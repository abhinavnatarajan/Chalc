#include <algorithm>
#include <array>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/multifiltration/_solver.h>
#include <chalc/multifiltration/delaunay_cech.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace chalc::multifiltration {

namespace {

// Evaluate exact 2-ball intersection distance in pre-projected 2D local coordinates where
// center_a -> (0, 0), center_b -> (dist_ab, 0), target -> (target_x, target_y).
auto two_ball_dist_local_2d(
	const double dist_ab,
	const double target_x,
	const double target_y,
	const double dist_to_a,
	const double dist_to_b,
	const double ra,
	const double rb
) noexcept -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (!(ra > 0.0 && rb > 0.0 && (ra + rb) * (1.0 + GEOM_TOL) >= dist_ab)) {
		return inf;
	}

	const bool target_inside =
		(dist_to_a <= ra * (1.0 + GEOM_TOL)) && (dist_to_b <= rb * (1.0 + GEOM_TOL));
	const bool b_inside_a = ra * (1.0 + GEOM_TOL) >= dist_ab + rb;
	const bool a_inside_b = rb * (1.0 + GEOM_TOL) >= dist_ab + ra;

	double best = target_inside ? 0.0 : inf;
	if (b_inside_a) {
		best = std::min(best, std::max(0.0, dist_to_b - rb));
	}
	if (a_inside_b) {
		best = std::min(best, std::max(0.0, dist_to_a - ra));
	}

	if (!b_inside_a && !a_inside_b) {
		const double chord_x      = (ra * ra - rb * rb + dist_ab * dist_ab) / (2.0 * dist_ab);
		const double chord_h      = std::sqrt(std::max(0.0, ra * ra - chord_x * chord_x));
		const double dist_corners = std::min(
			std::hypot(target_x - chord_x, target_y - chord_h),
			std::hypot(target_x - chord_x, target_y + chord_h)
		);
		best = std::min(best, dist_corners);

		if (dist_to_a > GEOM_TOL * dist_ab) {
			const double proj_x = ra * (target_x / dist_to_a);
			const double proj_y = ra * (target_y / dist_to_a);
			if (std::hypot(proj_x - dist_ab, proj_y) <= rb * (1.0 + GEOM_TOL)) {
				best = std::min(best, std::abs(dist_to_a - ra));
			}
		}
		if (dist_to_b > GEOM_TOL * dist_ab) {
			const double proj_x = dist_ab + rb * ((target_x - dist_ab) / dist_to_b);
			const double proj_y = rb * (target_y / dist_to_b);
			if (std::hypot(proj_x, proj_y) <= ra * (1.0 + GEOM_TOL)) {
				best = std::min(best, std::abs(dist_to_b - rb));
			}
		}
	}
	return best;
}

// Closest point to `target` on the 2-sphere intersection S_i cap S_j in R^d (d >= 3),
// tie-breaking toward `center_k` when `target` lies on the symmetry axis through a_i and a_j.
auto three_ball_circle_cand(
	const Eigen::Ref<const Eigen::VectorXd>& center_i,
	const Eigen::Ref<const Eigen::VectorXd>& center_j,
	const Eigen::Ref<const Eigen::VectorXd>& center_k,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             radius_i,
	const double                             radius_j
) -> std::optional<Eigen::VectorXd> {
	const Eigen::VectorXd axis_vec    = center_j - center_i;
	const double          dist_ij     = axis_vec.norm();
	const double          radius_sum  = radius_i + radius_j;
	const double          radius_diff = std::abs(radius_i - radius_j);
	if (dist_ij <= GEOM_TOL * std::max(radius_sum, MIN_SCALE)) {
		return std::nullopt;
	}
	if (dist_ij > radius_sum * (1.0 + GEOM_TOL) || dist_ij < radius_diff * (1.0 - GEOM_TOL)) {
		return std::nullopt;
	}

	const Eigen::VectorXd axis_unit = axis_vec / dist_ij;
	const double          plane_offset =
		(radius_i * radius_i - radius_j * radius_j + dist_ij * dist_ij) / (2.0 * dist_ij);
	const double          r_i_sq     = radius_i * radius_i;
	const double          offset_sq  = plane_offset * plane_offset;
	const double          rho_sq     = r_i_sq - offset_sq;
	const Eigen::VectorXd circle_mid = center_i + plane_offset * axis_unit;
	if (rho_sq <= GEOM_TOL * std::max(r_i_sq, offset_sq)) {
		return circle_mid;
	}

	const double          rho              = std::sqrt(rho_sq);
	const Eigen::VectorXd diff_target      = target - circle_mid;
	const Eigen::VectorXd perp_target      = diff_target - diff_target.dot(axis_unit) * axis_unit;
	const double          perp_target_norm = perp_target.norm();
	if (perp_target_norm > GEOM_TOL * std::max(rho, diff_target.norm())) {
		return circle_mid + (rho / perp_target_norm) * perp_target;
	}

	const Eigen::VectorXd diff_k      = center_k - circle_mid;
	const Eigen::VectorXd perp_k      = diff_k - diff_k.dot(axis_unit) * axis_unit;
	const double          perp_k_norm = perp_k.norm();
	if (perp_k_norm > GEOM_TOL * std::max(rho, diff_k.norm())) {
		return circle_mid + (rho / perp_k_norm) * perp_k;
	}

	Eigen::Index min_coord_idx = 0;
	axis_unit.cwiseAbs().minCoeff(&min_coord_idx);
	Eigen::VectorXd coord_basis = Eigen::VectorXd::Zero(axis_unit.size());
	coord_basis[min_coord_idx]  = 1.0;
	const Eigen::VectorXd orth  = coord_basis - coord_basis.dot(axis_unit) * axis_unit;
	return circle_mid + (rho / orth.norm()) * orth;
}

// Exact distance from `target` to the triple-sphere intersection S_0 cap S_1 cap S_2 in R^d (d >=
// 3).
auto three_ball_triple_dist(
	const Eigen::Ref<const Eigen::VectorXd>& center_0,
	const Eigen::Ref<const Eigen::VectorXd>& center_1,
	const Eigen::Ref<const Eigen::VectorXd>& center_2,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             r0,
	const double                             r1,
	const double                             r2
) -> double {
	constexpr double      inf        = std::numeric_limits<double>::infinity();
	const Eigen::VectorXd e1         = center_1 - center_0;
	const Eigen::VectorXd e2         = center_2 - center_0;
	const double          g11        = e1.squaredNorm();
	const double          g12        = e1.dot(e2);
	const double          g22        = e2.squaredNorm();
	const double          det        = g11 * g22 - g12 * g12;
	const double          lambda_max = 0.5 * (g11 + g22 + std::hypot(g11 - g22, 2.0 * g12));
	if (lambda_max <= 0.0 || det <= DET_TOL * lambda_max * lambda_max) {
		return inf;
	}

	const double          rhs_1        = 0.5 * (g11 + r0 * r0 - r1 * r1);
	const double          rhs_2        = 0.5 * (g22 + r0 * r0 - r2 * r2);
	const double          alpha_1      = (g22 * rhs_1 - g12 * rhs_2) / det;
	const double          alpha_2      = (-g12 * rhs_1 + g11 * rhs_2) / det;
	const Eigen::VectorXd p0           = center_0 + alpha_1 * e1 + alpha_2 * e2;
	const double          r0_sq        = r0 * r0;
	const double          foot_dist_sq = (p0 - center_0).squaredNorm();
	const double          rho3_sq      = r0_sq - foot_dist_sq;
	if (rho3_sq < -GEOM_TOL * std::max(r0_sq, foot_dist_sq)) {
		return inf;
	}

	const double          rho3   = std::sqrt(std::max(0.0, rho3_sq));
	const Eigen::VectorXd offset = target - p0;
	const double          dot_1  = offset.dot(e1);
	const double          dot_2  = offset.dot(e2);
	const Eigen::VectorXd v_par =
		((g22 * dot_1 - g12 * dot_2) / det) * e1 + ((-g12 * dot_1 + g11 * dot_2) / det) * e2;
	const Eigen::VectorXd w_perp = offset - v_par;
	return std::hypot(v_par.norm(), w_perp.norm() - rho3);
}

// Constant unit radial direction on S_i cap S_j when r_i == r_j.
auto equal_circle_radial_dir(
	const Eigen::Ref<const Eigen::VectorXd>& midpoint,
	const Eigen::Ref<const Eigen::VectorXd>& axis_unit,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& third_center,
	const double                             scale
) -> Eigen::VectorXd {
	const Eigen::VectorXd diff_target      = target - midpoint;
	const Eigen::VectorXd perp_target      = diff_target - diff_target.dot(axis_unit) * axis_unit;
	const double          perp_target_norm = perp_target.norm();
	if (perp_target_norm > GEOM_TOL * std::max(scale, diff_target.norm())) {
		return perp_target / perp_target_norm;
	}

	const Eigen::VectorXd diff_third      = third_center - midpoint;
	const Eigen::VectorXd perp_third      = diff_third - diff_third.dot(axis_unit) * axis_unit;
	const double          perp_third_norm = perp_third.norm();
	if (perp_third_norm > GEOM_TOL * std::max(scale, diff_third.norm())) {
		return perp_third / perp_third_norm;
	}

	Eigen::Index min_coord_idx = 0;
	axis_unit.cwiseAbs().minCoeff(&min_coord_idx);
	Eigen::VectorXd coord_basis = Eigen::VectorXd::Zero(axis_unit.size());
	coord_basis[min_coord_idx]  = 1.0;
	const Eigen::VectorXd orth  = coord_basis - coord_basis.dot(axis_unit) * axis_unit;
	return orth / orth.norm();
}

}  // namespace

auto disks_intersect_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool {
	if (centers.rows() != 2) {
		throw std::invalid_argument("`disks_intersect_2d` requires centers of shape (2, m).");
	}
	if (radii.size() != centers.cols()) {
		throw std::invalid_argument("`radii` length must match `centers` column count.");
	}
	if (!pairwise_disks_compatible(centers, radii)) {
		return false;
	}
	const Eigen::Index m = centers.cols();

	auto all_inside = [&](const double px, const double py) noexcept -> bool {
		for (Eigen::Index k = 0; k < m; ++k) {
			const double dx = centers(0, k) - px;
			const double dy = centers(1, k) - py;
			if (std::hypot(dx, dy) > radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	};

	// Witness group 1: disk centers.
	for (Eigen::Index i = 0; i < m; ++i) {
		if (all_inside(centers(0, i), centers(1, i))) {
			return true;
		}
	}

	// Witness group 2: pairwise circle-circle intersections.
	for (Eigen::Index i = 0; i < m; ++i) {
		const double c0x = centers(0, i);
		const double c0y = centers(1, i);
		const double r0  = radii[i];
		for (Eigen::Index j = i + 1; j < m; ++j) {
			const double dx          = centers(0, j) - c0x;
			const double dy          = centers(1, j) - c0y;
			const double dist        = std::hypot(dx, dy);
			const double r1          = radii[j];
			const double radius_sum  = r0 + r1;
			const double radius_diff = std::abs(r0 - r1);
			if (dist <= GEOM_TOL * std::max(radius_sum, MIN_SCALE)) {
				continue;
			}
			if (dist > radius_sum * (1.0 + GEOM_TOL) || dist < radius_diff * (1.0 - GEOM_TOL)) {
				continue;
			}

			const double chord_offset  = (r0 * r0 - r1 * r1 + dist * dist) / (2.0 * dist);
			const double r0_sq         = r0 * r0;
			const double offset_sq     = chord_offset * chord_offset;
			const double half_chord_sq = r0_sq - offset_sq;
			const double mid_x         = c0x + (chord_offset / dist) * dx;
			const double mid_y         = c0y + (chord_offset / dist) * dy;
			if (half_chord_sq <= GEOM_TOL * std::max(r0_sq, offset_sq)) {
				if (all_inside(mid_x, mid_y)) {
					return true;
				}
				continue;
			}

			const double scale = std::sqrt(half_chord_sq) / dist;
			const double px    = -dy * scale;
			const double py    = dx * scale;
			if (all_inside(mid_x + px, mid_y + py) || all_inside(mid_x - px, mid_y - py)) {
				return true;
			}
		}
	}
	return false;
}

auto delcech_two_ball_dist_nd_scalar(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             radius_a,
	const double                             radius_b
) -> double {
	constexpr double      inf     = std::numeric_limits<double>::infinity();
	const Eigen::VectorXd diff_ab = center_b - center_a;
	const double          dist_ab = diff_ab.norm();
	if (!(radius_a > 0.0 && radius_b > 0.0 &&
	      (radius_a + radius_b) * (1.0 + GEOM_TOL) >= dist_ab)) {
		return inf;
	}

	const Eigen::VectorXd diff_at   = target - center_a;
	const double          dist_to_a = diff_at.norm();
	if (dist_ab <= GEOM_TOL * std::max(dist_to_a, MIN_SCALE)) {
		return std::max(0.0, dist_to_a - std::min(radius_a, radius_b));
	}

	const Eigen::VectorXd axis_e1   = diff_ab / dist_ab;
	const double          target_x  = diff_at.dot(axis_e1);
	const double          target_y  = (diff_at - target_x * axis_e1).norm();
	const double          d_a_local = std::hypot(target_x, target_y);
	const double          d_b_local = std::hypot(target_x - dist_ab, target_y);
	return two_ball_dist_local_2d(
		dist_ab,
		target_x,
		target_y,
		d_a_local,
		d_b_local,
		radius_a,
		radius_b
	);
}

auto delcech_two_ball_dist_nd(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& radii_a,
	const Eigen::Ref<const Eigen::VectorXd>& radii_b
) -> Eigen::VectorXd {
	if (radii_a.size() != radii_b.size()) {
		throw std::invalid_argument("`radii_a` and `radii_b` must have matching length.");
	}
	constexpr double   inf = std::numeric_limits<double>::infinity();
	const Eigen::Index n   = radii_a.size();
	Eigen::VectorXd    out = Eigen::VectorXd::Constant(n, inf);
	if (n == 0) {
		return out;
	}

	const Eigen::VectorXd diff_ab   = center_b - center_a;
	const double          dist_ab   = diff_ab.norm();
	const Eigen::VectorXd diff_at   = target - center_a;
	const double          dist_to_a = diff_at.norm();

	if (dist_ab <= GEOM_TOL * std::max(dist_to_a, MIN_SCALE)) {
		for (Eigen::Index i = 0; i < n; ++i) {
			const double ra = radii_a[i];
			const double rb = radii_b[i];
			if (ra > 0.0 && rb > 0.0 && (ra + rb) * (1.0 + GEOM_TOL) >= dist_ab) {
				out[i] = std::max(0.0, dist_to_a - std::min(ra, rb));
			}
		}
		return out;
	}

	const Eigen::VectorXd axis_e1   = diff_ab / dist_ab;
	const double          target_x  = diff_at.dot(axis_e1);
	const double          target_y  = (diff_at - target_x * axis_e1).norm();
	const double          d_a_local = std::hypot(target_x, target_y);
	const double          d_b_local = std::hypot(target_x - dist_ab, target_y);

	for (Eigen::Index i = 0; i < n; ++i) {
		out[i] = two_ball_dist_local_2d(
			dist_ab,
			target_x,
			target_y,
			d_a_local,
			d_b_local,
			radii_a[i],
			radii_b[i]
		);
	}
	return out;
}

auto delcech_three_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> double {
	if (centers.cols() != 3 || radii.size() != 3 || target.size() != centers.rows()) {
		throw std::invalid_argument(
			"`delcech_three_ball_dist_nd` requires centers (d, 3), radii (3,), target (d,)."
		);
	}
	constexpr double inf = std::numeric_limits<double>::infinity();
	if ((radii.array() <= 0.0).any() || !pairwise_disks_compatible(centers, radii)) {
		return inf;
	}

	auto inside_all_balls = [&](const Eigen::Ref<const Eigen::VectorXd>& pt) -> bool {
		for (Eigen::Index k = 0; k < 3; ++k) {
			if ((centers.col(k) - pt).norm() > radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	};

	if (inside_all_balls(target)) {
		return 0.0;
	}

	double best_dist = inf;
	// Group 1: single-sphere radial projections.
	for (Eigen::Index i = 0; i < 3; ++i) {
		const Eigen::VectorXd diff      = target - centers.col(i);
		const double          dist_to_i = diff.norm();
		const double          radius_i  = radii[i];
		if (dist_to_i > GEOM_TOL * std::max(radius_i, MIN_SCALE)) {
			const Eigen::VectorXd cand_pt = centers.col(i) + (radius_i / dist_to_i) * diff;
			if (inside_all_balls(cand_pt)) {
				best_dist = std::min(best_dist, std::abs(dist_to_i - radius_i));
			}
		}
	}

	// Group 2: pairwise 2-sphere intersections.
	constexpr std::array<std::array<Eigen::Index, 3>, 3> pairs = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	for (const auto& [idx_i, idx_j, idx_k]: pairs) {
		const auto cand_pt = three_ball_circle_cand(
			centers.col(idx_i),
			centers.col(idx_j),
			centers.col(idx_k),
			target,
			radii[idx_i],
			radii[idx_j]
		);
		if (cand_pt.has_value() && inside_all_balls(*cand_pt)) {
			best_dist = std::min(best_dist, (*cand_pt - target).norm());
		}
	}

	// Group 3: triple-sphere intersection.
	const double triple_dist = three_ball_triple_dist(
		centers.col(0),
		centers.col(1),
		centers.col(2),
		target,
		radii[0],
		radii[1],
		radii[2]
	);
	return std::min(best_dist, triple_dist);
}

auto delcech_three_equal_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii_arr,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> Eigen::VectorXd {
	if (centers.cols() != 3 || target.size() != centers.rows()) {
		throw std::invalid_argument(
			"`delcech_three_equal_ball_dist_nd` requires centers (d, 3) and target (d,)."
		);
	}
	constexpr double   inf = std::numeric_limits<double>::infinity();
	const Eigen::Index n   = radii_arr.size();
	Eigen::VectorXd    out = Eigen::VectorXd::Constant(n, inf);
	if (n == 0) {
		return out;
	}

	const double max_pair_dist = std::max(
		{(centers.col(1) - centers.col(0)).norm(),
		 (centers.col(2) - centers.col(0)).norm(),
		 (centers.col(2) - centers.col(1)).norm()}
	);

	// Precompute Group 0 quantities.
	std::array<double, 3> dists_to_target{};
	for (Eigen::Index i = 0; i < 3; ++i) {
		dists_to_target[static_cast<size_t>(i)] = (centers.col(i) - target).norm();
	}
	const double max_dist_to_target =
		std::max({dists_to_target[0], dists_to_target[1], dists_to_target[2]});

	// Precompute Group 1 quantities (one active sphere).
	struct Group1Data {
		bool                  active{false};
		double                dist_i{0.0};
		std::array<double, 2> d_ij_sq{};
		std::array<double, 2> dot_ij{};
	};

	std::array<Group1Data, 3> g1{};
	for (Eigen::Index i = 0; i < 3; ++i) {
		const double dist_i = dists_to_target[static_cast<size_t>(i)];
		if (dist_i <= GEOM_TOL * std::max(max_pair_dist, MIN_SCALE)) {
			continue;
		}
		auto& item                     = g1[static_cast<size_t>(i)];
		item.active                    = true;
		item.dist_i                    = dist_i;
		const Eigen::VectorXd rad_unit = (target - centers.col(i)) / dist_i;
		size_t                slot     = 0;
		for (Eigen::Index j = 0; j < 3; ++j) {
			if (j == i) {
				continue;
			}
			const Eigen::VectorXd delta_ij = centers.col(i) - centers.col(j);
			item.d_ij_sq[slot]             = delta_ij.squaredNorm();
			item.dot_ij[slot]              = delta_ij.dot(rad_unit);
			++slot;
		}
	}

	// Precompute Group 2 quantities (two active spheres).
	struct Group2Data {
		bool   active{false};
		double half_d_sq{0.0};
		double diff_mid_k_sq{0.0};
		double diff_mid_k_dot_w{0.0};
		double h_par{0.0};
		double h_perp{0.0};
	};

	constexpr std::array<std::array<Eigen::Index, 3>, 3> pairs = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	std::array<Group2Data, 3> g2{};
	for (size_t p = 0; p < 3; ++p) {
		const auto [idx_i, idx_j, idx_k] = pairs[p];
		const Eigen::VectorXd axis_vec   = centers.col(idx_j) - centers.col(idx_i);
		const double          dist_ij    = axis_vec.norm();
		if (dist_ij <= GEOM_TOL * std::max(max_pair_dist, MIN_SCALE)) {
			continue;
		}
		auto& item                      = g2[p];
		item.active                     = true;
		item.half_d_sq                  = 0.25 * dist_ij * dist_ij;
		const Eigen::VectorXd midpoint  = 0.5 * (centers.col(idx_i) + centers.col(idx_j));
		const Eigen::VectorXd axis_unit = axis_vec / dist_ij;
		const Eigen::VectorXd rad_unit =
			equal_circle_radial_dir(midpoint, axis_unit, target, centers.col(idx_k), dist_ij);

		const Eigen::VectorXd diff_mid_k = midpoint - centers.col(idx_k);
		item.diff_mid_k_sq               = diff_mid_k.squaredNorm();
		item.diff_mid_k_dot_w            = diff_mid_k.dot(rad_unit);

		const Eigen::VectorXd diff_target = target - midpoint;
		const double          proj_par    = diff_target.dot(axis_unit);
		item.h_par                        = std::abs(proj_par);
		item.h_perp                       = (diff_target - proj_par * axis_unit).norm();
	}

	// Precompute Group 3 quantities (three active spheres).
	bool                  g3_active   = false;
	double                r_circ_sq   = 0.0;
	double                v_par_norm  = 0.0;
	double                w_perp_norm = 0.0;
	const Eigen::VectorXd e1          = centers.col(1) - centers.col(0);
	const Eigen::VectorXd e2          = centers.col(2) - centers.col(0);
	const double          g11         = e1.squaredNorm();
	const double          g12         = e1.dot(e2);
	const double          g22         = e2.squaredNorm();
	const double          gram_det    = g11 * g22 - g12 * g12;
	const double          lambda_max  = 0.5 * (g11 + g22 + std::hypot(g11 - g22, 2.0 * g12));
	if (lambda_max > 0.0 && gram_det > DET_TOL * lambda_max * lambda_max) {
		g3_active                   = true;
		const double          rhs_1 = 0.5 * g11;
		const double          rhs_2 = 0.5 * g22;
		const Eigen::VectorXd cc  = centers.col(0) + ((g22 * rhs_1 - g12 * rhs_2) / gram_det) * e1 +
		                            ((-g12 * rhs_1 + g11 * rhs_2) / gram_det) * e2;
		r_circ_sq                 = (cc - centers.col(0)).squaredNorm();
		const Eigen::VectorXd off = target - cc;
		const double          dot_1 = off.dot(e1);
		const double          dot_2 = off.dot(e2);
		const Eigen::VectorXd v_par = ((g22 * dot_1 - g12 * dot_2) / gram_det) * e1 +
		                              ((-g12 * dot_1 + g11 * dot_2) / gram_det) * e2;
		v_par_norm                  = v_par.norm();
		w_perp_norm                 = (off - v_par).norm();
	}

	const double tol_sq_factor = (1.0 + GEOM_TOL) * (1.0 + GEOM_TOL);
	for (Eigen::Index k = 0; k < n; ++k) {
		const double r = radii_arr[k];
		if (!(r > 0.0 && 2.0 * r * (1.0 + GEOM_TOL) >= max_pair_dist)) {
			continue;
		}
		if (r * (1.0 + GEOM_TOL) >= max_dist_to_target) {
			out[k] = 0.0;
			continue;
		}

		const double r_sq     = r * r;
		const double r_tol_sq = r_sq * tol_sq_factor;
		double       best     = inf;

		// Group 1.
		for (const auto& item: g1) {
			if (!item.active) {
				continue;
			}
			if (item.d_ij_sq[0] + 2.0 * r * item.dot_ij[0] + r_sq <= r_tol_sq &&
			    item.d_ij_sq[1] + 2.0 * r * item.dot_ij[1] + r_sq <= r_tol_sq) {
				best = std::min(best, std::abs(item.dist_i - r));
			}
		}

		// Group 2.
		for (const auto& item: g2) {
			if (!item.active) {
				continue;
			}
			const double rho_sq = r_sq - item.half_d_sq;
			if (rho_sq < -GEOM_TOL * std::max(r_sq, item.half_d_sq)) {
				continue;
			}
			const double rho = std::sqrt(std::max(0.0, rho_sq));
			if (item.diff_mid_k_sq + 2.0 * rho * item.diff_mid_k_dot_w + rho * rho <= r_tol_sq) {
				best = std::min(best, std::hypot(item.h_par, item.h_perp - rho));
			}
		}

		// Group 3.
		if (g3_active) {
			const double rho3_sq = r_sq - r_circ_sq;
			if (rho3_sq >= -GEOM_TOL * std::max(r_sq, r_circ_sq)) {
				const double rho3 = std::sqrt(std::max(0.0, rho3_sq));
				best              = std::min(best, std::hypot(v_par_norm, w_perp_norm - rho3));
			}
		}

		out[k] = best;
	}
	return out;
}

DelCechEngine::DelCechEngine(Eigen::MatrixXd points, std::vector<Colour> colours) :
	ChromaticMultifiltrationBase(std::move(points), std::move(colours)) {
	const Index num_points = base_complex_.num_vertices();
	const Index max_dim    = base_complex_.dimension();

	Filtration mono_filt(num_points, max_dim);
	for (Index v = 0; v < num_points; ++v) {
		mono_filt.set_vertex_colour(v, colours_[v]);
	}

	std::vector<std::vector<Index>> mono_to_base(static_cast<size_t>(max_dim) + 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index count = base_complex_.size_in_dimension(dim);
		for (Index id = 0; id < count; ++id) {
			if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
				const auto [mono_id, inserted] =
					mono_filt.add_simplex_sorted_unchecked(verts_of(dim, id), 0.0);
				if (inserted) {
					if (mono_to_base[dim].size() <= mono_id) {
						mono_to_base[dim].resize(static_cast<size_t>(mono_id) + 1, INVALID_IDX);
					}
					mono_to_base[dim][mono_id] = id;
				}
			}
		}
	}
	mono_filt.propagate_colours();
	chalc::intersect_with_cech_parallel<ArithmeticPrecision::DOUBLE>(mono_filt, points_);

	constexpr double nan_val = std::numeric_limits<double>::quiet_NaN();
	mono_radius_by_dim_.resize(static_cast<size_t>(max_dim) + 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		mono_radius_by_dim_[dim].assign(base_complex_.size_in_dimension(dim), nan_val);
		const Index mono_count = mono_filt.size_in_dimension(dim);
		for (Index mono_id = 0; mono_id < mono_count; ++mono_id) {
			Index base_id = INVALID_IDX;
			if (mono_id < mono_to_base[dim].size()) {
				base_id = mono_to_base[dim][mono_id];
			}
			if (base_id == INVALID_IDX) {
				// Face inserted implicitly while adding a higher-dimensional monochromatic simplex.
				const auto verts = mono_filt.vertex_idxs_at(dim, mono_id);
				base_id          = base_complex_.find_simplex_sorted_unchecked(verts);
			}
			if (base_id != INVALID_IDX) {
				mono_radius_by_dim_[dim][base_id] = mono_filt.value_at(dim, mono_id);
			}
		}
	}
}

auto DelCechEngine::get_mono_radius(
	const Index                  dim,
	const Index                  id,
	const std::span<const Index> verts
) const -> std::optional<double> {
	(void)verts;
	if (dim == 0 || dim >= mono_radius_by_dim_.size()) {
		return std::nullopt;
	}
	const double r = mono_radius_by_dim_[dim][id];
	if (std::isnan(r)) {
		return std::nullopt;
	}
	return r;
}

auto DelCechEngine::diagonal_birth_time(const Index dim, const Index id) const noexcept
	-> std::optional<double> {
	if (dim == 0) {
		return 0.0;
	}
	if (dim < mono_radius_by_dim_.size()) {
		const double r = mono_radius_by_dim_[dim][id];
		if (!std::isnan(r)) {
			return r;
		}
	}
	if (dim == 1) {
		const auto verts = verts_of(1, id);
		return 0.5 * (points_.col(static_cast<Eigen::Index>(verts[0])) -
		              points_.col(static_cast<Eigen::Index>(verts[1])))
		                 .norm();
	}
	return std::nullopt;
}

auto DelCechEngine::closed_form_ray_birth_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir
) const -> std::optional<double> {
	const auto mono_birth =
		ChromaticMultifiltrationBase::closed_form_ray_birth_interior(dim, id, verts, ray_dir);
	if (mono_birth.has_value()) {
		return mono_birth;
	}
	if (dim == 1) {
		const Index  v0       = verts[0];
		const Index  v1       = verts[1];
		const double edge_len = (points_.col(static_cast<Eigen::Index>(v0)) -
		                         points_.col(static_cast<Eigen::Index>(v1)))
		                            .norm();
		return edge_len / (ray_dir[colours_[v0]] + ray_dir[colours_[v1]]);
	}
	return std::nullopt;
}

auto DelCechEngine::find_singleton_colour(
	const std::span<const Index>        verts,
	const std::vector<Eigen::VectorXd>* axes
) const -> std::optional<SingletonInfo> {
	std::array<uint8_t, MAX_NUM_COLOURS> counts{};
	std::array<Index, MAX_NUM_COLOURS>   first_vert{};
	std::array<Colour, MAX_NUM_COLOURS>  order{};
	uint8_t                              num_seen = 0;

	for (const Index v: verts) {
		const Colour c = colours_[v];
		if (counts[c] == 0) {
			first_vert[c]     = v;
			order[num_seen++] = c;
		}
		++counts[c];
	}

	std::optional<SingletonInfo> best;
	Eigen::Index                 best_axis_len = -1;
	for (uint8_t k = 0; k < num_seen; ++k) {
		const Colour c = order[k];
		if (counts[c] != 1) {
			continue;
		}
		if (axes == nullptr) {
			return SingletonInfo{.single_colour = c, .single_vert = first_vert[c]};
		}
		const Eigen::Index axis_len = (*axes)[c].size();
		if (axis_len > best_axis_len) {
			best_axis_len = axis_len;
			best          = SingletonInfo{.single_colour = c, .single_vert = first_vert[c]};
		}
	}
	return best;
}

auto DelCechEngine::pick_drop_colour(
	const Index                         dim,
	const Index                         id,
	const std::span<const Index>        verts,
	const std::span<const Colour>       present,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::optional<Colour> {
	(void)dim;
	(void)id;
	(void)present;
	const auto found = find_singleton_colour(verts, &axes);
	if (!found.has_value()) {
		return std::nullopt;
	}
	return found->single_colour;
}

auto DelCechEngine::min_radius_for_colour(
	const Index                                dim,
	const Index                                id,
	const std::span<const Index>               verts,
	const Colour                               target_col,
	const std::array<double, MAX_NUM_COLOURS>& other_radii
) const -> std::optional<double> {
	(void)dim;
	(void)id;
	constexpr double inf = std::numeric_limits<double>::infinity();

	Index  target_vert  = INVALID_IDX;
	size_t target_count = 0;
	for (const Index v: verts) {
		if (colours_[v] == target_col) {
			target_vert = v;
			++target_count;
		}
	}
	if (target_count != 1) {
		return inf;
	}

	const Eigen::Index ambient_dim = points_.rows();
	const auto         target_pt   = points_.col(static_cast<Eigen::Index>(target_vert));
	const size_t       n_other     = verts.size() - 1;

	if (n_other == 1) {
		const Index  other_v = (verts[0] == target_vert) ? verts[1] : verts[0];
		const double edge_dist =
			(target_pt - points_.col(static_cast<Eigen::Index>(other_v))).norm();
		return std::max(0.0, edge_dist - other_radii[colours_[other_v]]);
	}

	if (n_other == 2 && ambient_dim >= 2) {
		std::array<Index, 2> other_v{};
		size_t               pos = 0;
		for (const Index v: verts) {
			if (v != target_vert) {
				other_v[pos++] = v;
			}
		}
		return delcech_two_ball_dist_nd_scalar(
			points_.col(static_cast<Eigen::Index>(other_v[0])),
			points_.col(static_cast<Eigen::Index>(other_v[1])),
			target_pt,
			other_radii[colours_[other_v[0]]],
			other_radii[colours_[other_v[1]]]
		);
	}

	if (ambient_dim == 1) {
		double lo_end = -inf;
		double hi_end = inf;
		double max_r  = 0.0;
		for (const Index v: verts) {
			if (v == target_vert) {
				continue;
			}
			const double c = points_(0, static_cast<Eigen::Index>(v));
			const double r = other_radii[colours_[v]];
			lo_end         = std::max(lo_end, c - r);
			hi_end         = std::min(hi_end, c + r);
			max_r          = std::max(max_r, r);
		}
		const double target_x = target_pt[0];
		const double scale    = std::max({max_r, std::abs(hi_end - lo_end), MIN_SCALE});
		if (lo_end > hi_end + GEOM_TOL * scale) {
			return inf;
		}
		return std::max({0.0, lo_end - target_x, target_x - hi_end});
	}

	Eigen::MatrixXd other_centers(ambient_dim, static_cast<Eigen::Index>(n_other));
	Eigen::VectorXd other_r(static_cast<Eigen::Index>(n_other));
	Eigen::Index    col_idx = 0;
	for (const Index v: verts) {
		if (v == target_vert) {
			continue;
		}
		other_centers.col(col_idx) = points_.col(static_cast<Eigen::Index>(v));
		other_r[col_idx]           = other_radii[colours_[v]];
		++col_idx;
	}

	if (n_other == 3 && ambient_dim >= 3) {
		return delcech_three_ball_dist_nd(other_centers, other_r, target_pt);
	}
	return project_onto_ball_poly_nd(target_pt, other_centers, other_r);
}

auto DelCechEngine::is_born_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	if (dim < mono_radius_by_dim_.size()) {
		const double mono_r = mono_radius_by_dim_[dim][id];
		if (!std::isnan(mono_r)) {
			return radii[colours_[verts[0]]] * (1.0 + GEOM_TOL) >= mono_r;
		}
	}

	if (dim == 1) {
		const Index  v0       = verts[0];
		const Index  v1       = verts[1];
		const double edge_len = (points_.col(static_cast<Eigen::Index>(v0)) -
		                         points_.col(static_cast<Eigen::Index>(v1)))
		                            .norm();
		return (radii[colours_[v0]] + radii[colours_[v1]]) * (1.0 + GEOM_TOL) >= edge_len;
	}

	const Eigen::Index ambient_dim = points_.rows();
	if (ambient_dim == 1) {
		constexpr double inf    = std::numeric_limits<double>::infinity();
		double           lo_end = -inf;
		double           hi_end = inf;
		double           max_r  = 0.0;
		for (const Index v: verts) {
			const double c = points_(0, static_cast<Eigen::Index>(v));
			const double r = radii[colours_[v]];
			lo_end         = std::max(lo_end, c - r);
			hi_end         = std::min(hi_end, c + r);
			max_r          = std::max(max_r, r);
		}
		const double scale = std::max({max_r, std::abs(hi_end - lo_end), MIN_SCALE});
		return lo_end <= hi_end + GEOM_TOL * scale;
	}

	if ((dim == 2 && ambient_dim >= 2) || (dim == 3 && ambient_dim >= 3)) {
		const auto found = find_singleton_colour(verts);
		if (found.has_value()) {
			std::array<double, MAX_NUM_COLOURS> other_radii{};
			for (const Index v: verts) {
				if (v != found->single_vert) {
					const Colour c = colours_[v];
					other_radii[c] = radii[c];
				}
			}
			const auto r_star =
				min_radius_for_colour(dim, id, verts, found->single_colour, other_radii);
			if (r_star.has_value()) {
				return radii[found->single_colour] * (1.0 + GEOM_TOL) >= *r_star;
			}
		}
	}

	const auto      m = static_cast<Eigen::Index>(verts.size());
	Eigen::MatrixXd centers(ambient_dim, m);
	Eigen::VectorXd simplex_radii(m);
	for (Eigen::Index k = 0; k < m; ++k) {
		const Index v    = verts[static_cast<size_t>(k)];
		centers.col(k)   = points_.col(static_cast<Eigen::Index>(v));
		simplex_radii[k] = radii[colours_[v]];
	}

	if (ambient_dim == 2) {
		return disks_intersect_2d(centers, simplex_radii);
	}
	return solve_ball_feasibility_nd(centers, simplex_radii);
}

auto DelCechEngine::grid_corners_pair(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	constexpr double inf = std::numeric_limits<double>::infinity();

	if (dim == 1) {
		const double    edge_len = (points_.col(static_cast<Eigen::Index>(verts[0])) -
		                            points_.col(static_cast<Eigen::Index>(verts[1])))
		                               .norm();
		Eigen::VectorXd r1_star(axis_0.size());
		for (Eigen::Index i = 0; i < axis_0.size(); ++i) {
			r1_star[i] = (axis_0[i] > 0.0) ? std::max(0.0, edge_len - axis_0[i]) : inf;
		}
		const double r1_at_zero_r0 =
			axis_has_zero(axis_0) ? boundary_min_other_radius(verts, col_0) : inf;
		const double r0_at_zero_r1 =
			axis_has_zero(axis_1) ? boundary_min_other_radius(verts, col_1) : inf;
		return corners_from_curve_2d(axis_0, axis_1, r1_star, r1_at_zero_r0, r0_at_zero_r1);
	}

	const Eigen::Index ambient_dim = points_.rows();
	const auto         found       = find_singleton_colour(verts);
	if (found.has_value()) {
		const Colour single_col  = found->single_colour;
		const Index  single_vert = found->single_vert;
		const Colour pair_col    = (single_col == col_0) ? col_1 : col_0;
		const bool   swapped     = (pair_col == col_1);

		const auto& axis_pair   = swapped ? axis_1 : axis_0;
		const auto& axis_single = swapped ? axis_0 : axis_1;

		if (dim == 2 && ambient_dim >= 2) {
			std::array<Index, 2> other_v{};
			size_t               pos = 0;
			for (const Index v: verts) {
				if (v != single_vert) {
					other_v[pos++] = v;
				}
			}
			const Eigen::VectorXd r_single_star = delcech_two_ball_dist_nd(
				points_.col(static_cast<Eigen::Index>(other_v[0])),
				points_.col(static_cast<Eigen::Index>(other_v[1])),
				points_.col(static_cast<Eigen::Index>(single_vert)),
				axis_pair,
				axis_pair
			);
			const double r_at_zero_pair =
				axis_has_zero(axis_pair) ? boundary_min_other_radius(verts, pair_col) : inf;
			const double r_at_zero_single =
				axis_has_zero(axis_single) ? boundary_min_other_radius(verts, single_col) : inf;
			return corners_from_curve_2d(
				axis_pair,
				axis_single,
				r_single_star,
				r_at_zero_pair,
				r_at_zero_single,
				swapped
			);
		}

		if (dim == 3 && ambient_dim >= 3) {
			Eigen::MatrixXd other_pts(ambient_dim, 3);
			Eigen::Index    col_idx = 0;
			for (const Index v: verts) {
				if (v != single_vert) {
					other_pts.col(col_idx++) = points_.col(static_cast<Eigen::Index>(v));
				}
			}
			const Eigen::VectorXd r_single_star = delcech_three_equal_ball_dist_nd(
				other_pts,
				axis_pair,
				points_.col(static_cast<Eigen::Index>(single_vert))
			);
			const double r_at_zero_pair =
				axis_has_zero(axis_pair) ? boundary_min_other_radius(verts, pair_col) : inf;
			const double r_at_zero_single =
				axis_has_zero(axis_single) ? boundary_min_other_radius(verts, single_col) : inf;
			return corners_from_curve_2d(
				axis_pair,
				axis_single,
				r_single_star,
				r_at_zero_pair,
				r_at_zero_single,
				swapped
			);
		}
	}

	return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
}

}  // namespace chalc::multifiltration
