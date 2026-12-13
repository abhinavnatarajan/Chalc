#include <algorithm>
#include <array>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/geometry/linear_algebra.h>
#include <chalc/multifiltration/_solver.h>
#include <chalc/multifiltration/delaunay_cech.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace chalc::multifiltration {

namespace {

// Choose a unit vector in R^d orthogonal to `axis_unit`, preferring the
// direction from `origin` toward `primary_ref`, then toward `secondary_ref`
// (for tie-breaking when `primary_ref` lies on the symmetry axis), and finally
// the coordinate basis vector least aligned with `axis_unit`.
//
// Used in Group 2 (two-sphere intersection S_i \cap S_j) of both the general
// 3-ball formula and the equal-radius 3-ball sweep to select the point on the
// intersection circle/sphere closest to `target` (or closest to the third ball
// center when `target` is equidistant from the entire circle).
[[nodiscard]]
auto pick_orthogonal_unit_direction(
	const Eigen::Ref<const Eigen::VectorXd>& origin,
	const Eigen::Ref<const Eigen::VectorXd>& axis_unit,
	const Eigen::Ref<const Eigen::VectorXd>& primary_ref,
	const Eigen::Ref<const Eigen::VectorXd>& secondary_ref,
	const double                             scale
) -> Eigen::VectorXd {
	const Eigen::VectorXd primary_diff = primary_ref - origin;
	const Eigen::VectorXd primary_perp = primary_diff - primary_diff.dot(axis_unit) * axis_unit;
	const double          primary_perp_norm = primary_perp.norm();
	if (primary_perp_norm > GEOM_TOL * std::max(scale, primary_diff.norm())) {
		return primary_perp / primary_perp_norm;
	}

	const Eigen::VectorXd secondary_diff = secondary_ref - origin;
	const Eigen::VectorXd secondary_perp =
		secondary_diff - secondary_diff.dot(axis_unit) * axis_unit;
	const double secondary_perp_norm = secondary_perp.norm();
	if (secondary_perp_norm > GEOM_TOL * std::max(scale, secondary_diff.norm())) {
		return secondary_perp / secondary_perp_norm;
	}

	// Both reference points lie on the symmetry axis; any unit vector orthogonal
	// to `axis_unit` gives the same distance. Pick the coordinate axis with the
	// smallest projection onto `axis_unit` to avoid cancellation.
	Eigen::Index min_coord_idx = 0;
	axis_unit.cwiseAbs().minCoeff(&min_coord_idx);
	Eigen::VectorXd coord_basis = Eigen::VectorXd::Zero(axis_unit.size());
	coord_basis[min_coord_idx]  = 1.0;
	const Eigen::VectorXd orth  = coord_basis - coord_basis.dot(axis_unit) * axis_unit;
	return orth / orth.norm();
}

// Compute the exact Euclidean distance from `target` to the 2-disk lens
// D((0, 0), radius_a) \cap D((center_dist, 0), radius_b) in pre-projected 2D
// local coordinates where:
//   - center_a sits at (0, 0),
//   - center_b sits at (center_dist, 0) with center_dist > 0,
//   - target sits at (target_x, target_y) with distances `dist_to_a` and
//     `dist_to_b` to the two centers.
//
// Evaluates all KKT candidates of the 2-disk lens:
//   - Interior: target itself -> distance 0.
//   - Nested disk containment: distance to the smaller nested disk.
//   - Transverse lens: the two circle-circle intersection corners
//     (chord_x, +/- chord_h), plus radial projections of target onto each
//     circular arc whenever the projected point lies inside the other disk.
[[nodiscard]]
auto two_ball_dist_local_2d(
	const double center_dist,
	const double target_x,
	const double target_y,
	const double dist_to_a,
	const double dist_to_b,
	const double radius_a,
	const double radius_b
) noexcept -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (!(radius_a > 0.0 && radius_b > 0.0 &&
	      (radius_a + radius_b) * (1.0 + GEOM_TOL) >= center_dist)) {
		return inf;
	}

	const bool target_inside =
		(dist_to_a <= radius_a * (1.0 + GEOM_TOL)) && (dist_to_b <= radius_b * (1.0 + GEOM_TOL));
	const bool b_inside_a = radius_a * (1.0 + GEOM_TOL) >= center_dist + radius_b;
	const bool a_inside_b = radius_b * (1.0 + GEOM_TOL) >= center_dist + radius_a;

	double best_dist = target_inside ? 0.0 : inf;
	if (b_inside_a) {
		best_dist = std::min(best_dist, std::max(0.0, dist_to_b - radius_b));
	}
	if (a_inside_b) {
		best_dist = std::min(best_dist, std::max(0.0, dist_to_a - radius_a));
	}

	if (!b_inside_a && !a_inside_b) {
		// Lens corners on S_a \cap S_b lie at (chord_x, +/- chord_h).
		const double chord_x =
			(radius_a * radius_a - radius_b * radius_b + center_dist * center_dist) /
			(2.0 * center_dist);
		const double chord_h = std::sqrt(std::max(0.0, radius_a * radius_a - chord_x * chord_x));
		const double corner_dist = std::min(
			std::hypot(target_x - chord_x, target_y - chord_h),
			std::hypot(target_x - chord_x, target_y + chord_h)
		);
		best_dist = std::min(best_dist, corner_dist);

		// Radial projection onto S_a (valid if inside D_b).
		if (dist_to_a > GEOM_TOL * center_dist) {
			const double proj_x = radius_a * (target_x / dist_to_a);
			const double proj_y = radius_a * (target_y / dist_to_a);
			if (std::hypot(proj_x - center_dist, proj_y) <= radius_b * (1.0 + GEOM_TOL)) {
				best_dist = std::min(best_dist, std::abs(dist_to_a - radius_a));
			}
		}

		// Radial projection onto S_b (valid if inside D_a).
		if (dist_to_b > GEOM_TOL * center_dist) {
			const double proj_x = center_dist + radius_b * ((target_x - center_dist) / dist_to_b);
			const double proj_y = radius_b * (target_y / dist_to_b);
			if (std::hypot(proj_x, proj_y) <= radius_a * (1.0 + GEOM_TOL)) {
				best_dist = std::min(best_dist, std::abs(dist_to_b - radius_b));
			}
		}
	}
	return best_dist;
}

// Compute the closest point to `target` on the codimension-2 sphere
// intersection S(center_i, radius_i) \cap S(center_j, radius_j) in R^d (d >= 3),
// tie-breaking toward `center_k` when `target` lies on the symmetry axis
// through `center_i` and `center_j`.
//
// Returns std::nullopt if the two spheres are concentric, separated, or
// strictly nested (no transverse boundary intersection).
[[nodiscard]]
auto three_ball_circle_candidate(
	const Eigen::Ref<const Eigen::VectorXd>& center_i,
	const Eigen::Ref<const Eigen::VectorXd>& center_j,
	const Eigen::Ref<const Eigen::VectorXd>& center_k,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             radius_i,
	const double                             radius_j
) -> std::optional<Eigen::VectorXd> {
	const Eigen::VectorXd axis_vec    = center_j - center_i;
	const double          center_dist = axis_vec.norm();
	const double          radius_sum  = radius_i + radius_j;
	const double          radius_diff = std::abs(radius_i - radius_j);
	if (center_dist <= GEOM_TOL * std::max(radius_sum, MIN_SCALE)) {
		return std::nullopt;
	}
	if (center_dist > radius_sum * (1.0 + GEOM_TOL) ||
	    center_dist < radius_diff * (1.0 - GEOM_TOL)) {
		return std::nullopt;
	}

	const Eigen::VectorXd axis_unit = axis_vec / center_dist;
	const double          r_i_sq    = radius_i * radius_i;
	const double          plane_offset =
		(r_i_sq - radius_j * radius_j + center_dist * center_dist) / (2.0 * center_dist);
	const double          offset_sq  = plane_offset * plane_offset;
	const double          rho_sq     = r_i_sq - offset_sq;
	const Eigen::VectorXd circle_mid = center_i + plane_offset * axis_unit;
	if (rho_sq <= GEOM_TOL * std::max(r_i_sq, offset_sq)) {
		// Tangent spheres intersect at the single point `circle_mid`.
		return circle_mid;
	}

	const double          circle_radius = std::sqrt(rho_sq);
	const Eigen::VectorXd radial_unit =
		pick_orthogonal_unit_direction(circle_mid, axis_unit, target, center_k, circle_radius);
	return circle_mid + circle_radius * radial_unit;
}

// Compute the exact Euclidean distance from `target` in R^d (d >= 3) to the
// codimension-3 triple-sphere intersection S_0 \cap S_1 \cap S_2, or +inf if
// the three spheres do not share a common point or their centers are collinear.
//
// In the 2D plane spanned by edge_01 = center_1 - center_0 and edge_02 =
// center_2 - center_0, the radical foot `radical_foot` satisfies the 2x2 Gram
// system for power equidistance from all three spheres, and S_0 \cap S_1 \cap S_2
// is the (d - 3)-sphere of radius `rho3 = sqrt(r0^2 - ||radical_foot - center_0||^2)`
// centered at `radical_foot` in the orthogonal complement of span(edge_01, edge_02).
// Decomposing `target - radical_foot = v_par + w_perp` into components parallel
// and perpendicular to span(edge_01, edge_02), the minimum distance to that
// sphere is `hypot(||v_par||, ||w_perp|| - rho3)`.
[[nodiscard]]
auto three_ball_triple_sphere_dist(
	const Eigen::Ref<const Eigen::VectorXd>& center_0,
	const Eigen::Ref<const Eigen::VectorXd>& center_1,
	const Eigen::Ref<const Eigen::VectorXd>& center_2,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             r0,
	const double                             r1,
	const double                             r2
) -> double {
	constexpr double      inf     = std::numeric_limits<double>::infinity();
	const Eigen::VectorXd edge_01 = center_1 - center_0;
	const Eigen::VectorXd edge_02 = center_2 - center_0;
	const double          gram_11 = edge_01.squaredNorm();
	const double          gram_12 = edge_01.dot(edge_02);
	const double          gram_22 = edge_02.squaredNorm();
	const double          rhs_1   = 0.5 * (gram_11 + r0 * r0 - r1 * r1);
	const double          rhs_2   = 0.5 * (gram_22 + r0 * r0 - r2 * r2);

	const auto foot_coeffs =
		chalc::geometry::solve_gram_2x2(gram_11, gram_12, gram_22, rhs_1, rhs_2, DET_TOL);
	if (!foot_coeffs.has_value()) {
		return inf;
	}

	const Eigen::VectorXd radical_foot =
		center_0 + foot_coeffs->first * edge_01 + foot_coeffs->second * edge_02;
	const double r0_sq        = r0 * r0;
	const double foot_dist_sq = (radical_foot - center_0).squaredNorm();
	const double rho3_sq      = r0_sq - foot_dist_sq;
	if (rho3_sq < -GEOM_TOL * std::max(r0_sq, foot_dist_sq)) {
		return inf;
	}

	const double          rho3        = std::sqrt(std::max(0.0, rho3_sq));
	const Eigen::VectorXd offset      = target - radical_foot;
	const auto            proj_coeffs = chalc::geometry::solve_gram_2x2(
		gram_11,
		gram_12,
		gram_22,
		offset.dot(edge_01),
		offset.dot(edge_02),
		DET_TOL
	);
	if (!proj_coeffs.has_value()) {
		return inf;
	}

	const Eigen::VectorXd v_par  = proj_coeffs->first * edge_01 + proj_coeffs->second * edge_02;
	const Eigen::VectorXd w_perp = offset - v_par;
	return std::hypot(v_par.norm(), w_perp.norm() - rho3);
}

// Intersect 1D closed intervals [x_v - r_v, x_v + r_v] over all vertices in
// `verts` except `skip_vert` (pass `INVALID_IDX` to include every vertex).
// Returns {lo_end, hi_end} if the intersection is non-empty within `GEOM_TOL`,
// or std::nullopt if empty. Shared by `is_born_interior` and
// `min_radius_for_colour` in ambient dimension 1.
template <typename RadiusLookup>
[[nodiscard]]
auto intersect_1d_balls(
	const Eigen::MatrixXd&       points,
	const std::span<const Index> verts,
	const Index                  skip_vert,
	const RadiusLookup&          radius_of_vert
) noexcept -> std::optional<std::pair<double, double>> {
	constexpr double inf        = std::numeric_limits<double>::infinity();
	double           lo_end     = -inf;
	double           hi_end     = inf;
	double           max_radius = 0.0;
	for (const Index vert: verts) {
		if (vert == skip_vert) {
			continue;
		}
		const double coord  = points(0, static_cast<Eigen::Index>(vert));
		const double radius = radius_of_vert(vert);
		lo_end              = std::max(lo_end, coord - radius);
		hi_end              = std::min(hi_end, coord + radius);
		max_radius          = std::max(max_radius, radius);
	}
	const double scale = std::max({max_radius, std::abs(hi_end - lo_end), MIN_SCALE});
	if (lo_end > hi_end + GEOM_TOL * scale) {
		return std::nullopt;
	}
	return std::make_pair(lo_end, hi_end);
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

	const Eigen::Index num_disks    = centers.cols();
	auto               in_all_disks = [&](const double px, const double py) noexcept -> bool {
		for (Eigen::Index k = 0; k < num_disks; ++k) {
			const double dx = centers(0, k) - px;
			const double dy = centers(1, k) - py;
			if (std::hypot(dx, dy) > radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	};

	// Witness group 1: individual disk centers (handles nested / interior cases).
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		if (in_all_disks(centers(0, i), centers(1, i))) {
			return true;
		}
	}

	// Witness group 2: pairwise boundary circle-circle intersections.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		for (Eigen::Index j = i + 1; j < num_disks; ++j) {
			if (chalc::geometry::for_each_circle_intersection_2d(
					centers(0, i),
					centers(1, i),
					radii[i],
					centers(0, j),
					centers(1, j),
					radii[j],
					GEOM_TOL,
					MIN_SCALE,
					in_all_disks
				)) {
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
	constexpr double      inf         = std::numeric_limits<double>::infinity();
	const Eigen::VectorXd diff_ab     = center_b - center_a;
	const double          center_dist = diff_ab.norm();
	if (!(radius_a > 0.0 && radius_b > 0.0 &&
	      (radius_a + radius_b) * (1.0 + GEOM_TOL) >= center_dist)) {
		return inf;
	}

	const Eigen::VectorXd diff_target = target - center_a;
	const double          dist_to_a   = diff_target.norm();
	if (center_dist <= GEOM_TOL * std::max(dist_to_a, MIN_SCALE)) {
		// Concentric balls: intersection is the smaller ball centered at center_a.
		return std::max(0.0, dist_to_a - std::min(radius_a, radius_b));
	}

	// Project target into the 2D symmetry plane spanned by (center_b - center_a)
	// and (target - center_a).
	const Eigen::VectorXd axis_unit = diff_ab / center_dist;
	const double          target_x  = diff_target.dot(axis_unit);
	const double          target_y  = (diff_target - target_x * axis_unit).norm();
	const double          d_a_local = std::hypot(target_x, target_y);
	const double          d_b_local = std::hypot(target_x - center_dist, target_y);
	return two_ball_dist_local_2d(
		center_dist,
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
	constexpr double   inf         = std::numeric_limits<double>::infinity();
	const Eigen::Index num_samples = radii_a.size();
	Eigen::VectorXd    result      = Eigen::VectorXd::Constant(num_samples, inf);
	if (num_samples == 0) {
		return result;
	}

	const Eigen::VectorXd diff_ab     = center_b - center_a;
	const double          center_dist = diff_ab.norm();
	const Eigen::VectorXd diff_target = target - center_a;
	const double          dist_to_a   = diff_target.norm();

	if (center_dist <= GEOM_TOL * std::max(dist_to_a, MIN_SCALE)) {
		for (Eigen::Index i = 0; i < num_samples; ++i) {
			const double ra = radii_a[i];
			const double rb = radii_b[i];
			if (ra > 0.0 && rb > 0.0 && (ra + rb) * (1.0 + GEOM_TOL) >= center_dist) {
				result[i] = std::max(0.0, dist_to_a - std::min(ra, rb));
			}
		}
		return result;
	}

	// Precompute the 2D local coordinates once for the entire radius sweep.
	const Eigen::VectorXd axis_unit = diff_ab / center_dist;
	const double          target_x  = diff_target.dot(axis_unit);
	const double          target_y  = (diff_target - target_x * axis_unit).norm();
	const double          d_a_local = std::hypot(target_x, target_y);
	const double          d_b_local = std::hypot(target_x - center_dist, target_y);

	for (Eigen::Index i = 0; i < num_samples; ++i) {
		result[i] = two_ball_dist_local_2d(
			center_dist,
			target_x,
			target_y,
			d_a_local,
			d_b_local,
			radii_a[i],
			radii_b[i]
		);
	}
	return result;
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

	// Group 0: target already lies inside all three balls.
	if (inside_all_balls(target)) {
		return 0.0;
	}

	double best_dist = inf;

	// Group 1: radial projection of target onto each single sphere S_i.
	for (Eigen::Index i = 0; i < 3; ++i) {
		const Eigen::VectorXd diff      = target - centers.col(i);
		const double          dist_to_i = diff.norm();
		const double          radius_i  = radii[i];
		if (dist_to_i > GEOM_TOL * std::max(radius_i, MIN_SCALE)) {
			const Eigen::VectorXd candidate = centers.col(i) + (radius_i / dist_to_i) * diff;
			if (inside_all_balls(candidate)) {
				best_dist = std::min(best_dist, std::abs(dist_to_i - radius_i));
			}
		}
	}

	// Group 2: closest point to target on each pairwise sphere intersection S_i \cap S_j.
	constexpr std::array<std::array<Eigen::Index, 3>, 3> pair_table = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	for (const auto& [idx_i, idx_j, idx_k]: pair_table) {
		const auto candidate = three_ball_circle_candidate(
			centers.col(idx_i),
			centers.col(idx_j),
			centers.col(idx_k),
			target,
			radii[idx_i],
			radii[idx_j]
		);
		if (candidate.has_value() && inside_all_balls(*candidate)) {
			best_dist = std::min(best_dist, (*candidate - target).norm());
		}
	}

	// Group 3: closest point to target on the triple-sphere intersection S_0 \cap S_1 \cap S_2.
	const double triple_dist = three_ball_triple_sphere_dist(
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
	constexpr double   inf         = std::numeric_limits<double>::infinity();
	const Eigen::Index num_samples = radii_arr.size();
	Eigen::VectorXd    result      = Eigen::VectorXd::Constant(num_samples, inf);
	if (num_samples == 0) {
		return result;
	}

	// Necessary pairwise overlap threshold: three equal-radius balls overlap
	// pairwise iff 2 * r >= max_{i < j} ||c_i - c_j||.
	const double max_pair_dist = std::max(
		{(centers.col(1) - centers.col(0)).norm(),
		 (centers.col(2) - centers.col(0)).norm(),
		 (centers.col(2) - centers.col(1)).norm()}
	);

	// Precompute Group 0 data (distances from target to each ball center).
	std::array<double, 3> dists_to_target{};
	for (Eigen::Index i = 0; i < 3; ++i) {
		dists_to_target[static_cast<size_t>(i)] = (centers.col(i) - target).norm();
	}
	const double max_dist_to_target =
		std::max({dists_to_target[0], dists_to_target[1], dists_to_target[2]});

	// Precompute Group 1 data (one active sphere S_i):
	// The radial projection of `target` onto S_i is y_i(r) = c_i + r * rad_unit,
	// whose squared distance to any other center c_j is
	//     ||y_i(r) - c_j||^2 = ||c_i - c_j||^2 + 2 * r * (c_i - c_j).rad_unit + r^2.
	struct SingleSpherePrecomp {
		bool                  active{false};
		double                dist_to_target{0.0};
		std::array<double, 2> other_center_dist_sq{};
		std::array<double, 2> other_center_dot_rad{};
	};

	std::array<SingleSpherePrecomp, 3> group1{};
	for (Eigen::Index i = 0; i < 3; ++i) {
		const double dist_i = dists_to_target[static_cast<size_t>(i)];
		if (dist_i <= GEOM_TOL * std::max(max_pair_dist, MIN_SCALE)) {
			continue;
		}
		auto& item                     = group1[static_cast<size_t>(i)];
		item.active                    = true;
		item.dist_to_target            = dist_i;
		const Eigen::VectorXd rad_unit = (target - centers.col(i)) / dist_i;
		size_t                slot     = 0;
		for (Eigen::Index j = 0; j < 3; ++j) {
			if (j == i) {
				continue;
			}
			const Eigen::VectorXd delta_ij  = centers.col(i) - centers.col(j);
			item.other_center_dist_sq[slot] = delta_ij.squaredNorm();
			item.other_center_dot_rad[slot] = delta_ij.dot(rad_unit);
			++slot;
		}
	}

	// Precompute Group 2 data (two active equal-radius spheres S_i \cap S_j):
	// Because r_i == r_j == r, the radical plane always passes through the fixed
	// midpoint m_{ij} = 0.5 * (c_i + c_j) with circle radius rho(r) = sqrt(r^2 -
	// (d_{ij}/2)^2), and the optimal radial direction `rad_unit` is independent
	// of r. Feasibility in ball D_k reduces to evaluating a quadratic in rho(r).
	struct PairSpherePrecomp {
		bool   active{false};
		double half_edge_sq{0.0};
		double mid_to_third_sq{0.0};
		double mid_to_third_dot_rad{0.0};
		double target_parallel_dist{0.0};
		double target_perp_dist{0.0};
	};

	constexpr std::array<std::array<Eigen::Index, 3>, 3> pair_table = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	std::array<PairSpherePrecomp, 3> group2{};
	for (size_t p = 0; p < 3; ++p) {
		const auto [idx_i, idx_j, idx_k] = pair_table[p];
		const Eigen::VectorXd axis_vec   = centers.col(idx_j) - centers.col(idx_i);
		const double          edge_dist  = axis_vec.norm();
		if (edge_dist <= GEOM_TOL * std::max(max_pair_dist, MIN_SCALE)) {
			continue;
		}
		auto& item                      = group2[p];
		item.active                     = true;
		item.half_edge_sq               = 0.25 * edge_dist * edge_dist;
		const Eigen::VectorXd midpoint  = 0.5 * (centers.col(idx_i) + centers.col(idx_j));
		const Eigen::VectorXd axis_unit = axis_vec / edge_dist;
		const Eigen::VectorXd rad_unit  = pick_orthogonal_unit_direction(
			midpoint,
			axis_unit,
			target,
			centers.col(idx_k),
			edge_dist
		);

		const Eigen::VectorXd mid_to_third = midpoint - centers.col(idx_k);
		item.mid_to_third_sq               = mid_to_third.squaredNorm();
		item.mid_to_third_dot_rad          = mid_to_third.dot(rad_unit);

		const Eigen::VectorXd target_from_mid = target - midpoint;
		const double          proj_parallel   = target_from_mid.dot(axis_unit);
		item.target_parallel_dist             = std::abs(proj_parallel);
		item.target_perp_dist = (target_from_mid - proj_parallel * axis_unit).norm();
	}

	// Precompute Group 3 data (all three equal-radius spheres S_0 \cap S_1 \cap S_2):
	// For equal radii, the radical foot in span(e1, e2) is the fixed triangle
	// circumcenter `circumcenter` with circumradius^2 = `circumradius_sq`, so
	// rho3(r) = sqrt(r^2 - circumradius_sq) and the parallel/perpendicular
	// offsets of `target` from `circumcenter` are independent of r.
	bool                  group3_active    = false;
	double                circumradius_sq  = 0.0;
	double                target_par_norm  = 0.0;
	double                target_perp_norm = 0.0;
	const Eigen::VectorXd edge_01          = centers.col(1) - centers.col(0);
	const Eigen::VectorXd edge_02          = centers.col(2) - centers.col(0);
	const double          gram_11          = edge_01.squaredNorm();
	const double          gram_12          = edge_01.dot(edge_02);
	const double          gram_22          = edge_02.squaredNorm();
	if (const auto circum_coeffs = chalc::geometry::solve_gram_2x2(
			gram_11,
			gram_12,
			gram_22,
			0.5 * gram_11,
			0.5 * gram_22,
			DET_TOL
		);
	    circum_coeffs.has_value()) {
		const Eigen::VectorXd circumcenter =
			centers.col(0) + circum_coeffs->first * edge_01 + circum_coeffs->second * edge_02;
		const Eigen::VectorXd target_offset = target - circumcenter;
		if (const auto proj_coeffs = chalc::geometry::solve_gram_2x2(
				gram_11,
				gram_12,
				gram_22,
				target_offset.dot(edge_01),
				target_offset.dot(edge_02),
				DET_TOL
			);
		    proj_coeffs.has_value()) {
			group3_active   = true;
			circumradius_sq = (circumcenter - centers.col(0)).squaredNorm();
			const Eigen::VectorXd v_par =
				proj_coeffs->first * edge_01 + proj_coeffs->second * edge_02;
			target_par_norm  = v_par.norm();
			target_perp_norm = (target_offset - v_par).norm();
		}
	}

	// Scalar sweep over `radii_arr`: O(1) arithmetic per radius sample.
	const double tol_sq_factor = (1.0 + GEOM_TOL) * (1.0 + GEOM_TOL);
	for (Eigen::Index sample_idx = 0; sample_idx < num_samples; ++sample_idx) {
		const double radius = radii_arr[sample_idx];
		if (!(radius > 0.0 && 2.0 * radius * (1.0 + GEOM_TOL) >= max_pair_dist)) {
			continue;
		}
		if (radius * (1.0 + GEOM_TOL) >= max_dist_to_target) {
			result[sample_idx] = 0.0;
			continue;
		}

		const double radius_sq = radius * radius;
		const double r_tol_sq  = radius_sq * tol_sq_factor;
		double       best_dist = inf;

		// Group 1 candidates.
		for (const auto& item: group1) {
			if (!item.active) {
				continue;
			}
			if (item.other_center_dist_sq[0] + 2.0 * radius * item.other_center_dot_rad[0] +
			            radius_sq <=
			        r_tol_sq &&
			    item.other_center_dist_sq[1] + 2.0 * radius * item.other_center_dot_rad[1] +
			            radius_sq <=
			        r_tol_sq) {
				best_dist = std::min(best_dist, std::abs(item.dist_to_target - radius));
			}
		}

		// Group 2 candidates.
		for (const auto& item: group2) {
			if (!item.active) {
				continue;
			}
			const double rho_sq = radius_sq - item.half_edge_sq;
			if (rho_sq < -GEOM_TOL * std::max(radius_sq, item.half_edge_sq)) {
				continue;
			}
			const double rho = std::sqrt(std::max(0.0, rho_sq));
			if (item.mid_to_third_sq + 2.0 * rho * item.mid_to_third_dot_rad + rho * rho <=
			    r_tol_sq) {
				best_dist = std::min(
					best_dist,
					std::hypot(item.target_parallel_dist, item.target_perp_dist - rho)
				);
			}
		}

		// Group 3 candidate.
		if (group3_active) {
			const double rho3_sq = radius_sq - circumradius_sq;
			if (rho3_sq >= -GEOM_TOL * std::max(radius_sq, circumradius_sq)) {
				const double rho3 = std::sqrt(std::max(0.0, rho3_sq));
				best_dist =
					std::min(best_dist, std::hypot(target_par_norm, target_perp_norm - rho3));
			}
		}

		result[sample_idx] = best_dist;
	}
	return result;
}

DelCechEngine::DelCechEngine(Eigen::MatrixXd points, std::vector<Colour> colours) :
	ChromaticMultifiltrationBase(std::move(points), std::move(colours)) {
	// Extract the monochromatic subcomplex of `base_complex_` and compute its
	// 1-parameter Čech radii in parallel in-place, avoiding computing 1-parameter
	// miniballs on polychromatic simplices that are never needed by DelCechEngine.
	const Index num_points = base_complex_.num_vertices();
	const Index max_dim    = base_complex_.dimension();

	Filtration mono_subcomplex(num_points, max_dim);
	for (Index vert = 0; vert < num_points; ++vert) {
		mono_subcomplex.set_vertex_colour(vert, colours_[vert]);
	}

	std::vector<std::vector<Index>> mono_to_base_id(static_cast<size_t>(max_dim) + 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index count = base_complex_.size_in_dimension(dim);
		for (Index id = 0; id < count; ++id) {
			if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
				const auto [mono_id, inserted] =
					mono_subcomplex.add_simplex_sorted_unchecked(verts_of(dim, id), 0.0);
				if (inserted) {
					if (mono_to_base_id[dim].size() <= mono_id) {
						mono_to_base_id[dim].resize(static_cast<size_t>(mono_id) + 1, INVALID_IDX);
					}
					mono_to_base_id[dim][mono_id] = id;
				}
			}
		}
	}
	mono_subcomplex.propagate_colours();
	chalc::intersect_with_cech_parallel<ArithmeticPrecision::DOUBLE>(mono_subcomplex, points_);

	// Copy the computed monochromatic Čech radii back into a dense table
	// indexed by `base_complex_` IDs (leaving polychromatic entries as NaN).
	constexpr double nan_val = std::numeric_limits<double>::quiet_NaN();
	mono_radius_by_dim_.resize(static_cast<size_t>(max_dim) + 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		mono_radius_by_dim_[dim].assign(base_complex_.size_in_dimension(dim), nan_val);
		const Index mono_count = mono_subcomplex.size_in_dimension(dim);
		for (Index mono_id = 0; mono_id < mono_count; ++mono_id) {
			Index base_id = INVALID_IDX;
			if (mono_id < mono_to_base_id[dim].size()) {
				base_id = mono_to_base_id[dim][mono_id];
			}
			if (base_id == INVALID_IDX) {
				// Face inserted implicitly while adding a higher-dimensional
				// monochromatic simplex.
				const auto verts = mono_subcomplex.vertex_idxs_at(dim, mono_id);
				base_id          = base_complex_.find_simplex_sorted_unchecked(verts);
			}
			if (base_id != INVALID_IDX) {
				mono_radius_by_dim_[dim][base_id] = mono_subcomplex.value_at(dim, mono_id);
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
	const double mono_radius = mono_radius_by_dim_[dim][id];
	if (std::isnan(mono_radius)) {
		return std::nullopt;
	}
	return mono_radius;
}

auto DelCechEngine::diagonal_birth_time(const Index dim, const Index id) const noexcept
	-> std::optional<double> {
	if (dim == 0) {
		return 0.0;
	}
	if (dim < mono_radius_by_dim_.size()) {
		const double mono_radius = mono_radius_by_dim_[dim][id];
		if (!std::isnan(mono_radius)) {
			return mono_radius;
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
		const Index  vert_0   = verts[0];
		const Index  vert_1   = verts[1];
		const double edge_len = (points_.col(static_cast<Eigen::Index>(vert_0)) -
		                         points_.col(static_cast<Eigen::Index>(vert_1)))
		                            .norm();
		return edge_len / (ray_dir[colours_[vert_0]] + ray_dir[colours_[vert_1]]);
	}
	return std::nullopt;
}

auto DelCechEngine::find_singleton_colour(
	const std::span<const Index>        verts,
	const std::vector<Eigen::VectorXd>* axes
) const -> std::optional<SingletonColourInfo> {
	std::array<uint8_t, MAX_NUM_COLOURS> counts{};
	std::array<Index, MAX_NUM_COLOURS>   first_vert{};
	std::array<Colour, MAX_NUM_COLOURS>  seen_order{};
	uint8_t                              num_seen = 0;

	for (const Index vert: verts) {
		const Colour col = colours_[vert];
		if (counts[col] == 0) {
			first_vert[col]        = vert;
			seen_order[num_seen++] = col;
		}
		++counts[col];
	}

	std::optional<SingletonColourInfo> best;
	Eigen::Index                       best_axis_len = -1;
	for (uint8_t idx = 0; idx < num_seen; ++idx) {
		const Colour col = seen_order[idx];
		if (counts[col] != 1) {
			continue;
		}
		if (axes == nullptr) {
			return SingletonColourInfo{.single_colour = col, .single_vert = first_vert[col]};
		}
		const Eigen::Index axis_len = (*axes)[col].size();
		if (axis_len > best_axis_len) {
			best_axis_len = axis_len;
			best = SingletonColourInfo{.single_colour = col, .single_vert = first_vert[col]};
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
	const auto singleton = find_singleton_colour(verts, &axes);
	if (!singleton.has_value()) {
		return std::nullopt;
	}
	return singleton->single_colour;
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

	// Closed-form distance projection requires `target_col` to appear on
	// exactly one vertex `target_vert` of the simplex.
	Index  target_vert  = INVALID_IDX;
	size_t target_count = 0;
	for (const Index vert: verts) {
		if (colours_[vert] == target_col) {
			target_vert = vert;
			++target_count;
		}
	}
	if (target_count != 1) {
		return inf;
	}

	const Eigen::Index ambient_dim = points_.rows();
	const auto         target_pt   = points_.col(static_cast<Eigen::Index>(target_vert));
	const size_t       num_other   = verts.size() - 1;

	// Case 1: 1 other vertex (bichromatic edge).
	if (num_other == 1) {
		const Index  other_vert = (verts[0] == target_vert) ? verts[1] : verts[0];
		const double edge_dist =
			(target_pt - points_.col(static_cast<Eigen::Index>(other_vert))).norm();
		return std::max(0.0, edge_dist - other_radii[colours_[other_vert]]);
	}

	// Case 2: 2 other vertices in d >= 2 (e.g. (2, 1) or (1, 1, 1) triangle).
	if (num_other == 2 && ambient_dim >= 2) {
		std::array<Index, 2> other_verts{};
		size_t               slot = 0;
		for (const Index vert: verts) {
			if (vert != target_vert) {
				other_verts[slot++] = vert;
			}
		}
		return delcech_two_ball_dist_nd_scalar(
			points_.col(static_cast<Eigen::Index>(other_verts[0])),
			points_.col(static_cast<Eigen::Index>(other_verts[1])),
			target_pt,
			other_radii[colours_[other_verts[0]]],
			other_radii[colours_[other_verts[1]]]
		);
	}

	// Case 3: 1D ambient space -> closed-form interval intersection.
	if (ambient_dim == 1) {
		const auto interval =
			intersect_1d_balls(points_, verts, target_vert, [&](const Index vert) noexcept {
				return other_radii[colours_[vert]];
			});
		if (!interval.has_value()) {
			return inf;
		}
		const double target_x = target_pt[0];
		return std::max({0.0, interval->first - target_x, target_x - interval->second});
	}

	// Case 4: 3 other vertices in d >= 3 (3-ball KKT formula) or general SLSQP projection.
	Eigen::MatrixXd other_centers(ambient_dim, static_cast<Eigen::Index>(num_other));
	Eigen::VectorXd other_r(static_cast<Eigen::Index>(num_other));
	Eigen::Index    col_idx = 0;
	for (const Index vert: verts) {
		if (vert == target_vert) {
			continue;
		}
		other_centers.col(col_idx) = points_.col(static_cast<Eigen::Index>(vert));
		other_r[col_idx]           = other_radii[colours_[vert]];
		++col_idx;
	}

	if (num_other == 3 && ambient_dim >= 3) {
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
	// Fast path 1: precomputed monochromatic 1-parameter Čech radius.
	if (dim < mono_radius_by_dim_.size()) {
		const double mono_radius = mono_radius_by_dim_[dim][id];
		if (!std::isnan(mono_radius)) {
			return radii[colours_[verts[0]]] * (1.0 + GEOM_TOL) >= mono_radius;
		}
	}

	// Fast path 2: edges overlap iff r_0 + r_1 >= ||x_0 - x_1||.
	if (dim == 1) {
		const Index  vert_0   = verts[0];
		const Index  vert_1   = verts[1];
		const double edge_len = (points_.col(static_cast<Eigen::Index>(vert_0)) -
		                         points_.col(static_cast<Eigen::Index>(vert_1)))
		                            .norm();
		return (radii[colours_[vert_0]] + radii[colours_[vert_1]]) * (1.0 + GEOM_TOL) >= edge_len;
	}

	// Fast path 3: 1D ambient space -> closed-form interval intersection.
	const Eigen::Index ambient_dim = points_.rows();
	if (ambient_dim == 1) {
		return intersect_1d_balls(
				   points_,
				   verts,
				   INVALID_IDX,
				   [&](const Index vert) noexcept {
					   return radii[colours_[vert]];
				   }
		).has_value();
	}

	// Fast path 4: triangles (d >= 2) or tetrahedra (d >= 3) with a singleton
	// colour reduce to exact 2-ball or 3-ball distance projection.
	if ((dim == 2 && ambient_dim >= 2) || (dim == 3 && ambient_dim >= 3)) {
		const auto singleton = find_singleton_colour(verts);
		if (singleton.has_value()) {
			std::array<double, MAX_NUM_COLOURS> other_radii{};
			for (const Index vert: verts) {
				if (vert != singleton->single_vert) {
					const Colour col = colours_[vert];
					other_radii[col] = radii[col];
				}
			}
			const auto min_radius =
				min_radius_for_colour(dim, id, verts, singleton->single_colour, other_radii);
			if (min_radius.has_value()) {
				return radii[singleton->single_colour] * (1.0 + GEOM_TOL) >= *min_radius;
			}
		}
	}

	// General path: 2D exact finite disk witness test, or NLopt SLSQP in d >= 3.
	const auto      num_verts = static_cast<Eigen::Index>(verts.size());
	Eigen::MatrixXd centers(ambient_dim, num_verts);
	Eigen::VectorXd simplex_radii(num_verts);
	for (Eigen::Index idx = 0; idx < num_verts; ++idx) {
		const Index vert   = verts[static_cast<size_t>(idx)];
		centers.col(idx)   = points_.col(static_cast<Eigen::Index>(vert));
		simplex_radii[idx] = radii[colours_[vert]];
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
	if (dim == 1) {
		const double edge_len = (points_.col(static_cast<Eigen::Index>(verts[0])) -
		                         points_.col(static_cast<Eigen::Index>(verts[1])))
		                            .norm();
		return grid_corners_bichromatic_edge(verts, col_0, col_1, axis_0, axis_1, edge_len);
	}

	// For 2-colour (2, 1) triangles (d >= 2) and (3, 1) tetrahedra (d >= 3),
	// sweep the non-singleton axis once with our vectorized closed-form 2-ball
	// or 3-equal-ball formula to obtain the exact birth curve r_single^*(r_pair).
	const Eigen::Index ambient_dim = points_.rows();
	const auto         singleton   = find_singleton_colour(verts);
	if (singleton.has_value()) {
		const Colour single_col  = singleton->single_colour;
		const Index  single_vert = singleton->single_vert;
		const Colour pair_col    = (single_col == col_0) ? col_1 : col_0;
		const bool   swapped     = (pair_col == col_1);

		const auto& axis_pair   = swapped ? axis_1 : axis_0;
		const auto& axis_single = swapped ? axis_0 : axis_1;

		if (dim == 2 && ambient_dim >= 2) {
			std::array<Index, 2> other_verts{};
			size_t               slot = 0;
			for (const Index vert: verts) {
				if (vert != single_vert) {
					other_verts[slot++] = vert;
				}
			}
			const Eigen::VectorXd r_single_curve = delcech_two_ball_dist_nd(
				points_.col(static_cast<Eigen::Index>(other_verts[0])),
				points_.col(static_cast<Eigen::Index>(other_verts[1])),
				points_.col(static_cast<Eigen::Index>(single_vert)),
				axis_pair,
				axis_pair
			);
			return snap_pair_curve_to_grid(
				verts,
				pair_col,
				single_col,
				axis_pair,
				axis_single,
				r_single_curve,
				swapped
			);
		}

		if (dim == 3 && ambient_dim >= 3) {
			Eigen::MatrixXd other_pts(ambient_dim, 3);
			Eigen::Index    col_idx = 0;
			for (const Index vert: verts) {
				if (vert != single_vert) {
					other_pts.col(col_idx++) = points_.col(static_cast<Eigen::Index>(vert));
				}
			}
			const Eigen::VectorXd r_single_curve = delcech_three_equal_ball_dist_nd(
				other_pts,
				axis_pair,
				points_.col(static_cast<Eigen::Index>(single_vert))
			);
			return snap_pair_curve_to_grid(
				verts,
				pair_col,
				single_col,
				axis_pair,
				axis_single,
				r_single_curve,
				swapped
			);
		}
	}

	return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
}

}  // namespace chalc::multifiltration
