#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/multifiltration/_solver.h>
#include <chalc/multifiltration/alpha.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace chalc::multifiltration {

namespace {

auto build_alpha_base_complex(const Eigen::MatrixXd& points, const std::vector<Colour>& colours)
	-> Filtration {
	if (points.rows() <= 0) {
		throw std::invalid_argument("Ambient dimension of `points` must be positive.");
	}
	if (points.cols() <= 0) {
		throw std::invalid_argument("Point cloud must be non-empty.");
	}
	if (colours.size() != static_cast<size_t>(points.cols())) {
		throw std::invalid_argument(
			"Length of `colours` must equal number of columns in `points`."
		);
	}
	for (const Colour c: colours) {
		if (c >= MAX_NUM_COLOURS) {
			throw std::invalid_argument("Colour index exceeds MAX_NUM_COLOURS.");
		}
	}
	return chalc::alpha_parallel<ArithmeticPrecision::DOUBLE>(points, colours);
}

// Clip line y(s) = line_origin + s * line_dir against ineq_a * y <= ineq_b.
auto clip_line_nd(
	const Eigen::Ref<const Eigen::VectorXd>& line_origin,
	const Eigen::Ref<const Eigen::VectorXd>& line_dir,
	const Eigen::Ref<const Eigen::MatrixXd>& ineq_a,
	const Eigen::Ref<const Eigen::VectorXd>& ineq_b
) -> std::pair<double, double> {
	constexpr double inf   = std::numeric_limits<double>::infinity();
	double           s_min = -inf;
	double           s_max = inf;
	if (ineq_a.rows() == 0) {
		return {s_min, s_max};
	}
	const double origin_norm = line_origin.norm();
	for (Eigen::Index k = 0; k < ineq_a.rows(); ++k) {
		const auto   row       = ineq_a.row(k);
		const double slope     = row.dot(line_dir);
		const double rhs_val   = ineq_b[k];
		const double slack     = rhs_val - row.dot(line_origin);
		const double row_norm  = row.norm();
		const double row_scale = std::max({std::abs(rhs_val), row_norm * origin_norm, MIN_SCALE});
		if (std::abs(slope) <= DET_TOL * std::max(row_norm, MIN_SCALE)) {
			if (slack < -GEOM_TOL * row_scale) {
				return {1.0, -1.0};
			}
		} else if (slope > 0.0) {
			s_max = std::min(s_max, slack / slope);
		} else {
			s_min = std::max(s_min, slack / slope);
		}
	}
	return {s_min, s_max};
}

// Invoke `fn(px, py)` for each intersection point of two 2D circles.
template <typename Fn>
auto for_each_circle_intersection_2d(
	const double c0x,
	const double c0y,
	const double r0,
	const double c1x,
	const double c1y,
	const double r1,
	const Fn&    fn
) -> bool {
	const double dx          = c1x - c0x;
	const double dy          = c1y - c0y;
	const double dist        = std::hypot(dx, dy);
	const double radius_sum  = r0 + r1;
	const double radius_diff = std::abs(r0 - r1);
	if (dist <= GEOM_TOL * std::max(radius_sum, MIN_SCALE)) {
		return false;
	}
	if (dist > radius_sum * (1.0 + GEOM_TOL) || dist < radius_diff * (1.0 - GEOM_TOL)) {
		return false;
	}

	const double chord_offset  = (r0 * r0 - r1 * r1 + dist * dist) / (2.0 * dist);
	const double r0_sq         = r0 * r0;
	const double offset_sq     = chord_offset * chord_offset;
	const double half_chord_sq = r0_sq - offset_sq;
	const double mid_x         = c0x + (chord_offset / dist) * dx;
	const double mid_y         = c0y + (chord_offset / dist) * dy;
	if (half_chord_sq <= GEOM_TOL * std::max(r0_sq, offset_sq)) {
		return fn(mid_x, mid_y);
	}
	const double scale = std::sqrt(half_chord_sq) / dist;
	const double px    = -dy * scale;
	const double py    = dx * scale;
	return fn(mid_x + px, mid_y + py) || fn(mid_x - px, mid_y - py);
}

// Invoke `fn(px, py)` for each intersection point of 2D line nx*x + ny*y = rhs and circle (cx, cy,
// r).
template <typename Fn>
auto for_each_line_circle_intersection_2d(
	const double nx,
	const double ny,
	const double rhs,
	const double cx,
	const double cy,
	const double r,
	const Fn&    fn
) -> bool {
	const double n_sq = nx * nx + ny * ny;
	if (n_sq <= DET_TOL * DET_TOL) {
		return false;
	}
	const double signed_off    = (nx * cx + ny * cy - rhs) / n_sq;
	const double fx            = cx - signed_off * nx;
	const double fy            = cy - signed_off * ny;
	const double foot_dist_sq  = (fx - cx) * (fx - cx) + (fy - cy) * (fy - cy);
	const double r_sq          = r * r;
	const double chord_half_sq = r_sq - foot_dist_sq;
	const double sq_scale      = std::max(r_sq, foot_dist_sq);
	if (chord_half_sq < -GEOM_TOL * sq_scale) {
		return false;
	}
	if (chord_half_sq <= GEOM_TOL * sq_scale) {
		return fn(fx, fy);
	}
	const double scale = std::sqrt(chord_half_sq / n_sq);
	const double tx    = -ny * scale;
	const double ty    = nx * scale;
	return fn(fx + tx, fy + ty) || fn(fx - tx, fy - ty);
}

// Vectorized distance from `target` to 1D segment [s_min, s_max] intersected with a single ball.
auto alpha_segment_dist_nd(
	const Eigen::Ref<const Eigen::VectorXd>& line_origin,
	const Eigen::Ref<const Eigen::VectorXd>& line_dir,
	const Eigen::Ref<const Eigen::VectorXd>& ball_center,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& ball_radii,
	const double                             s_min,
	const double                             s_max
) -> Eigen::VectorXd {
	constexpr double   inf = std::numeric_limits<double>::infinity();
	const Eigen::Index n   = ball_radii.size();
	Eigen::VectorXd    out = Eigen::VectorXd::Constant(n, inf);

	const Eigen::VectorXd delta_ball   = line_origin - ball_center;
	const Eigen::VectorXd delta_target = line_origin - target;
	const double          s_scale      = std::max(
		{std::isfinite(s_min) ? std::abs(s_min) : 0.0,
		 std::isfinite(s_max) ? std::abs(s_max) : 0.0,
		 delta_ball.norm(),
		 delta_target.norm(),
		 MIN_SCALE}
	);
	if (s_min > s_max + GEOM_TOL * s_scale) {
		return out;
	}

	const double proj_ball        = delta_ball.dot(line_dir);
	const double d_ball_perp_sq   = std::max(0.0, delta_ball.squaredNorm() - proj_ball * proj_ball);
	const double s_target         = -delta_target.dot(line_dir);
	const double d_target_perp_sq = std::max(0.0, delta_target.squaredNorm() - s_target * s_target);

	for (Eigen::Index i = 0; i < n; ++i) {
		const double r0 = ball_radii[i];
		if (!(r0 > 0.0)) {
			continue;
		}
		const double r0_sq = r0 * r0;
		const double disc  = r0_sq - d_ball_perp_sq;
		if (disc < -GEOM_TOL * std::max(r0_sq, d_ball_perp_sq)) {
			continue;
		}
		const double half_chord = std::sqrt(std::max(0.0, disc));
		const double lo_s       = std::max(s_min, -proj_ball - half_chord);
		const double hi_s       = std::min(s_max, -proj_ball + half_chord);
		const double int_scale  = std::max({std::abs(lo_s), std::abs(hi_s), s_scale});
		if (lo_s > hi_s + GEOM_TOL * int_scale) {
			continue;
		}
		const double hi_ok  = std::max(lo_s, hi_s);
		const double s_star = std::clamp(s_target, lo_s, hi_ok);
		const double ds     = s_star - s_target;
		out[i]              = std::sqrt(ds * ds + d_target_perp_sq);
	}
	return out;
}

// Scalar multi-ball distance from `target` to 1D segment [s_min, s_max] intersected with balls.
auto alpha_segment_dist_multi_nd(
	const Eigen::Ref<const Eigen::VectorXd>& line_origin,
	const Eigen::Ref<const Eigen::VectorXd>& line_dir,
	const Eigen::Ref<const Eigen::MatrixXd>& other_centers,
	const Eigen::Ref<const Eigen::VectorXd>& other_radii,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const double                             s_min,
	const double                             s_max
) -> double {
	constexpr double      inf          = std::numeric_limits<double>::infinity();
	const Eigen::VectorXd delta_target = line_origin - target;
	const double          max_r        = (other_radii.size() > 0) ? other_radii.maxCoeff() : 0.0;
	const double          s_scale      = std::max(
		{std::isfinite(s_min) ? std::abs(s_min) : 0.0,
		 std::isfinite(s_max) ? std::abs(s_max) : 0.0,
		 delta_target.norm(),
		 max_r,
		 MIN_SCALE}
	);
	if (s_min > s_max + GEOM_TOL * s_scale) {
		return inf;
	}

	double lo_s = s_min;
	double hi_s = s_max;
	for (Eigen::Index k = 0; k < other_centers.cols(); ++k) {
		const Eigen::VectorXd delta     = line_origin - other_centers.col(k);
		const double          proj      = delta.dot(line_dir);
		const double          d_perp_sq = std::max(0.0, delta.squaredNorm() - proj * proj);
		const double          r_sq      = other_radii[k] * other_radii[k];
		const double          disc      = r_sq - d_perp_sq;
		if (disc < -GEOM_TOL * std::max(r_sq, d_perp_sq)) {
			return inf;
		}
		const double half_chord = std::sqrt(std::max(0.0, disc));
		lo_s                    = std::max(lo_s, -proj - half_chord);
		hi_s                    = std::min(hi_s, -proj + half_chord);
		const double cur_scale  = std::max(
			{std::isfinite(lo_s) ? std::abs(lo_s) : 0.0,
			 std::isfinite(hi_s) ? std::abs(hi_s) : 0.0,
			 s_scale}
		);
		if (lo_s > hi_s + GEOM_TOL * cur_scale) {
			return inf;
		}
	}

	const double s_target         = -delta_target.dot(line_dir);
	const double d_target_perp_sq = std::max(0.0, delta_target.squaredNorm() - s_target * s_target);
	const double s_star           = std::clamp(s_target, lo_s, std::max(lo_s, hi_s));
	const double ds               = s_star - s_target;
	return std::sqrt(ds * ds + d_target_perp_sq);
}

// Re-normalize projected 2D halfplanes to unit normals; returns nullopt if any zero-normal row
// is infeasible.
auto normalize_2d_halfplanes(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs,
	const double                             scale
) -> std::optional<std::pair<Eigen::MatrixXd, Eigen::VectorXd>> {
	const Eigen::Index m = normals.rows();
	if (m == 0) {
		return std::make_pair(Eigen::MatrixXd(0, 2), Eigen::VectorXd(0));
	}
	const double max_rhs  = rhs.cwiseAbs().maxCoeff();
	const double zero_tol = GEOM_TOL * std::max({scale, max_rhs, MIN_SCALE});

	std::vector<Eigen::Index> keep;
	keep.reserve(static_cast<size_t>(m));
	std::vector<double> norms;
	norms.reserve(static_cast<size_t>(m));
	for (Eigen::Index k = 0; k < m; ++k) {
		const double nrm = std::hypot(normals(k, 0), normals(k, 1));
		if (nrm <= DET_TOL) {
			if (rhs[k] < -zero_tol) {
				return std::nullopt;
			}
			continue;
		}
		keep.push_back(k);
		norms.push_back(nrm);
	}

	const auto      n_keep = static_cast<Eigen::Index>(keep.size());
	Eigen::MatrixXd out_n(n_keep, 2);
	Eigen::VectorXd out_b(n_keep);
	for (Eigen::Index i = 0; i < n_keep; ++i) {
		const Eigen::Index k   = keep[static_cast<size_t>(i)];
		const double       inv = 1.0 / norms[static_cast<size_t>(i)];
		out_n(i, 0)            = normals(k, 0) * inv;
		out_n(i, 1)            = normals(k, 1) * inv;
		out_b[i]               = rhs[k] * inv;
	}
	return std::make_pair(std::move(out_n), std::move(out_b));
}

// Merge parallel 2D halfplanes and reject contradictory antiparallel pairs.
auto dedup_parallel_halfplanes_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs,
	const double                             scale
) -> std::optional<std::pair<Eigen::MatrixXd, Eigen::VectorXd>> {
	const Eigen::Index num_hp = normals.rows();
	if (num_hp == 0) {
		return std::make_pair(Eigen::MatrixXd(normals), Eigen::VectorXd(rhs));
	}
	const double strip_tol = GEOM_TOL * scale;
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			const double dot = normals(i, 0) * normals(j, 0) + normals(i, 1) * normals(j, 1);
			if (dot < -1.0 + DET_TOL && rhs[i] + rhs[j] < -strip_tol) {
				return std::nullopt;
			}
		}
	}

	std::vector<uint8_t>      visited(static_cast<size_t>(num_hp), 0);
	std::vector<Eigen::Index> kept;
	kept.reserve(static_cast<size_t>(num_hp));
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		if (visited[static_cast<size_t>(i)] != 0) {
			continue;
		}
		visited[static_cast<size_t>(i)] = 1;
		Eigen::Index tightest           = i;
		double       tightest_rhs       = rhs[i];
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			if (visited[static_cast<size_t>(j)] != 0) {
				continue;
			}
			const double dot = normals(i, 0) * normals(j, 0) + normals(i, 1) * normals(j, 1);
			if (dot > 1.0 - DET_TOL) {
				visited[static_cast<size_t>(j)] = 1;
				if (rhs[j] < tightest_rhs) {
					tightest     = j;
					tightest_rhs = rhs[j];
				}
			}
		}
		kept.push_back(tightest);
	}

	const auto      n_keep = static_cast<Eigen::Index>(kept.size());
	Eigen::MatrixXd out_n(n_keep, 2);
	Eigen::VectorXd out_b(n_keep);
	for (Eigen::Index i = 0; i < n_keep; ++i) {
		const Eigen::Index k = kept[static_cast<size_t>(i)];
		out_n.row(i)         = normals.row(k);
		out_b[i]             = rhs[k];
	}
	return std::make_pair(std::move(out_n), std::move(out_b));
}

auto build_alpha_edge_curve_2d(
	const Eigen::Ref<const Eigen::Vector2d>& center_0,
	const Eigen::Ref<const Eigen::Vector2d>& center_1,
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs,
	const Eigen::Ref<const Eigen::MatrixXd>& vertices
) -> AlphaEdgeCurve2D {
	AlphaEdgeCurve2D curve;
	const double     dx     = center_1[0] - center_0[0];
	const double     dy     = center_1[1] - center_0[1];
	const double     dist01 = std::hypot(dx, dy);
	const double     max_b  = (rhs.size() > 0) ? rhs.cwiseAbs().maxCoeff() : 0.0;
	const double     scale  = std::max(
		{dist01,
		 std::hypot(center_0[0], center_0[1]),
		 std::hypot(center_1[0], center_1[1]),
		 max_b,
		 MIN_SCALE}
	);
	const double lin_tol = GEOM_TOL * scale;
	curve.dist01         = dist01;
	curve.scale          = scale;

	// Case 4: clip ray from center_0 toward center_1 against P.
	if (dist01 > lin_tol) {
		Eigen::VectorXd c0_dyn(2);
		Eigen::VectorXd u01_dyn(2);
		c0_dyn << center_0[0], center_0[1];
		u01_dyn << dx / dist01, dy / dist01;
		auto [r_lo, r_hi] = clip_line_nd(c0_dyn, u01_dyn, normals, rhs);
		curve.ray_lo      = std::max(0.0, r_lo);
		curve.ray_hi      = r_hi;
	} else {
		curve.ray_lo = 1.0;
		curve.ray_hi = -1.0;
	}

	const Eigen::Index n_hp = normals.rows();
	const Eigen::Index n_v  = vertices.rows();
	curve.static_d0.reserve(static_cast<size_t>(1 + n_v + n_hp));
	curve.static_d1.reserve(static_cast<size_t>(1 + n_v + n_hp));

	// Case 1: center_1 itself when inside P.
	bool c1_in_poly = true;
	for (Eigen::Index k = 0; k < n_hp; ++k) {
		if (normals(k, 0) * center_1[0] + normals(k, 1) * center_1[1] > rhs[k] + lin_tol) {
			c1_in_poly = false;
			break;
		}
	}
	if (c1_in_poly) {
		curve.static_d0.push_back(dist01);
		curve.static_d1.push_back(0.0);
	}

	// Case 2: finite vertices of P.
	for (Eigen::Index v = 0; v < n_v; ++v) {
		const double vx = vertices(v, 0);
		const double vy = vertices(v, 1);
		curve.static_d0.push_back(std::hypot(vx - center_0[0], vy - center_0[1]));
		curve.static_d1.push_back(std::hypot(vx - center_1[0], vy - center_1[1]));
	}

	// Case 3 & Case 5: edge projections of center_1 and clipped boundary lines.
	curve.line_d0_perp.reserve(static_cast<size_t>(n_hp));
	curve.line_t_min.reserve(static_cast<size_t>(n_hp));
	curve.line_t_max.reserve(static_cast<size_t>(n_hp));
	curve.line_t_c1.reserve(static_cast<size_t>(n_hp));
	curve.line_c1_perp.reserve(static_cast<size_t>(n_hp));

	Eigen::VectorXd foot_dyn(2);
	Eigen::VectorXd tang_dyn(2);
	for (Eigen::Index k = 0; k < n_hp; ++k) {
		const double nx       = normals(k, 0);
		const double ny       = normals(k, 1);
		const double row_norm = std::hypot(nx, ny);
		if (row_norm <= DET_TOL) {
			continue;
		}
		const double unx       = nx / row_norm;
		const double uny       = ny / row_norm;
		const double utx       = -uny;
		const double uty       = unx;
		const double signed_c0 = (unx * center_0[0] + uny * center_0[1]) - rhs[k] / row_norm;
		const double fx        = center_0[0] - signed_c0 * unx;
		const double fy        = center_0[1] - signed_c0 * uny;
		foot_dyn << fx, fy;
		tang_dyn << utx, uty;
		const auto [t_min, t_max] = clip_line_nd(foot_dyn, tang_dyn, normals, rhs);
		if (t_min > t_max + lin_tol) {
			continue;
		}
		const double d0_perp = std::abs(signed_c0);
		const double dcx     = center_1[0] - fx;
		const double dcy     = center_1[1] - fy;
		const double t_c1    = dcx * utx + dcy * uty;
		const double c1_perp = dcx * unx + dcy * uny;
		if (t_c1 >= t_min - lin_tol && t_c1 <= t_max + lin_tol) {
			curve.static_d0.push_back(std::hypot(t_c1, d0_perp));
			curve.static_d1.push_back(std::abs(c1_perp));
		}
		curve.line_d0_perp.push_back(d0_perp);
		curve.line_t_min.push_back(t_min);
		curve.line_t_max.push_back(t_max);
		curve.line_t_c1.push_back(t_c1);
		curve.line_c1_perp.push_back(c1_perp);
	}
	return curve;
}

auto alpha_edge_dist_2d_scalar(
	const AlphaEdgeCurve2D& curve,
	const double            r0,
	const bool              allow_zero
) noexcept -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (allow_zero ? !(r0 >= 0.0) : !(r0 > 0.0)) {
		return inf;
	}
	const double lin_tol = GEOM_TOL * curve.scale;
	double       best    = inf;

	// Cases 1-3: static feasible points.
	const double r_thresh = r0 * (1.0 + GEOM_TOL) + lin_tol;
	const size_t n_static = curve.static_d0.size();
	for (size_t i = 0; i < n_static; ++i) {
		if (curve.static_d0[i] <= r_thresh && curve.static_d1[i] < best) {
			best = curve.static_d1[i];
		}
	}

	// Case 4: radial segment/ray toward c_1.
	if (curve.ray_lo <= curve.ray_hi + lin_tol && r0 >= curve.ray_lo - lin_tol &&
	    r0 <= curve.ray_hi + lin_tol) {
		best = std::min(best, std::abs(curve.dist01 - r0));
	}

	// Case 5: circle-line intersections on active edges.
	const double r_sq    = r0 * r0;
	const size_t n_lines = curve.line_d0_perp.size();
	for (size_t i = 0; i < n_lines; ++i) {
		const double d0_perp_sq = curve.line_d0_perp[i] * curve.line_d0_perp[i];
		const double disc       = r_sq - d0_perp_sq;
		if (disc < -GEOM_TOL * std::max(r_sq, d0_perp_sq)) {
			continue;
		}
		const double half_chord = std::sqrt(std::max(0.0, disc));
		const double t_lo       = curve.line_t_min[i] - lin_tol;
		const double t_hi       = curve.line_t_max[i] + lin_tol;
		const double t_c1       = curve.line_t_c1[i];
		const double c1_perp    = curve.line_c1_perp[i];
		if (half_chord >= t_lo && half_chord <= t_hi) {
			best = std::min(best, std::hypot(half_chord - t_c1, c1_perp));
		}
		if (-half_chord >= t_lo && -half_chord <= t_hi) {
			best = std::min(best, std::hypot(-half_chord - t_c1, c1_perp));
		}
	}
	return best;
}

auto alpha_plane_curve_dist_nd_scalar(
	const AlphaEdgeCurve2D& curve,
	const double            d0_perp_sq,
	const double            d1_perp_sq,
	const double            r0
) noexcept -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (!(r0 > 0.0)) {
		return inf;
	}
	const double r0_sq     = r0 * r0;
	const double eff_r0_sq = r0_sq - d0_perp_sq;
	if (eff_r0_sq < -GEOM_TOL * std::max(r0_sq, d0_perp_sq)) {
		return inf;
	}
	const double dist_2d =
		alpha_edge_dist_2d_scalar(curve, std::sqrt(std::max(0.0, eff_r0_sq)), true);
	if (!std::isfinite(dist_2d)) {
		return inf;
	}
	return std::sqrt(dist_2d * dist_2d + d1_perp_sq);
}

auto alpha_plane_curve_dist_nd(
	const AlphaEdgeCurve2D&                  curve,
	const double                             d0_perp_sq,
	const double                             d1_perp_sq,
	const Eigen::Ref<const Eigen::VectorXd>& r0_arr
) -> Eigen::VectorXd {
	const Eigen::Index n = r0_arr.size();
	Eigen::VectorXd    out(n);
	for (Eigen::Index i = 0; i < n; ++i) {
		out[i] = alpha_plane_curve_dist_nd_scalar(curve, d0_perp_sq, d1_perp_sq, r0_arr[i]);
	}
	return out;
}

// Compute exact distance from `target` to 2D polygon P intersected with multiple disks.
auto alpha_poly_multi_dist_2d(
	const Eigen::Ref<const Eigen::Vector2d>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& other_centers,
	const Eigen::Ref<const Eigen::VectorXd>& other_radii,
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::VectorXd&                   rhs,
	const Eigen::Ref<const Eigen::MatrixXd>& vertices
) -> double {
	constexpr double   inf       = std::numeric_limits<double>::infinity();
	const Eigen::Index num_disks = other_centers.cols();
	if (num_disks > 1 && !pairwise_disks_compatible(other_centers, other_radii)) {
		return inf;
	}

	const Eigen::VectorXd   target_dyn = target;
	const LinearConstraints lin{.ineq_b = &rhs};
	const double            scale   = problem_scale(other_centers, other_radii, lin, &target_dyn);
	const double            lin_tol = GEOM_TOL * scale;
	const Eigen::Index      num_hp  = normals.rows();

	auto is_feasible_2d = [&](const double px, const double py) noexcept -> bool {
		for (Eigen::Index k = 0; k < num_hp; ++k) {
			if (normals(k, 0) * px + normals(k, 1) * py > rhs[k] + lin_tol) {
				return false;
			}
		}
		for (Eigen::Index k = 0; k < num_disks; ++k) {
			if (std::hypot(other_centers(0, k) - px, other_centers(1, k) - py) >
			    other_radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	};

	if (is_feasible_2d(target[0], target[1])) {
		return 0.0;
	}

	double best_dist = inf;
	auto   consider  = [&](const double px, const double py) noexcept -> bool {
		if (is_feasible_2d(px, py)) {
			const double d = std::hypot(px - target[0], py - target[1]);
			if (d < best_dist) {
				best_dist = d;
			}
		}
		return false;  // evaluate all candidates to find minimum
	};

	// 1. Finite vertices of P.
	for (Eigen::Index v = 0; v < vertices.rows(); ++v) {
		consider(vertices(v, 0), vertices(v, 1));
	}

	// 2. Radial projections of target onto S_i and pairwise circle-circle intersections.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		const double cix  = other_centers(0, i);
		const double ciy  = other_centers(1, i);
		const double ri   = other_radii[i];
		const double dx   = target[0] - cix;
		const double dy   = target[1] - ciy;
		const double dist = std::hypot(dx, dy);
		if (dist > GEOM_TOL * std::max(ri, MIN_SCALE)) {
			const double s = ri / dist;
			consider(cix + s * dx, ciy + s * dy);
		}
		for (Eigen::Index j = i + 1; j < num_disks; ++j) {
			for_each_circle_intersection_2d(
				cix,
				ciy,
				ri,
				other_centers(0, j),
				other_centers(1, j),
				other_radii[j],
				consider
			);
		}
	}

	// 3. Orthogonal projections of target onto boundary lines and line-circle intersections.
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		const double nx   = normals(h, 0);
		const double ny   = normals(h, 1);
		const double n_sq = nx * nx + ny * ny;
		if (n_sq <= DET_TOL * DET_TOL) {
			continue;
		}
		const double b   = rhs[h];
		const double off = (nx * target[0] + ny * target[1] - b) / n_sq;
		consider(target[0] - off * nx, target[1] - off * ny);
		for (Eigen::Index k = 0; k < num_disks; ++k) {
			for_each_line_circle_intersection_2d(
				nx,
				ny,
				b,
				other_centers(0, k),
				other_centers(1, k),
				other_radii[k],
				consider
			);
		}
	}
	return best_dist;
}

auto line_intersects_disks_nd(
	const AlphaPolyhedron&                   poly,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii
) -> bool {
	if (poly.line_p0.size() == 0 || poly.line_dir.size() == 0) {
		return false;
	}
	const double max_r   = (rep_radii.size() > 0) ? rep_radii.maxCoeff() : 0.0;
	const double s_scale = std::max(
		{std::isfinite(poly.s_min) ? std::abs(poly.s_min) : 0.0,
		 std::isfinite(poly.s_max) ? std::abs(poly.s_max) : 0.0,
		 max_r,
		 MIN_SCALE}
	);
	if (poly.s_min > poly.s_max + GEOM_TOL * s_scale) {
		return false;
	}
	double lo_s = poly.s_min;
	double hi_s = poly.s_max;
	for (Eigen::Index k = 0; k < centers.cols(); ++k) {
		const Eigen::VectorXd delta     = poly.line_p0 - centers.col(k);
		const double          proj      = delta.dot(poly.line_dir);
		const double          d_perp_sq = std::max(0.0, delta.squaredNorm() - proj * proj);
		const double          r_sq      = rep_radii[k] * rep_radii[k];
		const double          disc      = r_sq - d_perp_sq;
		if (disc < -GEOM_TOL * std::max(r_sq, d_perp_sq)) {
			return false;
		}
		const double half_chord = std::sqrt(std::max(0.0, disc));
		lo_s                    = std::max(lo_s, -proj - half_chord);
		hi_s                    = std::min(hi_s, -proj + half_chord);
		const double cur_scale  = std::max(
			{std::isfinite(lo_s) ? std::abs(lo_s) : 0.0,
			 std::isfinite(hi_s) ? std::abs(hi_s) : 0.0,
			 s_scale}
		);
		if (lo_s > hi_s + GEOM_TOL * cur_scale) {
			return false;
		}
	}
	return true;
}

auto is_born_plane_poly(
	const AlphaPolyhedron&                   poly,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii
) -> bool {
	if (poly.perp_dist_sq.size() == 0 || poly.local_centers.cols() == 0) {
		return false;
	}
	if (poly.edge_curve.has_value()) {
		const double r1_star = alpha_plane_curve_dist_nd_scalar(
			*poly.edge_curve,
			poly.perp_dist_sq[0],
			poly.perp_dist_sq[1],
			rep_radii[0]
		);
		return rep_radii[1] * (1.0 + GEOM_TOL) >= r1_star;
	}

	const Eigen::Index m = rep_radii.size();
	Eigen::VectorXd    eff_radii(m);
	for (Eigen::Index k = 0; k < m; ++k) {
		const double r_sq     = rep_radii[k] * rep_radii[k];
		const double p_sq     = poly.perp_dist_sq[k];
		const double eff_r_sq = r_sq - p_sq;
		if (eff_r_sq < -GEOM_TOL * std::max(r_sq, p_sq)) {
			return false;
		}
		eff_radii[k] = std::sqrt(std::max(0.0, eff_r_sq));
	}

	if (!pairwise_disks_compatible(poly.local_centers, eff_radii)) {
		return false;
	}

	const LinearConstraints lin{.ineq_b = &poly.rhs};
	const double            scale   = problem_scale(poly.local_centers, eff_radii, lin);
	const double            lin_tol = GEOM_TOL * scale;
	const Eigen::Index      num_hp  = poly.normals.rows();

	auto is_witness = [&](const double px, const double py) noexcept -> bool {
		for (Eigen::Index h = 0; h < num_hp; ++h) {
			if (poly.normals(h, 0) * px + poly.normals(h, 1) * py > poly.rhs[h] + lin_tol) {
				return false;
			}
		}
		for (Eigen::Index k = 0; k < m; ++k) {
			if (std::hypot(poly.local_centers(0, k) - px, poly.local_centers(1, k) - py) >
			    eff_radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	};

	// 1. Disk centers.
	for (Eigen::Index i = 0; i < m; ++i) {
		if (is_witness(poly.local_centers(0, i), poly.local_centers(1, i))) {
			return true;
		}
	}

	// 2. Pairwise circle-circle intersections.
	for (Eigen::Index i = 0; i < m; ++i) {
		for (Eigen::Index j = i + 1; j < m; ++j) {
			if (for_each_circle_intersection_2d(
					poly.local_centers(0, i),
					poly.local_centers(1, i),
					eff_radii[i],
					poly.local_centers(0, j),
					poly.local_centers(1, j),
					eff_radii[j],
					is_witness
				)) {
				return true;
			}
		}
	}

	// 3. Finite polygon vertices.
	for (Eigen::Index v = 0; v < poly.vertices.rows(); ++v) {
		if (is_witness(poly.vertices(v, 0), poly.vertices(v, 1))) {
			return true;
		}
	}

	// 4. Radial projections of each disk center onto every other circle.
	for (Eigen::Index i = 0; i < m; ++i) {
		const double cix = poly.local_centers(0, i);
		const double ciy = poly.local_centers(1, i);
		const double ri  = eff_radii[i];
		for (Eigen::Index j = 0; j < m; ++j) {
			if (i == j) {
				continue;
			}
			const double dx   = poly.local_centers(0, j) - cix;
			const double dy   = poly.local_centers(1, j) - ciy;
			const double dist = std::hypot(dx, dy);
			if (dist > GEOM_TOL * std::max(ri, MIN_SCALE)) {
				const double s = ri / dist;
				if (is_witness(cix + s * dx, ciy + s * dy)) {
					return true;
				}
			}
		}
	}

	// 5. Orthogonal projections onto boundary lines and line-circle intersections.
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		const double nx   = poly.normals(h, 0);
		const double ny   = poly.normals(h, 1);
		const double n_sq = nx * nx + ny * ny;
		if (n_sq <= DET_TOL * DET_TOL) {
			continue;
		}
		const double b = poly.rhs[h];
		for (Eigen::Index k = 0; k < m; ++k) {
			const double cx  = poly.local_centers(0, k);
			const double cy  = poly.local_centers(1, k);
			const double off = (nx * cx + ny * cy - b) / n_sq;
			if (is_witness(cx - off * nx, cy - off * ny)) {
				return true;
			}
			if (for_each_line_circle_intersection_2d(nx, ny, b, cx, cy, eff_radii[k], is_witness)) {
				return true;
			}
		}
	}
	return false;
}

auto min_radius_plane(
	const AlphaPolyhedron&                   poly,
	const Eigen::Index                       target_pos,
	const std::span<const Eigen::Index>      other_positions,
	const Eigen::Ref<const Eigen::VectorXd>& other_radii
) -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (poly.local_centers.cols() == 0 || poly.perp_dist_sq.size() == 0) {
		return inf;
	}
	const auto      n_other = static_cast<Eigen::Index>(other_positions.size());
	Eigen::MatrixXd other_local(2, n_other);
	Eigen::VectorXd eff_radii(n_other);
	for (Eigen::Index k = 0; k < n_other; ++k) {
		const Eigen::Index pos      = other_positions[static_cast<size_t>(k)];
		const double       r_sq     = other_radii[k] * other_radii[k];
		const double       p_sq     = poly.perp_dist_sq[pos];
		const double       eff_r_sq = r_sq - p_sq;
		if (eff_r_sq < -GEOM_TOL * std::max(r_sq, p_sq)) {
			return inf;
		}
		other_local.col(k) = poly.local_centers.col(pos);
		eff_radii[k]       = std::sqrt(std::max(0.0, eff_r_sq));
	}

	const Eigen::Vector2d target_2d = poly.local_centers.col(target_pos);
	const double          dist_2d   = alpha_poly_multi_dist_2d(
		target_2d,
		other_local,
		eff_radii,
		poly.normals,
		poly.rhs,
		poly.vertices
	);
	if (!std::isfinite(dist_2d)) {
		return inf;
	}
	return std::sqrt(dist_2d * dist_2d + poly.perp_dist_sq[target_pos]);
}

auto is_born_1d(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii,
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const Eigen::Ref<const Eigen::MatrixXd>& ineq_a,
	const Eigen::Ref<const Eigen::VectorXd>& ineq_b
) -> bool {
	constexpr double inf   = std::numeric_limits<double>::infinity();
	double           lo_x  = -inf;
	double           hi_x  = inf;
	const double     scale = std::max(
		{(rep_radii.size() > 0) ? rep_radii.maxCoeff() : 0.0,
		 (eq_b.size() > 0) ? eq_b.cwiseAbs().maxCoeff() : 0.0,
		 (ineq_b.size() > 0) ? ineq_b.cwiseAbs().maxCoeff() : 0.0,
		 MIN_SCALE}
	);
	const double lin_tol = GEOM_TOL * scale;
	if (eq_a.rows() > 0) {
		const double y_star = eq_b[0] * eq_a(0, 0);
		for (Eigen::Index k = 0; k < eq_a.rows(); ++k) {
			if (std::abs(eq_a(k, 0) * y_star - eq_b[k]) > lin_tol) {
				return false;
			}
		}
		lo_x = hi_x = y_star;
	}
	for (Eigen::Index k = 0; k < ineq_a.rows(); ++k) {
		const double coeff = ineq_a(k, 0);
		if (coeff > 0.0) {
			hi_x = std::min(hi_x, ineq_b[k] / coeff);
		} else if (coeff < 0.0) {
			lo_x = std::max(lo_x, ineq_b[k] / coeff);
		}
	}
	for (Eigen::Index k = 0; k < centers.cols(); ++k) {
		lo_x = std::max(lo_x, centers(0, k) - rep_radii[k]);
		hi_x = std::min(hi_x, centers(0, k) + rep_radii[k]);
	}
	return lo_x <= hi_x + lin_tol;
}

auto solve_affine_subspace_closed_form(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const int                                ambient_dim
) -> std::optional<AffineSubspaceSolution> {
	const Eigen::Index num_rows = eq_a.rows();
	if (num_rows == 0) {
		return AffineSubspaceSolution{
			.rank    = 0,
			.y0      = Eigen::VectorXd::Zero(ambient_dim),
			.q_basis = Eigen::MatrixXd::Identity(ambient_dim, ambient_dim),
		};
	}

	if (num_rows == 1 && (ambient_dim == 2 || ambient_dim == 3)) {
		const Eigen::VectorXd unit_a0 = eq_a.row(0).transpose();
		const Eigen::VectorXd y0      = eq_b[0] * unit_a0;
		Eigen::MatrixXd       q_basis;
		if (ambient_dim == 2) {
			q_basis.resize(2, 1);
			q_basis(0, 0) = -unit_a0[1];
			q_basis(1, 0) = unit_a0[0];
		} else {
			Eigen::Index min_idx = 0;
			unit_a0.cwiseAbs().minCoeff(&min_idx);
			Eigen::Vector3d e_i         = Eigen::Vector3d::Zero();
			e_i[min_idx]                = 1.0;
			const Eigen::Vector3d a0_3d = unit_a0;
			Eigen::Vector3d       q1    = e_i.cross(a0_3d);
			q1.normalize();
			const Eigen::Vector3d q2 = a0_3d.cross(q1);
			q_basis.resize(3, 2);
			q_basis.col(0) = q1;
			q_basis.col(1) = q2;
		}
		return AffineSubspaceSolution{.rank = 1, .y0 = y0, .q_basis = std::move(q_basis)};
	}

	if (num_rows == 2 && ambient_dim == 3) {
		const Eigen::Vector3d a0       = eq_a.row(0).transpose();
		const Eigen::Vector3d a1       = eq_a.row(1).transpose();
		const double          gram_dot = a0.dot(a1);
		const double          gram_det = 1.0 - gram_dot * gram_dot;
		if (gram_det > DET_TOL) {
			const double          b0 = eq_b[0];
			const double          b1 = eq_b[1];
			const Eigen::Vector3d y0 =
				((b0 - gram_dot * b1) / gram_det) * a0 + ((b1 - gram_dot * b0) / gram_det) * a1;
			Eigen::MatrixXd q_basis(3, 1);
			q_basis.col(0) = a0.cross(a1) / std::sqrt(gram_det);
			return AffineSubspaceSolution{.rank = 2, .y0 = y0, .q_basis = std::move(q_basis)};
		}
	}
	return std::nullopt;
}

}  // namespace

auto solve_affine_subspace(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const int                                ambient_dim,
	const double                             local_scale
) -> std::optional<AffineSubspaceSolution> {
	if (ambient_dim <= 0) {
		throw std::invalid_argument("`ambient_dim` must be positive.");
	}
	if (eq_a.cols() != ambient_dim || eq_b.size() != eq_a.rows()) {
		throw std::invalid_argument("Dimension mismatch in `solve_affine_subspace`.");
	}
	const auto closed = solve_affine_subspace_closed_form(eq_a, eq_b, ambient_dim);
	if (closed.has_value()) {
		return closed;
	}

	const Eigen::JacobiSVD<Eigen::MatrixXd> svd(eq_a, Eigen::ComputeFullU | Eigen::ComputeFullV);
	const Eigen::VectorXd&                  s_vals = svd.singularValues();
	if (s_vals.size() == 0 || !(s_vals[0] > 0.0)) {
		return std::nullopt;
	}
	const double cutoff = RANK_TOL * s_vals[0];
	int          rank   = 0;
	for (Eigen::Index k = 0; k < s_vals.size(); ++k) {
		if (s_vals[k] > cutoff) {
			++rank;
		}
	}
	if (rank == 0) {
		if (eq_b.cwiseAbs().maxCoeff() > HP_TOL * std::max(local_scale, MIN_SCALE)) {
			return std::nullopt;
		}
		return AffineSubspaceSolution{
			.rank    = 0,
			.y0      = Eigen::VectorXd::Zero(ambient_dim),
			.q_basis = Eigen::MatrixXd::Identity(ambient_dim, ambient_dim),
		};
	}

	const Eigen::MatrixXd& u_mat = svd.matrixU();
	const Eigen::MatrixXd& v_mat = svd.matrixV();
	const Eigen::VectorXd  coeffs =
		(u_mat.leftCols(rank).transpose() * eq_b).array() / s_vals.head(rank).array();
	const Eigen::VectorXd y0 = v_mat.leftCols(rank) * coeffs;

	if (eq_a.rows() > rank) {
		const double res_scale =
			std::max({local_scale, y0.norm(), eq_b.cwiseAbs().maxCoeff(), MIN_SCALE});
		if ((eq_a * y0 - eq_b).cwiseAbs().maxCoeff() > HP_TOL * res_scale) {
			return std::nullopt;
		}
	}

	std::optional<Eigen::MatrixXd> q_basis;
	if (rank < ambient_dim) {
		q_basis = v_mat.rightCols(ambient_dim - rank);
	}
	return AffineSubspaceSolution{.rank = rank, .y0 = y0, .q_basis = std::move(q_basis)};
}

auto intersect_halfplanes_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& normals_in,
	const Eigen::Ref<const Eigen::VectorXd>& rhs_in
) -> std::optional<Halfplane2DResult> {
	if (normals_in.cols() != 2 || rhs_in.size() != normals_in.rows()) {
		throw std::invalid_argument(
			"`intersect_halfplanes_2d` requires normals (H, 2) and rhs (H,)."
		);
	}
	if (normals_in.rows() == 0) {
		return Halfplane2DResult{
			.normals  = Eigen::MatrixXd(0, 2),
			.rhs      = Eigen::VectorXd(0),
			.vertices = Eigen::MatrixXd(0, 2),
		};
	}

	const double scale   = std::max(rhs_in.cwiseAbs().maxCoeff(), MIN_SCALE);
	const auto   deduped = dedup_parallel_halfplanes_2d(normals_in, rhs_in, scale);
	if (!deduped.has_value()) {
		return std::nullopt;
	}
	const Eigen::MatrixXd& normals = deduped->first;
	const Eigen::VectorXd& rhs     = deduped->second;
	const Eigen::Index     num_hp  = normals.rows();
	if (num_hp < 2) {
		return Halfplane2DResult{
			.normals  = normals,
			.rhs      = rhs,
			.vertices = Eigen::MatrixXd(0, 2),
		};
	}

	// Solve all non-parallel pairwise line intersections and filter feasible vertices.
	std::vector<Eigen::Vector2d> unique_verts;
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		const double nix = normals(i, 0);
		const double niy = normals(i, 1);
		const double bi  = rhs[i];
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			const double njx = normals(j, 0);
			const double njy = normals(j, 1);
			const double det = nix * njy - niy * njx;
			if (std::abs(det) <= DET_TOL) {
				continue;
			}
			const double bj         = rhs[j];
			const double cx         = (bi * njy - niy * bj) / det;
			const double cy         = (nix * bj - bi * njx) / det;
			const double cand_scale = std::max(std::hypot(cx, cy), scale);
			const double feas_tol   = HP_TOL * cand_scale;

			bool feasible = true;
			for (Eigen::Index k = 0; k < num_hp; ++k) {
				if (normals(k, 0) * cx + normals(k, 1) * cy > rhs[k] + feas_tol) {
					feasible = false;
					break;
				}
			}
			if (!feasible) {
				continue;
			}

			// Deduplicate nearly coincident vertices immediately.
			bool is_dup = false;
			for (const Eigen::Vector2d& prev: unique_verts) {
				if (std::hypot(cx - prev[0], cy - prev[1]) <= feas_tol) {
					is_dup = true;
					break;
				}
			}
			if (!is_dup) {
				unique_verts.emplace_back(cx, cy);
			}
		}
	}

	if (unique_verts.empty()) {
		return Halfplane2DResult{
			.normals  = normals,
			.rhs      = rhs,
			.vertices = Eigen::MatrixXd(0, 2),
		};
	}

	const auto          n_verts = static_cast<Eigen::Index>(unique_verts.size());
	Eigen::MatrixXd     verts_mat(n_verts, 2);
	std::vector<double> vert_scales(unique_verts.size());
	for (size_t v = 0; v < unique_verts.size(); ++v) {
		verts_mat(static_cast<Eigen::Index>(v), 0) = unique_verts[v][0];
		verts_mat(static_cast<Eigen::Index>(v), 1) = unique_verts[v][1];
		vert_scales[v] = std::max(std::hypot(unique_verts[v][0], unique_verts[v][1]), scale);
	}

	// Count tight vertices per halfplane.
	std::vector<int> tight_counts(static_cast<size_t>(num_hp), 0);
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		int cnt = 0;
		for (size_t v = 0; v < unique_verts.size(); ++v) {
			const double resid = std::abs(
				normals(h, 0) * unique_verts[v][0] + normals(h, 1) * unique_verts[v][1] - rhs[h]
			);
			if (resid <= HP_TOL * vert_scales[v]) {
				++cnt;
			}
		}
		tight_counts[static_cast<size_t>(h)] = cnt;
	}

	std::vector<uint8_t> keep(static_cast<size_t>(num_hp), 0);
	bool                 pinched_1d = false;
	if (n_verts == 2) {
		for (Eigen::Index i = 0; i < num_hp && !pinched_1d; ++i) {
			for (Eigen::Index j = i + 1; j < num_hp; ++j) {
				const double dot = normals(i, 0) * normals(j, 0) + normals(i, 1) * normals(j, 1);
				if (dot < -1.0 + DET_TOL && rhs[i] + rhs[j] <= HP_TOL * scale) {
					pinched_1d = true;
					break;
				}
			}
		}
	}

	if (pinched_1d) {
		for (Eigen::Index h = 0; h < num_hp; ++h) {
			if (tight_counts[static_cast<size_t>(h)] >= 1) {
				keep[static_cast<size_t>(h)] = 1;
			}
		}
	} else {
		bool any_kept = false;
		for (Eigen::Index h = 0; h < num_hp; ++h) {
			const int tc = tight_counts[static_cast<size_t>(h)];
			if (tc >= 2) {
				keep[static_cast<size_t>(h)] = 1;
				any_kept                     = true;
			} else if (tc == 1) {
				const double tx      = -normals(h, 1);
				const double ty      = normals(h, 0);
				bool         all_pos = true;
				bool         all_neg = true;
				for (Eigen::Index k = 0; k < num_hp; ++k) {
					const double proj = normals(k, 0) * tx + normals(k, 1) * ty;
					if (proj > HP_TOL) {
						all_neg = false;
					}
					if (proj < -HP_TOL) {
						all_pos = false;
					}
				}
				if (all_neg || all_pos) {
					keep[static_cast<size_t>(h)] = 1;
					any_kept                     = true;
				}
			}
		}
		if (!any_kept) {
			for (Eigen::Index h = 0; h < num_hp; ++h) {
				if (tight_counts[static_cast<size_t>(h)] >= 1) {
					keep[static_cast<size_t>(h)] = 1;
				}
			}
		}
	}

	Eigen::Index n_active = 0;
	for (const uint8_t flag: keep) {
		if (flag != 0) {
			++n_active;
		}
	}
	Eigen::MatrixXd active_n(n_active, 2);
	Eigen::VectorXd active_b(n_active);
	Eigen::Index    row = 0;
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		if (keep[static_cast<size_t>(h)] != 0) {
			active_n.row(row) = normals.row(h);
			active_b[row]     = rhs[h];
			++row;
		}
	}

	return Halfplane2DResult{
		.normals  = std::move(active_n),
		.rhs      = std::move(active_b),
		.vertices = std::move(verts_mat),
	};
}

AlphaEngine::AlphaEngine(Eigen::MatrixXd points, std::vector<Colour> colours) :
	ChromaticMultifiltrationBase(points, colours, build_alpha_base_complex(points, colours)) {
	const Index      num_points = base_complex_.num_vertices();
	const Index      max_dim    = base_complex_.dimension();
	constexpr double nan_val    = std::numeric_limits<double>::quiet_NaN();

	mono_radius_by_dim_.resize(static_cast<size_t>(max_dim) + 1);
	poly_ptrs_.resize(static_cast<size_t>(max_dim) + 1);

	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index count = base_complex_.size_in_dimension(dim);
		mono_radius_by_dim_[dim].assign(count, nan_val);
		poly_ptrs_[dim] = std::make_unique<std::atomic<const AlphaPolyhedron*>[]>(count);
		for (Index id = 0; id < count; ++id) {
			poly_ptrs_[dim][id].store(nullptr, std::memory_order_relaxed);
			if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
				mono_radius_by_dim_[dim][id] = base_complex_.value_at(dim, id);
			}
		}
	}

	voronoi_neighbors_.resize(num_points);
	if (max_dim >= 1) {
		const Index num_edges = base_complex_.size_in_dimension(1);
		for (Index id = 0; id < num_edges; ++id) {
			if (std::popcount(base_complex_.colours_at(1, id)) == 1) {
				const auto  verts = verts_of(1, id);
				const Index u     = verts[0];
				const Index v     = verts[1];
				voronoi_neighbors_[u].push_back(v);
				voronoi_neighbors_[v].push_back(u);
			}
		}
	}
}

auto AlphaEngine::get_mono_radius(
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

auto AlphaEngine::get_poly(
	const Index                  dim,
	const Index                  id,
	const std::span<const Index> verts
) const -> const AlphaPolyhedron& {
	const AlphaPolyhedron* ptr = poly_ptrs_[dim][id].load(std::memory_order_acquire);
	if (ptr != nullptr) {
		return *ptr;
	}
	auto                        built = std::make_unique<AlphaPolyhedron>(build_polyhedron(verts));
	std::lock_guard<std::mutex> lock(poly_mutex_);
	ptr = poly_ptrs_[dim][id].load(std::memory_order_relaxed);
	if (ptr != nullptr) {
		return *ptr;
	}
	const AlphaPolyhedron* raw = built.get();
	poly_arena_.push_back(std::move(built));
	poly_ptrs_[dim][id].store(raw, std::memory_order_release);
	return *raw;
}

auto AlphaEngine::poly_aff_dim_for_verts(const std::span<const int64_t> simplex) const -> int {
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return -1;
	}
	const auto [dim, id] = *resolved;
	if (dim == 0) {
		return static_cast<int>(points_.rows());
	}
	return get_poly(dim, id, verts_of(dim, id)).aff_dim;
}

auto AlphaEngine::simplex_constraints(const std::span<const Index> verts) const
	-> SimplexConstraints {
	const Eigen::Index ambient_dim = points_.rows();

	// Group vertices by canonical colour (0 .. num_parameters_ - 1), preserving ascending vertex
	// order.
	std::array<std::vector<Index>, MAX_NUM_COLOURS> verts_by_col;
	for (const Index v: verts) {
		verts_by_col[colours_[v]].push_back(v);
	}

	SimplexConstraints sc;
	for (uint8_t col = 0; col < num_parameters_; ++col) {
		if (!verts_by_col[col].empty()) {
			sc.colour_reps.emplace_back(static_cast<Colour>(col), verts_by_col[col][0]);
		}
	}
	sc.anchor = points_.col(static_cast<Eigen::Index>(sc.colour_reps[0].second));

	std::vector<Eigen::VectorXd> eq_rows;
	std::vector<double>          eq_rhs;
	std::vector<Eigen::VectorXd> ineq_rows;
	std::vector<double>          ineq_rhs;
	std::vector<Index>           seen_neighbours;

	for (uint8_t col = 0; col < num_parameters_; ++col) {
		const auto& same_col = verts_by_col[col];
		if (same_col.empty()) {
			continue;
		}
		const Index           rep_v = same_col[0];
		const Eigen::VectorXd rep_shifted =
			points_.col(static_cast<Eigen::Index>(rep_v)) - sc.anchor;

		// Same-colour equidistance equalities.
		for (size_t i = 1; i < same_col.size(); ++i) {
			const Eigen::VectorXd other_shifted =
				points_.col(static_cast<Eigen::Index>(same_col[i])) - sc.anchor;
			const Eigen::VectorXd diff = other_shifted - rep_shifted;
			const double          nrm  = diff.norm();
			if (nrm > 0.0) {
				Eigen::VectorXd unit_n = diff / nrm;
				const double    b      = unit_n.dot(0.5 * (other_shifted + rep_shifted));
				eq_rows.push_back(std::move(unit_n));
				eq_rhs.push_back(b);
			}
		}

		// Same-colour Voronoi-cell inequalities against external neighbours.
		seen_neighbours.assign(same_col.begin(), same_col.end());
		for (const Index v: same_col) {
			const Eigen::VectorXd v_shifted = points_.col(static_cast<Eigen::Index>(v)) - sc.anchor;
			for (const Index nb: voronoi_neighbors_[v]) {
				if (std::find(seen_neighbours.begin(), seen_neighbours.end(), nb) !=
				    seen_neighbours.end()) {
					continue;
				}
				seen_neighbours.push_back(nb);
				const Eigen::VectorXd nb_shifted =
					points_.col(static_cast<Eigen::Index>(nb)) - sc.anchor;
				const Eigen::VectorXd diff = nb_shifted - v_shifted;
				const double          nrm  = diff.norm();
				if (nrm > 0.0) {
					Eigen::VectorXd unit_n = diff / nrm;
					const double    b      = unit_n.dot(0.5 * (nb_shifted + v_shifted));
					ineq_rows.push_back(std::move(unit_n));
					ineq_rhs.push_back(b);
				}
			}
		}
	}

	sc.eq_a.resize(static_cast<Eigen::Index>(eq_rows.size()), ambient_dim);
	sc.eq_b.resize(static_cast<Eigen::Index>(eq_rhs.size()));
	for (size_t i = 0; i < eq_rows.size(); ++i) {
		sc.eq_a.row(static_cast<Eigen::Index>(i)) = eq_rows[i].transpose();
		sc.eq_b[static_cast<Eigen::Index>(i)]     = eq_rhs[i];
	}

	sc.ineq_a.resize(static_cast<Eigen::Index>(ineq_rows.size()), ambient_dim);
	sc.ineq_b.resize(static_cast<Eigen::Index>(ineq_rhs.size()));
	for (size_t i = 0; i < ineq_rows.size(); ++i) {
		sc.ineq_a.row(static_cast<Eigen::Index>(i)) = ineq_rows[i].transpose();
		sc.ineq_b[static_cast<Eigen::Index>(i)]     = ineq_rhs[i];
	}
	return sc;
}

auto AlphaEngine::build_plane_polyhedron(
	const Eigen::VectorXd&                       anchor,
	const std::vector<std::pair<Colour, Index>>& colour_reps,
	const Eigen::VectorXd*                       y0,
	const Eigen::MatrixXd*                       q_basis,
	const Eigen::MatrixXd&                       ineq_a,
	const Eigen::VectorXd&                       ineq_b
) const -> AlphaPolyhedron {
	const Eigen::Index ambient_dim = points_.rows();
	const auto         m           = static_cast<Eigen::Index>(colour_reps.size());
	Eigen::MatrixXd    shifted_reps(ambient_dim, m);
	double             local_scale = MIN_SCALE;
	for (Eigen::Index k = 0; k < m; ++k) {
		shifted_reps.col(k) =
			points_.col(static_cast<Eigen::Index>(colour_reps[static_cast<size_t>(k)].second)) -
			anchor;
		local_scale = std::max(local_scale, shifted_reps.col(k).norm());
	}

	Eigen::MatrixXd local_centers(2, m);
	Eigen::VectorXd perp_dist_sq = Eigen::VectorXd::Zero(m);
	Eigen::MatrixXd normals_2d;
	Eigen::VectorXd rhs_2d;

	if (y0 == nullptr || q_basis == nullptr) {
		local_centers = shifted_reps;
		normals_2d    = ineq_a;
		rhs_2d        = ineq_b;
	} else {
		Eigen::MatrixXd raw_normals(ineq_a.rows(), 2);
		Eigen::VectorXd raw_rhs(ineq_a.rows());
		if (ineq_a.rows() > 0) {
			raw_normals = ineq_a * (*q_basis);
			raw_rhs     = ineq_b - ineq_a * (*y0);
		}
		const auto normed = normalize_2d_halfplanes(raw_normals, raw_rhs, local_scale);
		if (!normed.has_value()) {
			AlphaPolyhedron empty;
			empty.aff_dim     = 0;
			empty.colour_reps = colour_reps;
			empty.anchor      = anchor;
			return empty;
		}
		normals_2d = normed->first;
		rhs_2d     = normed->second;

		for (Eigen::Index k = 0; k < m; ++k) {
			const Eigen::VectorXd delta   = shifted_reps.col(k) - (*y0);
			const Eigen::Vector2d proj_2d = q_basis->transpose() * delta;
			local_centers.col(k)          = proj_2d;
			perp_dist_sq[k] = std::max(0.0, delta.squaredNorm() - proj_2d.squaredNorm());
		}
	}

	const auto hp_res = intersect_halfplanes_2d(normals_2d, rhs_2d);
	if (!hp_res.has_value()) {
		AlphaPolyhedron empty;
		empty.aff_dim     = 0;
		empty.colour_reps = colour_reps;
		empty.anchor      = anchor;
		return empty;
	}

	AlphaPolyhedron poly;
	poly.aff_dim       = 2;
	poly.colour_reps   = colour_reps;
	poly.anchor        = anchor;
	poly.local_centers = std::move(local_centers);
	poly.perp_dist_sq  = std::move(perp_dist_sq);
	poly.normals       = hp_res->normals;
	poly.rhs           = hp_res->rhs;
	poly.vertices      = hp_res->vertices;
	if (m == 2) {
		poly.edge_curve = build_alpha_edge_curve_2d(
			poly.local_centers.col(0),
			poly.local_centers.col(1),
			poly.normals,
			poly.rhs,
			poly.vertices
		);
	}
	return poly;
}

auto AlphaEngine::build_polyhedron(const std::span<const Index> verts) const -> AlphaPolyhedron {
	const int          ambient_dim = static_cast<int>(points_.rows());
	SimplexConstraints sc          = simplex_constraints(verts);

	double local_scale = MIN_SCALE;
	for (const auto& [col, rep_v]: sc.colour_reps) {
		(void)col;
		local_scale = std::max(
			local_scale,
			(points_.col(static_cast<Eigen::Index>(rep_v)) - sc.anchor).norm()
		);
	}

	const auto solved = solve_affine_subspace(sc.eq_a, sc.eq_b, ambient_dim, local_scale);
	if (!solved.has_value()) {
		AlphaPolyhedron empty;
		empty.aff_dim     = 0;
		empty.colour_reps = std::move(sc.colour_reps);
		empty.anchor      = std::move(sc.anchor);
		return empty;
	}

	const int aff_dim = std::max(0, ambient_dim - solved->rank);
	if (aff_dim == 0) {
		const double max_ineq_b = (sc.ineq_b.size() > 0) ? sc.ineq_b.cwiseAbs().maxCoeff() : 0.0;
		const double ineq_scale = std::max({local_scale, solved->y0.norm(), max_ineq_b});
		const bool   feasible =
			sc.ineq_a.rows() == 0 ||
			((sc.ineq_a * solved->y0 - sc.ineq_b).array() <= GEOM_TOL * ineq_scale).all();
		AlphaPolyhedron poly;
		poly.aff_dim     = 0;
		poly.colour_reps = std::move(sc.colour_reps);
		poly.anchor      = std::move(sc.anchor);
		if (feasible) {
			poly.point = solved->y0;
		}
		return poly;
	}

	if (aff_dim == 1 && solved->q_basis.has_value()) {
		const Eigen::VectorXd line_dir = solved->q_basis->col(0);
		const auto [s_min, s_max]      = clip_line_nd(solved->y0, line_dir, sc.ineq_a, sc.ineq_b);
		AlphaPolyhedron poly;
		poly.aff_dim     = 1;
		poly.colour_reps = std::move(sc.colour_reps);
		poly.anchor      = std::move(sc.anchor);
		poly.line_p0     = solved->y0;
		poly.line_dir    = line_dir;
		poly.s_min       = s_min;
		poly.s_max       = s_max;
		return poly;
	}

	if (aff_dim == 2) {
		if (solved->rank == 0) {
			return build_plane_polyhedron(
				sc.anchor,
				sc.colour_reps,
				nullptr,
				nullptr,
				sc.ineq_a,
				sc.ineq_b
			);
		}
		if (solved->q_basis.has_value()) {
			return build_plane_polyhedron(
				sc.anchor,
				sc.colour_reps,
				&solved->y0,
				&(*solved->q_basis),
				sc.ineq_a,
				sc.ineq_b
			);
		}
	}

	AlphaPolyhedron poly;
	poly.aff_dim     = aff_dim;
	poly.colour_reps = std::move(sc.colour_reps);
	poly.anchor      = std::move(sc.anchor);
	poly.eq_a        = std::move(sc.eq_a);
	poly.eq_b        = std::move(sc.eq_b);
	poly.ineq_a      = std::move(sc.ineq_a);
	poly.ineq_b      = std::move(sc.ineq_b);
	return poly;
}

auto AlphaEngine::is_born_poly(
	const AlphaPolyhedron&                   poly,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	const auto      m = static_cast<Eigen::Index>(poly.colour_reps.size());
	Eigen::VectorXd rep_radii(m);
	for (Eigen::Index k = 0; k < m; ++k) {
		rep_radii[k] = radii[poly.colour_reps[static_cast<size_t>(k)].first];
	}

	if (poly.aff_dim == 2) {
		return is_born_plane_poly(poly, rep_radii);
	}

	if (poly.aff_dim == 0) {
		if (!poly.point.has_value()) {
			return false;
		}
		for (Eigen::Index k = 0; k < m; ++k) {
			const Index  rep_v = poly.colour_reps[static_cast<size_t>(k)].second;
			const double d =
				((points_.col(static_cast<Eigen::Index>(rep_v)) - poly.anchor) - (*poly.point))
					.norm();
			if (d > rep_radii[k] * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
		return true;
	}

	Eigen::MatrixXd centers(points_.rows(), m);
	for (Eigen::Index k = 0; k < m; ++k) {
		const Index rep_v = poly.colour_reps[static_cast<size_t>(k)].second;
		centers.col(k)    = points_.col(static_cast<Eigen::Index>(rep_v)) - poly.anchor;
	}

	if (poly.aff_dim == 1) {
		return line_intersects_disks_nd(poly, centers, rep_radii);
	}

	const LinearConstraints lin{
		.eq_a   = poly.eq_a.rows() > 0 ? &poly.eq_a : nullptr,
		.eq_b   = poly.eq_b.size() > 0 ? &poly.eq_b : nullptr,
		.ineq_a = poly.ineq_a.rows() > 0 ? &poly.ineq_a : nullptr,
		.ineq_b = poly.ineq_b.size() > 0 ? &poly.ineq_b : nullptr,
	};
	return solve_ball_feasibility_nd(centers, rep_radii, lin);
}

auto AlphaEngine::closed_form_ray_birth_interior(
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
	if (points_.rows() >= 2) {
		const auto& poly = get_poly(dim, id, verts);
		if (poly.aff_dim == 0) {
			if (!poly.point.has_value()) {
				return std::numeric_limits<double>::infinity();
			}
			double birth = 0.0;
			for (const auto& [col, rep_v]: poly.colour_reps) {
				const double d =
					((points_.col(static_cast<Eigen::Index>(rep_v)) - poly.anchor) - (*poly.point))
						.norm();
				birth = std::max(birth, d / ray_dir[col]);
			}
			return birth;
		}
	}
	return std::nullopt;
}

auto AlphaEngine::pick_drop_colour(
	const Index                         dim,
	const Index                         id,
	const std::span<const Index>        verts,
	const std::span<const Colour>       present,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::optional<Colour> {
	(void)dim;
	(void)id;
	(void)verts;
	if (present.empty()) {
		return std::nullopt;
	}
	Colour       best_col = present[0];
	Eigen::Index best_len = axes[best_col].size();
	for (size_t k = 1; k < present.size(); ++k) {
		const Colour       col = present[k];
		const Eigen::Index len = axes[col].size();
		if (len > best_len) {
			best_len = len;
			best_col = col;
		}
	}
	return best_col;
}

auto AlphaEngine::min_radius_1d(
	const std::span<const Index>               verts,
	const Colour                               target_col,
	const std::array<double, MAX_NUM_COLOURS>& other_radii
) const -> double {
	constexpr double   inf  = std::numeric_limits<double>::infinity();
	SimplexConstraints sc   = simplex_constraints(verts);
	double             lo_x = -inf;
	double             hi_x = inf;

	double max_other_r = 0.0;
	for (const auto& [col, rep_v]: sc.colour_reps) {
		(void)rep_v;
		if (col != target_col) {
			max_other_r = std::max(max_other_r, other_radii[col]);
		}
	}
	const double scale = std::max(
		{max_other_r,
		 (sc.eq_b.size() > 0) ? sc.eq_b.cwiseAbs().maxCoeff() : 0.0,
		 (sc.ineq_b.size() > 0) ? sc.ineq_b.cwiseAbs().maxCoeff() : 0.0,
		 MIN_SCALE}
	);
	const double lin_tol = GEOM_TOL * scale;
	if (sc.eq_a.rows() > 0) {
		const double y_star = sc.eq_b[0] * sc.eq_a(0, 0);
		for (Eigen::Index k = 0; k < sc.eq_a.rows(); ++k) {
			if (std::abs(sc.eq_a(k, 0) * y_star - sc.eq_b[k]) > lin_tol) {
				return inf;
			}
		}
		lo_x = hi_x = y_star;
	}
	for (Eigen::Index k = 0; k < sc.ineq_a.rows(); ++k) {
		const double coeff = sc.ineq_a(k, 0);
		if (coeff > 0.0) {
			hi_x = std::min(hi_x, sc.ineq_b[k] / coeff);
		} else if (coeff < 0.0) {
			lo_x = std::max(lo_x, sc.ineq_b[k] / coeff);
		}
	}

	double target_x = 0.0;
	for (const auto& [col, rep_v]: sc.colour_reps) {
		const double rep_x = points_(0, static_cast<Eigen::Index>(rep_v)) - sc.anchor[0];
		if (col == target_col) {
			target_x = rep_x;
		} else {
			const double r = other_radii[col];
			lo_x           = std::max(lo_x, rep_x - r);
			hi_x           = std::min(hi_x, rep_x + r);
		}
	}
	if (lo_x > hi_x + lin_tol) {
		return inf;
	}
	return std::max({0.0, lo_x - target_x, target_x - hi_x});
}

auto AlphaEngine::min_radius_for_colour(
	const Index                                dim,
	const Index                                id,
	const std::span<const Index>               verts,
	const Colour                               target_col,
	const std::array<double, MAX_NUM_COLOURS>& other_radii
) const -> std::optional<double> {
	if (points_.rows() == 1) {
		return min_radius_1d(verts, target_col, other_radii);
	}

	constexpr double inf  = std::numeric_limits<double>::infinity();
	const auto&      poly = get_poly(dim, id, verts);

	Eigen::Index                              target_pos = -1;
	std::array<Eigen::Index, MAX_NUM_COLOURS> other_pos_buf{};
	size_t                                    n_other = 0;
	for (size_t pos = 0; pos < poly.colour_reps.size(); ++pos) {
		if (poly.colour_reps[pos].first == target_col) {
			target_pos = static_cast<Eigen::Index>(pos);
		} else {
			other_pos_buf[n_other++] = static_cast<Eigen::Index>(pos);
		}
	}
	const std::span<const Eigen::Index> other_positions(other_pos_buf.data(), n_other);
	Eigen::VectorXd                     other_r(static_cast<Eigen::Index>(n_other));
	for (size_t k = 0; k < n_other; ++k) {
		other_r[static_cast<Eigen::Index>(k)] =
			other_radii[poly.colour_reps[static_cast<size_t>(other_positions[k])].first];
	}

	if (poly.aff_dim == 0) {
		if (!poly.point.has_value()) {
			return inf;
		}
		for (size_t k = 0; k < n_other; ++k) {
			const Index  rep_v = poly.colour_reps[static_cast<size_t>(other_positions[k])].second;
			const double d =
				((points_.col(static_cast<Eigen::Index>(rep_v)) - poly.anchor) - (*poly.point))
					.norm();
			if (d > other_r[static_cast<Eigen::Index>(k)] * (1.0 + GEOM_TOL)) {
				return inf;
			}
		}
		const Index target_v = poly.colour_reps[static_cast<size_t>(target_pos)].second;
		return ((points_.col(static_cast<Eigen::Index>(target_v)) - poly.anchor) - (*poly.point))
		    .norm();
	}

	if (poly.aff_dim == 2) {
		return min_radius_plane(poly, target_pos, other_positions, other_r);
	}

	const Eigen::Index ambient_dim = points_.rows();
	Eigen::MatrixXd    other_pts(ambient_dim, static_cast<Eigen::Index>(n_other));
	for (size_t k = 0; k < n_other; ++k) {
		const Index rep_v = poly.colour_reps[static_cast<size_t>(other_positions[k])].second;
		other_pts.col(static_cast<Eigen::Index>(k)) =
			points_.col(static_cast<Eigen::Index>(rep_v)) - poly.anchor;
	}
	const Index           target_v = poly.colour_reps[static_cast<size_t>(target_pos)].second;
	const Eigen::VectorXd target_pt =
		points_.col(static_cast<Eigen::Index>(target_v)) - poly.anchor;

	if (poly.aff_dim == 1 && poly.line_p0.size() > 0 && poly.line_dir.size() > 0) {
		return alpha_segment_dist_multi_nd(
			poly.line_p0,
			poly.line_dir,
			other_pts,
			other_r,
			target_pt,
			poly.s_min,
			poly.s_max
		);
	}

	const LinearConstraints lin{
		.eq_a   = poly.eq_a.rows() > 0 ? &poly.eq_a : nullptr,
		.eq_b   = poly.eq_b.size() > 0 ? &poly.eq_b : nullptr,
		.ineq_a = poly.ineq_a.rows() > 0 ? &poly.ineq_a : nullptr,
		.ineq_b = poly.ineq_b.size() > 0 ? &poly.ineq_b : nullptr,
	};
	return project_onto_ball_poly_nd(target_pt, other_pts, other_r, lin);
}

auto AlphaEngine::grid_corners_alpha_edge_3d(
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const AlphaPolyhedron&                   poly,
	const double                             t_diag
) const -> std::vector<GridTuple> {
	constexpr double inf      = std::numeric_limits<double>::infinity();
	const Index      vert_0   = poly.colour_reps[0].second;
	const Index      vert_1   = poly.colour_reps[1].second;
	const bool       swapped  = axis_1.size() < axis_0.size();
	const auto&      axis_src = swapped ? axis_1 : axis_0;
	const auto&      axis_dst = swapped ? axis_0 : axis_1;
	const Index      vert_src = swapped ? vert_1 : vert_0;
	const Index      vert_dst = swapped ? vert_0 : vert_1;
	const Colour     col_src  = swapped ? col_1 : col_0;
	const Colour     col_dst  = swapped ? col_0 : col_1;

	const double max_dst = axis_dst[axis_dst.size() - 1];
	if (std::max(axis_src[axis_src.size() - 1], max_dst) * (1.0 + DIAG_PRUNE_TOL) < t_diag) {
		return {};
	}

	const Eigen::VectorXd c_src   = points_.col(static_cast<Eigen::Index>(vert_src)) - poly.anchor;
	const Eigen::VectorXd c_dst   = points_.col(static_cast<Eigen::Index>(vert_dst)) - poly.anchor;
	const Eigen::VectorXd diff_01 = c_dst - c_src;
	const double          dist_01 = diff_01.norm();
	const Eigen::Index    ambient_dim = points_.rows();

	const Eigen::MatrixXd   empty_centers(ambient_dim, 0);
	const Eigen::VectorXd   empty_radii(0);
	const LinearConstraints lin{
		.eq_a   = poly.eq_a.rows() > 0 ? &poly.eq_a : nullptr,
		.eq_b   = poly.eq_b.size() > 0 ? &poly.eq_b : nullptr,
		.ineq_a = poly.ineq_a.rows() > 0 ? &poly.ineq_a : nullptr,
		.ineq_b = poly.ineq_b.size() > 0 ? &poly.ineq_b : nullptr,
	};

	// 1. Precompute empty-range cutoff r_min and saturation cutoff (y_dst_star, d_dst, r_sat).
	const auto [r_min, _y_src] =
		project_onto_ball_poly_nd_with_point(c_src, empty_centers, empty_radii, lin);
	if (!std::isfinite(r_min)) {
		return {};
	}
	const auto [d_dst, y_dst_star] =
		project_onto_ball_poly_nd_with_point(c_dst, empty_centers, empty_radii, lin);
	const double r_sat = y_dst_star.has_value() ? (*y_dst_star - c_src).norm() : inf;

	// 2. Clip straight segment [c_src, c_dst] against P(sigma) for zero-SLSQP segment hits.
	Eigen::VectorXd unit_01 = Eigen::VectorXd::Zero(ambient_dim);
	double          seg_lo  = 1.0;
	double          seg_hi  = -1.0;
	if (dist_01 > 0.0) {
		unit_01                  = diff_01 / dist_01;
		std::tie(seg_lo, seg_hi) = clip_line_nd(c_src, unit_01, poly.ineq_a, poly.ineq_b);
	}

	Eigen::VectorXd r_dst_star = Eigen::VectorXd::Constant(axis_src.size(), inf);
	Eigen::MatrixXd src_col(ambient_dim, 1);
	src_col.col(0) = c_src;
	Eigen::VectorXd                r_vec(1);
	std::optional<Eigen::VectorXd> prev_y;

	for (Eigen::Index idx = 0; idx < axis_src.size(); ++idx) {
		const double r_val = axis_src[idx];
		if (!(r_val > 0.0) || r_val * (1.0 + GEOM_TOL) < r_min) {
			continue;
		}
		if (std::max(r_val, max_dst) * (1.0 + DIAG_PRUNE_TOL) < t_diag) {
			continue;
		}
		if ((r_val + max_dst) * (1.0 + GEOM_TOL) < dist_01) {
			continue;
		}
		if (r_val * (1.0 + GEOM_TOL) >= r_sat) {
			r_dst_star.tail(axis_src.size() - idx).setConstant(d_dst);
			break;
		}
		const double t_seg = std::min(r_val, dist_01);
		if (t_seg >= seg_lo - GEOM_TOL * dist_01 && t_seg <= seg_hi + GEOM_TOL * dist_01) {
			r_dst_star[idx] = std::max(0.0, dist_01 - r_val);
			prev_y          = c_src + t_seg * unit_01;
			continue;
		}
		r_vec[0]                   = r_val;
		const auto [r_proj, y_opt] = project_onto_ball_poly_nd_with_point(
			c_dst,
			src_col,
			r_vec,
			lin,
			prev_y.has_value() ? &(*prev_y) : nullptr
		);
		r_dst_star[idx] = r_proj;
		if (y_opt.has_value()) {
			prev_y = y_opt;
		}
	}

	const double r_at_zero_src =
		axis_has_zero(axis_src) ? boundary_min_other_radius(verts, col_src) : inf;
	const double r_at_zero_dst =
		axis_has_zero(axis_dst) ? boundary_min_other_radius(verts, col_dst) : inf;
	return corners_from_curve_2d(
		axis_src,
		axis_dst,
		r_dst_star,
		r_at_zero_src,
		r_at_zero_dst,
		swapped
	);
}

auto AlphaEngine::grid_corners_pair(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	if (points_.rows() == 1) {
		return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
	}

	constexpr double inf    = std::numeric_limits<double>::infinity();
	const auto&      poly   = get_poly(dim, id, verts);
	const Index      vert_0 = poly.colour_reps[0].second;
	const Index      vert_1 = poly.colour_reps[1].second;

	Eigen::VectorXd r1_star;
	if (poly.aff_dim == 0) {
		if (!poly.point.has_value()) {
			return {};
		}
		const double dist_0 =
			((points_.col(static_cast<Eigen::Index>(vert_0)) - poly.anchor) - (*poly.point)).norm();
		const double dist_1 =
			((points_.col(static_cast<Eigen::Index>(vert_1)) - poly.anchor) - (*poly.point)).norm();
		r1_star.resize(axis_0.size());
		for (Eigen::Index i = 0; i < axis_0.size(); ++i) {
			r1_star[i] = (axis_0[i] > 0.0 && axis_0[i] * (1.0 + GEOM_TOL) >= dist_0) ? dist_1 : inf;
		}
	} else if (poly.aff_dim == 1 && poly.line_p0.size() > 0 && poly.line_dir.size() > 0) {
		r1_star = alpha_segment_dist_nd(
			poly.line_p0,
			poly.line_dir,
			points_.col(static_cast<Eigen::Index>(vert_0)) - poly.anchor,
			points_.col(static_cast<Eigen::Index>(vert_1)) - poly.anchor,
			axis_0,
			poly.s_min,
			poly.s_max
		);
	} else if (poly.edge_curve.has_value() && poly.perp_dist_sq.size() >= 2) {
		r1_star = alpha_plane_curve_dist_nd(
			*poly.edge_curve,
			poly.perp_dist_sq[0],
			poly.perp_dist_sq[1],
			axis_0
		);
	} else {
		return grid_corners_alpha_edge_3d(
			verts,
			col_0,
			col_1,
			axis_0,
			axis_1,
			poly,
			base_complex_.value_at(dim, id)
		);
	}

	const double r1_at_zero_r0 =
		axis_has_zero(axis_0) ? boundary_min_other_radius(verts, col_0) : inf;
	const double r0_at_zero_r1 =
		axis_has_zero(axis_1) ? boundary_min_other_radius(verts, col_1) : inf;
	return corners_from_curve_2d(axis_0, axis_1, r1_star, r1_at_zero_r0, r0_at_zero_r1);
}

auto AlphaEngine::is_born_interior(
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

	if (points_.rows() == 1) {
		const SimplexConstraints sc = simplex_constraints(verts);
		const auto               m  = static_cast<Eigen::Index>(sc.colour_reps.size());
		Eigen::MatrixXd          centers(1, m);
		Eigen::VectorXd          rep_radii(m);
		for (Eigen::Index k = 0; k < m; ++k) {
			const auto [col, rep_v] = sc.colour_reps[static_cast<size_t>(k)];
			centers(0, k)           = points_(0, static_cast<Eigen::Index>(rep_v)) - sc.anchor[0];
			rep_radii[k]            = radii[col];
		}
		return is_born_1d(centers, rep_radii, sc.eq_a, sc.eq_b, sc.ineq_a, sc.ineq_b);
	}

	return is_born_poly(get_poly(dim, id, verts), radii);
}

}  // namespace chalc::multifiltration
