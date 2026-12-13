#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/geometry/linear_algebra.h>
#include <chalc/multifiltration/_solver.h>
#include <chalc/multifiltration/alpha.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace chalc::multifiltration {

namespace {

// Overload set helper for exhaustive `std::visit` dispatch on `AlphaPolyhedron::Payload`.
template <typename... Ts> struct Overloaded : Ts... {
	using Ts::operator()...;
};

// Validate input point cloud and colours, then compute the 1-parameter
// chromatic alpha filtration once in parallel. AlphaEngine reuses this single
// Filtration for Del(X, mu), diagonal birth times t*(sigma), monochromatic
// alpha radii, and the same-colour Voronoi adjacency graph.
[[nodiscard]]
auto build_alpha_base_complex(const Eigen::MatrixXd& points, const std::vector<Colour>& colours)
	-> Filtration {
	validate_point_cloud_and_colours(points, colours);
	return chalc::alpha_parallel<ArithmeticPrecision::DOUBLE>(points, colours);
}

// Clip the parameterized line y(s) = line_origin + s * line_dir (with unit
// direction `line_dir`) against the linear inequalities `ineq_a * y <= ineq_b`.
//
// Each halfspace row `a_k^T * (line_origin + s * line_dir) <= b_k` gives a 1D
// linear bound `slope * s <= slack` with `slope = a_k . line_dir` and
// `slack = b_k - a_k . line_origin`. Parallel rows (|slope| <= DET_TOL * ||a_k||)
// either hold everywhere on the line or immediately prove the intersection empty.
//
// Returns {s_min, s_max} (possibly +/-inf for unbounded rays, or {1.0, -1.0}
// when infeasible).
[[nodiscard]]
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
	for (Eigen::Index row_idx = 0; row_idx < ineq_a.rows(); ++row_idx) {
		const auto   row       = ineq_a.row(row_idx);
		const double slope     = row.dot(line_dir);
		const double rhs_val   = ineq_b[row_idx];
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

// 2D specialization of `clip_line_nd` operating directly on stack-allocated
// `Eigen::Vector2d` vectors and row-major `(H, 2)` halfplanes without heap
// allocations.
[[nodiscard]]
auto clip_line_2d(
	const Eigen::Vector2d&  line_origin,
	const Eigen::Vector2d&  line_dir,
	const MatrixX2RowMajor& normals,
	const Eigen::VectorXd&  rhs
) noexcept -> std::pair<double, double> {
	constexpr double inf   = std::numeric_limits<double>::infinity();
	double           s_min = -inf;
	double           s_max = inf;
	if (normals.rows() == 0) {
		return {s_min, s_max};
	}

	const double origin_norm = line_origin.norm();
	for (Eigen::Index row_idx = 0; row_idx < normals.rows(); ++row_idx) {
		const Eigen::Vector2d normal   = normals.row(row_idx).transpose();
		const double          slope    = normal.dot(line_dir);
		const double          rhs_val  = rhs[row_idx];
		const double          slack    = rhs_val - normal.dot(line_origin);
		const double          row_norm = normal.norm();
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

// Clip a 1D line segment {line_origin + s * line_dir : s in [s_min, s_max]}
// against a family of closed Euclidean balls D(ball_centers.col(k), ball_radii[k]).
//
// For each ball k with center c_k and radius r_k, let delta = line_origin - c_k,
// proj = delta . line_dir, and d_perp^2 = ||delta||^2 - proj^2. The line
// intersects D(c_k, r_k) along the chord interval
//     s in [-proj - sqrt(r_k^2 - d_perp^2), -proj + sqrt(r_k^2 - d_perp^2)].
// Intersecting these chords with [s_min, s_max] yields the exact feasible
// parameter interval [lo_s, hi_s], or std::nullopt if empty.
//
// Shared by `line_intersects_disks_nd` (feasibility) and
// `alpha_segment_dist_multi_nd` (distance minimization).
[[nodiscard]]
auto clip_segment_to_balls_nd(
	const Eigen::Ref<const Eigen::VectorXd>& line_origin,
	const Eigen::Ref<const Eigen::VectorXd>& line_dir,
	const Eigen::Ref<const Eigen::MatrixXd>& ball_centers,
	const Eigen::Ref<const Eigen::VectorXd>& ball_radii,
	const double                             s_min,
	const double                             s_max,
	const double                             extra_scale = 0.0
) -> std::optional<std::pair<double, double>> {
	const double max_radius = (ball_radii.size() > 0) ? ball_radii.maxCoeff() : 0.0;
	const double s_scale    = std::max(
		{std::isfinite(s_min) ? std::abs(s_min) : 0.0,
		 std::isfinite(s_max) ? std::abs(s_max) : 0.0,
		 extra_scale,
		 max_radius,
		 MIN_SCALE}
	);
	if (s_min > s_max + GEOM_TOL * s_scale) {
		return std::nullopt;
	}

	double lo_s = s_min;
	double hi_s = s_max;
	for (Eigen::Index k = 0; k < ball_centers.cols(); ++k) {
		const Eigen::VectorXd delta     = line_origin - ball_centers.col(k);
		const double          proj      = delta.dot(line_dir);
		const double          d_perp_sq = std::max(0.0, delta.squaredNorm() - proj * proj);
		const double          radius_sq = ball_radii[k] * ball_radii[k];
		const double          disc      = radius_sq - d_perp_sq;
		if (disc < -GEOM_TOL * std::max(radius_sq, d_perp_sq)) {
			return std::nullopt;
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
			return std::nullopt;
		}
	}
	return std::make_pair(lo_s, hi_s);
}

// Compute the vectorized Euclidean distance from `target` to the 1D segment
// {line_origin + s * line_dir : s in [s_min, s_max]} intersected with a single
// ball D(ball_center, ball_radii[i]) swept across all entries of `ball_radii`.
//
// Used for 2-colour aff_dim == 1 simplices (such as 2D (2, 1) triangles and
// 3D (3, 1) / (2, 2) tetrahedra) to evaluate the exact birth curve r_1^*(r_0)
// in O(ball_radii.size()) scalar operations.
[[nodiscard]]
auto alpha_segment_dist_nd(
	const Eigen::Ref<const Eigen::VectorXd>& line_origin,
	const Eigen::Ref<const Eigen::VectorXd>& line_dir,
	const Eigen::Ref<const Eigen::VectorXd>& ball_center,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& ball_radii,
	const double                             s_min,
	const double                             s_max
) -> Eigen::VectorXd {
	constexpr double   inf         = std::numeric_limits<double>::infinity();
	const Eigen::Index num_samples = ball_radii.size();
	Eigen::VectorXd    result      = Eigen::VectorXd::Constant(num_samples, inf);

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
		return result;
	}

	const double proj_ball        = delta_ball.dot(line_dir);
	const double d_ball_perp_sq   = std::max(0.0, delta_ball.squaredNorm() - proj_ball * proj_ball);
	const double s_target         = -delta_target.dot(line_dir);
	const double d_target_perp_sq = std::max(0.0, delta_target.squaredNorm() - s_target * s_target);

	for (Eigen::Index i = 0; i < num_samples; ++i) {
		const double radius = ball_radii[i];
		if (!(radius > 0.0)) {
			continue;
		}
		const double radius_sq = radius * radius;
		const double disc      = radius_sq - d_ball_perp_sq;
		if (disc < -GEOM_TOL * std::max(radius_sq, d_ball_perp_sq)) {
			continue;
		}
		const double half_chord = std::sqrt(std::max(0.0, disc));
		const double lo_s       = std::max(s_min, -proj_ball - half_chord);
		const double hi_s       = std::min(s_max, -proj_ball + half_chord);
		const double int_scale  = std::max({std::abs(lo_s), std::abs(hi_s), s_scale});
		if (lo_s > hi_s + GEOM_TOL * int_scale) {
			continue;
		}
		const double s_star = std::clamp(s_target, lo_s, std::max(lo_s, hi_s));
		const double ds     = s_star - s_target;
		result[i]           = std::sqrt(ds * ds + d_target_perp_sq);
	}
	return result;
}

// Compute the exact Euclidean distance from `target` to the 1D segment
// {line_origin + s * line_dir : s in [s_min, s_max]} intersected with multiple
// balls `other_centers` / `other_radii`, or +inf if the intersection is empty.
[[nodiscard]]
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
	const auto            clipped      = clip_segment_to_balls_nd(
		line_origin,
		line_dir,
		other_centers,
		other_radii,
		s_min,
		s_max,
		delta_target.norm()
	);
	if (!clipped.has_value()) {
		return inf;
	}
	const auto [lo_s, hi_s]       = *clipped;
	const double s_target         = -delta_target.dot(line_dir);
	const double d_target_perp_sq = std::max(0.0, delta_target.squaredNorm() - s_target * s_target);
	const double s_star           = std::clamp(s_target, lo_s, std::max(lo_s, hi_s));
	const double ds               = s_star - s_target;
	return std::sqrt(ds * ds + d_target_perp_sq);
}

// Invoke `visitor(point)` on each intersection point of the 2D line
// `normal^T * x = rhs` with the 2D circle S(center, radius).
// Short-circuits and returns true as soon as `visitor` returns true.
template <typename Visitor>
auto for_each_line_circle_intersection_2d(
	const Eigen::Vector2d& normal,
	const double           rhs,
	const Eigen::Vector2d& center,
	const double           radius,
	const Visitor&         visitor
) -> bool {
	const double norm_sq = normal.squaredNorm();
	if (norm_sq <= DET_TOL * DET_TOL) {
		return false;
	}
	const double          signed_off    = (normal.dot(center) - rhs) / norm_sq;
	const Eigen::Vector2d foot          = center - signed_off * normal;
	const double          foot_dist_sq  = (foot - center).squaredNorm();
	const double          radius_sq     = radius * radius;
	const double          chord_half_sq = radius_sq - foot_dist_sq;
	const double          sq_scale      = std::max(radius_sq, foot_dist_sq);
	if (chord_half_sq < -GEOM_TOL * sq_scale) {
		return false;
	}
	if (chord_half_sq <= GEOM_TOL * sq_scale) {
		return visitor(foot);
	}
	const Eigen::Vector2d tangent =
		std::sqrt(chord_half_sq / norm_sq) * chalc::geometry::perp_2d(normal);
	return visitor(foot + tangent) || visitor(foot - tangent);
}

// Test whether a 2D point satisfies both every polygon halfplane
// `normals.row(h) . point <= rhs[h] + lin_tol` and every closed disk
// `||point - disk_centers.col(k)||_2 <= disk_radii[k] * (1 + GEOM_TOL)`.
// Shared by `alpha_poly_multi_dist_2d` and `is_born_plane_poly`.
[[nodiscard]]
auto point_in_polygon_and_disks_2d(
	const Eigen::Vector2d&                    point,
	const MatrixX2RowMajor&                   normals,
	const Eigen::VectorXd&                    rhs,
	const double                              lin_tol,
	const Eigen::Ref<const Eigen::Matrix2Xd>& disk_centers,
	const Eigen::Ref<const Eigen::VectorXd>&  disk_radii
) noexcept -> bool {
	for (Eigen::Index h = 0; h < normals.rows(); ++h) {
		if (normals.row(h).dot(point) > rhs[h] + lin_tol) {
			return false;
		}
	}
	for (Eigen::Index k = 0; k < disk_centers.cols(); ++k) {
		if ((disk_centers.col(k) - point).norm() > disk_radii[k] * (1.0 + GEOM_TOL)) {
			return false;
		}
	}
	return true;
}

// Re-normalize projected 2D halfplanes `normals * u <= rhs` so every retained
// row has unit Euclidean norm. Rows whose projected normal vanishes are either
// dropped (when 0 <= rhs + zero_tol, i.e. trivially satisfied on the plane) or
// immediately prove the plane polyhedron empty (returning std::nullopt).
[[nodiscard]]
auto normalize_2d_halfplanes(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs,
	const double                             scale
) -> std::optional<std::pair<Eigen::MatrixXd, Eigen::VectorXd>> {
	const Eigen::Index num_rows = normals.rows();
	if (num_rows == 0) {
		return std::make_pair(Eigen::MatrixXd(0, 2), Eigen::VectorXd(0));
	}
	const double max_rhs  = rhs.cwiseAbs().maxCoeff();
	const double zero_tol = GEOM_TOL * std::max({scale, max_rhs, MIN_SCALE});

	std::vector<Eigen::Index> kept_rows;
	std::vector<double>       row_norms;
	kept_rows.reserve(static_cast<size_t>(num_rows));
	row_norms.reserve(static_cast<size_t>(num_rows));
	for (Eigen::Index row_idx = 0; row_idx < num_rows; ++row_idx) {
		const double row_norm = normals.row(row_idx).norm();
		if (row_norm <= DET_TOL) {
			if (rhs[row_idx] < -zero_tol) {
				return std::nullopt;
			}
			continue;
		}
		kept_rows.push_back(row_idx);
		row_norms.push_back(row_norm);
	}

	const auto      num_kept = static_cast<Eigen::Index>(kept_rows.size());
	Eigen::MatrixXd unit_normals(num_kept, 2);
	Eigen::VectorXd unit_rhs(num_kept);
	for (Eigen::Index out_idx = 0; out_idx < num_kept; ++out_idx) {
		const Eigen::Index orig_idx = kept_rows[static_cast<size_t>(out_idx)];
		const double       inv_norm = 1.0 / row_norms[static_cast<size_t>(out_idx)];
		unit_normals.row(out_idx)   = normals.row(orig_idx) * inv_norm;
		unit_rhs[out_idx]           = rhs[orig_idx] * inv_norm;
	}
	return std::make_pair(std::move(unit_normals), std::move(unit_rhs));
}

// Deduplicate parallel unit-normal 2D halfplanes (keeping only the tightest
// right-hand side in each parallel group) and immediately reject contradictory
// antiparallel pairs (n_i . n_j == -1 with b_i + b_j < -GEOM_TOL * scale).
[[nodiscard]]
auto dedup_parallel_halfplanes_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs,
	const double                             scale
) -> std::optional<std::pair<MatrixX2RowMajor, Eigen::VectorXd>> {
	const Eigen::Index num_hp = normals.rows();
	if (num_hp == 0) {
		return std::make_pair(MatrixX2RowMajor(0, 2), Eigen::VectorXd(0));
	}
	const double strip_tol = GEOM_TOL * scale;
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		const Eigen::Vector2d normal_i = normals.row(i).transpose();
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			const double dot_val = normal_i.dot(normals.row(j).transpose());
			if (dot_val < -1.0 + DET_TOL && rhs[i] + rhs[j] < -strip_tol) {
				return std::nullopt;
			}
		}
	}

	std::vector<uint8_t>      visited(static_cast<size_t>(num_hp), 0);
	std::vector<Eigen::Index> kept_rows;
	kept_rows.reserve(static_cast<size_t>(num_hp));
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		if (visited[static_cast<size_t>(i)] != 0) {
			continue;
		}
		visited[static_cast<size_t>(i)]    = 1;
		Eigen::Index          tightest_idx = i;
		double                tightest_rhs = rhs[i];
		const Eigen::Vector2d normal_i     = normals.row(i).transpose();
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			if (visited[static_cast<size_t>(j)] != 0) {
				continue;
			}
			if (normal_i.dot(normals.row(j).transpose()) > 1.0 - DET_TOL) {
				visited[static_cast<size_t>(j)] = 1;
				if (rhs[j] < tightest_rhs) {
					tightest_idx = j;
					tightest_rhs = rhs[j];
				}
			}
		}
		kept_rows.push_back(tightest_idx);
	}

	const auto       num_kept = static_cast<Eigen::Index>(kept_rows.size());
	MatrixX2RowMajor out_normals(num_kept, 2);
	Eigen::VectorXd  out_rhs(num_kept);
	for (Eigen::Index out_idx = 0; out_idx < num_kept; ++out_idx) {
		const Eigen::Index orig_idx = kept_rows[static_cast<size_t>(out_idx)];
		out_normals.row(out_idx)    = normals.row(orig_idx);
		out_rhs[out_idx]            = rhs[orig_idx];
	}
	return std::make_pair(std::move(out_normals), std::move(out_rhs));
}

// Precompute the 2D KKT curve structure `AlphaEdgeCurve2D` for a 2-colour
// planar polygon P = {u in R^2 : normals * u <= rhs} with finite vertices
// `vertices` and representative centers `center_0`, `center_1`.
[[nodiscard]]
auto build_alpha_edge_curve_2d(
	const Eigen::Vector2d&  center_0,
	const Eigen::Vector2d&  center_1,
	const MatrixX2RowMajor& normals,
	const Eigen::VectorXd&  rhs,
	const MatrixX2RowMajor& vertices
) -> std::unique_ptr<AlphaEdgeCurve2D> {
	auto                  curve   = std::make_unique<AlphaEdgeCurve2D>();
	const Eigen::Vector2d diff_01 = center_1 - center_0;
	const double          dist_01 = diff_01.norm();
	const double          max_rhs = (rhs.size() > 0) ? rhs.cwiseAbs().maxCoeff() : 0.0;
	const double scale = std::max({dist_01, center_0.norm(), center_1.norm(), max_rhs, MIN_SCALE});
	const double lin_tol = GEOM_TOL * scale;
	curve->dist_01       = dist_01;
	curve->scale         = scale;

	// Case 4: clip the ray from center_0 toward center_1 against polygon P.
	if (dist_01 > lin_tol) {
		const Eigen::Vector2d dir_01 = diff_01 / dist_01;
		const auto [ray_lo, ray_hi]  = clip_line_2d(center_0, dir_01, normals, rhs);
		curve->ray_lo                = std::max(0.0, ray_lo);
		curve->ray_hi                = ray_hi;
	} else {
		curve->ray_lo = 1.0;
		curve->ray_hi = -1.0;
	}

	const Eigen::Index num_hp    = normals.rows();
	const Eigen::Index num_verts = vertices.rows();
	curve->static_d0.reserve(static_cast<size_t>(1 + num_verts + num_hp));
	curve->static_d1.reserve(static_cast<size_t>(1 + num_verts + num_hp));

	// Case 1: center_1 itself when it already lies inside P.
	bool center_1_in_poly = true;
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		if (normals.row(h).dot(center_1) > rhs[h] + lin_tol) {
			center_1_in_poly = false;
			break;
		}
	}
	if (center_1_in_poly) {
		curve->static_d0.push_back(dist_01);
		curve->static_d1.push_back(0.0);
	}

	// Case 2: all finite vertices of P.
	for (Eigen::Index v = 0; v < num_verts; ++v) {
		const Eigen::Vector2d vert = vertices.row(v).transpose();
		curve->static_d0.push_back((vert - center_0).norm());
		curve->static_d1.push_back((vert - center_1).norm());
	}

	// Case 3 (projections of center_1 onto active polygon edges) and Case 5
	// (clipped boundary lines for dynamic circle-line intersections).
	curve->line_d0_perp.reserve(static_cast<size_t>(num_hp));
	curve->line_t_min.reserve(static_cast<size_t>(num_hp));
	curve->line_t_max.reserve(static_cast<size_t>(num_hp));
	curve->line_t_c1.reserve(static_cast<size_t>(num_hp));
	curve->line_c1_perp.reserve(static_cast<size_t>(num_hp));

	for (Eigen::Index h = 0; h < num_hp; ++h) {
		const Eigen::Vector2d normal   = normals.row(h).transpose();
		const double          row_norm = normal.norm();
		if (row_norm <= DET_TOL) {
			continue;
		}
		const Eigen::Vector2d unit_normal  = normal / row_norm;
		const Eigen::Vector2d unit_tangent = chalc::geometry::perp_2d(unit_normal);
		const double          signed_c0    = unit_normal.dot(center_0) - rhs[h] / row_norm;
		const Eigen::Vector2d foot         = center_0 - signed_c0 * unit_normal;
		const auto [t_min, t_max]          = clip_line_2d(foot, unit_tangent, normals, rhs);
		if (t_min > t_max + lin_tol) {
			continue;
		}
		const double          d0_perp = std::abs(signed_c0);
		const Eigen::Vector2d c1_rel  = center_1 - foot;
		const double          t_c1    = c1_rel.dot(unit_tangent);
		const double          c1_perp = c1_rel.dot(unit_normal);
		if (t_c1 >= t_min - lin_tol && t_c1 <= t_max + lin_tol) {
			curve->static_d0.push_back(std::hypot(t_c1, d0_perp));
			curve->static_d1.push_back(std::abs(c1_perp));
		}
		curve->line_d0_perp.push_back(d0_perp);
		curve->line_t_min.push_back(t_min);
		curve->line_t_max.push_back(t_max);
		curve->line_t_c1.push_back(t_c1);
		curve->line_c1_perp.push_back(c1_perp);
	}
	return curve;
}

// Evaluate the exact 2D planar birth curve r_1^*(r_0) from a precomputed
// `AlphaEdgeCurve2D` at a single effective planar radius `r0`.
// When `allow_zero` is true (e.g. a 3D ball tangent to the 2D bisector plane
// produces effective planar radius 0), r0 == 0 is accepted as a valid point disk.
[[nodiscard]]
auto alpha_edge_dist_2d_scalar(
	const AlphaEdgeCurve2D& curve,
	const double            r0,
	const bool              allow_zero
) noexcept -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (allow_zero ? !(r0 >= 0.0) : !(r0 > 0.0)) {
		return inf;
	}
	const double lin_tol   = GEOM_TOL * curve.scale;
	double       best_dist = inf;

	// Cases 1-3: static feasible points inside P(sigma).
	const double r_thresh   = r0 * (1.0 + GEOM_TOL) + lin_tol;
	const size_t num_static = curve.static_d0.size();
	for (size_t i = 0; i < num_static; ++i) {
		if (curve.static_d0[i] <= r_thresh && curve.static_d1[i] < best_dist) {
			best_dist = curve.static_d1[i];
		}
	}

	// Case 4: radial segment/ray from center_0 toward center_1.
	if (curve.ray_lo <= curve.ray_hi + lin_tol && r0 >= curve.ray_lo - lin_tol &&
	    r0 <= curve.ray_hi + lin_tol) {
		best_dist = std::min(best_dist, std::abs(curve.dist_01 - r0));
	}

	// Case 5: intersections of S(center_0, r0) with each active boundary edge.
	const double r_sq      = r0 * r0;
	const size_t num_lines = curve.line_d0_perp.size();
	for (size_t i = 0; i < num_lines; ++i) {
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
			best_dist = std::min(best_dist, std::hypot(half_chord - t_c1, c1_perp));
		}
		if (-half_chord >= t_lo && -half_chord <= t_hi) {
			best_dist = std::min(best_dist, std::hypot(-half_chord - t_c1, c1_perp));
		}
	}
	return best_dist;
}

// Lift `alpha_edge_dist_2d_scalar` to ambient dimension d >= 2 when the two
// representative centers have squared orthogonal heights `d0_perp_sq` and
// `d1_perp_sq` above the 2D affine plane of P(sigma):
//     eff_r0 = sqrt(r0^2 - d0_perp_sq),
//     r1*(r0) = sqrt( dist_2d(eff_r0)^2 + d1_perp_sq ).
[[nodiscard]]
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
		alpha_edge_dist_2d_scalar(curve, std::sqrt(std::max(0.0, eff_r0_sq)), /*allow_zero=*/true);
	if (!std::isfinite(dist_2d)) {
		return inf;
	}
	return std::sqrt(dist_2d * dist_2d + d1_perp_sq);
}

// Vectorized wrapper evaluating `alpha_plane_curve_dist_nd_scalar` across an
// entire grid axis `r0_arr`.
[[nodiscard]]
auto alpha_plane_curve_dist_nd(
	const AlphaEdgeCurve2D&                  curve,
	const double                             d0_perp_sq,
	const double                             d1_perp_sq,
	const Eigen::Ref<const Eigen::VectorXd>& r0_arr
) -> Eigen::VectorXd {
	const Eigen::Index num_samples = r0_arr.size();
	Eigen::VectorXd    result(num_samples);
	for (Eigen::Index i = 0; i < num_samples; ++i) {
		result[i] = alpha_plane_curve_dist_nd_scalar(curve, d0_perp_sq, d1_perp_sq, r0_arr[i]);
	}
	return result;
}

// Compute the exact Euclidean distance from `target` in R^2 to the intersection
// of a 2D convex polygon P = {u : normals * u <= rhs} with multiple closed
// disks D(other_centers.col(k), other_radii[k]), or +inf if empty.
//
// Enumerates every KKT boundary candidate of P \cap \bigcap_k D_k:
//   0. `target` itself if already feasible -> 0.
//   1. Finite vertices of P.
//   2. Radial projections of `target` onto each circle S_i and pairwise
//      circle-circle intersections S_i \cap S_j.
//   3. Orthogonal projections of `target` onto each boundary line of P and all
//      line-circle intersections.
[[nodiscard]]
auto alpha_poly_multi_dist_2d(
	const Eigen::Vector2d&                    target,
	const Eigen::Ref<const Eigen::Matrix2Xd>& other_centers,
	const Eigen::Ref<const Eigen::VectorXd>&  other_radii,
	const MatrixX2RowMajor&                   normals,
	const Eigen::VectorXd&                    rhs,
	const MatrixX2RowMajor&                   vertices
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

	if (point_in_polygon_and_disks_2d(target, normals, rhs, lin_tol, other_centers, other_radii)) {
		return 0.0;
	}

	double best_dist = inf;
	auto   consider  = [&](const Eigen::Vector2d& point) noexcept -> bool {
		if (point_in_polygon_and_disks_2d(
				point,
				normals,
				rhs,
				lin_tol,
				other_centers,
				other_radii
			)) {
			const double dist = (point - target).norm();
			if (dist < best_dist) {
				best_dist = dist;
			}
		}
		return false;  // Visit every candidate to guarantee finding the global minimum.
	};

	// Candidate group 1: finite vertices of polygon P.
	for (Eigen::Index v = 0; v < vertices.rows(); ++v) {
		consider(vertices.row(v).transpose());
	}

	// Candidate group 2: radial projections onto S_i and circle-circle crossings.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		const Eigen::Vector2d center_i = other_centers.col(i);
		const double          radius_i = other_radii[i];
		const Eigen::Vector2d delta    = target - center_i;
		const double          dist     = delta.norm();
		if (dist > GEOM_TOL * std::max(radius_i, MIN_SCALE)) {
			consider(center_i + (radius_i / dist) * delta);
		}
		for (Eigen::Index j = i + 1; j < num_disks; ++j) {
			chalc::geometry::for_each_circle_intersection_2d(
				center_i,
				radius_i,
				other_centers.col(j),
				other_radii[j],
				GEOM_TOL,
				MIN_SCALE,
				consider
			);
		}
	}

	// Candidate group 3: orthogonal projections onto boundary lines and line-circle crossings.
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		const Eigen::Vector2d normal  = normals.row(h).transpose();
		const double          norm_sq = normal.squaredNorm();
		if (norm_sq <= DET_TOL * DET_TOL) {
			continue;
		}
		const double b   = rhs[h];
		const double off = (normal.dot(target) - b) / norm_sq;
		consider(target - off * normal);
		for (Eigen::Index k = 0; k < num_disks; ++k) {
			for_each_line_circle_intersection_2d(
				normal,
				b,
				other_centers.col(k),
				other_radii[k],
				consider
			);
		}
	}
	return best_dist;
}

// Test whether an aff_dim == 1 polyhedron (a clipped line segment/ray) has
// non-empty intersection with the closed Euclidean balls D(centers.col(k), rep_radii[k]).
[[nodiscard]]
auto line_intersects_disks_nd(
	const LinePolyData&                      line,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii
) -> bool {
	return clip_segment_to_balls_nd(
			   line.origin,
			   line.direction,
			   centers,
			   rep_radii,
			   line.s_min,
			   line.s_max
	)
	    .has_value();
}

// Test whether an aff_dim == 2 polyhedron P(sigma) intersects the closed balls
// D(rep_k, rep_radii[k]) in R^d.
//
// For 2-colour simplices, evaluates the precomputed `AlphaEdgeCurve2D` in O(H).
// For >= 3 colours, reduces each d-dimensional ball to its effective 2D disk in
// the plane of P(sigma) (effective radius sqrt(r_k^2 - perp_dist_sq[k])) and
// runs an exact finite 2D witness test over disk centers, circle-circle
// crossings, polygon vertices, radial projections between disk centers, line
// projections, and line-circle crossings.
[[nodiscard]]
auto is_born_plane_poly(
	const PlanePolyData&                     plane,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii
) -> bool {
	if (plane.perp_dist_sq.size() == 0 || plane.local_centers.cols() == 0) {
		return false;
	}
	if (plane.edge_curve != nullptr) {
		const double r1_threshold = alpha_plane_curve_dist_nd_scalar(
			*plane.edge_curve,
			plane.perp_dist_sq[0],
			plane.perp_dist_sq[1],
			rep_radii[0]
		);
		return rep_radii[1] * (1.0 + GEOM_TOL) >= r1_threshold;
	}

	const Eigen::Index num_disks = rep_radii.size();
	Eigen::VectorXd    eff_radii(num_disks);
	for (Eigen::Index k = 0; k < num_disks; ++k) {
		const double r_sq     = rep_radii[k] * rep_radii[k];
		const double perp_sq  = plane.perp_dist_sq[k];
		const double eff_r_sq = r_sq - perp_sq;
		if (eff_r_sq < -GEOM_TOL * std::max(r_sq, perp_sq)) {
			return false;
		}
		eff_radii[k] = std::sqrt(std::max(0.0, eff_r_sq));
	}

	if (!pairwise_disks_compatible(plane.local_centers, eff_radii)) {
		return false;
	}

	const LinearConstraints lin{.ineq_b = &plane.rhs};
	const double            scale   = problem_scale(plane.local_centers, eff_radii, lin);
	const double            lin_tol = GEOM_TOL * scale;
	const Eigen::Index      num_hp  = plane.normals.rows();

	auto is_witness = [&](const Eigen::Vector2d& point) noexcept -> bool {
		return point_in_polygon_and_disks_2d(
			point,
			plane.normals,
			plane.rhs,
			lin_tol,
			plane.local_centers,
			eff_radii
		);
	};

	// Witness group 1: effective disk centers.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		if (is_witness(plane.local_centers.col(i))) {
			return true;
		}
	}

	// Witness group 2: pairwise circle-circle intersections.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		const Eigen::Vector2d center_i = plane.local_centers.col(i);
		for (Eigen::Index j = i + 1; j < num_disks; ++j) {
			if (chalc::geometry::for_each_circle_intersection_2d(
					center_i,
					eff_radii[i],
					plane.local_centers.col(j),
					eff_radii[j],
					GEOM_TOL,
					MIN_SCALE,
					is_witness
				)) {
				return true;
			}
		}
	}

	// Witness group 3: finite vertices of polygon P.
	for (Eigen::Index v = 0; v < plane.vertices.rows(); ++v) {
		if (is_witness(plane.vertices.row(v).transpose())) {
			return true;
		}
	}

	// Witness group 4: radial projections of each disk center onto every other circle.
	for (Eigen::Index i = 0; i < num_disks; ++i) {
		const Eigen::Vector2d center_i = plane.local_centers.col(i);
		const double          radius_i = eff_radii[i];
		for (Eigen::Index j = 0; j < num_disks; ++j) {
			if (i == j) {
				continue;
			}
			const Eigen::Vector2d delta = plane.local_centers.col(j) - center_i;
			const double          dist  = delta.norm();
			if (dist > GEOM_TOL * std::max(radius_i, MIN_SCALE)) {
				if (is_witness(center_i + (radius_i / dist) * delta)) {
					return true;
				}
			}
		}
	}

	// Witness group 5: orthogonal projections onto boundary lines and line-circle crossings.
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		const Eigen::Vector2d normal  = plane.normals.row(h).transpose();
		const double          norm_sq = normal.squaredNorm();
		if (norm_sq <= DET_TOL * DET_TOL) {
			continue;
		}
		const double b = plane.rhs[h];
		for (Eigen::Index k = 0; k < num_disks; ++k) {
			const Eigen::Vector2d center_k = plane.local_centers.col(k);
			const double          off      = (normal.dot(center_k) - b) / norm_sq;
			if (is_witness(center_k - off * normal)) {
				return true;
			}
			if (for_each_line_circle_intersection_2d(
					normal,
					b,
					center_k,
					eff_radii[k],
					is_witness
				)) {
				return true;
			}
		}
	}
	return false;
}

// Compute the exact minimum birth radius for representative `target_pos` on an
// aff_dim == 2 polyhedron given strictly positive radii for `other_positions`.
[[nodiscard]]
auto min_radius_plane(
	const PlanePolyData&                     plane,
	const Eigen::Index                       target_pos,
	const std::span<const Eigen::Index>      other_positions,
	const Eigen::Ref<const Eigen::VectorXd>& other_radii
) -> double {
	constexpr double inf = std::numeric_limits<double>::infinity();
	if (plane.local_centers.cols() == 0 || plane.perp_dist_sq.size() == 0) {
		return inf;
	}
	const auto       num_other = static_cast<Eigen::Index>(other_positions.size());
	Eigen::Matrix2Xd other_local(2, num_other);
	Eigen::VectorXd  eff_radii(num_other);
	for (Eigen::Index k = 0; k < num_other; ++k) {
		const Eigen::Index pos      = other_positions[static_cast<size_t>(k)];
		const double       r_sq     = other_radii[k] * other_radii[k];
		const double       perp_sq  = plane.perp_dist_sq[pos];
		const double       eff_r_sq = r_sq - perp_sq;
		if (eff_r_sq < -GEOM_TOL * std::max(r_sq, perp_sq)) {
			return inf;
		}
		other_local.col(k) = plane.local_centers.col(pos);
		eff_radii[k]       = std::sqrt(std::max(0.0, eff_r_sq));
	}

	const Eigen::Vector2d target_2d = plane.local_centers.col(target_pos);
	const double          dist_2d   = alpha_poly_multi_dist_2d(
		target_2d,
		other_local,
		eff_radii,
		plane.normals,
		plane.rhs,
		plane.vertices
	);
	if (!std::isfinite(dist_2d)) {
		return inf;
	}
	return std::sqrt(dist_2d * dist_2d + plane.perp_dist_sq[target_pos]);
}

// Intersect a 1D system of unit-normal linear equalities `eq_a * y = eq_b` and
// linear inequalities `ineq_a * y <= ineq_b` into a closed interval [lo_x, hi_x]
// (possibly unbounded). Returns std::nullopt if the equalities are inconsistent
// within `lin_tol`. Shared by `is_born_1d` and `AlphaEngine::min_radius_1d`.
[[nodiscard]]
auto intersect_1d_linear_constraints(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const Eigen::Ref<const Eigen::MatrixXd>& ineq_a,
	const Eigen::Ref<const Eigen::VectorXd>& ineq_b,
	const double                             lin_tol
) noexcept -> std::optional<std::pair<double, double>> {
	constexpr double inf  = std::numeric_limits<double>::infinity();
	double           lo_x = -inf;
	double           hi_x = inf;
	if (eq_a.rows() > 0) {
		// In 1D, unit-normal rows satisfy eq_a(k, 0) in {-1, +1}, so y* = eq_b[0] * eq_a(0, 0).
		const double y_star = eq_b[0] * eq_a(0, 0);
		for (Eigen::Index k = 0; k < eq_a.rows(); ++k) {
			if (std::abs(eq_a(k, 0) * y_star - eq_b[k]) > lin_tol) {
				return std::nullopt;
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
	return std::make_pair(lo_x, hi_x);
}

// Exact 1D interior birth check intersecting the 1D Voronoi polyhedron with
// the closed 1D balls [centers(0, k) - rep_radii[k], centers(0, k) + rep_radii[k]].
[[nodiscard]]
auto is_born_1d(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& rep_radii,
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const Eigen::Ref<const Eigen::MatrixXd>& ineq_a,
	const Eigen::Ref<const Eigen::VectorXd>& ineq_b
) -> bool {
	const double scale = std::max(
		{(rep_radii.size() > 0) ? rep_radii.maxCoeff() : 0.0,
		 (eq_b.size() > 0) ? eq_b.cwiseAbs().maxCoeff() : 0.0,
		 (ineq_b.size() > 0) ? ineq_b.cwiseAbs().maxCoeff() : 0.0,
		 MIN_SCALE}
	);
	const double lin_tol = GEOM_TOL * scale;
	const auto   bounds  = intersect_1d_linear_constraints(eq_a, eq_b, ineq_a, ineq_b, lin_tol);
	if (!bounds.has_value()) {
		return false;
	}
	auto [lo_x, hi_x] = *bounds;
	for (Eigen::Index k = 0; k < centers.cols(); ++k) {
		lo_x = std::max(lo_x, centers(0, k) - rep_radii[k]);
		hi_x = std::min(hi_x, centers(0, k) + rep_radii[k]);
	}
	return lo_x <= hi_x + lin_tol;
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
	const auto closed =
		chalc::geometry::solve_affine_subspace_closed_form(eq_a, eq_b, ambient_dim, DET_TOL);
	if (closed.has_value()) {
		return closed;
	}

	// General / ill-conditioned fallback: single full JacobiSVD gives both the
	// minimum-norm least-squares point y0 and an orthonormal nullspace basis.
	const Eigen::JacobiSVD<Eigen::MatrixXd> svd(eq_a, Eigen::ComputeFullU | Eigen::ComputeFullV);
	const Eigen::VectorXd&                  singular_vals = svd.singularValues();
	if (singular_vals.size() == 0 || !(singular_vals[0] > 0.0)) {
		return std::nullopt;
	}
	const double rank_cutoff = RANK_TOL * singular_vals[0];
	int          rank        = 0;
	for (Eigen::Index k = 0; k < singular_vals.size(); ++k) {
		if (singular_vals[k] > rank_cutoff) {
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
		(u_mat.leftCols(rank).transpose() * eq_b).array() / singular_vals.head(rank).array();
	const Eigen::VectorXd y0 = v_mat.leftCols(rank) * coeffs;

	// For overdetermined systems (num_rows > rank), explicitly verify that y0
	// satisfies every equality row within HP_TOL.
	if (eq_a.rows() > rank) {
		const double res_scale =
			std::max({local_scale, y0.norm(), eq_b.cwiseAbs().maxCoeff(), MIN_SCALE});
		if ((eq_a * y0 - eq_b).cwiseAbs().maxCoeff() > HP_TOL * res_scale) {
			return std::nullopt;
		}
	}

	std::optional<Eigen::MatrixXd> nullspace_basis;
	if (rank < ambient_dim) {
		nullspace_basis = v_mat.rightCols(ambient_dim - rank);
	}
	return AffineSubspaceSolution{.rank = rank, .y0 = y0, .q_basis = std::move(nullspace_basis)};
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
			.normals  = MatrixX2RowMajor(0, 2),
			.rhs      = Eigen::VectorXd(0),
			.vertices = MatrixX2RowMajor(0, 2),
		};
	}

	const double scale   = std::max(rhs_in.cwiseAbs().maxCoeff(), MIN_SCALE);
	const auto   deduped = dedup_parallel_halfplanes_2d(normals_in, rhs_in, scale);
	if (!deduped.has_value()) {
		return std::nullopt;
	}
	const MatrixX2RowMajor& normals = deduped->first;
	const Eigen::VectorXd&  rhs     = deduped->second;
	const Eigen::Index      num_hp  = normals.rows();
	if (num_hp < 2) {
		return Halfplane2DResult{
			.normals  = normals,
			.rhs      = rhs,
			.vertices = MatrixX2RowMajor(0, 2),
		};
	}

	// Step 1: Enumerate all non-parallel pairwise line intersections via 2x2
	// Cramer's rule and retain deduplicated feasible vertices.
	std::vector<Eigen::Vector2d> unique_verts;
	for (Eigen::Index i = 0; i < num_hp; ++i) {
		const Eigen::Vector2d normal_i = normals.row(i).transpose();
		const double          bi       = rhs[i];
		for (Eigen::Index j = i + 1; j < num_hp; ++j) {
			const Eigen::Vector2d normal_j = normals.row(j).transpose();
			const double          det = normal_i.x() * normal_j.y() - normal_i.y() * normal_j.x();
			if (std::abs(det) <= DET_TOL) {
				continue;
			}
			const double          bj = rhs[j];
			const Eigen::Vector2d cand(
				(bi * normal_j.y() - normal_i.y() * bj) / det,
				(normal_i.x() * bj - bi * normal_j.x()) / det
			);
			const double cand_scale = std::max(cand.norm(), scale);
			const double feas_tol   = HP_TOL * cand_scale;

			bool feasible = true;
			for (Eigen::Index k = 0; k < num_hp; ++k) {
				if (normals.row(k).dot(cand) > rhs[k] + feas_tol) {
					feasible = false;
					break;
				}
			}
			if (!feasible) {
				continue;
			}

			bool is_duplicate = false;
			for (const Eigen::Vector2d& prev: unique_verts) {
				if ((cand - prev).norm() <= feas_tol) {
					is_duplicate = true;
					break;
				}
			}
			if (!is_duplicate) {
				unique_verts.push_back(cand);
			}
		}
	}

	if (unique_verts.empty()) {
		return Halfplane2DResult{
			.normals  = normals,
			.rhs      = rhs,
			.vertices = MatrixX2RowMajor(0, 2),
		};
	}

	const auto          num_verts = static_cast<Eigen::Index>(unique_verts.size());
	MatrixX2RowMajor    verts_mat(num_verts, 2);
	std::vector<double> vert_scales(unique_verts.size());
	for (size_t v = 0; v < unique_verts.size(); ++v) {
		verts_mat.row(static_cast<Eigen::Index>(v)) = unique_verts[v].transpose();
		vert_scales[v]                              = std::max(unique_verts[v].norm(), scale);
	}

	// Step 2: Count how many distinct finite vertices lie tight on each halfplane.
	std::vector<int> tight_counts(static_cast<size_t>(num_hp), 0);
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		int count = 0;
		for (size_t v = 0; v < unique_verts.size(); ++v) {
			const double residual = std::abs(normals.row(h).dot(unique_verts[v]) - rhs[h]);
			if (residual <= HP_TOL * vert_scales[v]) {
				++count;
			}
		}
		tight_counts[static_cast<size_t>(h)] = count;
	}

	// Step 3: Retain only active halfplanes:
	//   - In a degenerate 1D pinched strip (two antiparallel halfplanes meeting
	//     with zero width), retain every halfplane touching at least one vertex.
	//   - Otherwise, retain halfplanes touching >= 2 vertices (bounded edge) or
	//     touching 1 vertex with a feasible tangent recession ray (unbounded ray).
	std::vector<uint8_t> keep_mask(static_cast<size_t>(num_hp), 0);
	bool                 is_pinched_1d = false;
	if (num_verts == 2) {
		for (Eigen::Index i = 0; i < num_hp && !is_pinched_1d; ++i) {
			const Eigen::Vector2d normal_i = normals.row(i).transpose();
			for (Eigen::Index j = i + 1; j < num_hp; ++j) {
				const double dot_val = normal_i.dot(normals.row(j).transpose());
				if (dot_val < -1.0 + DET_TOL && rhs[i] + rhs[j] <= HP_TOL * scale) {
					is_pinched_1d = true;
					break;
				}
			}
		}
	}

	if (is_pinched_1d) {
		for (Eigen::Index h = 0; h < num_hp; ++h) {
			if (tight_counts[static_cast<size_t>(h)] >= 1) {
				keep_mask[static_cast<size_t>(h)] = 1;
			}
		}
	} else {
		bool any_kept = false;
		for (Eigen::Index h = 0; h < num_hp; ++h) {
			const int tight = tight_counts[static_cast<size_t>(h)];
			if (tight >= 2) {
				keep_mask[static_cast<size_t>(h)] = 1;
				any_kept                          = true;
			} else if (tight == 1) {
				// A halfplane touching only 1 finite vertex is active iff either
				// +tangent or -tangent is a valid recession direction of the polygon.
				const Eigen::Vector2d tangent =
					chalc::geometry::perp_2d(normals.row(h).transpose());
				bool pos_ray = true;
				bool neg_ray = true;
				for (Eigen::Index k = 0; k < num_hp; ++k) {
					const double proj = normals.row(k).dot(tangent);
					if (proj > HP_TOL) {
						pos_ray = false;
					}
					if (proj < -HP_TOL) {
						neg_ray = false;
					}
				}
				if (pos_ray || neg_ray) {
					keep_mask[static_cast<size_t>(h)] = 1;
					any_kept                          = true;
				}
			}
		}
		if (!any_kept) {
			// Single-point degenerate polygon: keep every halfplane through that vertex.
			for (Eigen::Index h = 0; h < num_hp; ++h) {
				if (tight_counts[static_cast<size_t>(h)] >= 1) {
					keep_mask[static_cast<size_t>(h)] = 1;
				}
			}
		}
	}

	Eigen::Index num_active = 0;
	for (const uint8_t flag: keep_mask) {
		if (flag != 0) {
			++num_active;
		}
	}
	MatrixX2RowMajor active_normals(num_active, 2);
	Eigen::VectorXd  active_rhs(num_active);
	Eigen::Index     out_row = 0;
	for (Eigen::Index h = 0; h < num_hp; ++h) {
		if (keep_mask[static_cast<size_t>(h)] != 0) {
			active_normals.row(out_row) = normals.row(h);
			active_rhs[out_row]         = rhs[h];
			++out_row;
		}
	}

	return Halfplane2DResult{
		.normals  = std::move(active_normals),
		.rhs      = std::move(active_rhs),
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
		const Index num_simplices = base_complex_.size_in_dimension(dim);
		mono_radius_by_dim_[dim].assign(num_simplices, nan_val);
		poly_ptrs_[dim] = std::make_unique<std::atomic<const AlphaPolyhedron*>[]>(num_simplices);
		for (Index id = 0; id < num_simplices; ++id) {
			poly_ptrs_[dim][id].store(nullptr, std::memory_order_relaxed);
			if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
				mono_radius_by_dim_[dim][id] = base_complex_.value_at(dim, id);
			}
		}
	}

	// Extract the same-colour Voronoi adjacency graph from the monochromatic
	// 1-simplices of Del(X, mu): two points of the same colour share a Voronoi
	// facet iff they form a monochromatic Delaunay edge.
	voronoi_neighbors_.resize(num_points);
	if (max_dim >= 1) {
		const Index num_edges = base_complex_.size_in_dimension(1);
		for (Index edge_id = 0; edge_id < num_edges; ++edge_id) {
			if (std::popcount(base_complex_.colours_at(1, edge_id)) == 1) {
				const auto  verts  = verts_of(1, edge_id);
				const Index vert_u = verts[0];
				const Index vert_v = verts[1];
				voronoi_neighbors_[vert_u].push_back(vert_v);
				voronoi_neighbors_[vert_v].push_back(vert_u);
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
	const double mono_radius = mono_radius_by_dim_[dim][id];
	if (std::isnan(mono_radius)) {
		return std::nullopt;
	}
	return mono_radius;
}

auto AlphaEngine::get_poly(
	const Index                  dim,
	const Index                  id,
	const std::span<const Index> verts
) const -> const AlphaPolyhedron& {
	const AlphaPolyhedron* cached = poly_ptrs_[dim][id].load(std::memory_order_acquire);
	if (cached != nullptr) {
		return *cached;
	}
	auto                        built = std::make_unique<AlphaPolyhedron>(build_polyhedron(verts));
	std::lock_guard<std::mutex> lock(poly_mutex_);
	cached = poly_ptrs_[dim][id].load(std::memory_order_relaxed);
	if (cached != nullptr) {
		return *cached;
	}
	const AlphaPolyhedron* published = built.get();
	poly_arena_.push_back(std::move(built));
	poly_ptrs_[dim][id].store(published, std::memory_order_release);
	return *published;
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
	return get_poly(dim, id, verts_of(dim, id)).aff_dim();
}

auto AlphaEngine::simplex_constraints(const std::span<const Index> verts) const
	-> SimplexConstraints {
	const Eigen::Index ambient_dim = points_.rows();

	// Group simplex vertices by canonical colour while preserving ascending order.
	std::array<std::vector<Index>, MAX_NUM_COLOURS> verts_by_colour;
	for (const Index vert: verts) {
		verts_by_colour[colours_[vert]].push_back(vert);
	}

	SimplexConstraints constraints;
	for (uint8_t col = 0; col < num_parameters_; ++col) {
		if (!verts_by_colour[col].empty()) {
			constraints.colour_reps.emplace_back(static_cast<Colour>(col), verts_by_colour[col][0]);
		}
	}
	constraints.anchor = points_.col(static_cast<Eigen::Index>(constraints.colour_reps[0].second));

	std::vector<Eigen::VectorXd> eq_rows;
	std::vector<double>          eq_rhs;
	std::vector<Eigen::VectorXd> ineq_rows;
	std::vector<double>          ineq_rhs;
	std::vector<Index>           seen_neighbours;

	for (uint8_t col = 0; col < num_parameters_; ++col) {
		const auto& same_col_verts = verts_by_colour[col];
		if (same_col_verts.empty()) {
			continue;
		}
		const Index           rep_vert = same_col_verts[0];
		const Eigen::VectorXd rep_shifted =
			points_.col(static_cast<Eigen::Index>(rep_vert)) - constraints.anchor;

		// Same-colour equidistance equalities: every vertex of colour `col` in
		// the simplex must lie at equal distance from any point y in P(sigma).
		for (size_t i = 1; i < same_col_verts.size(); ++i) {
			const Eigen::VectorXd other_shifted =
				points_.col(static_cast<Eigen::Index>(same_col_verts[i])) - constraints.anchor;
			if (const auto bisector = chalc::geometry::unit_bisector_hyperplane<Eigen::Dynamic>(
					rep_shifted,
					other_shifted
				);
			    bisector.has_value()) {
				eq_rows.push_back(bisector->first);
				eq_rhs.push_back(bisector->second);
			}
		}

		// Same-colour Voronoi-cell inequalities against external same-colour
		// Delaunay neighbours: y must be at least as close to each vertex in
		// `same_col_verts` as to any external same-colour point.
		seen_neighbours.assign(same_col_verts.begin(), same_col_verts.end());
		for (const Index vert: same_col_verts) {
			const Eigen::VectorXd vert_shifted =
				points_.col(static_cast<Eigen::Index>(vert)) - constraints.anchor;
			for (const Index neighbour: voronoi_neighbors_[vert]) {
				if (std::find(seen_neighbours.begin(), seen_neighbours.end(), neighbour) !=
				    seen_neighbours.end()) {
					continue;
				}
				seen_neighbours.push_back(neighbour);
				const Eigen::VectorXd neighbour_shifted =
					points_.col(static_cast<Eigen::Index>(neighbour)) - constraints.anchor;
				if (const auto bisector = chalc::geometry::unit_bisector_hyperplane<Eigen::Dynamic>(
						vert_shifted,
						neighbour_shifted
					);
				    bisector.has_value()) {
					ineq_rows.push_back(bisector->first);
					ineq_rhs.push_back(bisector->second);
				}
			}
		}
	}

	constraints.eq_a.resize(static_cast<Eigen::Index>(eq_rows.size()), ambient_dim);
	constraints.eq_b.resize(static_cast<Eigen::Index>(eq_rhs.size()));
	for (size_t i = 0; i < eq_rows.size(); ++i) {
		constraints.eq_a.row(static_cast<Eigen::Index>(i)) = eq_rows[i].transpose();
		constraints.eq_b[static_cast<Eigen::Index>(i)]     = eq_rhs[i];
	}

	constraints.ineq_a.resize(static_cast<Eigen::Index>(ineq_rows.size()), ambient_dim);
	constraints.ineq_b.resize(static_cast<Eigen::Index>(ineq_rhs.size()));
	for (size_t i = 0; i < ineq_rows.size(); ++i) {
		constraints.ineq_a.row(static_cast<Eigen::Index>(i)) = ineq_rows[i].transpose();
		constraints.ineq_b[static_cast<Eigen::Index>(i)]     = ineq_rhs[i];
	}
	return constraints;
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
	const auto         num_reps    = static_cast<Eigen::Index>(colour_reps.size());
	Eigen::MatrixXd    shifted_reps(ambient_dim, num_reps);
	double             local_scale = MIN_SCALE;
	for (Eigen::Index k = 0; k < num_reps; ++k) {
		shifted_reps.col(k) =
			points_.col(static_cast<Eigen::Index>(colour_reps[static_cast<size_t>(k)].second)) -
			anchor;
		local_scale = std::max(local_scale, shifted_reps.col(k).norm());
	}

	Eigen::Matrix2Xd local_centers(2, num_reps);
	Eigen::VectorXd  perp_dist_sq = Eigen::VectorXd::Zero(num_reps);
	Eigen::MatrixXd  normals_2d;
	Eigen::VectorXd  rhs_2d;

	if (y0 == nullptr || q_basis == nullptr) {
		// Ambient space is already R^2 with no equality constraints.
		local_centers = shifted_reps;
		normals_2d    = ineq_a;
		rhs_2d        = ineq_b;
	} else {
		// Project inequalities and representative points onto the 2D affine
		// plane y(u) = y0 + q_basis * u.
		Eigen::MatrixXd raw_normals(ineq_a.rows(), 2);
		Eigen::VectorXd raw_rhs(ineq_a.rows());
		if (ineq_a.rows() > 0) {
			raw_normals = ineq_a * (*q_basis);
			raw_rhs     = ineq_b - ineq_a * (*y0);
		}
		const auto normalized = normalize_2d_halfplanes(raw_normals, raw_rhs, local_scale);
		if (!normalized.has_value()) {
			return AlphaPolyhedron{
				.colour_reps = colour_reps,
				.anchor      = anchor,
				.data        = PointPolyData{.point = std::nullopt},
			};
		}
		normals_2d = normalized->first;
		rhs_2d     = normalized->second;

		for (Eigen::Index k = 0; k < num_reps; ++k) {
			const Eigen::VectorXd delta   = shifted_reps.col(k) - (*y0);
			const Eigen::Vector2d proj_2d = q_basis->transpose() * delta;
			local_centers.col(k)          = proj_2d;
			perp_dist_sq[k] = std::max(0.0, delta.squaredNorm() - proj_2d.squaredNorm());
		}
	}

	auto polygon = intersect_halfplanes_2d(normals_2d, rhs_2d);
	if (!polygon.has_value()) {
		return AlphaPolyhedron{
			.colour_reps = colour_reps,
			.anchor      = anchor,
			.data        = PointPolyData{.point = std::nullopt},
		};
	}

	PlanePolyData plane;
	plane.local_centers = std::move(local_centers);
	plane.perp_dist_sq  = std::move(perp_dist_sq);
	plane.normals       = std::move(polygon->normals);
	plane.rhs           = std::move(polygon->rhs);
	plane.vertices      = std::move(polygon->vertices);
	if (num_reps == 2) {
		plane.edge_curve = build_alpha_edge_curve_2d(
			plane.local_centers.col(0),
			plane.local_centers.col(1),
			plane.normals,
			plane.rhs,
			plane.vertices
		);
	}
	return AlphaPolyhedron{
		.colour_reps = colour_reps,
		.anchor      = anchor,
		.data        = std::move(plane),
	};
}

auto AlphaEngine::build_polyhedron(const std::span<const Index> verts) const -> AlphaPolyhedron {
	const int          ambient_dim = static_cast<int>(points_.rows());
	SimplexConstraints constraints = simplex_constraints(verts);

	double local_scale = MIN_SCALE;
	for (const auto& [col, rep_vert]: constraints.colour_reps) {
		(void)col;
		local_scale = std::max(
			local_scale,
			(points_.col(static_cast<Eigen::Index>(rep_vert)) - constraints.anchor).norm()
		);
	}

	const auto solved =
		solve_affine_subspace(constraints.eq_a, constraints.eq_b, ambient_dim, local_scale);
	if (!solved.has_value()) {
		return AlphaPolyhedron{
			.colour_reps = std::move(constraints.colour_reps),
			.anchor      = std::move(constraints.anchor),
			.data        = PointPolyData{.point = std::nullopt},
		};
	}

	const int aff_dim = std::max(0, ambient_dim - solved->rank);

	// Case 0: Zero-dimensional affine subspace (single candidate point y0).
	if (aff_dim == 0) {
		const double max_ineq_b =
			(constraints.ineq_b.size() > 0) ? constraints.ineq_b.cwiseAbs().maxCoeff() : 0.0;
		const double ineq_scale = std::max({local_scale, solved->y0.norm(), max_ineq_b});
		const bool   feasible   = constraints.ineq_a.rows() == 0 ||
		                          ((constraints.ineq_a * solved->y0 - constraints.ineq_b).array() <=
		                           GEOM_TOL * ineq_scale)
		                              .all();
		return AlphaPolyhedron{
			.colour_reps = std::move(constraints.colour_reps),
			.anchor      = std::move(constraints.anchor),
			.data        = PointPolyData{
										 .point = feasible ? std::optional<Eigen::VectorXd>(solved->y0) : std::nullopt,
										 },
		};
	}

	// Case 1: 1D affine line clipped to a segment or ray [s_min, s_max].
	if (aff_dim == 1 && solved->q_basis.has_value()) {
		const Eigen::VectorXd line_dir = solved->q_basis->col(0);
		const auto [s_min, s_max] =
			clip_line_nd(solved->y0, line_dir, constraints.ineq_a, constraints.ineq_b);
		return AlphaPolyhedron{
			.colour_reps = std::move(constraints.colour_reps),
			.anchor      = std::move(constraints.anchor),
			.data        = LinePolyData{
										.origin    = solved->y0,
										.direction = line_dir,
										.s_min     = s_min,
										.s_max     = s_max,
										},
		};
	}

	// Case 2: 2D convex polygon (either ambient R^2 or an embedded 2D plane).
	if (aff_dim == 2) {
		if (solved->rank == 0) {
			return build_plane_polyhedron(
				constraints.anchor,
				constraints.colour_reps,
				nullptr,
				nullptr,
				constraints.ineq_a,
				constraints.ineq_b
			);
		}
		if (solved->q_basis.has_value()) {
			return build_plane_polyhedron(
				constraints.anchor,
				constraints.colour_reps,
				&solved->y0,
				&(*solved->q_basis),
				constraints.ineq_a,
				constraints.ineq_b
			);
		}
	}

	// Case 3+: aff_dim >= 3 -> store raw shifted linear constraints for SLSQP.
	return AlphaPolyhedron{
		.colour_reps = std::move(constraints.colour_reps),
		.anchor      = std::move(constraints.anchor),
		.data        = GeneralPolyData{
									   .aff_dim = aff_dim,
									   .eq_a    = std::move(constraints.eq_a),
									   .eq_b    = std::move(constraints.eq_b),
									   .ineq_a  = std::move(constraints.ineq_a),
									   .ineq_b  = std::move(constraints.ineq_b),
									   },
	};
}

auto AlphaEngine::is_born_poly(
	const AlphaPolyhedron&                   poly,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	const auto      num_reps = static_cast<Eigen::Index>(poly.colour_reps.size());
	Eigen::VectorXd rep_radii(num_reps);
	for (Eigen::Index k = 0; k < num_reps; ++k) {
		rep_radii[k] = radii[poly.colour_reps[static_cast<size_t>(k)].first];
	}

	auto build_shifted_centers = [&]() -> Eigen::MatrixXd {
		Eigen::MatrixXd centers(points_.rows(), num_reps);
		for (Eigen::Index k = 0; k < num_reps; ++k) {
			const Index rep_vert = poly.colour_reps[static_cast<size_t>(k)].second;
			centers.col(k)       = points_.col(static_cast<Eigen::Index>(rep_vert)) - poly.anchor;
		}
		return centers;
	};

	return std::visit(
		Overloaded{
			[&](const PointPolyData& point_data) -> bool {
				if (!point_data.point.has_value()) {
					return false;
				}
				for (Eigen::Index k = 0; k < num_reps; ++k) {
					const Index  rep_vert = poly.colour_reps[static_cast<size_t>(k)].second;
					const double dist =
						((points_.col(static_cast<Eigen::Index>(rep_vert)) - poly.anchor) -
						 (*point_data.point))
							.norm();
					if (dist > rep_radii[k] * (1.0 + GEOM_TOL)) {
						return false;
					}
				}
				return true;
			},
			[&](const LinePolyData& line_data) -> bool {
				return line_intersects_disks_nd(line_data, build_shifted_centers(), rep_radii);
			},
			[&](const PlanePolyData& plane_data) -> bool {
				return is_born_plane_poly(plane_data, rep_radii);
			},
			[&](const GeneralPolyData& general_data) -> bool {
				return solve_ball_feasibility_nd(
					build_shifted_centers(),
					rep_radii,
					general_data.linear_constraints_view()
				);
			},
		},
		poly.data
	);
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
	// When P(sigma) collapses to a unique point y* (aff_dim == 0), the exact
	// ray birth time is max_c ||x_c - y*|| / ray_dir[c] (or +inf if P is empty).
	if (points_.rows() >= 2) {
		const auto& poly = get_poly(dim, id, verts);
		if (const auto* point_data = std::get_if<PointPolyData>(&poly.data)) {
			if (!point_data->point.has_value()) {
				return std::numeric_limits<double>::infinity();
			}
			double birth_time = 0.0;
			for (const auto& [col, rep_vert]: poly.colour_reps) {
				const double dist =
					((points_.col(static_cast<Eigen::Index>(rep_vert)) - poly.anchor) -
					 (*point_data->point))
						.norm();
				birth_time = std::max(birth_time, dist / ray_dir[col]);
			}
			return birth_time;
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
	// Because every vertex of colour c in sigma is equidistant from every point
	// in P(sigma), ANY present colour can be eliminated via Euclidean projection
	// from its single representative vertex; dropping the longest grid axis
	// gives the largest grid-size reduction.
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
	constexpr double   inf         = std::numeric_limits<double>::infinity();
	SimplexConstraints constraints = simplex_constraints(verts);

	double max_other_r = 0.0;
	for (const auto& [col, rep_vert]: constraints.colour_reps) {
		(void)rep_vert;
		if (col != target_col) {
			max_other_r = std::max(max_other_r, other_radii[col]);
		}
	}
	const double scale = std::max(
		{max_other_r,
		 (constraints.eq_b.size() > 0) ? constraints.eq_b.cwiseAbs().maxCoeff() : 0.0,
		 (constraints.ineq_b.size() > 0) ? constraints.ineq_b.cwiseAbs().maxCoeff() : 0.0,
		 MIN_SCALE}
	);
	const double lin_tol = GEOM_TOL * scale;
	const auto   bounds  = intersect_1d_linear_constraints(
		constraints.eq_a,
		constraints.eq_b,
		constraints.ineq_a,
		constraints.ineq_b,
		lin_tol
	);
	if (!bounds.has_value()) {
		return inf;
	}
	auto [lo_x, hi_x] = *bounds;

	double target_x = 0.0;
	for (const auto& [col, rep_vert]: constraints.colour_reps) {
		const double rep_x =
			points_(0, static_cast<Eigen::Index>(rep_vert)) - constraints.anchor[0];
		if (col == target_col) {
			target_x = rep_x;
		} else {
			const double radius = other_radii[col];
			lo_x                = std::max(lo_x, rep_x - radius);
			hi_x                = std::min(hi_x, rep_x + radius);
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
	size_t                                    num_other = 0;
	for (size_t pos = 0; pos < poly.colour_reps.size(); ++pos) {
		if (poly.colour_reps[pos].first == target_col) {
			target_pos = static_cast<Eigen::Index>(pos);
		} else {
			other_pos_buf[num_other++] = static_cast<Eigen::Index>(pos);
		}
	}
	const std::span<const Eigen::Index> other_positions(other_pos_buf.data(), num_other);
	Eigen::VectorXd                     other_r(static_cast<Eigen::Index>(num_other));
	for (size_t k = 0; k < num_other; ++k) {
		other_r[static_cast<Eigen::Index>(k)] =
			other_radii[poly.colour_reps[static_cast<size_t>(other_positions[k])].first];
	}

	auto build_other_and_target = [&]() -> std::pair<Eigen::MatrixXd, Eigen::VectorXd> {
		const Eigen::Index ambient_dim = points_.rows();
		Eigen::MatrixXd    other_pts(ambient_dim, static_cast<Eigen::Index>(num_other));
		for (size_t k = 0; k < num_other; ++k) {
			const Index rep_vert = poly.colour_reps[static_cast<size_t>(other_positions[k])].second;
			other_pts.col(static_cast<Eigen::Index>(k)) =
				points_.col(static_cast<Eigen::Index>(rep_vert)) - poly.anchor;
		}
		const Index target_vert = poly.colour_reps[static_cast<size_t>(target_pos)].second;
		const Eigen::VectorXd target_pt =
			points_.col(static_cast<Eigen::Index>(target_vert)) - poly.anchor;
		return {std::move(other_pts), std::move(target_pt)};
	};

	return std::visit(
		Overloaded{
			[&](const PointPolyData& point_data) -> double {
				if (!point_data.point.has_value()) {
					return inf;
				}
				for (size_t k = 0; k < num_other; ++k) {
					const Index rep_vert =
						poly.colour_reps[static_cast<size_t>(other_positions[k])].second;
					const double dist =
						((points_.col(static_cast<Eigen::Index>(rep_vert)) - poly.anchor) -
						 (*point_data.point))
							.norm();
					if (dist > other_r[static_cast<Eigen::Index>(k)] * (1.0 + GEOM_TOL)) {
						return inf;
					}
				}
				const Index target_vert = poly.colour_reps[static_cast<size_t>(target_pos)].second;
				return ((points_.col(static_cast<Eigen::Index>(target_vert)) - poly.anchor) -
				        (*point_data.point))
				    .norm();
			},
			[&](const LinePolyData& line_data) -> double {
				const auto [other_pts, target_pt] = build_other_and_target();
				return alpha_segment_dist_multi_nd(
					line_data.origin,
					line_data.direction,
					other_pts,
					other_r,
					target_pt,
					line_data.s_min,
					line_data.s_max
				);
			},
			[&](const PlanePolyData& plane_data) -> double {
				return min_radius_plane(plane_data, target_pos, other_positions, other_r);
			},
			[&](const GeneralPolyData& general_data) -> double {
				const auto [other_pts, target_pt] = build_other_and_target();
				return project_onto_ball_poly_nd(
					target_pt,
					other_pts,
					other_r,
					general_data.linear_constraints_view()
				);
			},
		},
		poly.data
	);
}

auto AlphaEngine::grid_corners_alpha_edge_3d(
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const AlphaPolyhedron&                   poly,
	const GeneralPolyData&                   general,
	const double                             diagonal_birth
) const -> std::vector<GridTuple> {
	constexpr double inf    = std::numeric_limits<double>::infinity();
	const Index      vert_0 = poly.colour_reps[0].second;
	const Index      vert_1 = poly.colour_reps[1].second;
	// Sweep along the shorter axis to minimize the number of projection steps.
	const bool   swapped  = axis_1.size() < axis_0.size();
	const auto&  axis_src = swapped ? axis_1 : axis_0;
	const auto&  axis_dst = swapped ? axis_0 : axis_1;
	const Index  vert_src = swapped ? vert_1 : vert_0;
	const Index  vert_dst = swapped ? vert_0 : vert_1;
	const Colour col_src  = swapped ? col_1 : col_0;
	const Colour col_dst  = swapped ? col_0 : col_1;

	const double max_dst = axis_dst[axis_dst.size() - 1];
	if (std::max(axis_src[axis_src.size() - 1], max_dst) * (1.0 + DIAG_PRUNE_TOL) <
	    diagonal_birth) {
		return {};
	}

	const Eigen::VectorXd center_src =
		points_.col(static_cast<Eigen::Index>(vert_src)) - poly.anchor;
	const Eigen::VectorXd center_dst =
		points_.col(static_cast<Eigen::Index>(vert_dst)) - poly.anchor;
	const Eigen::VectorXd diff_01     = center_dst - center_src;
	const double          dist_01     = diff_01.norm();
	const Eigen::Index    ambient_dim = points_.rows();

	const Eigen::MatrixXd   empty_centers(ambient_dim, 0);
	const Eigen::VectorXd   empty_radii(0);
	const LinearConstraints linear = general.linear_constraints_view();

	// Step 1: Precompute empty-range cutoff `r_min = dist(center_src, P)` and
	// saturation cutoff `(y_dst_star, d_dst, r_sat)` where `y_dst_star` is the
	// closest point in P to `center_dst`. For all r_src >= r_sat, y_dst_star
	// lies inside D(center_src, r_src) so r_dst*(r_src) saturates at d_dst.
	const auto [r_min, _y_src] =
		project_onto_ball_poly_nd_with_point(center_src, empty_centers, empty_radii, linear);
	if (!std::isfinite(r_min)) {
		return {};
	}
	const auto [d_dst, y_dst_star] =
		project_onto_ball_poly_nd_with_point(center_dst, empty_centers, empty_radii, linear);
	const double r_sat = y_dst_star.has_value() ? (*y_dst_star - center_src).norm() : inf;

	// Step 2: Clip the straight segment [center_src, center_dst] against P so
	// any radius hitting inside [seg_lo, seg_hi] resolves in O(1) without SLSQP.
	Eigen::VectorXd unit_01 = Eigen::VectorXd::Zero(ambient_dim);
	double          seg_lo  = 1.0;
	double          seg_hi  = -1.0;
	if (dist_01 > 0.0) {
		unit_01 = diff_01 / dist_01;
		std::tie(seg_lo, seg_hi) =
			clip_line_nd(center_src, unit_01, general.ineq_a, general.ineq_b);
	}

	// Step 3: Sweep `axis_src`, skipping provably empty / below-diagonal samples
	// and warm-starting SLSQP from the previous optimal witness `prev_witness`.
	Eigen::VectorXd r_dst_curve = Eigen::VectorXd::Constant(axis_src.size(), inf);
	Eigen::MatrixXd src_center_mat(ambient_dim, 1);
	src_center_mat.col(0) = center_src;
	Eigen::VectorXd                src_radius_vec(1);
	std::optional<Eigen::VectorXd> prev_witness;

	for (Eigen::Index idx = 0; idx < axis_src.size(); ++idx) {
		const double r_src = axis_src[idx];
		if (!(r_src > 0.0) || r_src * (1.0 + GEOM_TOL) < r_min) {
			continue;
		}
		if (std::max(r_src, max_dst) * (1.0 + DIAG_PRUNE_TOL) < diagonal_birth) {
			continue;
		}
		if ((r_src + max_dst) * (1.0 + GEOM_TOL) < dist_01) {
			continue;
		}
		if (r_src * (1.0 + GEOM_TOL) >= r_sat) {
			r_dst_curve.tail(axis_src.size() - idx).setConstant(d_dst);
			break;
		}
		const double seg_t = std::min(r_src, dist_01);
		if (seg_t >= seg_lo - GEOM_TOL * dist_01 && seg_t <= seg_hi + GEOM_TOL * dist_01) {
			r_dst_curve[idx] = std::max(0.0, dist_01 - r_src);
			prev_witness     = center_src + seg_t * unit_01;
			continue;
		}
		src_radius_vec[0]          = r_src;
		const auto [r_proj, y_opt] = project_onto_ball_poly_nd_with_point(
			center_dst,
			src_center_mat,
			src_radius_vec,
			linear,
			prev_witness.has_value() ? &(*prev_witness) : nullptr
		);
		r_dst_curve[idx] = r_proj;
		if (y_opt.has_value()) {
			prev_witness = y_opt;
		}
	}

	return snap_pair_curve_to_grid(
		verts,
		col_src,
		col_dst,
		axis_src,
		axis_dst,
		r_dst_curve,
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

	return std::visit(
		Overloaded{
			[&](const PointPolyData& point_data) -> std::vector<GridTuple> {
				if (!point_data.point.has_value()) {
					return {};
				}
				const double dist_0 =
					((points_.col(static_cast<Eigen::Index>(vert_0)) - poly.anchor) -
					 (*point_data.point))
						.norm();
				const double dist_1 =
					((points_.col(static_cast<Eigen::Index>(vert_1)) - poly.anchor) -
					 (*point_data.point))
						.norm();
				Eigen::VectorXd r1_curve(axis_0.size());
				for (Eigen::Index i = 0; i < axis_0.size(); ++i) {
					r1_curve[i] =
						(axis_0[i] > 0.0 && axis_0[i] * (1.0 + GEOM_TOL) >= dist_0) ? dist_1 : inf;
				}
				return snap_pair_curve_to_grid(verts, col_0, col_1, axis_0, axis_1, r1_curve);
			},
			[&](const LinePolyData& line_data) -> std::vector<GridTuple> {
				const Eigen::VectorXd r1_curve = alpha_segment_dist_nd(
					line_data.origin,
					line_data.direction,
					points_.col(static_cast<Eigen::Index>(vert_0)) - poly.anchor,
					points_.col(static_cast<Eigen::Index>(vert_1)) - poly.anchor,
					axis_0,
					line_data.s_min,
					line_data.s_max
				);
				return snap_pair_curve_to_grid(verts, col_0, col_1, axis_0, axis_1, r1_curve);
			},
			[&](const PlanePolyData& plane_data) -> std::vector<GridTuple> {
				if (plane_data.edge_curve == nullptr || plane_data.perp_dist_sq.size() < 2) {
					return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
				}
				const Eigen::VectorXd r1_curve = alpha_plane_curve_dist_nd(
					*plane_data.edge_curve,
					plane_data.perp_dist_sq[0],
					plane_data.perp_dist_sq[1],
					axis_0
				);
				return snap_pair_curve_to_grid(verts, col_0, col_1, axis_0, axis_1, r1_curve);
			},
			[&](const GeneralPolyData& general_data) -> std::vector<GridTuple> {
				return grid_corners_alpha_edge_3d(
					verts,
					col_0,
					col_1,
					axis_0,
					axis_1,
					poly,
					general_data,
					base_complex_.value_at(dim, id)
				);
			},
		},
		poly.data
	);
}

auto AlphaEngine::is_born_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	if (dim < mono_radius_by_dim_.size()) {
		const double mono_radius = mono_radius_by_dim_[dim][id];
		if (!std::isnan(mono_radius)) {
			return radii[colours_[verts[0]]] * (1.0 + GEOM_TOL) >= mono_radius;
		}
	}

	if (points_.rows() == 1) {
		const SimplexConstraints constraints = simplex_constraints(verts);
		const auto      num_reps = static_cast<Eigen::Index>(constraints.colour_reps.size());
		Eigen::MatrixXd centers(1, num_reps);
		Eigen::VectorXd rep_radii(num_reps);
		for (Eigen::Index k = 0; k < num_reps; ++k) {
			const auto [col, rep_vert] = constraints.colour_reps[static_cast<size_t>(k)];
			centers(0, k) = points_(0, static_cast<Eigen::Index>(rep_vert)) - constraints.anchor[0];
			rep_radii[k]  = radii[col];
		}
		return is_born_1d(
			centers,
			rep_radii,
			constraints.eq_a,
			constraints.eq_b,
			constraints.ineq_a,
			constraints.ineq_b
		);
	}

	return is_born_poly(get_poly(dim, id, verts), radii);
}

}  // namespace chalc::multifiltration
