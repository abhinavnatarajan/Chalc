/*
 * Closed-form solutions for 1-parameter and multiparameter
 * chromatic alpha filtration values.
 */
#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <bit>
#include <chalc/geometry/cech_geometry.h>
#include <chalc/geometry/linear_algebra.h>
#include <cmath>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace chalc::geometry {

// Representation of the affine solution subspace {y in R^d : eq_a * y = eq_b}.
// Every point in the subspace has the form y = origin + nullspace_basis * u
// for u in R^(d - rank). When rank == d (a single point), `nullspace_basis` is
// std::nullopt.
struct AffineSubspaceSolution {
	int                            rank{0};
	Eigen::VectorXd                y0;
	std::optional<Eigen::MatrixXd> q_basis;  // shape (d, d - rank), nullopt when rank == d
};

// Solve the affine equality subspace {y in R^d : eq_a * y = eq_b} in closed
// form for low ambient dimensions when every row of `eq_a` has unit Euclidean
// norm, avoiding Eigen::JacobiSVD (which lacks small-matrix specializations).
//
// Covered configurations:
//   - 0 rows in any ambient dimension d (returns the entire space R^d).
//   - 1 unit-normal row in R^2 (bisector line) or R^3 (bisector plane, with an
//     orthonormal tangent basis built via cross product against the coordinate
//     axis most orthogonal to the normal).
//   - 2 unit-normal rows in R^2 (unique intersection point via 2x2 Cramer solve)
//     or R^3 (line of intersection of two planes, parameterized by the unit
//     cross product direction).
//   - 3 unit-normal rows in R^3 (unique intersection point via 3x3 cross-
//     product cofactor solve).
//
// Parameters:
//   eq_a:         equality matrix whose rows have unit Euclidean norm.
//   eq_b:         equality right-hand side vector.
//   ambient_dim:  ambient Euclidean dimension d.
//   gram_det_tol: squared-determinant conditioning threshold (default 1e-12);
//                 linear 2x2 and 3x3 determinant gates use sqrt(gram_det_tol).
//
// Returns the affine subspace parameterization if the shape is covered and
// well-conditioned, or std::nullopt so the caller falls back to full SVD.
[[nodiscard]]
inline auto solve_affine_subspace_closed_form(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const int                                ambient_dim,
	const double                             gram_det_tol = GRAM_DET_TOL
) -> std::optional<AffineSubspaceSolution> {
	const Eigen::Index num_rows = eq_a.rows();
	if (num_rows == 0) {
		return AffineSubspaceSolution{
			.rank    = 0,
			.y0      = Eigen::VectorXd::Zero(ambient_dim),
			.q_basis = Eigen::MatrixXd::Identity(ambient_dim, ambient_dim),
		};
	}

	const double linear_det_tol = std::sqrt(gram_det_tol);

	// 1 equality constraint in 2D (a line) or 3D (a plane).
	if (num_rows == 1 && (ambient_dim == 2 || ambient_dim == 3)) {
		const Eigen::VectorXd unit_normal = eq_a.row(0).transpose();
		Eigen::VectorXd       foot_point  = eq_b[0] * unit_normal;
		Eigen::MatrixXd       nullspace_basis;
		if (ambient_dim == 2) {
			nullspace_basis.resize(2, 1);
			nullspace_basis.col(0) = perp_2d(Eigen::Vector2d(unit_normal));
		} else {
			// Pick the standard basis vector least aligned with `unit_normal`
			// so the cross product has norm >= sqrt(2/3) and never degenerates.
			Eigen::Index min_coord_idx = 0;
			unit_normal.cwiseAbs().minCoeff(&min_coord_idx);
			Eigen::Vector3d basis_axis      = Eigen::Vector3d::Zero();
			basis_axis[min_coord_idx]       = 1.0;
			const Eigen::Vector3d normal_3d = unit_normal;
			Eigen::Vector3d       tangent_1 = basis_axis.cross(normal_3d);
			tangent_1.normalize();
			const Eigen::Vector3d tangent_2 = normal_3d.cross(tangent_1);
			nullspace_basis.resize(3, 2);
			nullspace_basis.col(0) = tangent_1;
			nullspace_basis.col(1) = tangent_2;
		}
		return AffineSubspaceSolution{
			.rank    = 1,
			.y0      = std::move(foot_point),
			.q_basis = std::move(nullspace_basis),
		};
	}

	// 2 equality constraints in 2D -> unique point when non-parallel.
	if (num_rows == 2 && ambient_dim == 2) {
		const Eigen::Matrix2d unit_rows = eq_a;
		const Eigen::Vector2d rhs       = eq_b;
		const auto            solved    = solve_2x2_unit_rows(unit_rows, rhs, linear_det_tol);
		if (solved.has_value()) {
			return AffineSubspaceSolution{.rank = 2, .y0 = *solved, .q_basis = std::nullopt};
		}
		return std::nullopt;
	}

	// 2 equality constraints in 3D -> line of intersection of two planes.
	if (num_rows == 2 && ambient_dim == 3) {
		const Eigen::Vector3d normal_0   = eq_a.row(0).transpose();
		const Eigen::Vector3d normal_1   = eq_a.row(1).transpose();
		const double          normal_dot = normal_0.dot(normal_1);
		const double          gram_det   = (1.0 - normal_dot) * (1.0 + normal_dot);
		if (gram_det > gram_det_tol) {
			const double          rhs_0 = eq_b[0];
			const double          rhs_1 = eq_b[1];
			const Eigen::Vector3d foot_point =
				((rhs_0 - (normal_dot * rhs_1)) / gram_det) * normal_0 +
				((rhs_1 - (normal_dot * rhs_0)) / gram_det) * normal_1;
			Eigen::MatrixXd line_basis(3, 1);
			line_basis.col(0) = normal_0.cross(normal_1) / std::sqrt(gram_det);
			return AffineSubspaceSolution{
				.rank    = 2,
				.y0      = foot_point,
				.q_basis = std::move(line_basis),
			};
		}
		return std::nullopt;
	}

	// 3 equality constraints in 3D -> unique point when full rank.
	if (num_rows == 3 && ambient_dim == 3) {
		const Eigen::Matrix3d unit_rows = eq_a;
		const Eigen::Vector3d rhs       = eq_b;
		const auto            solved    = solve_3x3_unit_rows(unit_rows, rhs, linear_det_tol);
		if (solved.has_value()) {
			return AffineSubspaceSolution{
				.rank    = 3,
				.y0      = solved->solution,
				.q_basis = std::nullopt
			};
		}
	}

	return std::nullopt;
}

namespace detail {

// Minimize the upper envelope of `num_terms` equal-curvature 1D parabolas:
//     F(s) = max_{j = 0 .. num_terms - 1} ( (s - proj_coord[j])^2 + perp_dist_sq[j] )
// over all real s in R.
//
// Because every term has identical leading quadratic coefficient +1, F(s) is
// strictly convex and piecewise quadratic. Its unique global minimizer must
// occur either at:
//   - a single parabola's vertex s = proj_coord[j] (when that term dominates
//     all other terms at its own minimum), or
//   - a pairwise crossing s_{ij} where two parabolas with distinct vertices
//     intersect:
//         s_{ij} = 0.5 * (a_i + a_j) + 0.5 * (h_j^2 - h_i^2) / (a_j - a_i).
// Evaluating F(s) over these O(num_terms^2) candidates directly yields the exact
// global minimizer without iterative search.
//
// Parameters:
//   proj_coord:   1D projections a_j along the affine line.
//   perp_dist_sq: squared perpendicular distances h_j^2 to the affine line.
//   num_terms:    number of active colour representatives (>= 1).
//   scale:        positive characteristic length scale for conditioning guards.
//
// Returns the minimizing coordinate s*, or std::nullopt if an active crossing
// involves nearly identical projections |a_j - a_i| <= UNIT_SYSTEM_DET_TOL * scale.
template <size_t MaxK>
[[nodiscard]]
inline auto minimize_1d_parabola_envelope(
	const std::array<double, MaxK>& proj_coord,
	const std::array<double, MaxK>& perp_dist_sq,
	const size_t                    num_terms,
	const double                    scale
) noexcept -> std::optional<double> {
	if (num_terms == 1) {
		return proj_coord[0];
	}

	// Fast specialization for 2 colours (e.g. 2D (2, 1) triangles and 3D (3, 1)
	// or (2, 2) tetrahedra).
	if (num_terms == 2) {
		const double delta_a    = proj_coord[1] - proj_coord[0];
		const double delta_a_sq = delta_a * delta_a;
		// Check whether one parabola's vertex already encloses the other.
		if (delta_a_sq + perp_dist_sq[1] <= perp_dist_sq[0]) {
			return proj_coord[0];
		}
		if (delta_a_sq + perp_dist_sq[0] <= perp_dist_sq[1]) {
			return proj_coord[1];
		}
		if (std::abs(delta_a) <= UNIT_SYSTEM_DET_TOL * scale) {
			return std::nullopt;
		}
		const double crossing = (0.5 * (proj_coord[0] + proj_coord[1])) +
		                        (0.5 * (perp_dist_sq[1] - perp_dist_sq[0]) / delta_a);
		if (!std::isfinite(crossing)) {
			return std::nullopt;
		}
		return crossing;
	}

	auto evaluate_envelope = [&](const double s_coord) noexcept -> double {
		double max_val = 0.0;
		for (size_t idx = 0; idx < num_terms; ++idx) {
			const double diff = s_coord - proj_coord[idx];
			max_val           = std::max(max_val, (diff * diff) + perp_dist_sq[idx]);
		}
		return max_val;
	};

	// Candidate group 1: individual parabola vertices s = proj_coord[j].
	double best_s   = proj_coord[0];
	double best_val = evaluate_envelope(proj_coord[0]);
	for (size_t j = 1; j < num_terms; ++j) {
		const double val = evaluate_envelope(proj_coord[j]);
		if (val < best_val) {
			best_val = val;
			best_s   = proj_coord[j];
		}
	}

	// Candidate group 2: non-dominated pairwise crossings s_{ij}.
	for (size_t i = 0; i < num_terms; ++i) {
		for (size_t j = i + 1; j < num_terms; ++j) {
			const double delta_a    = proj_coord[j] - proj_coord[i];
			const double delta_a_sq = delta_a * delta_a;
			if (delta_a_sq + perp_dist_sq[j] <= perp_dist_sq[i] ||
			    delta_a_sq + perp_dist_sq[i] <= perp_dist_sq[j]) {
				continue;
			}
			if (std::abs(delta_a) <= UNIT_SYSTEM_DET_TOL * scale) {
				return std::nullopt;
			}
			const double crossing = (0.5 * (proj_coord[i] + proj_coord[j])) +
			                        (0.5 * (perp_dist_sq[j] - perp_dist_sq[i]) / delta_a);
			if (!std::isfinite(crossing)) {
				return std::nullopt;
			}
			const double val = evaluate_envelope(crossing);
			if (val < best_val) {
				best_val = val;
				best_s   = crossing;
			}
		}
	}

	if (!std::isfinite(best_s) || !std::isfinite(best_val)) {
		return std::nullopt;
	}
	return best_s;
}

// Compute the certified closed-form weighted minimum enclosing ball of three
// points on a 2D plane {c in R^3 : plane_normal^T * c = plane_offset}:
//
//     min_{c : plane_normal^T c = plane_offset}
//         max_{j = 0, 1, 2} ( ||c - projected_pts[j]||_2^2 + perp_dist_sq[j] ),
//
// where each `projected_pts[j]` already lies on the plane and `perp_dist_sq[j]`
// is the squared orthogonal height of the j-th representative point above the
// plane. This arises for 3D 3-colour (2, 1, 1) tetrahedra in 1-parameter
// chromatic alpha.
//
// Because the gradient of f_j(c) = ||c - p_j||^2 + h_j^2 is 2 * (c - p_j)
// (independent of the constant weight h_j^2), KKT optimality still requires c*
// to lie in the convex hull of its active points:
//   1. 1-point support: c* = p_j if f_i(p_j) < h_j^2 for both other indices i.
//   2. 2-point support: c* on the open segment (p_i, p_j) where f_i(c*) = f_j(c*),
//      if f_m(c*) < f_i(c*) for the third index m.
//   3. 3-point support (power center): unique c* in the plane satisfying
//      f_0(c*) = f_1(c*) = f_2(c*), solved via a 3x3 unit-row system and
//      certified to lie strictly inside conv(p_0, p_1, p_2).
//
// Returns {center, sq_radius} if strictly KKT-certified, or std::nullopt to
// defer to fallback.
[[nodiscard]]
inline auto solve_weighted_miniball_3pts_on_plane_3d(
	const Eigen::Vector3d&                plane_normal,
	const double                          plane_offset,
	const std::array<Eigen::Vector3d, 3>& projected_pts,
	const std::array<double, 3>&          perp_dist_sq
) noexcept -> std::optional<std::pair<Eigen::Vector3d, double>> {
	auto weighted_sq_dist = [&](const size_t           idx,
	                            const Eigen::Vector3d& candidate) noexcept -> double {
		return (candidate - projected_pts[idx]).squaredNorm() + perp_dist_sq[idx];
	};

	// Step 1: Test 1-point supports c = projected_pts[j].
	for (size_t j = 0; j < 3; ++j) {
		const size_t other_1   = (j + 1) % 3;
		const size_t other_2   = (j + 2) % 3;
		const double sq_radius = perp_dist_sq[j];
		const double val_1     = weighted_sq_dist(other_1, projected_pts[j]);
		const double val_2     = weighted_sq_dist(other_2, projected_pts[j]);
		if (!std::isfinite(sq_radius) || !std::isfinite(val_1) || !std::isfinite(val_2)) {
			return std::nullopt;
		}
		const double scale_1 = std::max(sq_radius, val_1);
		const double scale_2 = std::max(sq_radius, val_2);
		if (val_1 < sq_radius - (MINIBALL_AMBIGUITY_TOL * scale_1) &&
		    val_2 < sq_radius - (MINIBALL_AMBIGUITY_TOL * scale_2)) {
			return std::make_pair(projected_pts[j], sq_radius);
		}
		if (val_1 <= sq_radius + (MINIBALL_AMBIGUITY_TOL * scale_1) &&
		    val_2 <= sq_radius + (MINIBALL_AMBIGUITY_TOL * scale_2)) {
			return std::nullopt;
		}
	}

	// Step 2: Test pairwise 2-point supports along segments (p_i, p_j).
	constexpr std::array<std::array<size_t, 3>, 3> pair_table = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	for (const auto& [idx_i, idx_j, idx_other]: pair_table) {
		const Eigen::Vector3d seg_vec = projected_pts[idx_j] - projected_pts[idx_i];
		const double          seg_sq  = seg_vec.squaredNorm();
		if (!std::isfinite(seg_sq)) {
			return std::nullopt;
		}
		// Only a genuine 2-point support if neither endpoint dominates the other.
		if (seg_sq + perp_dist_sq[idx_j] <= perp_dist_sq[idx_i] ||
		    seg_sq + perp_dist_sq[idx_i] <= perp_dist_sq[idx_j]) {
			continue;
		}
		const double pair_scale = std::max(
			{std::sqrt(seg_sq), std::sqrt(perp_dist_sq[idx_i]), std::sqrt(perp_dist_sq[idx_j])}
		);
		if (seg_sq <= (UNIT_SYSTEM_DET_TOL * pair_scale) * (UNIT_SYSTEM_DET_TOL * pair_scale)) {
			return std::nullopt;
		}
		const double interp_t = 0.5 + (0.5 * (perp_dist_sq[idx_j] - perp_dist_sq[idx_i]) / seg_sq);
		const Eigen::Vector3d center    = projected_pts[idx_i] + interp_t * seg_vec;
		const double          sq_radius = (interp_t * interp_t * seg_sq) + perp_dist_sq[idx_i];
		const double          val_other = weighted_sq_dist(idx_other, center);
		if (!center.allFinite() || !std::isfinite(sq_radius) || !std::isfinite(val_other)) {
			return std::nullopt;
		}
		const double other_scale = std::max(sq_radius, val_other);
		if (val_other < sq_radius - (MINIBALL_AMBIGUITY_TOL * other_scale)) {
			return std::make_pair(center, sq_radius);
		}
		if (val_other <= sq_radius + (MINIBALL_AMBIGUITY_TOL * other_scale)) {
			return std::nullopt;
		}
	}

	// Step 3: Solve for the 3-point weighted circumcenter (power center) in
	// the plane by solving the 3x3 linear system:
	//     plane_normal^T * c = plane_offset,
	//     (p_1 - p_0)^T * c  = 0.5 * ( (p_1 - p_0).(p_1 + p_0) + (h_1^2 - h_0^2) ),
	//     (p_2 - p_0)^T * c  = 0.5 * ( (p_2 - p_0).(p_2 + p_0) + (h_2^2 - h_0^2) ).
	const Eigen::Vector3d edge_01 = projected_pts[1] - projected_pts[0];
	const Eigen::Vector3d edge_02 = projected_pts[2] - projected_pts[0];
	const double          len_01  = edge_01.norm();
	const double          len_02  = edge_02.norm();
	if (!std::isfinite(len_01) || !std::isfinite(len_02) || !(len_01 > 0.0) || !(len_02 > 0.0)) {
		return std::nullopt;
	}

	Eigen::Matrix3d unit_rows;
	unit_rows.row(0) = plane_normal.transpose();
	unit_rows.row(1) = (edge_01 / len_01).transpose();
	unit_rows.row(2) = (edge_02 / len_02).transpose();
	const Eigen::Vector3d rhs(
		plane_offset,
		0.5 *
			(edge_01.dot(projected_pts[1] + projected_pts[0]) +
			 (perp_dist_sq[1] - perp_dist_sq[0])) /
			len_01,
		0.5 *
			(edge_02.dot(projected_pts[2] + projected_pts[0]) +
			 (perp_dist_sq[2] - perp_dist_sq[0])) /
			len_02
	);
	const auto solved = solve_3x3_unit_rows(unit_rows, rhs, UNIT_SYSTEM_DET_TOL);
	if (!solved.has_value()) {
		return std::nullopt;
	}

	const Eigen::Vector3d& center = solved->solution;
	const double           val_0  = weighted_sq_dist(0, center);
	const double           val_1  = weighted_sq_dist(1, center);
	const double           val_2  = weighted_sq_dist(2, center);
	const double           scale  = std::max({val_0, val_1, val_2});
	if (!std::isfinite(val_0) || !std::isfinite(val_1) || !std::isfinite(val_2) ||
	    std::abs(val_1 - val_0) > MINIBALL_RESIDUAL_TOL * scale ||
	    std::abs(val_2 - val_0) > MINIBALL_RESIDUAL_TOL * scale) {
		return std::nullopt;
	}

	// KKT certificate: `center` must lie strictly inside conv(p_0, p_1, p_2).
	const Eigen::Vector3d offset_from_0 = center - projected_pts[0];
	const double          edge_dot      = edge_01.dot(edge_02);
	Eigen::Matrix2d       gram;
	gram(0, 0) = edge_01.squaredNorm();
	gram(0, 1) = gram(1, 0) = edge_dot;
	gram(1, 1)              = edge_02.squaredNorm();
	const Eigen::Vector2d gram_rhs(offset_from_0.dot(edge_01), offset_from_0.dot(edge_02));
	const auto            barycentric = solve_gram_2x2(gram, gram_rhs, GRAM_DET_TOL);
	if (!barycentric.has_value()) {
		return std::nullopt;
	}
	const double weight_1 = (*barycentric)[0];
	const double weight_2 = (*barycentric)[1];
	const double weight_0 = 1.0 - weight_1 - weight_2;
	if (std::min({weight_0, weight_1, weight_2}) > MINIBALL_AMBIGUITY_TOL) {
		return std::make_pair(center, val_0);
	}
	return std::nullopt;
}

}  // namespace detail

// Zero-allocation stack-based closed-form constrained miniball solver for
// 1-parameter chromatic alpha simplices in double precision.
//
// Given the simplex's vertices shifted by `anchor = points.col(verts[0])` and
// partitioned by colour into `num_colours` non-empty groups with `num_eq_rows =
// num_verts - num_colours` bisector equality constraints E * c = b, this solver
// computes
//     min_{c in R^d : E * c = b}  max_{j = 1 .. num_colours} ||c - rep_j||_2^2
// directly in closed form for all low-dimensional configurations:
//   1. All distinct colours (num_eq_rows == 0, 3 or 4 vertices): unconstrained
//      `miniball_3pts_double` or `miniball_4pts_double`.
//   2. Monochromatic triangles (3 vertices, any d >= 2) and monochromatic
//      tetrahedra (4 vertices, any d >= 3): circumcenter in the simplex's
//      affine hull via `solve_2vec_circumcenter_double` or 3x3 Gram solve.
//   3. Zero-dimensional affine subspaces (Dim == 2 & num_eq_rows == 2, or
//      Dim == 3 & num_eq_rows == 3): unique intersection point via 2x2 or 3x3
//      unit-row linear solve.
//   4. 1D affine lines (Dim == 2 & num_eq_rows == 1, or Dim == 3 & num_eq_rows
//      == 2): exact upper-envelope minimization of `num_colours` 1D parabolas.
//   5. 2D bisector planes in R^3 (Dim == 3 & num_eq_rows == 1): 2-colour
//      segment closed form (3D (2, 1) triangles) and 3-colour weighted planar
//      miniball (3D (2, 1, 1) tetrahedra).
//
// Note that the caller (`alpha_simplex_double`) still verifies equidistance
// across every colour class, vertex enclosure, and empty-stack coface
// certificates on the returned ball, falling back to exact arithmetic if any
// check fails. Returning std::nullopt defers directly to ConstrainedMiniball /
// exact arithmetic.
template <int Dim, size_t MaxColours>
[[nodiscard]]
inline auto solve_alpha_constrained_miniball_double(
	const Eigen::Matrix<double, Dim, Eigen::Dynamic>&        shifted_pts,
	const std::array<std::vector<Eigen::Index>, MaxColours>& local_verts_by_colour,
	const uint16_t                                           active_colour_mask
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const Eigen::Index num_pts     = shifted_pts.cols();
	const auto         num_colours = static_cast<size_t>(std::popcount(active_colour_mask));
	const Eigen::Index num_eq_rows = num_pts - static_cast<Eigen::Index>(num_colours);

	// Branch 1: No equality constraints (every vertex has a distinct colour).
	if (num_eq_rows == 0) {
		if (num_pts == 3) {
			return miniball_3pts_double<Dim>(
				shifted_pts.col(0),
				shifted_pts.col(1),
				shifted_pts.col(2)
			);
		}
		if (num_pts == 4) {
			return miniball_4pts_double<Dim>(
				shifted_pts.col(0),
				shifted_pts.col(1),
				shifted_pts.col(2),
				shifted_pts.col(3)
			);
		}
		return std::nullopt;
	}

	// Branch 2: Monochromatic simplices in general ambient dimensions (for
	// Dim == 2 triangles and Dim == 3 tetrahedra, Branch 3 solves the full-rank
	// unit-row system directly without squaring the condition number).
	if (num_colours == 1) {
		if constexpr (Dim != 2) {
			if (num_pts == 3) {
				const VecD   edge_01   = shifted_pts.col(1);
				const VecD   edge_02   = shifted_pts.col(2);
				const double sq_len_01 = edge_01.squaredNorm();
				const double sq_len_02 = edge_02.squaredNorm();
				const auto   solved =
					solve_2vec_circumcenter_double<Dim>(edge_01, edge_02, sq_len_01, sq_len_02);
				if (!solved.has_value()) {
					return std::nullopt;
				}
				const double sq_radius = solved->circumcenter_rel.squaredNorm();
				if (!std::isfinite(sq_radius)) {
					return std::nullopt;
				}
				return std::make_pair(solved->circumcenter_rel, sq_radius);
			}
		}
		if constexpr (Dim != 3) {
			if (num_pts == 4 && shifted_pts.rows() >= 3) {
				const VecD   edge_01 = shifted_pts.col(1);
				const VecD   edge_02 = shifted_pts.col(2);
				const VecD   edge_03 = shifted_pts.col(3);
				const double len_01  = edge_01.norm();
				const double len_02  = edge_02.norm();
				const double len_03  = edge_03.norm();
				if (!std::isfinite(len_01) || !std::isfinite(len_02) || !std::isfinite(len_03) ||
				    !(len_01 > 0.0) || !(len_02 > 0.0) || !(len_03 > 0.0)) {
					return std::nullopt;
				}
				const VecD      unit_1 = edge_01 / len_01;
				const VecD      unit_2 = edge_02 / len_02;
				const VecD      unit_3 = edge_03 / len_03;
				Eigen::Matrix3d gram;
				gram(0, 0) = 1.0;
				gram(1, 1) = 1.0;
				gram(2, 2) = 1.0;
				gram(0, 1) = gram(1, 0) = unit_1.dot(unit_2);
				gram(0, 2) = gram(2, 0) = unit_1.dot(unit_3);
				gram(1, 2) = gram(2, 1) = unit_2.dot(unit_3);
				const Eigen::Vector3d rhs(0.5 * len_01, 0.5 * len_02, 0.5 * len_03);
				const auto            coeffs = solve_3x3_sym_unit_gram(gram, rhs, GRAM_DET_TOL);
				if (!coeffs.has_value()) {
					return std::nullopt;
				}
				VecD center =
					((*coeffs)[0] * unit_1) + ((*coeffs)[1] * unit_2) + ((*coeffs)[2] * unit_3);
				const double sq_radius = center.squaredNorm();
				if (!center.allFinite() || !std::isfinite(sq_radius)) {
					return std::nullopt;
				}
				return std::make_pair(std::move(center), sq_radius);
			}
		}
	}

	if constexpr (Dim != 2 && Dim != 3) {
		return std::nullopt;
	} else {
		if (num_eq_rows > Dim) {
			return std::nullopt;
		}

		// Build the unit-normalized bisector rows and one representative local
		// vertex index per active colour directly on the stack.
		std::array<VecD, static_cast<size_t>(Dim)>   bisector_normals;
		std::array<double, static_cast<size_t>(Dim)> bisector_offsets{};
		std::array<Eigen::Index, MaxColours>         rep_local_indices{};
		size_t                                       row_count = 0;
		size_t                                       rep_count = 0;

		for (uint16_t mask = active_colour_mask; mask != 0U;
		     mask          = static_cast<uint16_t>(mask & static_cast<uint16_t>(mask - 1U))) {
			const auto& colour_verts =
				local_verts_by_colour[static_cast<size_t>(std::countr_zero(mask))];
			rep_local_indices[rep_count++] = colour_verts[0];
			if (colour_verts.size() <= 1) {
				continue;
			}
			const VecD rep_pt = shifted_pts.col(colour_verts[0]);
			for (size_t idx = 1; idx < colour_verts.size(); ++idx) {
				const VecD other_pt = shifted_pts.col(colour_verts[idx]);
				const auto bisector = unit_bisector_hyperplane<Dim>(rep_pt, other_pt);
				if (!bisector.has_value()) {
					return std::nullopt;
				}
				bisector_normals[row_count]   = bisector->first;
				bisector_offsets[row_count++] = bisector->second;
			}
		}

		auto max_sq_dist_to_reps = [&](const VecD& center) noexcept -> std::optional<double> {
			double max_sq_dist = 0.0;
			for (size_t j = 0; j < rep_count; ++j) {
				const double dist_sq =
					(shifted_pts.col(rep_local_indices[j]) - center).squaredNorm();
				if (!std::isfinite(dist_sq)) {
					return std::nullopt;
				}
				max_sq_dist = std::max(max_sq_dist, dist_sq);
			}
			return max_sq_dist;
		};

		// Branch 3: Zero-dimensional affine subspace (unique feasible center).
		if (num_eq_rows == Dim) {
			VecD center;
			if constexpr (Dim == 2) {
				Eigen::Matrix2d unit_rows;
				unit_rows.row(0) = bisector_normals[0].transpose();
				unit_rows.row(1) = bisector_normals[1].transpose();
				const Eigen::Vector2d rhs(bisector_offsets[0], bisector_offsets[1]);
				const auto solved = solve_2x2_unit_rows(unit_rows, rhs, UNIT_SYSTEM_DET_TOL);
				if (!solved.has_value()) {
					return std::nullopt;
				}
				center = *solved;
			} else {
				Eigen::Matrix3d unit_rows;
				unit_rows.row(0) = bisector_normals[0].transpose();
				unit_rows.row(1) = bisector_normals[1].transpose();
				unit_rows.row(2) = bisector_normals[2].transpose();
				const Eigen::Vector3d rhs(
					bisector_offsets[0],
					bisector_offsets[1],
					bisector_offsets[2]
				);
				const auto solved = solve_3x3_unit_rows(unit_rows, rhs, UNIT_SYSTEM_DET_TOL);
				if (!solved.has_value()) {
					return std::nullopt;
				}
				center = solved->solution;
			}
			const auto sq_radius = max_sq_dist_to_reps(center);
			if (!sq_radius.has_value()) {
				return std::nullopt;
			}
			return std::make_pair(center, *sq_radius);
		}

		// Branch 4: 1D affine line c(s) = line_origin + s * line_dir (||line_dir|| == 1).
		if (num_eq_rows == Dim - 1) {
			VecD line_origin;
			VecD line_dir;
			if constexpr (Dim == 2) {
				line_origin = bisector_offsets[0] * bisector_normals[0];
				line_dir    = perp_2d(bisector_normals[0]);
			} else {
				const double normal_dot = bisector_normals[0].dot(bisector_normals[1]);
				const double gram_det   = (1.0 - normal_dot) * (1.0 + normal_dot);
				if (!std::isfinite(gram_det) || gram_det <= GRAM_DET_TOL) {
					return std::nullopt;
				}
				line_origin =
					(((bisector_offsets[0] - (normal_dot * bisector_offsets[1])) / gram_det) *
					 bisector_normals[0]) +
					(((bisector_offsets[1] - (normal_dot * bisector_offsets[0])) / gram_det) *
					 bisector_normals[1]);
				line_dir = bisector_normals[0].cross(bisector_normals[1]) / std::sqrt(gram_det);
			}
			if (!line_origin.allFinite() || !line_dir.allFinite()) {
				return std::nullopt;
			}

			// Project each colour representative onto the line to obtain
			// ||c(s) - rep_j||^2 = (s - proj_coord[j])^2 + perp_dist_sq[j].
			std::array<double, MaxColours> proj_coord{};
			std::array<double, MaxColours> perp_dist_sq{};
			double                         line_scale = 0.0;
			for (size_t j = 0; j < rep_count; ++j) {
				const VecD   delta    = shifted_pts.col(rep_local_indices[j]) - line_origin;
				const double proj_s   = delta.dot(line_dir);
				const double delta_sq = delta.squaredNorm();
				if (!std::isfinite(proj_s) || !std::isfinite(delta_sq)) {
					return std::nullopt;
				}
				const double perp_sq = std::max(0.0, delta_sq - (proj_s * proj_s));
				proj_coord[j]        = proj_s;
				perp_dist_sq[j]      = perp_sq;
				line_scale           = std::max({line_scale, std::abs(proj_s), std::sqrt(perp_sq)});
			}

			const auto optimal_s = detail::minimize_1d_parabola_envelope(
				proj_coord,
				perp_dist_sq,
				rep_count,
				line_scale
			);
			if (!optimal_s.has_value()) {
				return std::nullopt;
			}
			const VecD center = line_origin + ((*optimal_s) * line_dir);
			if (!center.allFinite()) {
				return std::nullopt;
			}
			const auto sq_radius = max_sq_dist_to_reps(center);
			if (!sq_radius.has_value()) {
				return std::nullopt;
			}
			return std::make_pair(center, *sq_radius);
		}

		// Branch 5: 2D bisector plane in R^3 (Dim == 3, num_eq_rows == 1).
		if constexpr (Dim == 3) {
			if (num_eq_rows == 1 && (rep_count == 2 || rep_count == 3)) {
				const Eigen::Vector3d& plane_normal = bisector_normals[0];
				const double           plane_offset = bisector_offsets[0];

				// 2 colours on a 2D plane (3D (2, 1) bichromatic triangle):
				// by rotational symmetry around the segment joining the two
				// planar projections, the minimizer lies on that segment.
				if (rep_count == 2) {
					const Eigen::Vector3d rep_0   = shifted_pts.col(rep_local_indices[0]);
					const Eigen::Vector3d rep_1   = shifted_pts.col(rep_local_indices[1]);
					const double          height0 = plane_normal.dot(rep_0) - plane_offset;
					const double          height1 = plane_normal.dot(rep_1) - plane_offset;
					const Eigen::Vector3d proj_0  = rep_0 - height0 * plane_normal;
					const Eigen::Vector3d proj_1  = rep_1 - height1 * plane_normal;
					const double          h0_sq   = height0 * height0;
					const double          h1_sq   = height1 * height1;
					const Eigen::Vector3d seg_vec = proj_1 - proj_0;
					const double          seg_sq  = seg_vec.squaredNorm();
					if (!proj_0.allFinite() || !proj_1.allFinite() || !std::isfinite(seg_sq) ||
					    !std::isfinite(h0_sq) || !std::isfinite(h1_sq)) {
						return std::nullopt;
					}
					if (seg_sq + h1_sq <= h0_sq) {
						return std::make_pair(proj_0, h0_sq);
					}
					if (seg_sq + h0_sq <= h1_sq) {
						return std::make_pair(proj_1, h1_sq);
					}
					const double plane_scale =
						std::max({std::sqrt(seg_sq), std::abs(height0), std::abs(height1)});
					if (seg_sq <=
					    (UNIT_SYSTEM_DET_TOL * plane_scale) * (UNIT_SYSTEM_DET_TOL * plane_scale)) {
						return std::nullopt;
					}
					const double          interp_t  = 0.5 + (0.5 * (h1_sq - h0_sq) / seg_sq);
					const Eigen::Vector3d center    = proj_0 + interp_t * seg_vec;
					const double          sq_radius = (interp_t * interp_t * seg_sq) + h0_sq;
					if (!center.allFinite() || !std::isfinite(sq_radius)) {
						return std::nullopt;
					}
					return std::make_pair(center, sq_radius);
				}

				// 3 colours on a 2D plane (3D (2, 1, 1) 3-colour tetrahedron).
				std::array<Eigen::Vector3d, 3> projected_pts;
				std::array<double, 3>          perp_dist_sq{};
				for (size_t j = 0; j < 3; ++j) {
					const Eigen::Vector3d rep_j  = shifted_pts.col(rep_local_indices[j]);
					const double          height = plane_normal.dot(rep_j) - plane_offset;
					projected_pts[j]             = rep_j - height * plane_normal;
					perp_dist_sq[j]              = height * height;
					if (!projected_pts[j].allFinite() || !std::isfinite(perp_dist_sq[j])) {
						return std::nullopt;
					}
				}
				return detail::solve_weighted_miniball_3pts_on_plane_3d(
					plane_normal,
					plane_offset,
					projected_pts,
					perp_dist_sq
				);
			}
		}

		return std::nullopt;
	}
}

}  // namespace chalc::geometry
