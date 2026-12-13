#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>

namespace chalc::geometry {

// -----------------------------------------------------------------------------
// Numerical tolerances for certified double-precision closed-form geometry
// -----------------------------------------------------------------------------
//
// All closed-form solvers in chalc::geometry follow a strict "certify or fall
// back" contract: they return a result only when conditioning, optimality
// margins, and post-solve residuals pass these tolerances (matching the
// numerical safety bands used inside ConstrainedMiniballSolver). Whenever a
// configuration is nearly degenerate, nearly co-spherical, or ill-conditioned,
// the closed-form solver returns std::nullopt so the caller transparently falls
// back to exact arithmetic (CGAL::Mpzf / Quotient<Mpzf>) or a full SVD.

// Relative margin separating strict KKT interior / exterior decisions from the
// near-boundary ambiguity band (e.g., near-right-angled triangles or points
// lying almost on a circumsphere).
inline constexpr double MINIBALL_AMBIGUITY_TOL = 1e-9;

// Relative residual tolerance for verifying linear system accuracy and sphere
// equidistance after a closed-form solve.
inline constexpr double MINIBALL_RESIDUAL_TOL = 1e-10;

// Minimum acceptable determinant magnitude for a row-equilibrated 2x2 or 3x3
// linear system whose rows have unit Euclidean norm. For unit rows in R^2 or
// R^3, |det(U)| = prod_i sigma_i with sigma_max <= sqrt(d), so |det(U)| > 1e-7
// bounds the matrix condition number below ~5.2e7.
inline constexpr double UNIT_SYSTEM_DET_TOL = 1e-7;

// Minimum acceptable relative determinant for a 2x2 or 3x3 symmetric positive-
// definite Gram matrix. Because Gram determinants scale as the square of the
// underlying linear determinant (e.g., sin^2(theta) for two unit vectors), a
// cutoff of 1e-12 corresponds to a linear conditioning threshold of 1e-6.
inline constexpr double GRAM_DET_TOL = 1e-12;

// Tiny additive floor preventing division by zero or zero-scale tolerance
// collapse when all local coordinates are identically zero.
inline constexpr double SCALE_ABS_PAD = 1e-15;

// Result of solving a 3x3 row-equilibrated linear system U * x = rhs where each
// row of U has unit Euclidean norm. Both the solution vector and the exact
// cofactor inverse U^{-1} are returned so callers (such as 4-point circumsphere
// solvers) can compute barycentric coordinates via (U^{-1})^T * x at negligible
// extra cost.
struct LinearSolve3x3Result {
	Eigen::Vector3d solution;
	Eigen::Matrix3d inverse;
};

// Result of computing the circumcenter of three points {p0, p0 + edge_01,
// p0 + edge_02} in R^d relative to the anchor p0. The circumcenter offset is
//     circumcenter_rel = barycentric_1 * edge_01 + barycentric_2 * edge_02,
// with the remaining barycentric weight on p0 equal to
//     barycentric_0 = 1 - barycentric_1 - barycentric_2.
template <int Dim> struct Circumcenter2VecResult {
	Eigen::Matrix<double, Dim, 1> circumcenter_rel;
	double                        barycentric_1{0.0};
	double                        barycentric_2{0.0};
};

// Solve a 2x2 symmetric positive-definite Gram system:
//
//     [ gram_11  gram_12 ] [ coeff_1 ]   [ rhs_1 ]
//     [ gram_12  gram_22 ] [ coeff_2 ] = [ rhs_2 ]
//
// using Cramer's rule guarded by a scale-invariant condition-number check.
//
// The largest eigenvalue of the symmetric 2x2 matrix is
//     lambda_max = 0.5 * (gram_11 + gram_22 + hypot(gram_11 - gram_22, 2 * gram_12)).
// Requiring det = gram_11 * gram_22 - gram_12^2 > det_tol * lambda_max^2 is
// equivalent to requiring lambda_min / lambda_max > det_tol (invariant under
// uniform rescaling of the point cloud).
//
// Parameters:
//   gram_11, gram_12, gram_22: entries of the symmetric 2x2 Gram matrix.
//   rhs_1, rhs_2:              right-hand side entries.
//   det_tol:                   minimum allowed ratio det / lambda_max^2.
//
// Returns {coeff_1, coeff_2} if well-conditioned and finite, or std::nullopt
// otherwise.
[[nodiscard]]
inline auto solve_gram_2x2(
	const double gram_11,
	const double gram_12,
	const double gram_22,
	const double rhs_1,
	const double rhs_2,
	const double det_tol = GRAM_DET_TOL
) noexcept -> std::optional<std::pair<double, double>> {
	const double det = gram_11 * gram_22 - gram_12 * gram_12;
	const double lambda_max =
		0.5 * (gram_11 + gram_22 + std::hypot(gram_11 - gram_22, 2.0 * gram_12));
	if (!std::isfinite(det) || !std::isfinite(lambda_max) || !(lambda_max > 0.0) ||
	    det <= det_tol * lambda_max * lambda_max) {
		return std::nullopt;
	}

	const double coeff_1 = (gram_22 * rhs_1 - gram_12 * rhs_2) / det;
	const double coeff_2 = (-gram_12 * rhs_1 + gram_11 * rhs_2) / det;
	if (!std::isfinite(coeff_1) || !std::isfinite(coeff_2)) {
		return std::nullopt;
	}
	return std::make_pair(coeff_1, coeff_2);
}

// Solve a 2x2 row-equilibrated linear system whose rows have unit Euclidean
// norm:
//     unit_row_0^T * x = rhs_0
//     unit_row_1^T * x = rhs_1
//
// For two unit-norm rows in R^2, |det| = |sin(theta)| = sigma_1 * sigma_2 with
// sigma_1 <= sqrt(2), so requiring |det| > det_tol guarantees a condition
// number bounded by 2 / det_tol. After computing x via Cramer's rule, the
// relative residual ||U * x - rhs||_2 is verified against
// MINIBALL_RESIDUAL_TOL.
//
// Parameters:
//   unit_row_0, unit_row_1: unit-norm row vectors in R^2.
//   rhs_0, rhs_1:           corresponding right-hand side scalars.
//   det_tol:                minimum acceptable |det|.
//
// Returns the certified solution vector x in R^2, or std::nullopt if the system
// is nearly singular, non-finite, or fails the residual check.
[[nodiscard]]
inline auto solve_2x2_unit_rows(
	const Eigen::Vector2d& unit_row_0,
	const Eigen::Vector2d& unit_row_1,
	const double           rhs_0,
	const double           rhs_1,
	const double           det_tol = UNIT_SYSTEM_DET_TOL
) noexcept -> std::optional<Eigen::Vector2d> {
	const double det = unit_row_0[0] * unit_row_1[1] - unit_row_0[1] * unit_row_1[0];
	if (!std::isfinite(det) || std::abs(det) <= det_tol) {
		return std::nullopt;
	}

	const Eigen::Vector2d solution(
		(rhs_0 * unit_row_1[1] - unit_row_0[1] * rhs_1) / det,
		(unit_row_0[0] * rhs_1 - rhs_0 * unit_row_1[0]) / det
	);
	if (!solution.allFinite()) {
		return std::nullopt;
	}

	const double residual_norm =
		std::hypot(unit_row_0.dot(solution) - rhs_0, unit_row_1.dot(solution) - rhs_1);
	const double residual_scale =
		std::sqrt(2.0) * solution.norm() + std::hypot(rhs_0, rhs_1) + SCALE_ABS_PAD;
	if (!std::isfinite(residual_norm) || residual_norm > MINIBALL_RESIDUAL_TOL * residual_scale) {
		return std::nullopt;
	}
	return solution;
}

// Solve a 3x3 row-equilibrated linear system
//     unit_rows * x = rhs
// where every row of `unit_rows` has unit Euclidean norm, using exact 3D
// cross-product cofactors on the stack (no heap allocations).
//
// Let r_0, r_1, r_2 be the three rows of `unit_rows`. The cofactor columns
//     c_0 = r_1 x r_2,   c_1 = r_2 x r_0,   c_2 = r_0 x r_1
// satisfy unit_rows * [c_0, c_1, c_2] = det * I_3 with det = r_0 . c_0, giving
// both U^{-1} = (1 / det) * [c_0, c_1, c_2] and x = U^{-1} * rhs in ~45 flops.
//
// Because each row has unit norm, |det| = sigma_1 * sigma_2 * sigma_3 with
// sigma_1, sigma_2 <= sqrt(3), so |det| > det_tol guarantees a condition number
// bounded by 3 * sqrt(3) / det_tol. The relative residual ||U * x - rhs||_2 is
// verified before returning.
//
// Parameters:
//   unit_rows: 3x3 matrix whose rows each have Euclidean norm 1.
//   rhs:       right-hand side vector in R^3.
//   det_tol:   minimum acceptable |det(unit_rows)|.
//
// Returns {solution, inverse} if certified, or std::nullopt otherwise.
[[nodiscard]]
inline auto solve_3x3_unit_rows(
	const Eigen::Matrix3d& unit_rows,
	const Eigen::Vector3d& rhs,
	const double           det_tol = UNIT_SYSTEM_DET_TOL
) noexcept -> std::optional<LinearSolve3x3Result> {
	const Eigen::Vector3d row_0   = unit_rows.row(0).transpose();
	const Eigen::Vector3d row_1   = unit_rows.row(1).transpose();
	const Eigen::Vector3d row_2   = unit_rows.row(2).transpose();
	const Eigen::Vector3d cofac_0 = row_1.cross(row_2);
	const Eigen::Vector3d cofac_1 = row_2.cross(row_0);
	const Eigen::Vector3d cofac_2 = row_0.cross(row_1);
	const double          det     = row_0.dot(cofac_0);
	if (!std::isfinite(det) || std::abs(det) <= det_tol) {
		return std::nullopt;
	}

	const double          inv_det = 1.0 / det;
	const Eigen::Vector3d solution =
		(rhs[0] * cofac_0 + rhs[1] * cofac_1 + rhs[2] * cofac_2) * inv_det;
	if (!solution.allFinite()) {
		return std::nullopt;
	}

	const double residual_norm  = (unit_rows * solution - rhs).norm();
	const double residual_scale = std::sqrt(3.0) * solution.norm() + rhs.norm() + SCALE_ABS_PAD;
	if (!std::isfinite(residual_norm) || residual_norm > MINIBALL_RESIDUAL_TOL * residual_scale) {
		return std::nullopt;
	}

	Eigen::Matrix3d inverse;
	inverse.col(0) = cofac_0 * inv_det;
	inverse.col(1) = cofac_1 * inv_det;
	inverse.col(2) = cofac_2 * inv_det;
	return LinearSolve3x3Result{.solution = solution, .inverse = inverse};
}

// Solve a 3x3 symmetric positive-definite Gram system
//     gram * coeffs = rhs
// where `gram` has unit diagonal (i.e., gram_{ij} = u_i . u_j for unit vectors
// u_0, u_1, u_2 in R^d). Used for 4-point circumspheres and monochromatic
// tetrahedra in ambient dimensions d >= 4 where a direct 3x3 coordinate system
// does not apply.
//
// Because gram is positive-definite with trace 3, det(gram) = (sigma_1 *
// sigma_2 * sigma_3)^2, so det > det_tol certifies positive definiteness and
// conditioning. The relative residual ||gram * coeffs - rhs||_2 is verified
// before returning.
//
// Parameters:
//   gram:    3x3 symmetric Gram matrix with ones on the diagonal.
//   rhs:     right-hand side vector in R^3.
//   det_tol: minimum acceptable det(gram) (default GRAM_DET_TOL = 1e-12).
//
// Returns `coeffs` in R^3 if certified, or std::nullopt otherwise.
[[nodiscard]]
inline auto solve_3x3_sym_unit_gram(
	const Eigen::Matrix3d& gram,
	const Eigen::Vector3d& rhs,
	const double           det_tol = GRAM_DET_TOL
) noexcept -> std::optional<Eigen::Vector3d> {
	const Eigen::Vector3d col_0   = gram.col(0);
	const Eigen::Vector3d col_1   = gram.col(1);
	const Eigen::Vector3d col_2   = gram.col(2);
	const Eigen::Vector3d cofac_0 = col_1.cross(col_2);
	const Eigen::Vector3d cofac_1 = col_2.cross(col_0);
	const Eigen::Vector3d cofac_2 = col_0.cross(col_1);
	const double          det     = col_0.dot(cofac_0);
	if (!std::isfinite(det) || det <= det_tol) {
		return std::nullopt;
	}

	const Eigen::Vector3d coeffs = (rhs[0] * cofac_0 + rhs[1] * cofac_1 + rhs[2] * cofac_2) / det;
	if (!coeffs.allFinite()) {
		return std::nullopt;
	}

	const double residual_norm  = (gram * coeffs - rhs).norm();
	const double residual_scale = 3.0 * coeffs.norm() + rhs.norm() + SCALE_ABS_PAD;
	if (!std::isfinite(residual_norm) || residual_norm > MINIBALL_RESIDUAL_TOL * residual_scale) {
		return std::nullopt;
	}
	return coeffs;
}

// Compute the circumcenter (relative to anchor p0) of three points
// {p0, p0 + edge_01, p0 + edge_02} in R^d using row-equilibrated unit edge
// vectors so the conditioning gate is invariant to aspect ratio.
//
// Let unit_01 = edge_01 / ||edge_01|| and unit_02 = edge_02 / ||edge_02||, with
// cosine cos_theta = unit_01 . unit_02. The circumcenter offset c_rel lying in
// span(edge_01, edge_02) satisfies the equidistance equations
//     unit_01 . c_rel = 0.5 * ||edge_01||
//     unit_02 . c_rel = 0.5 * ||edge_02||.
// Writing c_rel = lam_1 * unit_01 + lam_2 * unit_02 reduces this to a 2x2 unit-
// diagonal Gram system with determinant sin^2(theta) = (1 - cos_theta)(1 +
// cos_theta). Unlike solving an unnormalized Gram matrix on raw edges (whose
// determinant scales with ||edge_01||^2 * ||edge_02||^2), normalizing first
// ensures skinny triangles with one very short edge and one long edge remain
// well-conditioned whenever their angle is non-degenerate.
//
// Parameters:
//   edge_01, edge_02:   edge vectors p1 - p0 and p2 - p0 in R^d.
//   sq_len_01, sq_len_02: precomputed squared norms ||edge_01||^2, ||edge_02||^2.
//
// Returns {circumcenter_rel, barycentric_1, barycentric_2} if sin^2(theta) >
// GRAM_DET_TOL and all quantities are finite, or std::nullopt otherwise.
template <int Dim>
[[nodiscard]]
inline auto solve_2vec_circumcenter_double(
	const Eigen::Matrix<double, Dim, 1>& edge_01,
	const Eigen::Matrix<double, Dim, 1>& edge_02,
	const double                         sq_len_01,
	const double                         sq_len_02
) -> std::optional<Circumcenter2VecResult<Dim>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const double len_01 = std::sqrt(sq_len_01);
	const double len_02 = std::sqrt(sq_len_02);
	if (!std::isfinite(len_01) || !std::isfinite(len_02) || !(len_01 > 0.0) || !(len_02 > 0.0)) {
		return std::nullopt;
	}

	const VecD   unit_01   = edge_01 / len_01;
	const VecD   unit_02   = edge_02 / len_02;
	const double cos_theta = unit_01.dot(unit_02);
	// Factored form (1 - cos_theta) * (1 + cos_theta) avoids catastrophic
	// cancellation near |cos_theta| == 1 compared to 1 - cos_theta^2.
	const double sin_sq_theta = (1.0 - cos_theta) * (1.0 + cos_theta);
	if (!std::isfinite(cos_theta) || !std::isfinite(sin_sq_theta) || sin_sq_theta <= GRAM_DET_TOL) {
		return std::nullopt;
	}

	const double rhs_1            = 0.5 * len_01;
	const double rhs_2            = 0.5 * len_02;
	const double lam_1            = (rhs_1 - cos_theta * rhs_2) / sin_sq_theta;
	const double lam_2            = (rhs_2 - cos_theta * rhs_1) / sin_sq_theta;
	const double barycentric_1    = lam_1 / len_01;
	const double barycentric_2    = lam_2 / len_02;
	const VecD   circumcenter_rel = lam_1 * unit_01 + lam_2 * unit_02;
	if (!std::isfinite(barycentric_1) || !std::isfinite(barycentric_2) ||
	    !circumcenter_rel.allFinite()) {
		return std::nullopt;
	}
	return Circumcenter2VecResult<Dim>{
		.circumcenter_rel = circumcenter_rel,
		.barycentric_1    = barycentric_1,
		.barycentric_2    = barycentric_2,
	};
}

// Compute the unit-normalized perpendicular bisector equation of two points
// `point_a` and `point_b` in R^d:
//     unit_normal^T * y = offset,
// where unit_normal = (point_b - point_a) / ||point_b - point_a||_2 and
// offset = unit_normal^T * (0.5 * (point_a + point_b)).
//
// Points y satisfying unit_normal^T * y <= offset lie closer to `point_a` than
// to `point_b`; points satisfying equality are equidistant from both. Writing
// the right-hand side as 0.5 * unit_normal . (point_a + point_b) rather than
// 0.5 * (||point_b||^2 - ||point_a||^2) / ||point_b - point_a|| avoids
// subtracting large squared norms.
//
// Returns {unit_normal, offset}, or std::nullopt if the two points coincide or
// produce non-finite values.
template <int Dim>
[[nodiscard]]
inline auto unit_bisector_hyperplane(
	const Eigen::Matrix<double, Dim, 1>& point_a,
	const Eigen::Matrix<double, Dim, 1>& point_b
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const VecD   diff = point_b - point_a;
	const double norm = diff.norm();
	if (!std::isfinite(norm) || !(norm > 0.0)) {
		return std::nullopt;
	}
	const VecD   unit_normal = diff / norm;
	const double offset      = 0.5 * unit_normal.dot(point_a + point_b);
	if (!unit_normal.allFinite() || !std::isfinite(offset)) {
		return std::nullopt;
	}
	return std::make_pair(unit_normal, offset);
}

// Invoke `visitor(px, py)` on each intersection point of two 2D circles
// S(center_0, radius_0) and S(center_1, radius_1).
//
// Short-circuits and returns true as soon as `visitor` returns true (allowing
// feasibility predicates to stop on the first witness), or returns false after
// visiting all intersection points (0, 1 for tangent circles, or 2 for
// transverse intersections).
//
// Parameters:
//   center_0_x, center_0_y, radius_0: center and radius of the first circle.
//   center_1_x, center_1_y, radius_1: center and radius of the second circle.
//   geom_tol:  relative geometric tolerance for tangency / overlap checks.
//   min_scale: positive length floor preventing division by zero.
//   visitor:   callable bool(double px, double py).
template <typename Visitor>
inline auto for_each_circle_intersection_2d(
	const double   center_0_x,
	const double   center_0_y,
	const double   radius_0,
	const double   center_1_x,
	const double   center_1_y,
	const double   radius_1,
	const double   geom_tol,
	const double   min_scale,
	const Visitor& visitor
) -> bool {
	const double delta_x     = center_1_x - center_0_x;
	const double delta_y     = center_1_y - center_0_y;
	const double center_dist = std::hypot(delta_x, delta_y);
	const double radius_sum  = radius_0 + radius_1;
	const double radius_diff = std::abs(radius_0 - radius_1);

	// Concentric circles, separated circles, or strictly nested circles have no
	// transverse boundary crossings.
	if (center_dist <= geom_tol * std::max(radius_sum, min_scale)) {
		return false;
	}
	if (center_dist > radius_sum * (1.0 + geom_tol) ||
	    center_dist < radius_diff * (1.0 - geom_tol)) {
		return false;
	}

	// Distance from center_0 along the centerline to the radical-chord foot:
	//     chord_offset = (r0^2 - r1^2 + d^2) / (2 d).
	const double r0_sq = radius_0 * radius_0;
	const double chord_offset =
		(r0_sq - radius_1 * radius_1 + center_dist * center_dist) / (2.0 * center_dist);
	const double offset_sq     = chord_offset * chord_offset;
	const double half_chord_sq = r0_sq - offset_sq;
	const double foot_x        = center_0_x + (chord_offset / center_dist) * delta_x;
	const double foot_y        = center_0_y + (chord_offset / center_dist) * delta_y;

	// Tangent (or nearly tangent) circles meet at the single radical foot.
	if (half_chord_sq <= geom_tol * std::max(r0_sq, offset_sq)) {
		return visitor(foot_x, foot_y);
	}

	// Transverse intersection: step +/- half_chord perpendicular to the centerline.
	const double perp_scale = std::sqrt(half_chord_sq) / center_dist;
	const double perp_x     = -delta_y * perp_scale;
	const double perp_y     = delta_x * perp_scale;
	return visitor(foot_x + perp_x, foot_y + perp_y) || visitor(foot_x - perp_x, foot_y - perp_y);
}

}  // namespace chalc::geometry
