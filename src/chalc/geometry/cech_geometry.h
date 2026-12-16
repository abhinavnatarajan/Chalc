/*
 * Closed-form solutions for miniball algorithm with 3 and 4 points.
 * Used by 1-parameter Delaunay--Čech filtration.
 */
#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <chalc/geometry/linear_algebra.h>
#include <cmath>
#include <optional>
#include <utility>

namespace chalc::geometry {

namespace detail {

// Compute the circumcenter (relative to vertex p_a) and squared circumradius
// of an acute triangle {p_a, p_b, p_c} in R^d, given its precomputed squared
// edge lengths sq_len_ab = ||p_b - p_a||^2, sq_len_ac = ||p_c - p_a||^2.
//
// Shared by both `miniball_3pts_double` (2-simplices) and Step 3 of
// `miniball_4pts_double` (face-supported 3-simplices). Calling this identical
// helper with vertices ordered a < b < c guarantees that face-supported
// tetrahedra produce the bitwise-identical squared radius as their active
// triangular facet, preventing spurious 1-ULP monotonicity inversions.
//
// Returns {circumcenter_rel_to_pa, sq_radius} only when:
//   1. The 2-vector circumcenter solve passes row-equilibrated conditioning;
//   2. All three barycentric weights lie strictly inside (MINIBALL_AMBIGUITY_TOL,
//      1 - MINIBALL_AMBIGUITY_TOL), certifying KKT optimality for a 3-point support;
//   3. Squared distances from circumcenter_rel to all three vertices agree
//      within MINIBALL_RESIDUAL_TOL.
// Otherwise returns std::nullopt.
template <int Dim>
[[nodiscard]]
inline auto certified_acute_triangle_circumcircle(
	const Eigen::Matrix<double, Dim, 1>& p_a,
	const Eigen::Matrix<double, Dim, 1>& p_b,
	const Eigen::Matrix<double, Dim, 1>& p_c,
	const double                         sq_len_ab,
	const double                         sq_len_ac
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const VecD edge_ab = p_b - p_a;
	const VecD edge_ac = p_c - p_a;
	const auto solved = solve_2vec_circumcenter_double<Dim>(edge_ab, edge_ac, sq_len_ab, sq_len_ac);
	if (!solved.has_value()) {
		return std::nullopt;
	}

	// KKT optimality for a 3-point minimum enclosing ball requires the
	// circumcenter to lie strictly inside the triangle's convex hull.
	const double barycentric_a = 1.0 - solved->barycentric_1 - solved->barycentric_2;
	if (solved->barycentric_1 <= MINIBALL_AMBIGUITY_TOL ||
	    solved->barycentric_2 <= MINIBALL_AMBIGUITY_TOL ||
	    barycentric_a <= MINIBALL_AMBIGUITY_TOL) {
		return std::nullopt;
	}

	const VecD&  circumcenter_rel = solved->circumcenter_rel;
	const double sq_radius        = circumcenter_rel.squaredNorm();
	if (!std::isfinite(sq_radius)) {
		return std::nullopt;
	}

	// Verify equidistance to vertices b and c relative to vertex a.
	const double dist_sq_b = (circumcenter_rel - edge_ab).squaredNorm();
	const double dist_sq_c = (circumcenter_rel - edge_ac).squaredNorm();
	const double scale     = std::max({sq_radius, dist_sq_b, dist_sq_c});
	if (!std::isfinite(dist_sq_b) || !std::isfinite(dist_sq_c) ||
	    std::abs(dist_sq_b - sq_radius) > MINIBALL_RESIDUAL_TOL * scale ||
	    std::abs(dist_sq_c - sq_radius) > MINIBALL_RESIDUAL_TOL * scale) {
		return std::nullopt;
	}
	return std::make_pair(circumcenter_rel, sq_radius);
}

}  // namespace detail

// Compute the certified closed-form minimum enclosing ball of three points
// {p0, p1, p2} in R^d (d >= 2).
//
// Mathematical characterization:
// Let a^2 = ||p1 - p0||^2, b^2 = ||p2 - p0||^2, c^2 = ||p2 - p1||^2 be the
// three squared edge lengths, with perimeter sum S = a^2 + b^2 + c^2 and
// longest squared edge M = max(a^2, b^2, c^2). By the law of cosines:
//   - 2 * M > S  iff the triangle is strictly obtuse, in which case the unique
//     minimum enclosing ball is the diametral ball of the longest edge
//     (radius^2 = M / 4).
//   - 2 * M < S  iff the triangle is strictly acute, in which case the unique
//     minimum enclosing ball is the triangle's circumsphere (whose center lies
//     strictly inside conv(p0, p1, p2)).
//   - 2 * M == S iff the triangle is right-angled. Near this boundary
//     (|2 * M - S| <= MINIBALL_AMBIGUITY_TOL * S), we return std::nullopt so
//     the caller defers to exact arithmetic.
//
// Raw coordinates (rather than p0-shifted vectors) are accepted so that all
// three edge differences are computed directly without intermediate subtraction
// rounding, ensuring bitwise consistency with 1-simplex edge lengths and
// avoiding far-from-origin cancellation.
//
// Parameters:
//   p0, p1, p2: the three vertices in R^d (typically in ascending vertex-ID order).
//
// Returns {center_rel_to_p0, sq_radius} where `center_rel_to_p0 = center - p0`,
// or std::nullopt if the triangle is nearly right-angled, degenerate, or
// ill-conditioned.
template <int Dim>
[[nodiscard]]
inline auto miniball_3pts_double(
	const Eigen::Matrix<double, Dim, 1>& p0,
	const Eigen::Matrix<double, Dim, 1>& p1,
	const Eigen::Matrix<double, Dim, 1>& p2
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const VecD   edge_01   = p1 - p0;
	const VecD   edge_02   = p2 - p0;
	const VecD   edge_12   = p2 - p1;
	const double sq_len_01 = edge_01.squaredNorm();
	const double sq_len_02 = edge_02.squaredNorm();
	const double sq_len_12 = edge_12.squaredNorm();
	if (!std::isfinite(sq_len_01) || !std::isfinite(sq_len_02) || !std::isfinite(sq_len_12) ||
	    !(sq_len_01 > 0.0) || !(sq_len_02 > 0.0) || !(sq_len_12 > 0.0)) {
		return std::nullopt;
	}

	const double sq_perimeter = sq_len_01 + sq_len_02 + sq_len_12;
	const double max_edge_sq  = std::max({sq_len_01, sq_len_02, sq_len_12});
	if (!std::isfinite(sq_perimeter)) {
		return std::nullopt;
	}

	const double obtuseness_margin = (2.0 * max_edge_sq) - sq_perimeter;

	// Case 1: Strictly obtuse triangle -> diametral ball of the longest edge.
	if (obtuseness_margin > MINIBALL_AMBIGUITY_TOL * sq_perimeter) {
		VecD         center_rel;
		const double sq_radius = 0.25 * max_edge_sq;
		if (sq_len_01 == max_edge_sq) {
			center_rel = 0.5 * edge_01;
		} else if (sq_len_02 == max_edge_sq) {
			center_rel = 0.5 * edge_02;
		} else {
			center_rel = edge_01 + (0.5 * edge_12);
		}
		if (!center_rel.allFinite() || !std::isfinite(sq_radius)) {
			return std::nullopt;
		}
		return std::make_pair(std::move(center_rel), sq_radius);
	}

	// Case 2: Strictly acute triangle -> certified circumcircle.
	if (obtuseness_margin < -MINIBALL_AMBIGUITY_TOL * sq_perimeter) {
		return detail::certified_acute_triangle_circumcircle<Dim>(p0, p1, p2, sq_len_01, sq_len_02);
	}

	// Case 3: Near-right-angled triangle -> defer to exact fallback.
	return std::nullopt;
}

// Compute the certified closed-form minimum enclosing ball of four points
// {p0, p1, p2, p3} in R^d (d >= 3).
//
// By the Karush-Kuhn-Tucker (KKT) optimality theorem for Euclidean minimum
// enclosing balls, a ball B(c, r) enclosing a finite point set P is the unique
// minimum enclosing ball of P if and only if c lies in conv(P cap dB(c, r)).
// For four points, the minimal support has size 2, 3, or 4:
//   1. 2-point support (edge): Only a longest edge (i, j) can enclose all four
//      points, because every pair inside a ball of diameter ||p_j - p_i|| has
//      distance at most ||p_j - p_i||. If the diametral ball strictly encloses
//      the other two vertices, it is immediately certified.
//   2. 4-point support (circumsphere): Solve for the unique circumcenter in
//      aff(p0, p1, p2, p3) using a 3x3 unit-row cofactor system (for Dim == 3)
//      or a 3x3 symmetric unit-diagonal Gram system (for Dim != 3), together
//      with its four barycentric coordinates. If all four barycentric weights
//      are strictly positive, the circumsphere is immediately certified without
//      visiting any triangular faces.
//   3. 3-point support (acute triangular face): For each of the four faces
//      (a < b < c) with opposite vertex `opp`, skip strictly obtuse faces (their
//      own MEB is an edge, already ruled out in Step 1), compute the acute
//      circumcircle via `certified_acute_triangle_circumcircle`, and certify if
//      `opp` lies strictly inside it.
//
// Any near-boundary ambiguity (e.g., co-spherical points on a regular grid) or
// ill-conditioning causes an immediate return of std::nullopt so the caller
// falls back cleanly to exact arithmetic.
//
// Parameters:
//   p0, p1, p2, p3: the four vertices in R^d (in ascending vertex-ID order).
//
// Returns {center_rel_to_p0, sq_radius} where `center_rel_to_p0 = center - p0`,
// or std::nullopt to defer to fallback.
template <int Dim>
[[nodiscard]]
inline auto miniball_4pts_double(
	const Eigen::Matrix<double, Dim, 1>& p0,
	const Eigen::Matrix<double, Dim, 1>& p1,
	const Eigen::Matrix<double, Dim, 1>& p2,
	const Eigen::Matrix<double, Dim, 1>& p3
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const std::array<VecD, 4> vertices = {p0, p1, p2, p3};

	// Precompute all six pairwise squared edge lengths directly from raw
	// coordinates and record the longest edge (longest_i, longest_j).
	std::array<std::array<double, 4>, 4> edge_sq         = {};
	int                                  longest_i       = 0;
	int                                  longest_j       = 1;
	double                               longest_edge_sq = -1.0;
	for (int i = 0; i < 4; ++i) {
		for (int j = i + 1; j < 4; ++j) {
			const double sq_len =
				(vertices[static_cast<size_t>(j)] - vertices[static_cast<size_t>(i)]).squaredNorm();
			if (!std::isfinite(sq_len) || !(sq_len > 0.0)) {
				return std::nullopt;
			}
			edge_sq[i][j] = sq_len;
			edge_sq[j][i] = sq_len;
			if (sq_len > longest_edge_sq) {
				longest_edge_sq = sq_len;
				longest_i       = i;
				longest_j       = j;
			}
		}
	}

	// Step 1: Test the diametral ball of the longest edge (2-point support).
	{
		int other_1 = -1;
		int other_2 = -1;
		for (int idx = 0; idx < 4; ++idx) {
			if (idx != longest_i && idx != longest_j) {
				if (other_1 < 0) {
					other_1 = idx;
				} else {
					other_2 = idx;
				}
			}
		}

		const VecD&  base_vert = vertices[static_cast<size_t>(longest_i)];
		const VecD   half_edge = 0.5 * (vertices[static_cast<size_t>(longest_j)] - base_vert);
		const double sq_radius = 0.25 * longest_edge_sq;
		const double dist_sq_1 =
			((vertices[static_cast<size_t>(other_1)] - base_vert) - half_edge).squaredNorm();
		const double dist_sq_2 =
			((vertices[static_cast<size_t>(other_2)] - base_vert) - half_edge).squaredNorm();
		if (!half_edge.allFinite() || !std::isfinite(sq_radius) || !std::isfinite(dist_sq_1) ||
		    !std::isfinite(dist_sq_2)) {
			return std::nullopt;
		}
		const double scale_1 = std::max(sq_radius, dist_sq_1);
		const double scale_2 = std::max(sq_radius, dist_sq_2);
		if (dist_sq_1 < sq_radius - (MINIBALL_AMBIGUITY_TOL * scale_1) &&
		    dist_sq_2 < sq_radius - (MINIBALL_AMBIGUITY_TOL * scale_2)) {
			VecD center_rel = (base_vert - p0) + half_edge;
			if (!center_rel.allFinite()) {
				return std::nullopt;
			}
			return std::make_pair(std::move(center_rel), sq_radius);
		}
		if (dist_sq_1 <= sq_radius + (MINIBALL_AMBIGUITY_TOL * scale_1) &&
		    dist_sq_2 <= sq_radius + (MINIBALL_AMBIGUITY_TOL * scale_2)) {
			// At least one remaining vertex lies in the ambiguity band around
			// the diametral sphere; defer to exact fallback.
			return std::nullopt;
		}
	}

	// Step 2: Test the 4-point circumsphere. If the four points are nearly
	// coplanar, the 3x3 system is singular and we fall through cleanly to Step 3
	// (an acute triangular face may still strictly enclose the fourth point).
	{
		const VecD   edge_01 = p1 - p0;
		const VecD   edge_02 = p2 - p0;
		const VecD   edge_03 = p3 - p0;
		const double len_01  = std::sqrt(edge_sq[0][1]);
		const double len_02  = std::sqrt(edge_sq[0][2]);
		const double len_03  = std::sqrt(edge_sq[0][3]);
		if (std::isfinite(len_01) && std::isfinite(len_02) && std::isfinite(len_03) &&
		    len_01 > 0.0 && len_02 > 0.0 && len_03 > 0.0) {
			VecD            circumcenter_rel;
			Eigen::Vector3d barycentric_123;
			bool            solved_circumsphere = false;

			if constexpr (Dim == 3) {
				// Row-equilibrated 3x3 system U * c = rhs where row i is
				// (edge_0{i+1} / len_0{i+1})^T and rhs_i = 0.5 * len_0{i+1}.
				// Since c = U^T * diag(len) * barycentric_123, multiplying by
				// (U^{-1})^T recovers diag(len) * barycentric_123 directly.
				Eigen::Matrix3d unit_rows;
				unit_rows.row(0) = (edge_01 / len_01).transpose();
				unit_rows.row(1) = (edge_02 / len_02).transpose();
				unit_rows.row(2) = (edge_03 / len_03).transpose();
				const Eigen::Vector3d rhs(0.5 * len_01, 0.5 * len_02, 0.5 * len_03);
				const auto solved = solve_3x3_unit_rows(unit_rows, rhs, UNIT_SYSTEM_DET_TOL);
				if (solved.has_value()) {
					circumcenter_rel               = solved->solution;
					const Eigen::Vector3d scaled_w = solved->inverse.transpose() * circumcenter_rel;
					barycentric_123                = Eigen::Vector3d(
						scaled_w[0] / len_01,
						scaled_w[1] / len_02,
						scaled_w[2] / len_03
					);
					solved_circumsphere = true;
				}
			} else {
				// In ambient dimension d >= 4, solve for the circumcenter inside
				// the 3D affine span via the 3x3 unit-edge Gram matrix.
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
				if (coeffs.has_value()) {
					circumcenter_rel =
						((*coeffs)[0] * unit_1) + ((*coeffs)[1] * unit_2) + ((*coeffs)[2] * unit_3);
					barycentric_123 = Eigen::Vector3d(
						(*coeffs)[0] / len_01,
						(*coeffs)[1] / len_02,
						(*coeffs)[2] / len_03
					);
					solved_circumsphere = true;
				}
			}

			if (solved_circumsphere && circumcenter_rel.allFinite() &&
			    barycentric_123.allFinite()) {
				const double barycentric_0 =
					1.0 - barycentric_123[0] - barycentric_123[1] - barycentric_123[2];
				const double min_barycentric = std::min(
					{barycentric_0, barycentric_123[0], barycentric_123[1], barycentric_123[2]}
				);
				if (min_barycentric > MINIBALL_AMBIGUITY_TOL) {
					const double sq_radius = circumcenter_rel.squaredNorm();
					const double dist_sq_1 = (circumcenter_rel - edge_01).squaredNorm();
					const double dist_sq_2 = (circumcenter_rel - edge_02).squaredNorm();
					const double dist_sq_3 = (circumcenter_rel - edge_03).squaredNorm();
					const double scale     = std::max({sq_radius, dist_sq_1, dist_sq_2, dist_sq_3});
					if (std::isfinite(sq_radius) && std::isfinite(dist_sq_1) &&
					    std::isfinite(dist_sq_2) && std::isfinite(dist_sq_3) &&
					    std::abs(dist_sq_1 - sq_radius) <= MINIBALL_RESIDUAL_TOL * scale &&
					    std::abs(dist_sq_2 - sq_radius) <= MINIBALL_RESIDUAL_TOL * scale &&
					    std::abs(dist_sq_3 - sq_radius) <= MINIBALL_RESIDUAL_TOL * scale) {
						return std::make_pair(circumcenter_rel, sq_radius);
					}
					return std::nullopt;
				}
				if (min_barycentric >= -MINIBALL_AMBIGUITY_TOL) {
					// Circumcenter lies near a facet plane (co-spherical / near-
					// boundary configuration); defer to exact fallback.
					return std::nullopt;
				}
			}
		}
	}

	// Step 3: Test all four triangular faces (a < b < c) for a 3-point support.
	constexpr std::array<std::array<int, 4>, 4> face_table = {
		{{0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 3, 1}, {1, 2, 3, 0}}
	};
	for (const auto& [idx_a, idx_b, idx_c, idx_opp]: face_table) {
		const double sq_ab             = edge_sq[idx_a][idx_b];
		const double sq_ac             = edge_sq[idx_a][idx_c];
		const double sq_bc             = edge_sq[idx_b][idx_c];
		const double face_sq_perimeter = sq_ab + sq_ac + sq_bc;
		const double face_max_edge_sq  = std::max({sq_ab, sq_ac, sq_bc});
		const double obtuseness_margin = (2.0 * face_max_edge_sq) - face_sq_perimeter;
		if (obtuseness_margin > MINIBALL_AMBIGUITY_TOL * face_sq_perimeter) {
			// A strictly obtuse face has a 2-point MEB, which was already ruled
			// out by Step 1.
			continue;
		}
		if (obtuseness_margin >= -MINIBALL_AMBIGUITY_TOL * face_sq_perimeter) {
			// Near-right-angled face: defer to exact fallback to avoid boundary
			// ambiguity.
			return std::nullopt;
		}

		const VecD& vert_a    = vertices[static_cast<size_t>(idx_a)];
		const auto  face_ball = detail::certified_acute_triangle_circumcircle<Dim>(
			vert_a,
			vertices[static_cast<size_t>(idx_b)],
			vertices[static_cast<size_t>(idx_c)],
			sq_ab,
			sq_ac
		);
		if (!face_ball.has_value()) {
			return std::nullopt;
		}
		const auto& [face_center_rel, face_sq_radius] = *face_ball;
		const double dist_sq_opp =
			((vertices[static_cast<size_t>(idx_opp)] - vert_a) - face_center_rel).squaredNorm();
		if (!std::isfinite(dist_sq_opp)) {
			return std::nullopt;
		}
		const double opp_scale = std::max(face_sq_radius, dist_sq_opp);
		if (dist_sq_opp < face_sq_radius - (MINIBALL_AMBIGUITY_TOL * opp_scale)) {
			VecD center_rel = (vert_a - p0) + face_center_rel;
			if (!center_rel.allFinite()) {
				return std::nullopt;
			}
			return std::make_pair(std::move(center_rel), face_sq_radius);
		}
		if (dist_sq_opp <= face_sq_radius + (MINIBALL_AMBIGUITY_TOL * opp_scale)) {
			return std::nullopt;
		}
	}

	return std::nullopt;
}

}  // namespace chalc::geometry
