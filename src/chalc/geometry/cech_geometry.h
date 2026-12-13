#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <utility>

namespace chalc::geometry {

// Numerical tolerances matching ConstrainedMiniballSolver's certified double-precision fast path.
inline constexpr double MB_AMBIG_TOL = 1e-9;
inline constexpr double MB_RES_TOL   = 1e-10;
inline constexpr double MB_COND_TOL  = 1e-7;
inline constexpr double MB_GRAM_TOL  = 1e-12;
inline constexpr double MB_ABS_PAD   = 1e-15;

// Result of a certified 3x3 unit-row linear solve U * x = r, returning both the solution vector
// and the exact cofactor inverse U^{-1} (reused e.g. to compute 4-point barycentric coordinates).
struct Solve3x3Result {
	Eigen::Vector3d x;
	Eigen::Matrix3d inv;
};

// Solve a 2x2 symmetric positive-definite Gram system:
//     [ g11  g12 ] [ a1 ] = [ rhs1 ]
//     [ g12  g22 ] [ a2 ]   [ rhs2 ]
// using a scale-invariant condition-number gate det > det_tol * lambda_max^2.
// Shared by 1-parameter 3-point/4-point miniballs, 1-parameter monochromatic triangles,
// and multiparameter Delaunay--Cech triple-sphere intersection queries.
[[nodiscard]]
inline auto solve_gram_2x2(
	const double g11,
	const double g12,
	const double g22,
	const double rhs1,
	const double rhs2,
	const double det_tol = MB_GRAM_TOL
) noexcept -> std::optional<std::pair<double, double>> {
	const double det        = g11 * g22 - g12 * g12;
	const double lambda_max = 0.5 * (g11 + g22 + std::hypot(g11 - g22, 2.0 * g12));
	if (!std::isfinite(det) || !std::isfinite(lambda_max) || !(lambda_max > 0.0) ||
	    det <= det_tol * lambda_max * lambda_max) {
		return std::nullopt;
	}
	const double a1 = (g22 * rhs1 - g12 * rhs2) / det;
	const double a2 = (-g12 * rhs1 + g11 * rhs2) / det;
	if (!std::isfinite(a1) || !std::isfinite(a2)) {
		return std::nullopt;
	}
	return std::make_pair(a1, a2);
}

// Solve a 2x2 row-equilibrated linear system with unit-norm rows u0, u1:
//     u0^T x = rhs0,  u1^T x = rhs1.
// Certifies conditioning via |det| > det_tol and verifies the relative residual.
[[nodiscard]]
inline auto solve_2x2_unit_rows(
	const Eigen::Vector2d& u0,
	const Eigen::Vector2d& u1,
	const double           rhs0,
	const double           rhs1,
	const double           det_tol = MB_COND_TOL
) noexcept -> std::optional<Eigen::Vector2d> {
	const double det = u0[0] * u1[1] - u0[1] * u1[0];
	if (!std::isfinite(det) || std::abs(det) <= det_tol) {
		return std::nullopt;
	}
	const Eigen::Vector2d x(
		(rhs0 * u1[1] - u0[1] * rhs1) / det,
		(u0[0] * rhs1 - rhs0 * u1[0]) / det
	);
	if (!x.allFinite()) {
		return std::nullopt;
	}
	const double res_norm = std::hypot(u0.dot(x) - rhs0, u1.dot(x) - rhs1);
	const double scale    = std::sqrt(2.0) * x.norm() + std::hypot(rhs0, rhs1) + MB_ABS_PAD;
	if (!std::isfinite(res_norm) || res_norm > MB_RES_TOL * scale) {
		return std::nullopt;
	}
	return x;
}

// Solve a 3x3 row-equilibrated linear system U * x = r where each row of U has unit Euclidean
// norm, using exact cross-product cofactors on the stack.
// For unit-norm rows, |det(U)| = sigma_1 * sigma_2 * sigma_3 with sigma_1, sigma_2 <= sqrt(3),
// so |det(U)| > det_tol bounds the condition number by 3*sqrt(3) / det_tol.
[[nodiscard]]
inline auto solve_3x3_unit_rows(
	const Eigen::Matrix3d& U,
	const Eigen::Vector3d& r,
	const double           det_tol = MB_COND_TOL
) noexcept -> std::optional<Solve3x3Result> {
	const Eigen::Vector3d r0  = U.row(0).transpose();
	const Eigen::Vector3d r1  = U.row(1).transpose();
	const Eigen::Vector3d r2  = U.row(2).transpose();
	const Eigen::Vector3d c0  = r1.cross(r2);
	const Eigen::Vector3d c1  = r2.cross(r0);
	const Eigen::Vector3d c2  = r0.cross(r1);
	const double          det = r0.dot(c0);
	if (!std::isfinite(det) || std::abs(det) <= det_tol) {
		return std::nullopt;
	}
	const double          inv_det = 1.0 / det;
	const Eigen::Vector3d x       = (r[0] * c0 + r[1] * c1 + r[2] * c2) * inv_det;
	if (!x.allFinite()) {
		return std::nullopt;
	}
	const double res_norm = (U * x - r).norm();
	const double scale    = std::sqrt(3.0) * x.norm() + r.norm() + MB_ABS_PAD;
	if (!std::isfinite(res_norm) || res_norm > MB_RES_TOL * scale) {
		return std::nullopt;
	}
	Eigen::Matrix3d inv;
	inv.col(0) = c0 * inv_det;
	inv.col(1) = c1 * inv_det;
	inv.col(2) = c2 * inv_det;
	return Solve3x3Result{.x = x, .inv = inv};
}

// Solve a 3x3 symmetric positive-definite unit-diagonal Gram system G * lam = r.
[[nodiscard]]
inline auto solve_3x3_sym_unit_gram(
	const Eigen::Matrix3d& G,
	const Eigen::Vector3d& r,
	const double           det_tol = MB_GRAM_TOL
) noexcept -> std::optional<Eigen::Vector3d> {
	const Eigen::Vector3d g0  = G.col(0);
	const Eigen::Vector3d g1  = G.col(1);
	const Eigen::Vector3d g2  = G.col(2);
	const Eigen::Vector3d c0  = g1.cross(g2);
	const Eigen::Vector3d c1  = g2.cross(g0);
	const Eigen::Vector3d c2  = g0.cross(g1);
	const double          det = g0.dot(c0);
	if (!std::isfinite(det) || det <= det_tol) {
		return std::nullopt;
	}
	const Eigen::Vector3d lam = (r[0] * c0 + r[1] * c1 + r[2] * c2) / det;
	if (!lam.allFinite()) {
		return std::nullopt;
	}
	const double res_norm = (G * lam - r).norm();
	const double scale    = 3.0 * lam.norm() + r.norm() + MB_ABS_PAD;
	if (!std::isfinite(res_norm) || res_norm > MB_RES_TOL * scale) {
		return std::nullopt;
	}
	return lam;
}

// Solve for the circumcenter (relative to anchor a) of 3 points {a, a + u, a + v} using
// row-equilibrated unit vectors u_hat = u / ||u||, v_hat = v / ||v|| so the determinant
// det = 1 - (u_hat . v_hat)^2 = sin^2(theta) is completely invariant to edge-length ratios.
// Returns {c_rel, alpha, beta} where c_rel = alpha * u + beta * v.
template <int Dim> struct Circum2VecResult {
	Eigen::Matrix<double, Dim, 1> c_rel;
	double                        alpha{0.0};
	double                        beta{0.0};
};

template <int Dim>
[[nodiscard]]
inline auto solve_2vec_circumcenter_double(
	const Eigen::Matrix<double, Dim, 1>& u,
	const Eigen::Matrix<double, Dim, 1>& v,
	const double                         u_sq,
	const double                         v_sq
) -> std::optional<Circum2VecResult<Dim>> {
	using VecD      = Eigen::Matrix<double, Dim, 1>;
	const double nu = std::sqrt(u_sq);
	const double nv = std::sqrt(v_sq);
	if (!std::isfinite(nu) || !std::isfinite(nv) || !(nu > 0.0) || !(nv > 0.0)) {
		return std::nullopt;
	}
	const VecD   uh  = u / nu;
	const VecD   vh  = v / nv;
	const double g   = uh.dot(vh);
	const double det = (1.0 - g) * (1.0 + g);
	if (!std::isfinite(g) || !std::isfinite(det) || det <= MB_GRAM_TOL) {
		return std::nullopt;
	}
	const double rhs_u = 0.5 * nu;
	const double rhs_v = 0.5 * nv;
	const double lam1  = (rhs_u - g * rhs_v) / det;
	const double lam2  = (rhs_v - g * rhs_u) / det;
	const double alpha = lam1 / nu;
	const double beta  = lam2 / nv;
	const VecD   c_rel = lam1 * uh + lam2 * vh;
	if (!std::isfinite(alpha) || !std::isfinite(beta) || !c_rel.allFinite()) {
		return std::nullopt;
	}
	return Circum2VecResult<Dim>{.c_rel = c_rel, .alpha = alpha, .beta = beta};
}

// Certified closed-form minimum enclosing ball of 3 points {p0, p1, p2} in R^d.
// Takes raw point coordinates so all 3 edge vectors (p1-p0, p2-p0, p2-p1) are computed directly
// without intermediate subtraction rounding, ensuring bitwise consistency with 1-simplex edge
// lengths and zero far-from-origin cancellation. Returns {centre_rel_to_p0, sq_radius}.
template <int Dim>
[[nodiscard]]
inline auto miniball_3pts_double(
	const Eigen::Matrix<double, Dim, 1>& p0,
	const Eigen::Matrix<double, Dim, 1>& p1,
	const Eigen::Matrix<double, Dim, 1>& p2
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const VecD   u  = p1 - p0;
	const VecD   v  = p2 - p0;
	const VecD   w  = p2 - p1;
	const double a2 = u.squaredNorm();
	const double b2 = v.squaredNorm();
	const double c2 = w.squaredNorm();
	if (!std::isfinite(a2) || !std::isfinite(b2) || !std::isfinite(c2) || !(a2 > 0.0) ||
	    !(b2 > 0.0) || !(c2 > 0.0)) {
		return std::nullopt;
	}

	const double sum_e2 = a2 + b2 + c2;
	const double max_e2 = std::max({a2, b2, c2});
	if (!std::isfinite(sum_e2)) {
		return std::nullopt;
	}

	// Triangle is obtuse iff 2 * max_e2 > sum_e2, acute iff 2 * max_e2 < sum_e2.
	const double margin = 2.0 * max_e2 - sum_e2;
	if (margin > MB_AMBIG_TOL * sum_e2) {
		VecD   centre;
		double sq_radius = 0.25 * max_e2;
		if (a2 == max_e2) {
			centre = 0.5 * u;
		} else if (b2 == max_e2) {
			centre = 0.5 * v;
		} else {
			centre = u + 0.5 * w;
		}
		if (!centre.allFinite() || !std::isfinite(sq_radius)) {
			return std::nullopt;
		}
		return std::make_pair(std::move(centre), sq_radius);
	}

	if (margin < -MB_AMBIG_TOL * sum_e2) {
		const auto sol = solve_2vec_circumcenter_double<Dim>(u, v, a2, b2);
		if (!sol.has_value()) {
			return std::nullopt;
		}
		if (!(sol->alpha > MB_AMBIG_TOL && sol->beta > MB_AMBIG_TOL &&
		      sol->alpha + sol->beta < 1.0 - MB_AMBIG_TOL)) {
			return std::nullopt;
		}
		const VecD&  centre = sol->c_rel;
		const double r2     = centre.squaredNorm();
		if (!std::isfinite(r2)) {
			return std::nullopt;
		}
		const double d1    = (centre - u).squaredNorm();
		const double d2    = (centre - v).squaredNorm();
		const double scale = std::max({r2, d1, d2, MB_ABS_PAD});
		if (!std::isfinite(d1) || !std::isfinite(d2) || std::abs(d1 - r2) > MB_RES_TOL * scale ||
		    std::abs(d2 - r2) > MB_RES_TOL * scale) {
			return std::nullopt;
		}
		return std::make_pair(centre, r2);
	}

	// Near-right-angled triangle: defer to exact fallback.
	return std::nullopt;
}

// Certified closed-form minimum enclosing ball of 4 points {p0, p1, p2, p3} in R^d (d >= 3).
// Computes every edge and face vector directly from raw point coordinates so face/edge-supported
// radii are bitwise identical to miniball_3pts_double and edge_half_length_double (preventing
// spurious 1-ULP monotonicity inversions). Returns {centre_rel_to_p0, sq_radius}.
template <int Dim>
[[nodiscard]]
inline auto miniball_4pts_double(
	const Eigen::Matrix<double, Dim, 1>& p0,
	const Eigen::Matrix<double, Dim, 1>& p1,
	const Eigen::Matrix<double, Dim, 1>& p2,
	const Eigen::Matrix<double, Dim, 1>& p3
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const std::array<VecD, 4> pts = {p0, p1, p2, p3};

	// Compute all 6 pairwise squared edge lengths directly from raw points and track longest edge.
	double d2[4][4] = {};
	int    ei       = 0;
	int    ej       = 1;
	double max_d2   = -1.0;
	for (int i = 0; i < 4; ++i) {
		for (int j = i + 1; j < 4; ++j) {
			const double val =
				(pts[static_cast<size_t>(j)] - pts[static_cast<size_t>(i)]).squaredNorm();
			if (!std::isfinite(val) || !(val > 0.0)) {
				return std::nullopt;
			}
			d2[i][j] = val;
			d2[j][i] = val;
			if (val > max_d2) {
				max_d2 = val;
				ei     = i;
				ej     = j;
			}
		}
	}

	// 1. Longest-edge 2-point support test (only a longest edge can enclose all 4 points).
	{
		int k1 = -1;
		int k2 = -1;
		for (int k = 0; k < 4; ++k) {
			if (k != ei && k != ej) {
				if (k1 < 0) {
					k1 = k;
				} else {
					k2 = k;
				}
			}
		}
		const VecD half_edge = 0.5 * (pts[static_cast<size_t>(ej)] - pts[static_cast<size_t>(ei)]);
		const double r2      = 0.25 * max_d2;
		const double dk1 =
			((pts[static_cast<size_t>(k1)] - pts[static_cast<size_t>(ei)]) - half_edge)
				.squaredNorm();
		const double dk2 =
			((pts[static_cast<size_t>(k2)] - pts[static_cast<size_t>(ei)]) - half_edge)
				.squaredNorm();
		if (!half_edge.allFinite() || !std::isfinite(r2) || !std::isfinite(dk1) ||
		    !std::isfinite(dk2)) {
			return std::nullopt;
		}
		const double s1 = std::max({r2, dk1, MB_ABS_PAD});
		const double s2 = std::max({r2, dk2, MB_ABS_PAD});
		if (dk1 < r2 - MB_AMBIG_TOL * s1 && dk2 < r2 - MB_AMBIG_TOL * s2) {
			const VecD centre_rel = (pts[static_cast<size_t>(ei)] - p0) + half_edge;
			if (!centre_rel.allFinite()) {
				return std::nullopt;
			}
			return std::make_pair(centre_rel, r2);
		}
		if (dk1 <= r2 + MB_AMBIG_TOL * s1 && dk2 <= r2 + MB_AMBIG_TOL * s2) {
			// At least one remaining vertex lies in the ambiguity band around the diametral ball.
			return std::nullopt;
		}
	}

	// 2. 4-point circumsphere test (immediate KKT certification when circumcenter is strictly
	// inside the tetrahedron). If nearly coplanar, fall through to Step 3 (3-point faces).
	{
		const VecD   u1 = p1 - p0;
		const VecD   u2 = p2 - p0;
		const VecD   u3 = p3 - p0;
		const double n1 = std::sqrt(d2[0][1]);
		const double n2 = std::sqrt(d2[0][2]);
		const double n3 = std::sqrt(d2[0][3]);
		if (std::isfinite(n1) && std::isfinite(n2) && std::isfinite(n3) && n1 > 0.0 && n2 > 0.0 &&
		    n3 > 0.0) {
			VecD            centre;
			Eigen::Vector3d mu_123;
			bool            got_circum = false;
			if constexpr (Dim == 3) {
				Eigen::Matrix3d U;
				U.row(0) = (u1 / n1).transpose();
				U.row(1) = (u2 / n2).transpose();
				U.row(2) = (u3 / n3).transpose();
				const Eigen::Vector3d rhs(0.5 * n1, 0.5 * n2, 0.5 * n3);
				const auto            sol = solve_3x3_unit_rows(U, rhs, MB_COND_TOL);
				if (sol.has_value()) {
					centre                          = sol->x;
					const Eigen::Vector3d scaled_mu = sol->inv.transpose() * centre;
					mu_123 =
						Eigen::Vector3d(scaled_mu[0] / n1, scaled_mu[1] / n2, scaled_mu[2] / n3);
					got_circum = true;
				}
			} else {
				const VecD      eh1 = u1 / n1;
				const VecD      eh2 = u2 / n2;
				const VecD      eh3 = u3 / n3;
				Eigen::Matrix3d G;
				G(0, 0) = 1.0;
				G(1, 1) = 1.0;
				G(2, 2) = 1.0;
				G(0, 1) = G(1, 0) = eh1.dot(eh2);
				G(0, 2) = G(2, 0) = eh1.dot(eh3);
				G(1, 2) = G(2, 1) = eh2.dot(eh3);
				const Eigen::Vector3d rhs(0.5 * n1, 0.5 * n2, 0.5 * n3);
				const auto            lam = solve_3x3_sym_unit_gram(G, rhs, MB_GRAM_TOL);
				if (lam.has_value()) {
					centre     = (*lam)[0] * eh1 + (*lam)[1] * eh2 + (*lam)[2] * eh3;
					mu_123     = Eigen::Vector3d((*lam)[0] / n1, (*lam)[1] / n2, (*lam)[2] / n3);
					got_circum = true;
				}
			}
			if (got_circum && centre.allFinite() && mu_123.allFinite()) {
				const double mu0    = 1.0 - mu_123[0] - mu_123[1] - mu_123[2];
				const double min_mu = std::min({mu0, mu_123[0], mu_123[1], mu_123[2]});
				if (min_mu > MB_AMBIG_TOL) {
					const double r2    = centre.squaredNorm();
					const double r1_sq = (centre - u1).squaredNorm();
					const double r2_sq = (centre - u2).squaredNorm();
					const double r3_sq = (centre - u3).squaredNorm();
					const double scale = std::max({r2, r1_sq, r2_sq, r3_sq, MB_ABS_PAD});
					if (std::isfinite(r2) && std::isfinite(r1_sq) && std::isfinite(r2_sq) &&
					    std::isfinite(r3_sq) && std::abs(r1_sq - r2) <= MB_RES_TOL * scale &&
					    std::abs(r2_sq - r2) <= MB_RES_TOL * scale &&
					    std::abs(r3_sq - r2) <= MB_RES_TOL * scale) {
						return std::make_pair(centre, r2);
					}
					return std::nullopt;
				}
				if (min_mu >= -MB_AMBIG_TOL) {
					// Circumcenter lies near a facet plane (co-spherical / near-boundary);
					// defer to exact fallback.
					return std::nullopt;
				}
			}
		}
	}

	// 3. Acute 3-point face supports (4 faces), using ascending vertex indices a < b < c_idx so
	//    c_rel and r2 are bitwise identical to miniball_3pts_double(pts[a], pts[b], pts[c_idx]).
	constexpr std::array<std::array<int, 4>, 4> faces = {
		{{0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 3, 1}, {1, 2, 3, 0}}
	};
	for (const auto& [a, b, c_idx, opp]: faces) {
		const double fa2     = d2[a][b];
		const double fb2     = d2[a][c_idx];
		const double fc2     = d2[b][c_idx];
		const double fsum    = fa2 + fb2 + fc2;
		const double fmax    = std::max({fa2, fb2, fc2});
		const double fmargin = 2.0 * fmax - fsum;
		if (fmargin > MB_AMBIG_TOL * fsum) {
			// Strictly obtuse face cannot be a minimal 3-point support.
			continue;
		}
		if (fmargin >= -MB_AMBIG_TOL * fsum) {
			// Near-right-angled face: defer to exact fallback to avoid boundary ambiguity.
			return std::nullopt;
		}
		const VecD fu  = pts[static_cast<size_t>(b)] - pts[static_cast<size_t>(a)];
		const VecD fv  = pts[static_cast<size_t>(c_idx)] - pts[static_cast<size_t>(a)];
		const auto sol = solve_2vec_circumcenter_double<Dim>(fu, fv, fa2, fb2);
		if (!sol.has_value()) {
			return std::nullopt;
		}
		if (!(sol->alpha > MB_AMBIG_TOL && sol->beta > MB_AMBIG_TOL &&
		      sol->alpha + sol->beta < 1.0 - MB_AMBIG_TOL)) {
			return std::nullopt;
		}
		const VecD&  c_rel = sol->c_rel;
		const double r2    = c_rel.squaredNorm();
		if (!std::isfinite(r2)) {
			return std::nullopt;
		}
		const double rb2   = (c_rel - fu).squaredNorm();
		const double rc2   = (c_rel - fv).squaredNorm();
		const double scale = std::max({r2, rb2, rc2, MB_ABS_PAD});
		if (!std::isfinite(rb2) || !std::isfinite(rc2) || std::abs(rb2 - r2) > MB_RES_TOL * scale ||
		    std::abs(rc2 - r2) > MB_RES_TOL * scale) {
			return std::nullopt;
		}
		const double d_opp =
			((pts[static_cast<size_t>(opp)] - pts[static_cast<size_t>(a)]) - c_rel).squaredNorm();
		const double opp_scale = std::max({r2, d_opp, MB_ABS_PAD});
		if (!std::isfinite(d_opp)) {
			return std::nullopt;
		}
		if (d_opp < r2 - MB_AMBIG_TOL * opp_scale) {
			const VecD centre_rel = (pts[static_cast<size_t>(a)] - p0) + c_rel;
			if (!centre_rel.allFinite()) {
				return std::nullopt;
			}
			return std::make_pair(centre_rel, r2);
		}
		if (d_opp <= r2 + MB_AMBIG_TOL * opp_scale) {
			return std::nullopt;
		}
	}

	return std::nullopt;
}

}  // namespace chalc::geometry
