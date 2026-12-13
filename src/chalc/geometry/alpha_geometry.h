#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <array>
#include <bit>
#include <chalc/geometry/cech_geometry.h>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace chalc::geometry {

// Result of solving an affine equality system {y in R^d : eq_a * y = eq_b}.
struct AffineSubspaceSolution {
	int                            rank{0};
	Eigen::VectorXd                y0;
	std::optional<Eigen::MatrixXd> q_basis;  // shape (d, d - rank), nullopt when rank == d
};

// Closed-form affine subspace solver for unit-normal equality constraints eq_a * y = eq_b in
// low ambient dimensions, avoiding Eigen::JacobiSVD (which has no small-matrix fast paths).
// Handles:
//   - 0 rows in any dimension d,
//   - 1 unit-normal row in 2D or 3D,
//   - 2 unit-normal rows in 2D (rank-2 unique point) or 3D (rank-2 line),
//   - 3 unit-normal rows in 3D (rank-3 unique point).
// Returns std::nullopt when ill-conditioned or outside the covered shapes so callers can fall
// back to full SVD. `gram_det_tol` is the squared-determinant cutoff (e.g. 1e-12); linear
// determinant cutoffs use sqrt(gram_det_tol).
[[nodiscard]]
inline auto solve_affine_subspace_closed_form(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	const int                                ambient_dim,
	const double                             gram_det_tol = MB_GRAM_TOL
) -> std::optional<AffineSubspaceSolution> {
	const Eigen::Index num_rows = eq_a.rows();
	if (num_rows == 0) {
		return AffineSubspaceSolution{
			.rank    = 0,
			.y0      = Eigen::VectorXd::Zero(ambient_dim),
			.q_basis = Eigen::MatrixXd::Identity(ambient_dim, ambient_dim),
		};
	}

	const double lin_det_tol = std::sqrt(gram_det_tol);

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

	if (num_rows == 2 && ambient_dim == 2) {
		const Eigen::Vector2d a0  = eq_a.row(0).transpose();
		const Eigen::Vector2d a1  = eq_a.row(1).transpose();
		const auto            sol = solve_2x2_unit_rows(a0, a1, eq_b[0], eq_b[1], lin_det_tol);
		if (sol.has_value()) {
			return AffineSubspaceSolution{.rank = 2, .y0 = *sol, .q_basis = std::nullopt};
		}
		return std::nullopt;
	}

	if (num_rows == 2 && ambient_dim == 3) {
		const Eigen::Vector3d a0       = eq_a.row(0).transpose();
		const Eigen::Vector3d a1       = eq_a.row(1).transpose();
		const double          gram_dot = a0.dot(a1);
		const double          gram_det = 1.0 - gram_dot * gram_dot;
		if (gram_det > gram_det_tol) {
			const double          b0 = eq_b[0];
			const double          b1 = eq_b[1];
			const Eigen::Vector3d y0 =
				((b0 - gram_dot * b1) / gram_det) * a0 + ((b1 - gram_dot * b0) / gram_det) * a1;
			Eigen::MatrixXd q_basis(3, 1);
			q_basis.col(0) = a0.cross(a1) / std::sqrt(gram_det);
			return AffineSubspaceSolution{.rank = 2, .y0 = y0, .q_basis = std::move(q_basis)};
		}
		return std::nullopt;
	}

	if (num_rows == 3 && ambient_dim == 3) {
		const Eigen::Matrix3d U   = eq_a;
		const Eigen::Vector3d rhs = eq_b;
		const auto            sol = solve_3x3_unit_rows(U, rhs, lin_det_tol);
		if (sol.has_value()) {
			return AffineSubspaceSolution{.rank = 3, .y0 = sol->x, .q_basis = std::nullopt};
		}
	}

	return std::nullopt;
}

namespace detail {

// Minimize F(s) = max_{j=0..k-1} ((s - a[j])^2 + h2[j]) over s in R.
// Because F(s) is strictly convex and piecewise quadratic with equal curvature, the unique global
// minimizer is attained either at a parabola vertex a[j] or at a pairwise crossing s_{ij}.
template <size_t MaxK>
[[nodiscard]]
inline auto solve_miniball_1d_parabolas(
	const std::array<double, MaxK>& a,
	const std::array<double, MaxK>& h2,
	const size_t                    k,
	const double                    scale
) noexcept -> std::optional<double> {
	if (k == 1) {
		return a[0];
	}
	if (k == 2) {
		const double da = a[1] - a[0];
		const double d2 = da * da;
		if (d2 + h2[1] <= h2[0]) {
			return a[0];
		}
		if (d2 + h2[0] <= h2[1]) {
			return a[1];
		}
		if (std::abs(da) <= MB_COND_TOL * scale) {
			return std::nullopt;
		}
		const double s_star = 0.5 * (a[0] + a[1]) + 0.5 * (h2[1] - h2[0]) / da;
		if (!std::isfinite(s_star)) {
			return std::nullopt;
		}
		return s_star;
	}

	auto eval_F = [&](const double s) noexcept -> double {
		double val = 0.0;
		for (size_t m = 0; m < k; ++m) {
			const double ds = s - a[m];
			val             = std::max(val, ds * ds + h2[m]);
		}
		return val;
	};

	double best_s  = a[0];
	double best_r2 = eval_F(a[0]);
	for (size_t j = 1; j < k; ++j) {
		const double val = eval_F(a[j]);
		if (val < best_r2) {
			best_r2 = val;
			best_s  = a[j];
		}
	}

	for (size_t i = 0; i < k; ++i) {
		for (size_t j = i + 1; j < k; ++j) {
			const double da = a[j] - a[i];
			const double d2 = da * da;
			if (d2 + h2[j] <= h2[i] || d2 + h2[i] <= h2[j]) {
				continue;
			}
			if (std::abs(da) <= MB_COND_TOL * scale) {
				return std::nullopt;
			}
			const double s_ij = 0.5 * (a[i] + a[j]) + 0.5 * (h2[j] - h2[i]) / da;
			if (!std::isfinite(s_ij)) {
				return std::nullopt;
			}
			const double val = eval_F(s_ij);
			if (val < best_r2) {
				best_r2 = val;
				best_s  = s_ij;
			}
		}
	}

	if (!std::isfinite(best_s) || !std::isfinite(best_r2)) {
		return std::nullopt;
	}
	return best_s;
}

// Closed-form weighted 3-point miniball on a 2D plane {c in R^3 : n^T c = b0}:
//     min_{c : n^T c = b0} max_{j=0,1,2} (||c - p[j]||^2 + h2[j]),
// where p[j] already lie on the plane. Returns {c, sq_radius} only when KKT-certified with
// relative ambiguity margin MB_AMBIG_TOL.
[[nodiscard]]
inline auto solve_weighted_miniball_3pts_on_plane_3d(
	const Eigen::Vector3d&                n,
	const double                          b0,
	const std::array<Eigen::Vector3d, 3>& p,
	const std::array<double, 3>&          h2
) noexcept -> std::optional<std::pair<Eigen::Vector3d, double>> {
	auto f_val = [&](const size_t j, const Eigen::Vector3d& c) noexcept -> double {
		return (c - p[j]).squaredNorm() + h2[j];
	};

	// 1. Single-point supports c = p[j].
	for (size_t j = 0; j < 3; ++j) {
		const size_t i1 = (j + 1) % 3;
		const size_t i2 = (j + 2) % 3;
		const double r2 = h2[j];
		const double v1 = f_val(i1, p[j]);
		const double v2 = f_val(i2, p[j]);
		if (!std::isfinite(r2) || !std::isfinite(v1) || !std::isfinite(v2)) {
			return std::nullopt;
		}
		const double s1 = std::max({r2, v1, MB_ABS_PAD});
		const double s2 = std::max({r2, v2, MB_ABS_PAD});
		if (v1 < r2 - MB_AMBIG_TOL * s1 && v2 < r2 - MB_AMBIG_TOL * s2) {
			return std::make_pair(p[j], r2);
		}
		if (v1 <= r2 + MB_AMBIG_TOL * s1 && v2 <= r2 + MB_AMBIG_TOL * s2) {
			return std::nullopt;
		}
	}

	// 2. Pairwise 2-point supports on the segment joining p[i] and p[j].
	constexpr std::array<std::array<size_t, 3>, 3> pairs = {
		{{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}
	};
	for (const auto& [i, j, m]: pairs) {
		const Eigen::Vector3d diff = p[j] - p[i];
		const double          d2   = diff.squaredNorm();
		if (!std::isfinite(d2)) {
			return std::nullopt;
		}
		if (d2 + h2[j] <= h2[i] || d2 + h2[i] <= h2[j]) {
			continue;
		}
		const double scale_ij =
			std::max({std::sqrt(d2), std::sqrt(h2[i]), std::sqrt(h2[j]), MB_ABS_PAD});
		if (d2 <= (MB_COND_TOL * scale_ij) * (MB_COND_TOL * scale_ij)) {
			return std::nullopt;
		}
		const double          t    = 0.5 + 0.5 * (h2[j] - h2[i]) / d2;
		const Eigen::Vector3d c_ij = p[i] + t * diff;
		const double          r2   = t * t * d2 + h2[i];
		const double          vm   = f_val(m, c_ij);
		if (!c_ij.allFinite() || !std::isfinite(r2) || !std::isfinite(vm)) {
			return std::nullopt;
		}
		const double s_m = std::max({r2, vm, MB_ABS_PAD});
		if (vm < r2 - MB_AMBIG_TOL * s_m) {
			return std::make_pair(c_ij, r2);
		}
		if (vm <= r2 + MB_AMBIG_TOL * s_m) {
			return std::nullopt;
		}
	}

	// 3. 3-point weighted circumcenter (power center) in the plane:
	//     n^T c = b0
	//     (p[1] - p[0])^T c = 0.5 * ((p[1] - p[0]) . (p[1] + p[0]) + (h2[1] - h2[0]))
	//     (p[2] - p[0])^T c = 0.5 * ((p[2] - p[0]) . (p[2] + p[0]) + (h2[2] - h2[0]))
	const Eigen::Vector3d e1 = p[1] - p[0];
	const Eigen::Vector3d e2 = p[2] - p[0];
	const double          n1 = e1.norm();
	const double          n2 = e2.norm();
	if (!std::isfinite(n1) || !std::isfinite(n2) || !(n1 > 0.0) || !(n2 > 0.0)) {
		return std::nullopt;
	}
	Eigen::Matrix3d U;
	U.row(0) = n.transpose();
	U.row(1) = (e1 / n1).transpose();
	U.row(2) = (e2 / n2).transpose();
	const Eigen::Vector3d rhs(
		b0,
		0.5 * (e1.dot(p[1] + p[0]) + (h2[1] - h2[0])) / n1,
		0.5 * (e2.dot(p[2] + p[0]) + (h2[2] - h2[0])) / n2
	);
	const auto sol = solve_3x3_unit_rows(U, rhs, MB_COND_TOL);
	if (!sol.has_value()) {
		return std::nullopt;
	}
	const Eigen::Vector3d& c     = sol->x;
	const double           f0    = f_val(0, c);
	const double           f1    = f_val(1, c);
	const double           f2    = f_val(2, c);
	const double           scale = std::max({f0, f1, f2, MB_ABS_PAD});
	if (!std::isfinite(f0) || !std::isfinite(f1) || !std::isfinite(f2) ||
	    std::abs(f1 - f0) > MB_RES_TOL * scale || std::abs(f2 - f0) > MB_RES_TOL * scale) {
		return std::nullopt;
	}

	// KKT certificate: c must lie strictly inside conv(p[0], p[1], p[2]).
	const Eigen::Vector3d delta = c - p[0];
	const auto            bary  = solve_gram_2x2(
		e1.squaredNorm(),
		e1.dot(e2),
		e2.squaredNorm(),
		delta.dot(e1),
		delta.dot(e2),
		MB_GRAM_TOL
	);
	if (!bary.has_value()) {
		return std::nullopt;
	}
	const auto [lam1, lam2] = *bary;
	const double lam0       = 1.0 - lam1 - lam2;
	if (std::min({lam0, lam1, lam2}) > MB_AMBIG_TOL) {
		return std::make_pair(c, f0);
	}
	return std::nullopt;
}

}  // namespace detail

// Zero-allocation stack-based closed-form constrained miniball solver for 1-parameter chromatic
// alpha in double precision (given simplex vertices already translated by anchor = verts[0]).
// Covers all low-dimensional configurations:
//   - All distinct colours (r_eq == 0) with 3 or 4 vertices -> unconstrained miniball_3pts/4pts
//   - Monochromatic triangles (k == 1, 3 vertices, any d >= 2) and tetrahedra (k == 1, 4 vertices)
//   - Zero-dimensional affine subspaces (Dim == 2 & r_eq == 2, Dim == 3 & r_eq == 3)
//   - 1D affine lines (Dim == 2 & r_eq == 1, Dim == 3 & r_eq == 2) for any number of colours k
//   - 2D bisector planes in 3D (Dim == 3 & r_eq == 1) for k == 2 and k == 3 colours
// Returns {centre_shifted, sq_radius} on success, or std::nullopt to fall back to Welzl/exact.
template <int Dim, size_t MaxColours>
[[nodiscard]]
inline auto solve_alpha_constrained_miniball_double(
	const Eigen::Matrix<double, Dim, Eigen::Dynamic>&        shifted_pts,
	const std::array<std::vector<Eigen::Index>, MaxColours>& local_verts_by_colour,
	const uint16_t                                           active_mask
) -> std::optional<std::pair<Eigen::Matrix<double, Dim, 1>, double>> {
	using VecD = Eigen::Matrix<double, Dim, 1>;

	const Eigen::Index num_pts = shifted_pts.cols();
	const size_t       k       = static_cast<size_t>(std::popcount(active_mask));
	const Eigen::Index r_eq    = num_pts - static_cast<Eigen::Index>(k);

	// 1. No equality constraints (all vertices have distinct colours): unconstrained miniball.
	if (r_eq == 0) {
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

	// 2. Monochromatic triangles/tetrahedra in general ambient dimensions (Dim == 2/3 full-rank
	//    cases are handled directly by the unit-row solvers below with better conditioning).
	if (k == 1) {
		if constexpr (Dim != 2) {
			if (num_pts == 3) {
				const VecD   u   = shifted_pts.col(1);
				const VecD   v   = shifted_pts.col(2);
				const double u2  = u.squaredNorm();
				const double v2  = v.squaredNorm();
				const auto   sol = solve_2vec_circumcenter_double<Dim>(u, v, u2, v2);
				if (!sol.has_value()) {
					return std::nullopt;
				}
				const double r2 = sol->c_rel.squaredNorm();
				if (!std::isfinite(r2)) {
					return std::nullopt;
				}
				return std::make_pair(sol->c_rel, r2);
			}
		}
		if constexpr (Dim != 3) {
			if (num_pts == 4 && shifted_pts.rows() >= 3) {
				const VecD   u1 = shifted_pts.col(1);
				const VecD   u2 = shifted_pts.col(2);
				const VecD   u3 = shifted_pts.col(3);
				const double n1 = u1.norm();
				const double n2 = u2.norm();
				const double n3 = u3.norm();
				if (!std::isfinite(n1) || !std::isfinite(n2) || !std::isfinite(n3) || !(n1 > 0.0) ||
				    !(n2 > 0.0) || !(n3 > 0.0)) {
					return std::nullopt;
				}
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
				if (!lam.has_value()) {
					return std::nullopt;
				}
				const VecD   c  = (*lam)[0] * eh1 + (*lam)[1] * eh2 + (*lam)[2] * eh3;
				const double r2 = c.squaredNorm();
				if (!c.allFinite() || !std::isfinite(r2)) {
					return std::nullopt;
				}
				return std::make_pair(c, r2);
			}
		}
	}

	if constexpr (Dim != 2 && Dim != 3) {
		return std::nullopt;
	} else {
		if (r_eq > Dim) {
			return std::nullopt;
		}
		// Extract unit-normalized bisector rows and representative local indices on the stack.
		std::array<VecD, static_cast<size_t>(Dim)>   a_rows;
		std::array<double, static_cast<size_t>(Dim)> b_rows{};
		std::array<Eigen::Index, MaxColours>         reps{};
		size_t                                       row_idx = 0;
		size_t                                       rep_idx = 0;
		for (uint16_t mask = active_mask; mask != 0U;
		     mask          = static_cast<uint16_t>(mask & static_cast<uint16_t>(mask - 1U))) {
			const auto& lv  = local_verts_by_colour[static_cast<size_t>(std::countr_zero(mask))];
			reps[rep_idx++] = lv[0];
			if (lv.size() <= 1) {
				continue;
			}
			const VecD p0 = shifted_pts.col(lv[0]);
			for (size_t m = 1; m < lv.size(); ++m) {
				const VecD   pm   = shifted_pts.col(lv[m]);
				const VecD   diff = pm - p0;
				const double nrm  = diff.norm();
				if (!std::isfinite(nrm) || !(nrm > 0.0)) {
					return std::nullopt;
				}
				const VecD   unit_a = diff / nrm;
				const double rhs_b  = 0.5 * unit_a.dot(pm + p0);
				if (!unit_a.allFinite() || !std::isfinite(rhs_b)) {
					return std::nullopt;
				}
				a_rows[row_idx]   = unit_a;
				b_rows[row_idx++] = rhs_b;
			}
		}

		// 3. Unique point in affine subspace (aff_dim == 0): r_eq == Dim.
		if (r_eq == Dim) {
			VecD c;
			if constexpr (Dim == 2) {
				const auto sol =
					solve_2x2_unit_rows(a_rows[0], a_rows[1], b_rows[0], b_rows[1], MB_COND_TOL);
				if (!sol.has_value()) {
					return std::nullopt;
				}
				c = *sol;
			} else {
				Eigen::Matrix3d U;
				U.row(0) = a_rows[0].transpose();
				U.row(1) = a_rows[1].transpose();
				U.row(2) = a_rows[2].transpose();
				const Eigen::Vector3d rhs(b_rows[0], b_rows[1], b_rows[2]);
				const auto            sol = solve_3x3_unit_rows(U, rhs, MB_COND_TOL);
				if (!sol.has_value()) {
					return std::nullopt;
				}
				c = sol->x;
			}
			double sq_radius = 0.0;
			for (size_t j = 0; j < rep_idx; ++j) {
				const double d2 = (shifted_pts.col(reps[j]) - c).squaredNorm();
				if (!std::isfinite(d2)) {
					return std::nullopt;
				}
				sq_radius = std::max(sq_radius, d2);
			}
			return std::make_pair(c, sq_radius);
		}

		// 4. 1D affine line (aff_dim == 1): r_eq == Dim - 1.
		if (r_eq == Dim - 1) {
			VecD y0;
			VecD q;
			if constexpr (Dim == 2) {
				y0 = b_rows[0] * a_rows[0];
				q  = Eigen::Vector2d(-a_rows[0][1], a_rows[0][0]);
			} else {
				const double g01  = a_rows[0].dot(a_rows[1]);
				const double gdet = 1.0 - g01 * g01;
				if (!std::isfinite(gdet) || gdet <= MB_GRAM_TOL) {
					return std::nullopt;
				}
				y0 = ((b_rows[0] - g01 * b_rows[1]) / gdet) * a_rows[0] +
				     ((b_rows[1] - g01 * b_rows[0]) / gdet) * a_rows[1];
				q  = a_rows[0].cross(a_rows[1]) / std::sqrt(gdet);
			}
			if (!y0.allFinite() || !q.allFinite()) {
				return std::nullopt;
			}

			std::array<double, MaxColours> a_proj{};
			std::array<double, MaxColours> h2{};
			double                         scale = MB_ABS_PAD;
			for (size_t j = 0; j < rep_idx; ++j) {
				const VecD   delta = shifted_pts.col(reps[j]) - y0;
				const double aj    = delta.dot(q);
				const double d2    = delta.squaredNorm();
				if (!std::isfinite(aj) || !std::isfinite(d2)) {
					return std::nullopt;
				}
				const double hj2 = std::max(0.0, d2 - aj * aj);
				a_proj[j]        = aj;
				h2[j]            = hj2;
				scale            = std::max({scale, std::abs(aj), std::sqrt(hj2)});
			}

			const auto s_star = detail::solve_miniball_1d_parabolas(a_proj, h2, rep_idx, scale);
			if (!s_star.has_value()) {
				return std::nullopt;
			}
			const VecD c = y0 + (*s_star) * q;
			if (!c.allFinite()) {
				return std::nullopt;
			}
			double sq_radius = 0.0;
			for (size_t j = 0; j < rep_idx; ++j) {
				const double d2 = (shifted_pts.col(reps[j]) - c).squaredNorm();
				if (!std::isfinite(d2)) {
					return std::nullopt;
				}
				sq_radius = std::max(sq_radius, d2);
			}
			return std::make_pair(c, sq_radius);
		}

		// 5. 2D bisector plane in 3D (aff_dim == 2): Dim == 3 && r_eq == 1.
		if constexpr (Dim == 3) {
			if (r_eq == 1 && (rep_idx == 2 || rep_idx == 3)) {
				const Eigen::Vector3d& n  = a_rows[0];
				const double           b0 = b_rows[0];
				if (rep_idx == 2) {
					const Eigen::Vector3d x0   = shifted_pts.col(reps[0]);
					const Eigen::Vector3d x1   = shifted_pts.col(reps[1]);
					const double          off0 = n.dot(x0) - b0;
					const double          off1 = n.dot(x1) - b0;
					const Eigen::Vector3d p0   = x0 - off0 * n;
					const Eigen::Vector3d p1   = x1 - off1 * n;
					const double          h0   = off0 * off0;
					const double          h1   = off1 * off1;
					const Eigen::Vector3d diff = p1 - p0;
					const double          d2   = diff.squaredNorm();
					if (!p0.allFinite() || !p1.allFinite() || !std::isfinite(d2) ||
					    !std::isfinite(h0) || !std::isfinite(h1)) {
						return std::nullopt;
					}
					if (d2 + h1 <= h0) {
						return std::make_pair(p0, h0);
					}
					if (d2 + h0 <= h1) {
						return std::make_pair(p1, h1);
					}
					const double scale =
						std::max({std::sqrt(d2), std::abs(off0), std::abs(off1), MB_ABS_PAD});
					if (d2 <= (MB_COND_TOL * scale) * (MB_COND_TOL * scale)) {
						return std::nullopt;
					}
					const double          t  = 0.5 + 0.5 * (h1 - h0) / d2;
					const Eigen::Vector3d c  = p0 + t * diff;
					const double          r2 = t * t * d2 + h0;
					if (!c.allFinite() || !std::isfinite(r2)) {
						return std::nullopt;
					}
					return std::make_pair(c, r2);
				}

				// rep_idx == 3: 3D 3-colour (2, 1, 1) tetrahedron on a bisector plane.
				std::array<Eigen::Vector3d, 3> p;
				std::array<double, 3>          h2{};
				for (size_t j = 0; j < 3; ++j) {
					const Eigen::Vector3d xj  = shifted_pts.col(reps[j]);
					const double          off = n.dot(xj) - b0;
					p[j]                      = xj - off * n;
					h2[j]                     = off * off;
					if (!p[j].allFinite() || !std::isfinite(h2[j])) {
						return std::nullopt;
					}
				}
				return detail::solve_weighted_miniball_3pts_on_plane_3d(n, b0, p, h2);
			}
		}
		return std::nullopt;
	}
}

}  // namespace chalc::geometry
