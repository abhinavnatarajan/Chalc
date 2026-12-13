#pragma once

#include <Eigen/Core>
#include <atomic>
#include <chalc/multifiltration/base.h>
#include <memory>
#include <mutex>
#include <optional>
#include <utility>
#include <vector>

namespace chalc::multifiltration {

// Relative tolerance for 2D halfplane feasibility, tightness, and vertex deduplication.
inline constexpr double HP_TOL = 1e-9;
// Relative singular-value cutoff for determining numerical rank in affine-subspace SVD solves.
inline constexpr double RANK_TOL = 1e-10;

// Result of solving an affine equality system {y in R^d : eq_a * y = eq_b}.
struct AffineSubspaceSolution {
	int                            rank{0};
	Eigen::VectorXd                y0;
	std::optional<Eigen::MatrixXd> q_basis;  // shape (d, d - rank), nullopt when rank == d
};

// Result of pruning a 2D halfplane intersection {u in R^2 : normals * u <= rhs}.
struct Halfplane2DResult {
	Eigen::MatrixXd normals;   // shape (num_active, 2)
	Eigen::VectorXd rhs;       // length num_active
	Eigen::MatrixXd vertices;  // shape (num_verts, 2)
};

// Solve the affine equality subspace {y in R^d : eq_a * y = eq_b} with closed-form fast paths
// for 0, 1 (2D/3D), and well-conditioned 2 (3D) unit-normal rows and a single full SVD fallback
// with explicit overdetermined consistency checking. Returns std::nullopt if inconsistent.
[[nodiscard]]
auto solve_affine_subspace(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	int                                      ambient_dim,
	double                                   local_scale
) -> std::optional<AffineSubspaceSolution>;

// Compute active non-redundant halfplanes and deduplicated finite vertices of the 2D convex
// polygon {u in R^2 : normals * u <= rhs}. Returns std::nullopt if antiparallel halfplanes
// prove the intersection is empty.
[[nodiscard]]
auto intersect_halfplanes_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs
) -> std::optional<Halfplane2DResult>;

// Precomputed 2D polygon KKT data structure for evaluating 2-colour Chromatic Alpha birth curves.
struct AlphaEdgeCurve2D {
	double              dist01{0.0};
	double              ray_lo{1.0};
	double              ray_hi{-1.0};
	std::vector<double> static_d0;
	std::vector<double> static_d1;
	std::vector<double> line_d0_perp;
	std::vector<double> line_t_min;
	std::vector<double> line_t_max;
	std::vector<double> line_t_c1;
	std::vector<double> line_c1_perp;
	double              scale{1.0};
};

// Anchor-shifted affine-subspace representation of a simplex's Voronoi intersection P(sigma).
struct AlphaPolyhedron {
	int                                   aff_dim{0};
	std::vector<std::pair<Colour, Index>> colour_reps;
	Eigen::VectorXd                       anchor;
	std::optional<Eigen::VectorXd>        point;          // aff_dim == 0
	Eigen::VectorXd                       line_p0;        // aff_dim == 1
	Eigen::VectorXd                       line_dir;       // aff_dim == 1
	double                                s_min{0.0};     // aff_dim == 1
	double                                s_max{0.0};     // aff_dim == 1
	Eigen::MatrixXd                       local_centers;  // aff_dim == 2, shape (2, m)
	Eigen::VectorXd                       perp_dist_sq;   // aff_dim == 2, length m
	Eigen::MatrixXd                       normals;        // aff_dim == 2, shape (H, 2)
	Eigen::VectorXd                       rhs;            // aff_dim == 2, length H
	Eigen::MatrixXd                       vertices;       // aff_dim == 2, shape (V, 2)
	std::optional<AlphaEdgeCurve2D>       edge_curve;     // aff_dim == 2, 2-colour
	Eigen::MatrixXd                       eq_a;           // aff_dim >= 3
	Eigen::VectorXd                       eq_b;           // aff_dim >= 3
	Eigen::MatrixXd                       ineq_a;         // aff_dim >= 3
	Eigen::VectorXd                       ineq_b;         // aff_dim >= 3
};

// C++ engine for the multiparameter chromatic alpha filtration.
// Calls chalc::alpha_parallel once to obtain Del(X, mu), monochromatic alpha radii, and the
// same-colour Voronoi adjacency graph, and lazily caches anchor-shifted affine-reduced
// AlphaPolyhedron objects per simplex in a thread-safe lock-free-read arena.
class AlphaEngine final : public ChromaticMultifiltrationBase {
  public:
	AlphaEngine(Eigen::MatrixXd points, std::vector<Colour> colours);

	// Diagnostic helper returning the intrinsic affine dimension of P(simplex) (or -1 if absent).
	[[nodiscard]]
	auto poly_aff_dim_for_verts(std::span<const int64_t> simplex) const -> int;

  protected:
	[[nodiscard]]
	auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool override;

	[[nodiscard]]
	auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> override;

	[[nodiscard]]
	auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> override {
		if (dim == 0) {
			return 0.0;
		}
		return base_complex_.value_at(dim, id);
	}

	[[nodiscard]]
	auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double> override;

	[[nodiscard]]
	auto pick_drop_colour(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour> override;

	[[nodiscard]]
	auto min_radius_for_colour(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> std::optional<double> override;

	[[nodiscard]]
	auto grid_corners_pair(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple> override;

  private:
	struct SimplexConstraints {
		Eigen::VectorXd                       anchor;
		std::vector<std::pair<Colour, Index>> colour_reps;
		Eigen::MatrixXd                       eq_a;
		Eigen::VectorXd                       eq_b;
		Eigen::MatrixXd                       ineq_a;
		Eigen::VectorXd                       ineq_b;
	};

	[[nodiscard]]
	auto get_poly(Index dim, Index id, std::span<const Index> verts) const
		-> const AlphaPolyhedron&;

	[[nodiscard]]
	auto simplex_constraints(std::span<const Index> verts) const -> SimplexConstraints;

	[[nodiscard]]
	auto build_plane_polyhedron(
		const Eigen::VectorXd&                       anchor,
		const std::vector<std::pair<Colour, Index>>& colour_reps,
		const Eigen::VectorXd*                       y0,
		const Eigen::MatrixXd*                       q_basis,
		const Eigen::MatrixXd&                       ineq_a,
		const Eigen::VectorXd&                       ineq_b
	) const -> AlphaPolyhedron;

	[[nodiscard]]
	auto build_polyhedron(std::span<const Index> verts) const -> AlphaPolyhedron;

	[[nodiscard]]
	auto
	is_born_poly(const AlphaPolyhedron& poly, const Eigen::Ref<const Eigen::VectorXd>& radii) const
		-> bool;

	[[nodiscard]]
	auto min_radius_1d(
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> double;

	[[nodiscard]]
	auto grid_corners_alpha_edge_3d(
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1,
		const AlphaPolyhedron&                   poly,
		double                                   t_diag
	) const -> std::vector<GridTuple>;

	// Monochromatic 1-parameter alpha radii indexed by [dim][id] (NaN for polychromatic).
	std::vector<std::vector<double>> mono_radius_by_dim_;
	// Same-colour Voronoi adjacency lists indexed by vertex ID.
	std::vector<std::vector<Index>> voronoi_neighbors_;
	// Thread-safe lock-free-read lazy polyhedron cache indexed by [dim][id].
	std::vector<std::unique_ptr<std::atomic<const AlphaPolyhedron*>[]>> poly_ptrs_;
	mutable std::mutex                                                  poly_mutex_;
	mutable std::vector<std::unique_ptr<AlphaPolyhedron>>               poly_arena_;
};

}  // namespace chalc::multifiltration
