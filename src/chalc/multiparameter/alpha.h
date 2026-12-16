#pragma once

#include <Eigen/Core>
#include <atomic>
#include <chalc/geometry/alpha_geometry.h>
#include <chalc/multiparameter/base.h>
#include <memory>
#include <mutex>
#include <optional>
#include <utility>
#include <variant>
#include <vector>

namespace chalc::multiparameter {

// Relative tolerance for 2D halfplane feasibility, boundary tightness, and
// vertex deduplication in `intersect_halfplanes_2d`.
inline constexpr double HP_TOL = 1e-9;

// Relative singular-value cutoff for determining numerical rank in the
// full-SVD fallback of `solve_affine_subspace`.
inline constexpr double RANK_TOL = 1e-10;

// Affine subspace parameterization shared with `chalc::geometry`.
using chalc::geometry::AffineSubspaceSolution;

// Row-major matrix of 2D vectors (N x 2), storing each 2D row contiguously so
// row lookups load directly without stride overhead.
using MatrixX2RowMajor = Eigen::Matrix<double, Eigen::Dynamic, 2, Eigen::RowMajor>;

// Result of pruning a 2D convex polygon {u in R^2 : normals * u <= rhs}:
//   - `normals` (num_active x 2) and `rhs` (num_active): active non-redundant
//     unit-normal halfplanes supporting an edge or ray of the polygon.
//   - `vertices` (num_verts x 2): deduplicated finite vertices of the polygon.
struct Halfplane2DResult {
	MatrixX2RowMajor normals;
	Eigen::VectorXd  rhs;
	MatrixX2RowMajor vertices;
};

// Solve the affine equality subspace {y in R^d : eq_a * y = eq_b} with
// closed-form fast paths for 0, 1 (2D/3D), 2 (2D/3D), and 3 (3D) unit-normal
// rows (via `chalc::geometry::solve_affine_subspace_closed_form`), falling
// back to a single full JacobiSVD with explicit overdetermined residual
// verification.
//
// Parameters:
//   eq_a:        matrix of shape (num_eq, ambient_dim) with unit-norm rows.
//   eq_b:        right-hand side vector of length `num_eq`.
//   ambient_dim: ambient Euclidean dimension d (> 0).
//   local_scale: positive local length scale used for overdetermined residual
//                verification when num_eq > rank.
//
// Returns the affine parameterization `{rank, y0, q_basis}`, or std::nullopt
// if the equality system is inconsistent.
[[nodiscard]]
auto solve_affine_subspace(
	const Eigen::Ref<const Eigen::MatrixXd>& eq_a,
	const Eigen::Ref<const Eigen::VectorXd>& eq_b,
	int                                      ambient_dim,
	double                                   local_scale
) -> std::optional<AffineSubspaceSolution>;

// Compute active non-redundant halfplanes and deduplicated finite vertices of
// the 2D convex polygon {u in R^2 : normals * u <= rhs}, where each row of
// `normals` has unit Euclidean norm.
//
// First merges parallel halfplanes (retaining the tightest right-hand side)
// and rejects contradictory antiparallel pairs; then solves all non-parallel
// pairwise line intersections via Cramer's rule, filters feasible vertices,
// and retains only halfplanes supporting a positive-length boundary edge
// (>= 2 tight vertices) or an unbounded boundary ray (1 tight vertex with a
// feasible recession tangent).
//
// Returns std::nullopt if antiparallel halfplanes prove the polygon is empty.
[[nodiscard]]
auto intersect_halfplanes_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& normals,
	const Eigen::Ref<const Eigen::VectorXd>& rhs
) -> std::optional<Halfplane2DResult>;

// Precomputed KKT evaluation structure for a 2-colour multiparameter chromatic
// alpha simplex whose Voronoi intersection polyhedron P(sigma) has intrinsic
// affine dimension 2.
//
// Given two representative centers c_0, c_1 in the 2D affine plane of P(sigma)
// and active halfplanes `normals * u <= rhs`, the exact minimum planar distance
// r_1^*(r_0) = min { ||u - c_1||_2 : u in P(sigma), ||u - c_0||_2 <= r_0 }
// is attained by one of five exhaustive KKT candidate families:
//   - Case 1 (static): c_1 itself when c_1 lies inside P(sigma).
//   - Case 2 (static): any finite vertex of P(sigma).
//   - Case 3 (static): orthogonal projection of c_1 onto any clipped boundary
//     edge of P(sigma).
//   - Case 4 (radial ray): intersection of the circle S(c_0, r_0) with the ray
//     from c_0 toward c_1, clipped to parameter interval [ray_lo, ray_hi] inside P.
//   - Case 5 (circle-line): intersections of S(c_0, r_0) with each active
//     boundary line parameterized by signed arc length t from the orthogonal
//     foot of c_0 onto that line, clipped to [line_t_min[k], line_t_max[k]].
//
// Cases 1-3 are stored in parallel arrays `(static_d0, static_d1)` giving
// (||u - c_0||_2, ||u - c_1||_2) for each static point u; Case 5 stores the
// per-line perpendicular offsets and clipped parameter intervals so evaluating
// r_1^*(r_0) for any r_0 takes O(num_static + num_lines) scalar operations.
struct AlphaEdgeCurve2D {
	double              dist_01{0.0};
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

// Intrinsic 0D Voronoi polyhedron payload: either a unique anchor-shifted
// intersection point, or std::nullopt when P(sigma) is empty.
struct PointPolyData {
	std::optional<Eigen::VectorXd> point;
};

// Intrinsic 1D Voronoi polyhedron payload: clipped line segment or ray
// `origin + s * direction` for `s in [s_min, s_max]` with unit `direction`.
struct LinePolyData {
	Eigen::VectorXd origin;
	Eigen::VectorXd direction;
	double          s_min{0.0};
	double          s_max{0.0};
};

// Intrinsic 2D Voronoi polyhedron payload: convex polygon in orthonormal plane
// coordinates, with projected representative centers `local_centers` (2 x m),
// squared orthogonal heights `perp_dist_sq` (m), pruned unit-normal halfplanes
// `(normals, rhs)`, deduplicated finite `vertices`, and (for 2-colour simplices)
// a precomputed `AlphaEdgeCurve2D` held behind `std::unique_ptr` so non-2-colour
// and non-2D polyhedra do not carry its ~200-byte footprint.
struct PlanePolyData {
	Eigen::Matrix2Xd                  local_centers;  // shape (2, m)
	Eigen::VectorXd                   perp_dist_sq;   // length m
	MatrixX2RowMajor                  normals;        // shape (H, 2)
	Eigen::VectorXd                   rhs;            // length H
	MatrixX2RowMajor                  vertices;       // shape (V, 2)
	std::unique_ptr<AlphaEdgeCurve2D> edge_curve;     // non-null iff 2-colour
};

// Intrinsic >= 3D Voronoi polyhedron payload: raw anchor-shifted linear
// constraints `(eq_a, eq_b, ineq_a, ineq_b)` passed to NLopt SLSQP.
struct GeneralPolyData {
	int             aff_dim{3};
	Eigen::MatrixXd eq_a;
	Eigen::VectorXd eq_b;
	Eigen::MatrixXd ineq_a;
	Eigen::VectorXd ineq_b;

	// Return a non-owning `LinearConstraints` view of `(eq_a, eq_b, ineq_a, ineq_b)`
	// for passing into NLopt SLSQP helpers.
	[[nodiscard]]
	auto linear_constraints_view() const noexcept -> LinearConstraints {
		return LinearConstraints{
			.eq_a   = eq_a.rows() > 0 ? &eq_a : nullptr,
			.eq_b   = eq_b.size() > 0 ? &eq_b : nullptr,
			.ineq_a = ineq_a.rows() > 0 ? &ineq_a : nullptr,
			.ineq_b = ineq_b.size() > 0 ? &ineq_b : nullptr,
		};
	}
};

// Anchor-shifted, affine-subspace-reduced representation of a simplex's
// chromatic Voronoi intersection polyhedron
//     P(sigma) = \bigcap_{c in mu(sigma)} \bigcap_{v in sigma_c} Vor_c(v).
//
// Coordinates are shifted by `anchor = x_{v_0}` (where v_0 is the first
// representative vertex) to prevent far-from-origin cancellation. The active
// alternative of `data` selects the exact layout for the intrinsic affine
// dimension `aff_dim = ambient_dim - rank(eq_a)`:
//   - `PointPolyData`   (aff_dim == 0)
//   - `LinePolyData`    (aff_dim == 1)
//   - `PlanePolyData`   (aff_dim == 2)
//   - `GeneralPolyData` (aff_dim >= 3)
struct AlphaPolyhedron {
	using Payload = std::variant<PointPolyData, LinePolyData, PlanePolyData, GeneralPolyData>;

	std::vector<std::pair<Colour, Index>> colour_reps;
	Eigen::VectorXd                       anchor;
	Payload                               data{PointPolyData{}};

	// Return the intrinsic affine dimension of P(sigma) (0, 1, 2, or >= 3).
	[[nodiscard]]
	auto aff_dim() const noexcept -> int {
		if (std::holds_alternative<PointPolyData>(data)) {
			return 0;
		}
		if (std::holds_alternative<LinePolyData>(data)) {
			return 1;
		}
		if (std::holds_alternative<PlanePolyData>(data)) {
			return 2;
		}
		return std::get<GeneralPolyData>(data).aff_dim;
	}
};

// C++ engine for the multiparameter chromatic alpha filtration.
//
// Populates `base_complex_` via `chalc::alpha_parallel<DOUBLE>` once during
// construction (BaseComplexKind::Alpha) to obtain the chromatic Delaunay
// complex Del(X, mu), exact 1-parameter diagonal birth times t*(sigma) for
// every simplex, monochromatic alpha birth radii directly on `base_complex_`,
// and the same-colour Voronoi adjacency graph (monochromatic edges of Del(X, mu)).
// Anchor-shifted `AlphaPolyhedron` objects are built lazily on first access per
// simplex and stored in a thread-safe arena with lock-free acquire/release reads.
class AlphaEngine final : public ChromaticMultifiltrationBase {
  public:
	// Construct the multiparameter chromatic alpha engine from a (d x n) point
	// cloud and canonical colour labels, building 1-parameter chromatic alpha
	// once and extracting the same-colour Voronoi adjacency graph.
	AlphaEngine(
		Eigen::MatrixXd     points,
		std::vector<Colour> colours,
		std::optional<int>  max_num_threads = std::nullopt
	);

	// Diagnostic helper returning the intrinsic affine dimension of P(simplex),
	// or -1 if `simplex` is not present in `base_complex_`.
	[[nodiscard]]
	auto poly_aff_dim_for_verts(std::span<const int64_t> simplex) const -> int;

  protected:
	// Interior membership test checking whether P(sigma) intersects the closed
	// balls D(x_v, r_{mu(v)}). Precondition: `verts == verts_of(dim, id)`.
	[[nodiscard]]
	auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool override;

	// Return the precomputed 1-parameter alpha radius from `base_complex_` if
	// simplex `(dim, id)` is monochromatic (`dim >= 1`), or std::nullopt otherwise.
	[[nodiscard]]
	auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> override;

	// Return the exact 1-parameter diagonal alpha birth time t*(sigma) stored on
	// `base_complex_` (0.0 for vertices, `base_complex_.value_at(dim, id)` for dim >= 1).
	[[nodiscard]]
	auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> override {
		if (dim == 0) {
			return 0.0;
		}
		return base_complex_.value_at(dim, id);
	}

	// Exact closed-form interior ray birth for monochromatic simplices and
	// zero-dimensional polyhedra (`aff_dim == 0`); returns std::nullopt otherwise
	// so `ray_birth_interior` bisects using `is_born_poly`.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double> override;

	// Pick the present colour with the longest grid axis to eliminate during
	// s >= 3 grid discretization (for chromatic alpha, every present colour has
	// a single representative distance on P(sigma)).
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto pick_drop_colour(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour> override;

	// Compute the exact minimum birth radius on `target_col` given strictly
	// positive radii for all other present colours via `PointPolyData`,
	// `LinePolyData`, `PlanePolyData`, or NLopt SLSQP projection (`GeneralPolyData`).
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto min_radius_for_colour(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> std::optional<double> override;

	// Specialized 2-colour grid sweeps dispatching by `AlphaPolyhedron` payload
	// (`PointPolyData`, `LinePolyData`, `PlanePolyData` KKT curve, or 3D edge SLSQP).
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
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
	// Raw anchor-shifted equality and inequality constraints defining P(sigma)
	// in ambient coordinates before affine subspace reduction.
	struct SimplexConstraints {
		Eigen::VectorXd                       anchor;
		std::vector<std::pair<Colour, Index>> colour_reps;
		Eigen::MatrixXd                       eq_a;
		Eigen::VectorXd                       eq_b;
		Eigen::MatrixXd                       ineq_a;
		Eigen::VectorXd                       ineq_b;
	};

	// Return the cached `AlphaPolyhedron` for `(dim, id)`, building and
	// publishing it thread-safely on first access.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto get_poly(Index dim, Index id, std::span<const Index> verts) const
		-> const AlphaPolyhedron&;

	// Assemble unit-normalized equidistance equalities and same-colour Voronoi
	// halfspace inequalities for `verts` in anchor-shifted coordinates.
	[[nodiscard]]
	auto simplex_constraints(std::span<const Index> verts) const -> SimplexConstraints;

	// Project `ineq_a * y <= ineq_b` and representative centers into an
	// intrinsic 2D plane (either the ambient R^2 when y0/q_basis are null, or
	// the affine plane y0 + q_basis * u in R^d) and prune redundant halfplanes.
	[[nodiscard]]
	auto build_plane_polyhedron(
		const Eigen::VectorXd&                       anchor,
		const std::vector<std::pair<Colour, Index>>& colour_reps,
		const Eigen::VectorXd*                       y0,
		const Eigen::MatrixXd*                       q_basis,
		const Eigen::MatrixXd&                       ineq_a,
		const Eigen::VectorXd&                       ineq_b
	) const -> AlphaPolyhedron;

	// Build the affine-reduced `AlphaPolyhedron` representation for `verts`.
	[[nodiscard]]
	auto build_polyhedron(std::span<const Index> verts) const -> AlphaPolyhedron;

	// Evaluate interior birth of a simplex from its prebuilt `AlphaPolyhedron`.
	[[nodiscard]]
	auto
	is_born_poly(const AlphaPolyhedron& poly, const Eigen::Ref<const Eigen::VectorXd>& radii) const
		-> bool;

	// Exact 1D minimum birth radius on `target_col` given other colour radii.
	[[nodiscard]]
	auto min_radius_1d(
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> double;

	// Specialized 2-colour grid discretization for 3D (and higher-dimensional)
	// aff_dim >= 3 simplices (specifically 3D (1, 1) bichromatic edges), using
	// precomputed empty/saturation cutoffs, straight-segment clipping, diagonal
	// birth pruning, and warm-started SLSQP projection along the shorter axis.
	[[nodiscard]]
	auto grid_corners_alpha_edge_3d(
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1,
		const AlphaPolyhedron&                   poly,
		const GeneralPolyData&                   general,
		double                                   diagonal_birth
	) const -> std::vector<GridTuple>;

	// Same-colour Voronoi adjacency graph: `voronoi_neighbors_[v]` lists all
	// vertices of colour `colours_[v]` connected to `v` by a monochromatic edge
	// in `base_complex_`.
	std::vector<std::vector<Index>> voronoi_neighbors_;

	// Thread-safe lock-free-read lazy polyhedron cache indexed by [dim][dense_id].
	std::vector<std::unique_ptr<std::atomic<const AlphaPolyhedron*>[]>> poly_ptrs_;
	mutable std::mutex                                                  poly_mutex_;
	mutable std::vector<std::unique_ptr<AlphaPolyhedron>>               poly_arena_;
};

}  // namespace chalc::multiparameter
