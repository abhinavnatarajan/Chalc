#pragma once

#include <Eigen/Core>
#include <array>
#include <chalc/filtration/filtration.h>
#include <chalc/multifiltration/grid.h>
#include <cstdint>
#include <mutex>
#include <optional>
#include <span>
#include <vector>

namespace chalc::multifiltration {

// Validate that `points` has positive ambient dimension and at least one
// column, that `colours.size() == points.cols()`, and that every colour index
// lies in [0, MAX_NUM_COLOURS - 1]. Shared by `ChromaticMultifiltrationBase`
// and `AlphaEngine` before constructing the underlying chromatic complex.
void validate_point_cloud_and_colours(
	const Eigen::MatrixXd&     points,
	const std::vector<Colour>& colours
);

// Abstract C++ engine for multiparameter chromatic filtrations supported on
// the chromatic Delaunay triangulation Del(X, mu).
//
// Each parameter coordinate r_c >= 0 controls the ball radius assigned to
// points of canonical colour c in {0, ..., num_parameters - 1}. A simplex
// sigma in Del(X, mu) is born at parameter r = (r_0, ..., r_{s-1}) according to
// two regimes:
//   - Boundary regime (at least one vertex of sigma has colour c with r_c == 0):
//     common to all multiparameter chromatic filtrations. A simplex of
//     dimension >= 1 is born iff exactly one vertex u of sigma has r_{mu(u)} == 0
//     and every other vertex v of sigma satisfies both ||v - u|| <= r_{mu(v)}
//     and u lies in the colour-mu(v) Voronoi cell of v.
//   - Interior regime (r_c > 0 for every colour present in sigma):
//     filtration-specific, delegated to the subclass virtual hook
//     `is_born_interior` (Delaunay-Rips, Delaunay-Cech, or chromatic alpha).
//
// This base class owns the point cloud, canonical colours, dense simplex
// vertex cache, and base complex, and implements all filtration-agnostic
// queries (`is_born`, `filtration_at`, `slice_along_ray`, and
// `to_multicritical_grid_indices`) once in C++ with zero Python overhead.
//
// Thread safety: all `const` query methods are safe to call concurrently from
// multiple threads; internal lazy caches synchronize via `std::call_once` or
// acquire/release atomics in subclasses.
class ChromaticMultifiltrationBase {
  public:
	ChromaticMultifiltrationBase(
		Eigen::MatrixXd           points,
		std::vector<Colour>       colours,
		std::optional<Filtration> prebuilt_base_complex = std::nullopt
	);

	virtual ~ChromaticMultifiltrationBase() = default;

	ChromaticMultifiltrationBase(const ChromaticMultifiltrationBase&)                    = delete;
	auto operator=(const ChromaticMultifiltrationBase&) -> ChromaticMultifiltrationBase& = delete;
	ChromaticMultifiltrationBase(ChromaticMultifiltrationBase&&)                         = delete;
	auto operator=(ChromaticMultifiltrationBase&&) -> ChromaticMultifiltrationBase&      = delete;

	// Accessors for the input point cloud (shape d x n), canonical colour labels
	// in {0, ..., num_parameters - 1}, parameter count s, maximal simplex
	// dimension, and underlying chromatic Delaunay Filtration.
	[[nodiscard]]
	auto points() const noexcept -> const Eigen::MatrixXd& {
		return points_;
	}

	[[nodiscard]]
	auto colours() const noexcept -> const std::vector<Colour>& {
		return colours_;
	}

	[[nodiscard]]
	auto num_parameters() const noexcept -> uint8_t {
		return num_parameters_;
	}

	[[nodiscard]]
	auto dimension() const noexcept -> Index {
		return base_complex_.dimension();
	}

	[[nodiscard]]
	auto base_complex() noexcept -> Filtration& {
		return base_complex_;
	}

	[[nodiscard]]
	auto base_complex() const noexcept -> const Filtration& {
		return base_complex_;
	}

	// Return the dense simplex IDs in dimension `dim` ordered by ascending
	// lexicographic order of their sorted vertex tuples (used for deterministic
	// Python export).
	[[nodiscard]]
	auto ordered_ids_in_dim(const Index dim) const noexcept -> std::span<const Index> {
		return ordered_ids_by_dim_[static_cast<size_t>(dim)];
	}

	// Return an O(1) contiguous view of the (dim + 1) sorted vertex indices
	// belonging to simplex `(dim, id)` in `base_complex_`.
	[[nodiscard]]
	auto verts_of(const Index dim, const Index id) const noexcept -> std::span<const Index> {
		const size_t stride = static_cast<size_t>(dim) + 1;
		const size_t offset = static_cast<size_t>(id) * stride;
		return std::span<const Index>{flat_verts_by_dim_[static_cast<size_t>(dim)]}.subspan(
			offset,
			stride
		);
	}

	// Test whether `simplex` belongs to `base_complex_` and is born at
	// parameter vector `radii`. Validates `radii` length and throws
	// std::invalid_argument on negative or duplicate vertex labels.
	[[nodiscard]]
	auto
	is_born(std::span<const int64_t> simplex, const Eigen::Ref<const Eigen::VectorXd>& radii) const
		-> bool;

	// Fast birth test for a simplex already known to reside at `(dim, id)` in
	// `base_complex_` with sorted vertex span `verts`, bypassing validation and
	// hash-trie lookup.
	[[nodiscard]]
	auto is_born_unchecked(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool;

	// Materialize the simplicial subcomplex born at non-negative parameter
	// vector `radii` as a `Filtration` (all present simplices receive value 0.0).
	[[nodiscard]]
	auto filtration_at(const Eigen::Ref<const Eigen::VectorXd>& radii) const -> Filtration;

	// Compute the 1-parameter slice t -> K_{t * direction} along a non-negative,
	// non-zero ray `direction` as a `Filtration` whose simplex values are exact
	// (or bisected within `tol`) ray birth times t >= 0. If `t_max` is provided,
	// simplices not born by `t_max` are omitted.
	[[nodiscard]]
	auto slice_along_ray(
		const Eigen::Ref<const Eigen::VectorXd>& direction,
		std::optional<double>                    t_max = std::nullopt,
		double                                   tol   = 1e-10
	) const -> Filtration;

	// Discretize the multifiltration onto a finite s-dimensional grid specified
	// by strictly increasing 1D arrays `axes[0..s-1]`. Returns the lexicographically
	// sorted Pareto-minimal grid index corners for every simplex, indexed by
	// `result[dim][dense_id]`.
	[[nodiscard]]
	auto to_multicritical_grid_indices(const std::vector<Eigen::VectorXd>& axes) const
		-> std::vector<std::vector<std::vector<GridTuple>>>;

	// Diagnostic / test hooks exposing specific grid-discretization strategies
	// for a single simplex specified by its vertex sequence.
	[[nodiscard]]
	auto pick_drop_colour_for_verts(
		std::span<const int64_t>            simplex,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour>;

	[[nodiscard]]
	auto grid_corners_drop_axis_for_verts(
		std::span<const int64_t>            simplex,
		Colour                              drop_col,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto minimal_grid_indices_nd_for_verts(
		std::span<const int64_t>            simplex,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto grid_corners_pair_for_verts(
		std::span<const int64_t>                 simplex,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto grid_corners_pair_generic_for_verts(
		std::span<const int64_t>                 simplex,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple>;

  protected:
	// Dimension above which simplex membership is determined purely by its
	// codimension-1 facets:
	//   - Defaults to ambient dimension d (by Helly's theorem for convex balls
	//     and Voronoi cells in R^d, a family of >= d + 2 convex sets intersects
	//     iff every (d + 1)-element subfamily intersects).
	//   - DelRipsEngine overrides this to 1 (flag complex property).
	[[nodiscard]]
	virtual auto facet_determined_above_dim() const noexcept -> Index {
		return static_cast<Index>(points_.rows());
	}

	// Filtration-specific interior membership predicate. Guaranteed by caller:
	// dim >= 1 and radii[c] > 0 for every colour c present in `verts`.
	[[nodiscard]]
	virtual auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool = 0;

	// Return the exact 1-parameter birth radius for a monochromatic simplex
	// (dim >= 1) if precomputed or available in O(1), or std::nullopt otherwise.
	[[nodiscard]]
	virtual auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> {
		(void)dim;
		(void)id;
		(void)verts;
		return std::nullopt;
	}

	// Return the exact 1-parameter diagonal birth time t*(sigma) (the smallest
	// t >= 0 such that sigma is born at (t, ..., t)) if available in O(1), or
	// std::nullopt otherwise. Used for downward-box grid pruning ((-inf, t*)^s
	// is guaranteed empty) and tighter monotone search brackets.
	[[nodiscard]]
	virtual auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> {
		(void)dim;
		(void)id;
		return std::nullopt;
	}

	// Optional closed-form birth time along a strictly positive interior ray
	// (ray_dir[c] > 0 for every colour present in `verts`). Return +inf if the
	// simplex is provably never born along the ray, or std::nullopt to fall
	// back to bisection. Default implementation handles monochromatic simplices.
	[[nodiscard]]
	virtual auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double>;

	// Compute the birth time of simplex `(dim, id)` along an interior ray.
	// Defaults to `closed_form_ray_birth_interior` followed by bisection in
	// [lo_bound, t_bound] (expanding the upper bracket geometrically when
	// `expand` is true).
	[[nodiscard]]
	virtual auto ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		double                                   t_bound,
		double                                   lo_bound,
		bool                                     expand,
		double                                   tol
	) const -> std::optional<double>;

	// Choose a present colour axis to eliminate via `min_radius_for_colour`
	// during s >= 3 grid discretization (dropping the largest grid dimension
	// reduces an O(prod N_c) search to O(prod_{c != drop} N_c)), or return
	// std::nullopt to fall back to the generic nD grid scan.
	[[nodiscard]]
	virtual auto pick_drop_colour(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour> {
		(void)dim;
		(void)id;
		(void)verts;
		(void)present;
		(void)axes;
		return std::nullopt;
	}

	// Compute the exact minimum birth radius on `target_col` given strictly
	// positive radii for all other present colours in `other_radii`.
	// Return std::nullopt if unsupported (fall back to binary search along
	// `drop_axis`), or +inf if supported and the other balls/constraints have
	// empty intersection.
	[[nodiscard]]
	virtual auto min_radius_for_colour(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> std::optional<double> {
		(void)dim;
		(void)id;
		(void)verts;
		(void)target_col;
		(void)other_radii;
		return std::nullopt;
	}

	// Compute the Pareto-minimal 2D grid corners over `axis_0 x axis_1` for a
	// simplex with exactly two present colours `(col_0, col_1)`. Defaults to
	// the monotone staircase walk `grid_corners_pair_generic`.
	[[nodiscard]]
	virtual auto grid_corners_pair(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple>;

	// Validate a raw user-supplied vertex sequence and look up its `(dim, id)`
	// pair in `base_complex_`, returning std::nullopt if absent.
	[[nodiscard]]
	auto resolve_simplex(std::span<const int64_t> simplex) const
		-> std::optional<std::pair<Index, Index>>;

	// Lazily compute and return the (num_points x num_parameters) matrix whose
	// (v, c) entry is the minimum squared Euclidean distance from point `v` to
	// any point of colour `c`. Used to evaluate Voronoi-cell membership in O(1)
	// on boundary parameter hyperplanes (r_c == 0).
	[[nodiscard]]
	auto min_dist_sq_to_colour() const -> const Eigen::MatrixXd&;

	// Return true iff `other_vert` achieves the minimum distance from
	// `zero_vert` among all points of colour `colours_[other_vert]` (within
	// GEOM_TOL), i.e. `zero_vert` lies in the Voronoi cell of `other_vert`
	// within that colour class.
	[[nodiscard]]
	auto is_nearest_of_colour(Index zero_vert, Index other_vert, double dist_to_zero) const -> bool;

	// Evaluate the shared boundary membership predicate when at least one
	// present colour has radius 0.
	[[nodiscard]]
	auto is_born_boundary(
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool;

	// For a simplex with one present colour fixed to `zero_colour` (radius 0),
	// return the minimum uniform radius on all remaining present colours needed
	// for the simplex to be born on the boundary hyperplane, or +inf if the
	// boundary Voronoi condition fails.
	[[nodiscard]]
	auto boundary_min_other_radius(std::span<const Index> verts, Colour zero_colour) const
		-> double;

	// Snap a precomputed 2-colour threshold curve `threshold_second[i]` (giving
	// the minimum radius on `col_second` as a function of `axis_first[i]`) onto
	// Pareto-minimal grid corners, automatically querying exact boundary birth
	// thresholds whenever 0.0 appears on either axis.
	[[nodiscard]]
	auto snap_pair_curve_to_grid(
		std::span<const Index>                   verts,
		Colour                                   col_first,
		Colour                                   col_second,
		const Eigen::Ref<const Eigen::VectorXd>& axis_first,
		const Eigen::Ref<const Eigen::VectorXd>& axis_second,
		const Eigen::Ref<const Eigen::VectorXd>& threshold_second,
		bool                                     swapped = false
	) const -> std::vector<GridTuple>;

	// Shared closed-form 2-colour grid discretization for a bichromatic edge of
	// Euclidean length `edge_length` whose interior birth curve is
	// r_1^*(r_0) = max(0, edge_length - r_0). Reused by both DelRipsEngine and
	// DelCechEngine.
	[[nodiscard]]
	auto grid_corners_bichromatic_edge(
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1,
		double                                   edge_length
	) const -> std::vector<GridTuple>;

	// Generic O((N_0 + N_1) log N) monotone staircase walk for a 2-colour
	// simplex using galloping searches (`first_true_left` / `first_true_right`)
	// tightened by 1-parameter diagonal birth bounds t*(sigma) when available.
	[[nodiscard]]
	auto grid_corners_pair_generic(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple>;

	Eigen::MatrixXd                 points_;
	std::vector<Colour>             colours_;
	uint8_t                         num_parameters_{0};
	std::vector<std::vector<Index>> indices_by_colour_;
	Filtration                      base_complex_;
	std::vector<std::vector<Index>> flat_verts_by_dim_;
	std::vector<std::vector<Index>> ordered_ids_by_dim_;

  private:
	void validate_radii(const Eigen::Ref<const Eigen::VectorXd>& radii) const;
	void validate_grid(const std::vector<Eigen::VectorXd>& axes) const;

	// Extract sorted present colour indices from the simplex's colour bitmask.
	[[nodiscard]]
	auto present_colours(Index dim, Index id, std::array<Colour, MAX_NUM_COLOURS>& buf) const
		-> std::span<const Colour>;

	// Infer a finite initial upper bracket for ray bisection from the point
	// cloud's bounding-box diagonal and the smallest positive ray speed.
	[[nodiscard]]
	auto infer_ray_bound(const Eigen::Ref<const Eigen::VectorXd>& ray_dir) const -> double;

	// Exact ray birth time when one or more vertices lie on a colour with
	// ray_dir[c] == 0 (boundary ray).
	[[nodiscard]]
	auto ray_birth_boundary(
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		std::span<const Index>                   zero_dir_verts
	) const -> std::optional<double>;

	// Compute the birth time of simplex `(dim, id)` along `ray_dir`, routing to
	// either the boundary ray formula or `ray_birth_interior`.
	[[nodiscard]]
	auto ray_birth(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		double                                   t_bound,
		double                                   lo_bound,
		std::optional<double>                    t_max,
		double                                   tol
	) const -> std::optional<double>;

	// Embed grid corners defined over the subset `present_cols` into full
	// s-parameter tuples with 0 on every absent colour coordinate.
	[[nodiscard]]
	auto embed_indices(
		std::span<const Colour>       present_cols,
		const std::vector<GridTuple>& sub_corners
	) const -> std::vector<GridTuple>;

	// Find the minimum grid index on `drop_axis` inside [lo_bound, hi_bound]
	// where simplex `(dim, id)` is born, given fixed radii for `other_cols`.
	[[nodiscard]]
	auto drop_axis_min_index(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     drop_col,
		const Eigen::Ref<const Eigen::VectorXd>&   drop_axis,
		std::span<const Colour>                    other_cols,
		const std::array<double, MAX_NUM_COLOURS>& other_radii,
		Eigen::VectorXd&                           radii_buf,
		int                                        lo_bound,
		int                                        hi_bound
	) const -> std::optional<int>;

	// Compute Pareto-minimal grid corners for an s >= 3 colour simplex by
	// eliminating `drop_col` via `min_radius_for_colour`, pruned by both
	// monotonicity along the innermost axis (zero-frontier / running upper
	// bound `j_ub`) and 1-parameter diagonal birth bounds t*(sigma).
	[[nodiscard]]
	auto grid_corners_drop_axis(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		Colour                              drop_col,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	// Unpruned brute-force Cartesian grid scan for s >= 3 simplices (also
	// serves as an independent test oracle for verifying pruned fast paths).
	[[nodiscard]]
	auto minimal_grid_indices_nd(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	// Compute the single grid corner (or empty list) for a monochromatic simplex.
	[[nodiscard]]
	auto grid_corners_mono(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col,
		const Eigen::Ref<const Eigen::VectorXd>& axis
	) const -> std::vector<GridTuple>;

	// Dispatch grid discretization for a single simplex based on its colour
	// count, guarded by O(1) diagonal downward-box pruning.
	[[nodiscard]]
	auto grid_corners_simplex(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	// Compute grid corners for a simplex above `facet_determined_above_dim()`
	// by intersecting the precomputed upper sets of its codimension-1 facets.
	[[nodiscard]]
	auto helly_grid_corners(
		Index                                      dim,
		Index                                      id,
		const std::vector<std::vector<GridTuple>>& prev_corners,
		const std::vector<Eigen::VectorXd>&        axes
	) const -> std::vector<GridTuple>;

	mutable std::once_flag  min_dist_sq_once_;
	mutable Eigen::MatrixXd min_dist_sq_to_colour_;
};

}  // namespace chalc::multifiltration
