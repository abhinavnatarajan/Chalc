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

// Abstract C++ engine for multiparameter chromatic filtrations on Del(X, mu).
//
// Owns the point cloud, canonicalised colours in {0, ..., num_parameters - 1}, and the underlying
// chromatic Delaunay Filtration. Implements shared boundary support (Alpha_{infty q}), bottom-up
// Helly/flag facet reduction, filtration_at, slice_along_ray, and to_multicritical_grid_indices
// once in C++ with zero Python bouncing; concrete subclasses (DelRipsEngine, DelCechEngine, and
// AlphaEngine) specialize the interior predicate and closed-form fast paths.
//
// All const query methods (is_born, filtration_at, slice_along_ray, to_multicritical_grid_indices)
// are safe for concurrent execution across threads (lazy caches use std::call_once).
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

	// Accessors for point cloud, canonical colours, parameter count, and base complex.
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

	// Canonical lexicographically sorted simplex IDs in `dim` (0 .. size_in_dimension(dim) - 1).
	[[nodiscard]]
	auto ordered_ids_in_dim(const Index dim) const noexcept -> std::span<const Index> {
		return ordered_ids_by_dim_[static_cast<size_t>(dim)];
	}

	// O(1) contiguous span of the (dim + 1) sorted vertex indices of simplex (dim, id).
	[[nodiscard]]
	auto verts_of(const Index dim, const Index id) const noexcept -> std::span<const Index> {
		const size_t stride = static_cast<size_t>(dim) + 1;
		const size_t offset = static_cast<size_t>(id) * stride;
		return std::span<const Index>{flat_verts_by_dim_[static_cast<size_t>(dim)]}.subspan(
			offset,
			stride
		);
	}

	// Test whether `simplex` belongs to base_complex and is born at parameter `radii`.
	// Validates `radii` length and rejects negative or duplicate vertex indices.
	[[nodiscard]]
	auto
	is_born(std::span<const int64_t> simplex, const Eigen::Ref<const Eigen::VectorXd>& radii) const
		-> bool;

	// Fast membership check for a simplex already known to live at (dim, id) in base_complex.
	[[nodiscard]]
	auto is_born_unchecked(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool;

	// Build the simplicial subcomplex at non-negative parameter `radii` as a Filtration.
	[[nodiscard]]
	auto filtration_at(const Eigen::Ref<const Eigen::VectorXd>& radii) const -> Filtration;

	// Compute the 1-parameter slice t -> K_{t * direction} as a Filtration.
	[[nodiscard]]
	auto slice_along_ray(
		const Eigen::Ref<const Eigen::VectorXd>& direction,
		std::optional<double>                    t_max = std::nullopt,
		double                                   tol   = 1e-10
	) const -> Filtration;

	// Discretize the multifiltration onto a finite grid, returning Pareto-minimal index corners
	// stored per dimension and indexed by dense Filtration ID: result[dim][id].
	[[nodiscard]]
	auto to_multicritical_grid_indices(const std::vector<Eigen::VectorXd>& axes) const
		-> std::vector<std::vector<std::vector<GridTuple>>>;

	// Diagnostic / testing helpers exposing specific grid-discretization strategies by vertex
	// tuple.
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
	// Dimension above which membership is determined purely by codimension-1 facets.
	// Defaults to ambient dimension (Helly's theorem); DelRips overrides to 1.
	[[nodiscard]]
	virtual auto facet_determined_above_dim() const noexcept -> Index {
		return static_cast<Index>(points_.rows());
	}

	// Interior membership test (len(verts) >= 2 and all present colours have strictly positive
	// radius).
	[[nodiscard]]
	virtual auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool = 0;

	// Precomputed 1-parameter birth radius for a monochromatic simplex (dim >= 1), or nullopt.
	[[nodiscard]]
	virtual auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> {
		(void)dim;
		(void)id;
		(void)verts;
		return std::nullopt;
	}

	// Exact 1-parameter diagonal birth time t*(sigma) (smallest t >= 0 where sigma is born at
	// (t, ..., t)), if available in O(1), or std::nullopt otherwise. Used for downward-box grid
	// pruning and tighter monotone search brackets.
	[[nodiscard]]
	virtual auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> {
		(void)dim;
		(void)id;
		return std::nullopt;
	}

	// Exact closed-form birth time along an interior ray (returns +inf if provably never born,
	// or nullopt to fall back to binary search).
	[[nodiscard]]
	virtual auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double>;

	// Interior ray birth computation; defaults to closed_form_ray_birth_interior + bisection.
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

	// Choose a present colour axis to eliminate during s >= 3 grid discretization, or nullopt.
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

	// Exact minimum radius on `target_col` given strictly positive radii for all other present
	// colours in `other_radii`. Returns std::nullopt if unsupported (fall back to binary search),
	// or +inf if supported and infeasible.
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

	// Exact Pareto-minimal 2D grid corners for a 2-colour simplex; defaults to generic walk.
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

	// Shared geometric/grid helpers usable by subclasses.
	[[nodiscard]]
	auto resolve_simplex(std::span<const int64_t> simplex) const
		-> std::optional<std::pair<Index, Index>>;

	[[nodiscard]]
	auto min_dist_sq_to_colour() const -> const Eigen::MatrixXd&;

	[[nodiscard]]
	auto is_born_boundary(
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool;

	[[nodiscard]]
	auto boundary_min_other_radius(std::span<const Index> verts, Colour zero_colour) const
		-> double;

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

	// Extract sorted present colour indices from base_complex_.colours_at(dim, id).
	[[nodiscard]]
	auto present_colours(Index dim, Index id, std::array<Colour, MAX_NUM_COLOURS>& buf) const
		-> std::span<const Colour>;

	[[nodiscard]]
	auto infer_ray_bound(const Eigen::Ref<const Eigen::VectorXd>& ray_dir) const -> double;

	[[nodiscard]]
	auto ray_birth_boundary(
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		std::span<const Index>                   zero_dir_verts
	) const -> std::optional<double>;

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

	[[nodiscard]]
	auto embed_indices(
		std::span<const Colour>       present_cols,
		const std::vector<GridTuple>& sub_corners
	) const -> std::vector<GridTuple>;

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

	[[nodiscard]]
	auto grid_corners_drop_axis(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		Colour                              drop_col,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto minimal_grid_indices_nd(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto grid_corners_mono(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col,
		const Eigen::Ref<const Eigen::VectorXd>& axis
	) const -> std::vector<GridTuple>;

	[[nodiscard]]
	auto grid_corners_simplex(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::vector<GridTuple>;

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
