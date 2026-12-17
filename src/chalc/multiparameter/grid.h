#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <chalc/filtration/filtration.h>
#include <chalc/multiparameter/_solver.h>
#include <compare>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

namespace chalc::multiparameter {

// -----------------------------------------------------------------------------
// Shared geometric and grid-discretization tolerances
// -----------------------------------------------------------------------------

// Relative geometric tolerance shared across closed-form predicates, boundary
// birth checks, and curve-to-grid snapping.
inline constexpr double GEOM_TOL = SOLVER_GEOM_TOL;

// Conservative relative safety margin for 1-parameter diagonal birth pruning
// and monotone search brackets. Chosen strictly larger than SOLVER_TOL (1e-7)
// so diagonal pruning never discards a grid point that NLopt SLSQP considers
// numerically feasible.
inline constexpr double DIAG_PRUNE_TOL = 1e-6;

// Relative Gram-matrix determinant / degeneracy cutoff used in closed-form
// planar and 3D intersection formulas.
inline constexpr double DET_TOL = 1e-12;

// Positive floor for local characteristic length scales preventing division by
// zero or zero-scale tolerance collapse.
inline constexpr double MIN_SCALE = 1e-30;

// Safety cap on geometric bracket doubling when bisecting along an unbounded
// ray whose simplex never becomes born.
inline constexpr double MAX_RAY_BOUND = 1e12;

// Default absolute bisection width tolerance on the scalar ray parameter t
// in `ChromaticMultifiltrationBase::slice_along_ray` when a simplex does not
// have a closed-form ray birth time.
inline constexpr double DEFAULT_RAY_BISECT_TOL = 1e-10;

// Fixed-capacity stack-allocated integer grid index tuple of length
// `size <= MAX_NUM_COLOURS`. Representing s-parameter grid corners on the stack
// avoids per-corner heap allocations during Pareto filtering, staircase walks,
// and upper-set intersections.
class GridTuple {
  private:
	uint8_t                          size_{0};
	std::array<int, MAX_NUM_COLOURS> coords_{};

  public:
	GridTuple() = default;

	explicit constexpr GridTuple(const uint8_t size) {
		if (size > MAX_NUM_COLOURS) {
			throw std::invalid_argument("Grid tuple length exceeds MAX_NUM_COLOURS.");
		}
		size_ = size;
	}

	[[nodiscard]]
	constexpr auto size() const noexcept -> uint8_t {
		return size_;
	}

	[[nodiscard]]
	static constexpr auto make_pair(const int first_idx, const int second_idx) noexcept
		-> GridTuple {
		GridTuple tuple{};
		tuple.size_      = 2;
		tuple.coords_[0] = first_idx;
		tuple.coords_[1] = second_idx;
		return tuple;
	}

	[[nodiscard]]
	constexpr auto operator[](const size_t idx) noexcept -> int& {
		return coords_[idx];
	}

	[[nodiscard]]
	constexpr auto operator[](const size_t idx) const noexcept -> int {
		return coords_[idx];
	}

	[[nodiscard]]
	constexpr auto operator==(const GridTuple& other) const noexcept -> bool {
		if (size_ != other.size_) {
			return false;
		}
		for (uint8_t pos = 0; pos < size_; ++pos) {
			if (coords_[pos] != other.coords_[pos]) {
				return false;
			}
		}
		return true;
	}

	// Lexicographic comparison of grid tuples.
	// This does NOT agree with the product ordering on parameter values.
	[[nodiscard]]
	constexpr auto operator<=>(const GridTuple& other) const noexcept -> std::strong_ordering {
		const uint8_t common_len = std::min(size_, other.size_);
		for (uint8_t pos = 0; pos < common_len; ++pos) {
			if (const auto cmp = (coords_[pos] <=> other.coords_[pos]); std::is_neq(cmp)) {
				return cmp;
			}
		}
		return size_ <=> other.size_;
	}
};

// Advance a lexicographic multi-index odometer `indices` in-place over the
// Cartesian product [0, axis_lengths[0]) x ... x [0, axis_lengths[k-1]),
// incrementing starting at position `carry_pos` (usually `k - 1`, or `k - 2`
// when skipping the remainder of the innermost row).
//
// Preconditions:
//   - `indices.size() == axis_lengths.size()`.
//   - `carry_pos < static_cast<int>(axis_lengths.size())`.
//
// Returns true if the odometer advanced to a valid next tuple, or false once
// all tuples have been exhausted (or when `carry_pos < 0`).
[[nodiscard]]
inline auto advance_odometer(
	GridTuple&                 indices,
	const std::span<const int> axis_lengths,
	int                        carry_pos
) noexcept -> bool {
	while (carry_pos >= 0) {
		const auto pos = static_cast<size_t>(carry_pos);
		++indices[pos];
		if (indices[pos] < axis_lengths[pos]) {
			return true;
		}
		indices[pos] = 0;
		--carry_pos;
	}
	return false;
}

// Return the smallest index i in [0, axis.size()] satisfying axis[i] >= value,
// matching `np.searchsorted(axis, value, side="left")` on a strictly increasing
// 1D grid axis.
[[nodiscard]]
auto lower_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, double value) noexcept -> int;

// Return the smallest index i in [0, axis.size()] satisfying axis[i] > value,
// matching `np.searchsorted(axis, value, side="right")` on a strictly increasing
// 1D grid axis.
[[nodiscard]]
auto upper_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, double value) noexcept -> int;

// Return true iff 0.0 appears as an exact sample of the strictly increasing
// 1D grid axis.
[[nodiscard]]
auto axis_has_zero(const Eigen::Ref<const Eigen::VectorXd>& axis) noexcept -> bool;

// Find the smallest index k in [lo_start, hi_max] where a monotone non-
// decreasing boolean predicate holds, using exponential (galloping) search
// starting from `lo_start` followed by binary search on the resulting bracket.
//
// Galloping search takes O(log(k - lo_start + 1)) predicate evaluations instead
// of O(log(hi_max - lo_start + 1)), which saves evaluations when consecutive
// staircase steps are close together.
//
// Parameters:
//   predicate:     callable `bool(int)` that is monotone non-decreasing on
//                  [lo_start, hi_max].
//   lo_start:      inclusive lower index of the search range.
//   hi_max:        inclusive upper index of the search range.
//   hi_known_true: set true if the caller already knows predicate(hi_max) == true,
//                  avoiding a redundant predicate call at the upper endpoint.
//
// Returns the smallest index where `predicate` holds, or std::nullopt if it is
// false throughout [lo_start, hi_max] (or if lo_start > hi_max).
template <typename Predicate>
[[nodiscard]]
auto first_true_left(
	const Predicate& predicate,
	const int        lo_start,
	const int        hi_max,
	const bool       hi_known_true = false
) -> std::optional<int> {
	if (lo_start > hi_max) {
		return std::nullopt;
	}
	if (lo_start == hi_max) {
		if (hi_known_true || predicate(lo_start)) {
			return lo_start;
		}
		return std::nullopt;
	}
	if (predicate(lo_start)) {
		return lo_start;
	}

	// Gallop rightward from lo_start (known false) until we bracket the first true.
	int lo_idx = lo_start;
	int hi_idx = hi_max;
	int step   = 1;
	while (true) {
		if (step >= hi_max - lo_idx) {
			if (!hi_known_true && !predicate(hi_max)) {
				return std::nullopt;
			}
			hi_idx = hi_max;
			break;
		}
		const int candidate_idx = lo_idx + step;
		if (predicate(candidate_idx)) {
			hi_idx = candidate_idx;
			break;
		}
		lo_idx  = candidate_idx;
		step   *= 2;
	}

	// Invariant: predicate(lo_idx) == false and predicate(hi_idx) == true.
	while (hi_idx - lo_idx > 1) {
		const int mid_idx = lo_idx + ((hi_idx - lo_idx) / 2);
		if (predicate(mid_idx)) {
			hi_idx = mid_idx;
		} else {
			lo_idx = mid_idx;
		}
	}
	return hi_idx;
}

// Find the smallest index k in [lo_min, hi_known] where a monotone non-
// decreasing boolean predicate holds, given that `predicate(hi_known)` is
// already known to be true.
//
// Gallops leftward from `hi_known` in powers of 2 until finding an index where
// `predicate` is false (or reaching `lo_min`), then binary-searches the
// resulting bracket. Takes O(log(hi_known - k + 1)) evaluations.
template <typename Predicate>
[[nodiscard]]
auto first_true_right(const Predicate& predicate, const int lo_min, const int hi_known) -> int {
	if (hi_known <= lo_min) {
		return lo_min;
	}

	// Gallop leftward from hi_known (known true) until we bracket a false index.
	int hi_idx = hi_known;
	int lo_idx = lo_min;
	int step   = 1;
	while (true) {
		if (step >= hi_idx - lo_min) {
			if (predicate(lo_min)) {
				return lo_min;
			}
			lo_idx = lo_min;
			break;
		}
		const int candidate_idx = hi_idx - step;
		if (!predicate(candidate_idx)) {
			lo_idx = candidate_idx;
			break;
		}
		hi_idx  = candidate_idx;
		step   *= 2;
	}

	// Invariant: predicate(lo_idx) == false and predicate(hi_idx) == true.
	while (hi_idx - lo_idx > 1) {
		const int mid_idx = lo_idx + ((hi_idx - lo_idx) / 2);
		if (predicate(mid_idx)) {
			hi_idx = mid_idx;
		} else {
			lo_idx = mid_idx;
		}
	}
	return hi_idx;
}

// Return true iff some tuple `z` in `frontier` dominates `query`
// coordinatewise (i.e., z[k] <= query[k] for every coordinate k).
[[nodiscard]]
auto dominated_by_frontier(const GridTuple& query, std::span<const GridTuple> frontier) noexcept
	-> bool;

// Extract the lexicographically sorted antichain of coordinatewise-minimal
// (Pareto-minimal) elements of `points`. Because the tuples are sorted
// lexicographically first, any element dominating a candidate must appear
// earlier in the sorted order.
[[nodiscard]]
auto pareto_minimal(std::vector<GridTuple> points) -> std::vector<GridTuple>;

// Intersect a collection of 2D grid upper sets represented by their sorted
// Pareto-minimal corner lists (non-owning pointer-span overload used internally
// to avoid copying facet corner lists during Helly / flag dimension sweeps).
//
// Each 2D upper set U_f is represented by its minimal corners
// (i_0, j_0), (i_1, j_1), ... with i strictly increasing and j strictly
// decreasing, defining a step function J_f(i) = min { j : (i, j) in U_f }.
// The intersection \bigcap_f U_f has step function J(i) = max_f J_f(i), whose
// strict drops yield the exact Pareto-minimal corner list in
// O(num_facets * num_axis_0) time.
[[nodiscard]]
auto intersect_staircases_2d(
	std::span<const std::vector<GridTuple>* const> facet_corners,
	int                                            num_axis_0,
	int                                            num_axis_1
) -> std::vector<GridTuple>;

// Owning convenience overload of `intersect_staircases_2d`.
[[nodiscard]]
auto intersect_staircases_2d(
	const std::vector<std::vector<GridTuple>>& facet_corners,
	int                                        num_axis_0,
	int                                        num_axis_1
) -> std::vector<GridTuple>;

// Intersect a collection of s-parameter grid upper sets represented by their
// Pareto-minimal corner lists (non-owning pointer-span overload).
//
// For upper sets generated by minimal sets A and B, their intersection is
// generated by the pairwise coordinatewise joins
//     { (max(a_0, b_0), ..., max(a_{s-1}, b_{s-1})) : a in A, b in B },
// reduced to its Pareto-minimal antichain after each facet is folded in.
[[nodiscard]]
auto intersect_upper_sets_nd(std::span<const std::vector<GridTuple>* const> facet_corners)
	-> std::vector<GridTuple>;

// Owning convenience overload of `intersect_upper_sets_nd`.
[[nodiscard]]
auto intersect_upper_sets_nd(const std::vector<std::vector<GridTuple>>& facet_corners)
	-> std::vector<GridTuple>;

// Discretize a continuous non-increasing 2-parameter birth threshold curve
// r_1^*(r_0) evaluated at every sample of `axis_0` onto Pareto-minimal grid
// index pairs over `axis_0 x axis_1`.
//
// Along the strictly positive interior (r_0 > 0, r_1 > 0), a grid point
// (axis_0[i], axis_1[j]) is born iff axis_1[j] >= r_1^*(axis_0[i]) * (1 - GEOM_TOL).
// On the coordinate boundary hyperplanes (axis_0 == 0 or axis_1 == 0), a
// simplex has a stricter Voronoi-membership birth condition:
//   - At r_0 == 0, birth requires r_1 >= r1_at_zero_r0 (or never born if +inf).
//   - At r_1 == 0 (with r_0 > 0), birth requires r_0 >= r0_at_zero_r1; if a
//     curve threshold rounds down to r_1 == 0 while axis_0[i] < r0_at_zero_r1,
//     the snapped index is bumped to the first strictly positive sample on axis_1.
//
// Parameters:
//   axis_0, axis_1:   strictly increasing 1D grid axes.
//   r1_threshold:     vector of length axis_0.size() giving r_1^*(axis_0[i]),
//                     with +inf where no finite r_1 makes the simplex born.
//   r1_at_zero_r0:    exact boundary birth threshold on axis_1 when axis_0 == 0.
//   r0_at_zero_r1:    exact boundary birth threshold on axis_0 when axis_1 == 0.
//   swapped:          if true, swap coordinates back to (axis_1_idx, axis_0_idx)
//                     and reverse the list so the output remains sorted in
//                     lexicographic order.
[[nodiscard]]
auto corners_from_curve_2d(
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const Eigen::Ref<const Eigen::VectorXd>& r1_threshold,
	double                                   r1_at_zero_r0,
	double                                   r0_at_zero_r1,
	bool                                     swapped = false
) -> std::vector<GridTuple>;

}  // namespace chalc::multiparameter
