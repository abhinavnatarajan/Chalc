#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <chalc/filtration/filtration.h>
#include <chalc/multifiltration/_solver.h>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace chalc::multifiltration {

// Relative geometric tolerance shared across grid discretization and closed-form predicates.
inline constexpr double GEOM_TOL = SOLVER_GEOM_TOL;
// Conservative relative margin for 1-parameter diagonal birth pruning and bracket bounds
// (strictly exceeds SOLVER_TOL = 1e-7 so pruning never discards a numerically feasible grid point).
inline constexpr double DIAG_PRUNE_TOL = 1e-6;
// Relative determinant / Gram-matrix conditioning cutoff for degeneracy detection.
inline constexpr double DET_TOL = 1e-12;
// Positive floor for local characteristic length scales to prevent division by zero.
inline constexpr double MIN_SCALE = 1e-30;
// Safety cap when geometrically doubling the upper bracket for unbounded ray bisection.
inline constexpr double MAX_RAY_BOUND = 1e12;

// Stack-allocated integer grid index tuple of length `size <= MAX_NUM_COLOURS`.
// Eliminates per-corner heap allocations during Pareto filtering and upper-set intersections.
struct GridTuple {
	std::array<int, MAX_NUM_COLOURS> coords{};
	uint8_t                          size{0};

	[[nodiscard]]
	static constexpr auto make_pair(const int i, const int j) noexcept -> GridTuple {
		GridTuple t;
		t.size      = 2;
		t.coords[0] = i;
		t.coords[1] = j;
		return t;
	}

	[[nodiscard]]
	constexpr auto operator[](const size_t idx) noexcept -> int& {
		return coords[idx];
	}

	[[nodiscard]]
	constexpr auto operator[](const size_t idx) const noexcept -> int {
		return coords[idx];
	}

	[[nodiscard]]
	constexpr auto operator==(const GridTuple& other) const noexcept -> bool {
		if (size != other.size) {
			return false;
		}
		for (uint8_t k = 0; k < size; ++k) {
			if (coords[k] != other.coords[k]) {
				return false;
			}
		}
		return true;
	}

	[[nodiscard]]
	constexpr auto operator<(const GridTuple& other) const noexcept -> bool {
		const uint8_t n = std::min(size, other.size);
		for (uint8_t k = 0; k < n; ++k) {
			if (coords[k] != other.coords[k]) {
				return coords[k] < other.coords[k];
			}
		}
		return size < other.size;
	}
};

// Return the smallest index in [0, axis.size()] with axis[i] >= value (matching
// np.searchsorted(axis, value, side="left")).
[[nodiscard]]
auto lower_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, double value) noexcept -> int;

// Return the smallest index in [0, axis.size()] with axis[i] > value (matching
// np.searchsorted(axis, value, side="right")).
[[nodiscard]]
auto upper_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, double value) noexcept -> int;

// Return true iff 0.0 is an exact sample of the strictly increasing 1D grid axis.
[[nodiscard]]
auto axis_has_zero(const Eigen::Ref<const Eigen::VectorXd>& axis) noexcept -> bool;

// Find the smallest index k in [lo_start, hi_max] where a monotone non-decreasing predicate
// holds, using galloping search from lo_start followed by binary search. Returns std::nullopt
// if predicate is false on the entire interval.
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
		const int cand_idx = lo_idx + step;
		if (predicate(cand_idx)) {
			hi_idx = cand_idx;
			break;
		}
		lo_idx  = cand_idx;
		step   *= 2;
	}

	while (hi_idx - lo_idx > 1) {
		const int mid_idx = lo_idx + (hi_idx - lo_idx) / 2;
		if (predicate(mid_idx)) {
			hi_idx = mid_idx;
		} else {
			lo_idx = mid_idx;
		}
	}
	return hi_idx;
}

// Find the smallest index k in [lo_min, hi_known] where a monotone non-decreasing predicate
// holds, assuming predicate(hi_known) is already known to be true. Uses leftward galloping
// search from hi_known followed by binary search.
template <typename Predicate>
[[nodiscard]]
auto first_true_right(const Predicate& predicate, const int lo_min, const int hi_known) -> int {
	if (hi_known <= lo_min) {
		return lo_min;
	}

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
		const int cand_idx = hi_idx - step;
		if (!predicate(cand_idx)) {
			lo_idx = cand_idx;
			break;
		}
		hi_idx  = cand_idx;
		step   *= 2;
	}

	while (hi_idx - lo_idx > 1) {
		const int mid_idx = lo_idx + (hi_idx - lo_idx) / 2;
		if (predicate(mid_idx)) {
			hi_idx = mid_idx;
		} else {
			lo_idx = mid_idx;
		}
	}
	return hi_idx;
}

// Extract the lexicographically sorted incomparable coordinatewise-minimal elements of `points`.
[[nodiscard]]
auto pareto_minimal(std::vector<GridTuple> points) -> std::vector<GridTuple>;

// Return true iff some tuple in `frontier` is coordinatewise <= `query`.
[[nodiscard]]
auto dominated_by_frontier(const GridTuple& query, std::span<const GridTuple> frontier) noexcept
	-> bool;

// Intersect 2D grid upper sets represented by sorted Pareto-minimal corner lists (non-owning
// pointer span overload used internally for zero-copy facet lookups).
[[nodiscard]]
auto intersect_staircases_2d(
	std::span<const std::vector<GridTuple>* const> facet_corners,
	int                                            num_axis_0,
	int                                            num_axis_1
) -> std::vector<GridTuple>;

// Convenience overload accepting an owning vector of corner lists.
[[nodiscard]]
auto intersect_staircases_2d(
	const std::vector<std::vector<GridTuple>>& facet_corners,
	int                                        num_axis_0,
	int                                        num_axis_1
) -> std::vector<GridTuple>;

// Intersect s-parameter grid upper sets via pairwise coordinatewise joins + Pareto reduction
// (non-owning pointer span overload used internally for zero-copy facet lookups).
[[nodiscard]]
auto intersect_upper_sets_nd(std::span<const std::vector<GridTuple>* const> facet_corners)
	-> std::vector<GridTuple>;

// Convenience overload accepting an owning vector of corner lists.
[[nodiscard]]
auto intersect_upper_sets_nd(const std::vector<std::vector<GridTuple>>& facet_corners)
	-> std::vector<GridTuple>;

// Snap a continuous non-increasing 2-parameter threshold curve r1^*(r0) evaluated along `axis_0`
// onto Pareto-minimal grid indices over `axis_0 x axis_1`, enforcing exact boundary birth
// thresholds along `axis_0 == 0` and `axis_1 == 0`.
[[nodiscard]]
auto corners_from_curve_2d(
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const Eigen::Ref<const Eigen::VectorXd>& r1_threshold,
	double                                   r1_at_zero_r0,
	double                                   r0_at_zero_r1,
	bool                                     swapped = false
) -> std::vector<GridTuple>;

}  // namespace chalc::multifiltration
