#include <algorithm>
#include <chalc/multifiltration/grid.h>
#include <cmath>
#include <utility>

namespace chalc::multifiltration {

namespace {

// Build a non-owning vector of const pointers to each facet's corner list so
// owning convenience overloads can forward directly to the zero-copy span
// implementations.
[[nodiscard]]
auto to_corner_pointers(const std::vector<std::vector<GridTuple>>& facet_corners)
	-> std::vector<const std::vector<GridTuple>*> {
	std::vector<const std::vector<GridTuple>*> pointers;
	pointers.reserve(facet_corners.size());
	for (const auto& corners: facet_corners) {
		pointers.push_back(&corners);
	}
	return pointers;
}

}  // namespace

auto lower_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, const double value) noexcept
	-> int {
	const double* begin = axis.data();
	const double* end   = begin + axis.size();
	return static_cast<int>(std::lower_bound(begin, end, value) - begin);
}

auto upper_bound_index(const Eigen::Ref<const Eigen::VectorXd>& axis, const double value) noexcept
	-> int {
	const double* begin = axis.data();
	const double* end   = begin + axis.size();
	return static_cast<int>(std::upper_bound(begin, end, value) - begin);
}

auto axis_has_zero(const Eigen::Ref<const Eigen::VectorXd>& axis) noexcept -> bool {
	const int zero_idx = lower_bound_index(axis, 0.0);
	return zero_idx < axis.size() && axis[zero_idx] == 0.0;
}

auto dominated_by_frontier(
	const GridTuple&                 query,
	const std::span<const GridTuple> frontier
) noexcept -> bool {
	const uint8_t num_coords = query.size;
	for (const GridTuple& frontier_pt: frontier) {
		bool all_coords_le = true;
		for (uint8_t pos = 0; pos < num_coords; ++pos) {
			if (frontier_pt.coords[pos] > query.coords[pos]) {
				all_coords_le = false;
				break;
			}
		}
		if (all_coords_le) {
			return true;
		}
	}
	return false;
}

auto pareto_minimal(std::vector<GridTuple> points) -> std::vector<GridTuple> {
	if (points.empty()) {
		return {};
	}
	// Sorting lexicographically guarantees that any tuple dominating `candidate`
	// has already been processed and (by transitivity) some minimal element
	// dominating `candidate` already sits in `frontier`.
	std::sort(points.begin(), points.end());
	points.erase(std::unique(points.begin(), points.end()), points.end());

	std::vector<GridTuple> frontier;
	frontier.reserve(points.size());
	for (const GridTuple& candidate: points) {
		if (!dominated_by_frontier(candidate, frontier)) {
			frontier.push_back(candidate);
		}
	}
	return frontier;
}

auto intersect_staircases_2d(
	const std::span<const std::vector<GridTuple>* const> facet_corners,
	const int                                            num_axis_0,
	const int                                            num_axis_1
) -> std::vector<GridTuple> {
	if (facet_corners.empty() || num_axis_0 <= 0 || num_axis_1 <= 0) {
		return {};
	}
	for (const auto* corners_ptr: facet_corners) {
		if (corners_ptr == nullptr || corners_ptr->empty()) {
			return {};
		}
	}

	// Accumulate the pointwise maximum step function max_j[i] = max_f J_f(i),
	// where J_f(i) = num_axis_1 encodes "facet f is not born for any j at row i".
	std::vector<int> max_j_by_row(static_cast<size_t>(num_axis_0), 0);
	for (const auto* corners_ptr: facet_corners) {
		const auto& corners = *corners_ptr;
		const int   first_i = corners[0].coords[0];
		for (int row_i = 0; row_i < first_i; ++row_i) {
			max_j_by_row[static_cast<size_t>(row_i)] = num_axis_1;
		}
		const size_t num_corners = corners.size();
		for (size_t pos = 0; pos < num_corners; ++pos) {
			const int corner_i = corners[pos].coords[0];
			const int corner_j = corners[pos].coords[1];
			const int next_i   = (pos + 1 < num_corners) ? corners[pos + 1].coords[0] : num_axis_0;
			for (int row_i = corner_i; row_i < next_i; ++row_i) {
				auto& slot = max_j_by_row[static_cast<size_t>(row_i)];
				if (corner_j > slot) {
					slot = corner_j;
				}
			}
		}
	}

	// Extract the Pareto-minimal corners: indices where the non-increasing
	// envelope `max_j_by_row` strictly drops below the previously emitted column.
	std::vector<GridTuple> result;
	int                    prev_j = num_axis_1;
	for (int row_i = 0; row_i < num_axis_0; ++row_i) {
		const int cur_j = max_j_by_row[static_cast<size_t>(row_i)];
		if (cur_j < prev_j) {
			result.push_back(GridTuple::make_pair(row_i, cur_j));
			prev_j = cur_j;
		}
	}
	return result;
}

auto intersect_staircases_2d(
	const std::vector<std::vector<GridTuple>>& facet_corners,
	const int                                  num_axis_0,
	const int                                  num_axis_1
) -> std::vector<GridTuple> {
	return intersect_staircases_2d(to_corner_pointers(facet_corners), num_axis_0, num_axis_1);
}

auto intersect_upper_sets_nd(const std::span<const std::vector<GridTuple>* const> facet_corners)
	-> std::vector<GridTuple> {
	if (facet_corners.empty()) {
		return {};
	}
	for (const auto* corners_ptr: facet_corners) {
		if (corners_ptr == nullptr || corners_ptr->empty()) {
			return {};
		}
	}

	// Fold each facet's upper set into `accumulated` via coordinatewise joins
	// followed by immediate Pareto reduction to keep intermediate frontiers small.
	std::vector<GridTuple> accumulated = *facet_corners[0];
	const uint8_t          num_params  = accumulated[0].size;
	std::vector<GridTuple> joins;

	for (size_t facet_idx = 1; facet_idx < facet_corners.size(); ++facet_idx) {
		const auto& next_corners = *facet_corners[facet_idx];
		joins.clear();
		joins.reserve(accumulated.size() * next_corners.size());
		for (const GridTuple& pt_a: accumulated) {
			for (const GridTuple& pt_b: next_corners) {
				GridTuple joined;
				joined.size = num_params;
				for (uint8_t coord = 0; coord < num_params; ++coord) {
					joined.coords[coord] = std::max(pt_a.coords[coord], pt_b.coords[coord]);
				}
				joins.push_back(joined);
			}
		}
		accumulated = pareto_minimal(std::move(joins));
		if (accumulated.empty()) {
			return {};
		}
	}
	return accumulated;
}

auto intersect_upper_sets_nd(const std::vector<std::vector<GridTuple>>& facet_corners)
	-> std::vector<GridTuple> {
	return intersect_upper_sets_nd(to_corner_pointers(facet_corners));
}

auto corners_from_curve_2d(
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const Eigen::Ref<const Eigen::VectorXd>& r1_threshold,
	const double                             r1_at_zero_r0,
	const double                             r0_at_zero_r1,
	const bool                               swapped
) -> std::vector<GridTuple> {
	const int num_axis_0 = static_cast<int>(axis_0.size());
	const int num_axis_1 = static_cast<int>(axis_1.size());
	if (num_axis_0 == 0 || num_axis_1 == 0) {
		return {};
	}

	// Locate 0.0 on axis_1 (if present) so interior curve entries that evaluate
	// to r_1 == 0 can be checked against the exact boundary threshold on axis_0.
	const int  j_first_nonneg  = lower_bound_index(axis_1, 0.0);
	const int  j_first_pos     = upper_bound_index(axis_1, 0.0);
	const bool has_zero_axis_1 = j_first_nonneg < j_first_pos;

	std::vector<int> min_j_by_row(static_cast<size_t>(num_axis_0), num_axis_1);
	for (int row_i = 0; row_i < num_axis_0; ++row_i) {
		const double threshold = r1_threshold[row_i];
		int          col_j     = lower_bound_index(axis_1, threshold * (1.0 - GEOM_TOL));
		if (has_zero_axis_1 && axis_0[row_i] > 0.0 && col_j == j_first_nonneg &&
		    axis_0[row_i] * (1.0 + GEOM_TOL) < r0_at_zero_r1) {
			// On the r_1 == 0 boundary hyperplane, birth requires the stricter
			// Voronoi threshold r_0 >= r0_at_zero_r1; bump to the first strictly
			// positive sample on axis_1.
			col_j = j_first_pos;
		}
		min_j_by_row[static_cast<size_t>(row_i)] = col_j;
	}

	// Override the r_0 == 0 row (if present on axis_0) with the exact boundary
	// birth threshold `r1_at_zero_r0`.
	const int i_first_nonneg = lower_bound_index(axis_0, 0.0);
	const int i_first_pos    = upper_bound_index(axis_0, 0.0);
	if (i_first_nonneg < i_first_pos) {
		if (std::isfinite(r1_at_zero_r0)) {
			min_j_by_row[static_cast<size_t>(i_first_nonneg)] =
				lower_bound_index(axis_1, r1_at_zero_r0 * (1.0 - GEOM_TOL));
		} else {
			min_j_by_row[static_cast<size_t>(i_first_nonneg)] = num_axis_1;
		}
	}

	// Scan rows in ascending order and emit strictly decreasing column drops.
	std::vector<GridTuple> corners;
	int                    prev_j = num_axis_1;
	for (int row_i = 0; row_i < num_axis_0; ++row_i) {
		const int cur_j = min_j_by_row[static_cast<size_t>(row_i)];
		if (cur_j < prev_j) {
			corners.push_back(GridTuple::make_pair(row_i, cur_j));
			prev_j = cur_j;
		}
	}

	// If the caller swapped (col_0, col_1) so the swept curve ran along col_1,
	// swap coordinates back and reverse so the returned corners remain sorted
	// with first coordinate strictly increasing and second strictly decreasing.
	if (swapped) {
		std::reverse(corners.begin(), corners.end());
		for (GridTuple& corner: corners) {
			std::swap(corner.coords[0], corner.coords[1]);
		}
	}
	return corners;
}

}  // namespace chalc::multifiltration
