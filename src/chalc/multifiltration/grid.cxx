#include <algorithm>
#include <chalc/multifiltration/grid.h>
#include <cmath>
#include <utility>

namespace chalc::multifiltration {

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

auto pareto_minimal(std::vector<GridTuple> points) -> std::vector<GridTuple> {
	if (points.empty()) {
		return {};
	}
	std::sort(points.begin(), points.end());
	points.erase(std::unique(points.begin(), points.end()), points.end());

	const uint8_t          num_coords = points[0].size;
	std::vector<GridTuple> frontier;
	frontier.reserve(points.size());
	for (const GridTuple& cand: points) {
		bool dominated = false;
		for (const GridTuple& prev: frontier) {
			bool all_le = true;
			for (uint8_t k = 0; k < num_coords; ++k) {
				if (prev.coords[k] > cand.coords[k]) {
					all_le = false;
					break;
				}
			}
			if (all_le) {
				dominated = true;
				break;
			}
		}
		if (!dominated) {
			frontier.push_back(cand);
		}
	}
	return frontier;
}

auto dominated_by_frontier(
	const GridTuple&                 query,
	const std::span<const GridTuple> frontier
) noexcept -> bool {
	const uint8_t num_coords = query.size;
	for (const GridTuple& z_pt: frontier) {
		bool all_le = true;
		for (uint8_t k = 0; k < num_coords; ++k) {
			if (z_pt.coords[k] > query.coords[k]) {
				all_le = false;
				break;
			}
		}
		if (all_le) {
			return true;
		}
	}
	return false;
}

auto intersect_staircases_2d(
	const std::span<const std::vector<GridTuple>* const> facet_corners,
	const int                                            num_axis_0,
	const int                                            num_axis_1
) -> std::vector<GridTuple> {
	if (facet_corners.empty() || num_axis_0 <= 0 || num_axis_1 <= 0) {
		return {};
	}
	for (const auto* corners: facet_corners) {
		if (corners == nullptr || corners->empty()) {
			return {};
		}
	}

	std::vector<int> max_j(static_cast<size_t>(num_axis_0), 0);
	for (const auto* corners_ptr: facet_corners) {
		const auto& corners = *corners_ptr;
		const int   first_i = corners[0].coords[0];
		for (int idx_i = 0; idx_i < first_i; ++idx_i) {
			max_j[static_cast<size_t>(idx_i)] = num_axis_1;
		}
		const size_t n_corners = corners.size();
		for (size_t pos = 0; pos < n_corners; ++pos) {
			const int corner_i = corners[pos].coords[0];
			const int corner_j = corners[pos].coords[1];
			const int next_i   = (pos + 1 < n_corners) ? corners[pos + 1].coords[0] : num_axis_0;
			for (int idx_i = corner_i; idx_i < next_i; ++idx_i) {
				auto& slot = max_j[static_cast<size_t>(idx_i)];
				if (corner_j > slot) {
					slot = corner_j;
				}
			}
		}
	}

	std::vector<GridTuple> result;
	int                    prev_j = num_axis_1;
	for (int idx_i = 0; idx_i < num_axis_0; ++idx_i) {
		const int cur_j = max_j[static_cast<size_t>(idx_i)];
		if (cur_j < prev_j) {
			result.push_back(GridTuple::make_pair(idx_i, cur_j));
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
	std::vector<const std::vector<GridTuple>*> ptrs;
	ptrs.reserve(facet_corners.size());
	for (const auto& fc: facet_corners) {
		ptrs.push_back(&fc);
	}
	return intersect_staircases_2d(ptrs, num_axis_0, num_axis_1);
}

auto intersect_upper_sets_nd(const std::span<const std::vector<GridTuple>* const> facet_corners)
	-> std::vector<GridTuple> {
	if (facet_corners.empty()) {
		return {};
	}
	for (const auto* corners: facet_corners) {
		if (corners == nullptr || corners->empty()) {
			return {};
		}
	}

	std::vector<GridTuple> accumulated = *facet_corners[0];
	const uint8_t          num_params  = accumulated[0].size;
	std::vector<GridTuple> joins;

	for (size_t f_idx = 1; f_idx < facet_corners.size(); ++f_idx) {
		const auto& corners = *facet_corners[f_idx];
		joins.clear();
		joins.reserve(accumulated.size() * corners.size());
		for (const GridTuple& pt_a: accumulated) {
			for (const GridTuple& pt_b: corners) {
				GridTuple joined;
				joined.size = num_params;
				for (uint8_t k = 0; k < num_params; ++k) {
					joined.coords[k] = std::max(pt_a.coords[k], pt_b.coords[k]);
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
	std::vector<const std::vector<GridTuple>*> ptrs;
	ptrs.reserve(facet_corners.size());
	for (const auto& fc: facet_corners) {
		ptrs.push_back(&fc);
	}
	return intersect_upper_sets_nd(ptrs);
}

auto corners_from_curve_2d(
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const Eigen::Ref<const Eigen::VectorXd>& r1_threshold,
	const double                             r1_at_zero_r0,
	const double                             r0_at_zero_r1,
	const bool                               swapped
) -> std::vector<GridTuple> {
	const int num_0 = static_cast<int>(axis_0.size());
	const int num_1 = static_cast<int>(axis_1.size());
	if (num_0 == 0 || num_1 == 0) {
		return {};
	}

	const int  j_nonneg        = lower_bound_index(axis_1, 0.0);
	const int  j_pos           = upper_bound_index(axis_1, 0.0);
	const bool has_zero_axis_1 = j_nonneg < j_pos;

	std::vector<int> j_indices(static_cast<size_t>(num_0), num_1);
	for (int idx_i = 0; idx_i < num_0; ++idx_i) {
		const double thresh = r1_threshold[idx_i];
		int          j      = lower_bound_index(axis_1, thresh * (1.0 - GEOM_TOL));
		if (has_zero_axis_1 && axis_0[idx_i] > 0.0 && j == j_nonneg &&
		    axis_0[idx_i] * (1.0 + GEOM_TOL) < r0_at_zero_r1) {
			j = j_pos;
		}
		j_indices[static_cast<size_t>(idx_i)] = j;
	}

	const int i_nonneg = lower_bound_index(axis_0, 0.0);
	const int i_pos    = upper_bound_index(axis_0, 0.0);
	if (i_nonneg < i_pos) {
		if (std::isfinite(r1_at_zero_r0)) {
			j_indices[static_cast<size_t>(i_nonneg)] =
				lower_bound_index(axis_1, r1_at_zero_r0 * (1.0 - GEOM_TOL));
		} else {
			j_indices[static_cast<size_t>(i_nonneg)] = num_1;
		}
	}

	std::vector<GridTuple> corners;
	int                    prev_j = num_1;
	for (int idx_i = 0; idx_i < num_0; ++idx_i) {
		const int cur_j = j_indices[static_cast<size_t>(idx_i)];
		if (cur_j < prev_j) {
			corners.push_back(GridTuple::make_pair(idx_i, cur_j));
			prev_j = cur_j;
		}
	}

	if (swapped) {
		std::reverse(corners.begin(), corners.end());
		for (GridTuple& c: corners) {
			std::swap(c.coords[0], c.coords[1]);
		}
	}
	return corners;
}

}  // namespace chalc::multifiltration
