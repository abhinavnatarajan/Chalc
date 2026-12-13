#include <algorithm>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/multifiltration/base.h>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace chalc::multifiltration {

namespace {

constexpr size_t SIMPLEX_STACK_CAP = 64;

auto build_base_complex(
	const Eigen::MatrixXd&     points,
	const std::vector<Colour>& colours,
	std::optional<Filtration>  prebuilt
) -> Filtration {
	if (points.rows() <= 0) {
		throw std::invalid_argument("Ambient dimension of `points` must be positive.");
	}
	if (points.cols() <= 0) {
		throw std::invalid_argument("Point cloud must be non-empty.");
	}
	if (colours.size() != static_cast<size_t>(points.cols())) {
		throw std::invalid_argument(
			"Length of `colours` must equal number of columns in `points`."
		);
	}
	for (const Colour c: colours) {
		if (c >= MAX_NUM_COLOURS) {
			throw std::invalid_argument("Colour index exceeds MAX_NUM_COLOURS.");
		}
	}
	if (prebuilt.has_value()) {
		return std::move(*prebuilt);
	}
	return chalc::delaunay<CGAL::Parallel_tag>(points, colours);
}

}  // namespace

ChromaticMultifiltrationBase::ChromaticMultifiltrationBase(
	Eigen::MatrixXd           points,
	std::vector<Colour>       colours,
	std::optional<Filtration> prebuilt_base_complex
) :
	points_(std::move(points)),
	colours_(std::move(colours)),
	base_complex_(build_base_complex(points_, colours_, std::move(prebuilt_base_complex))) {
	Colour max_col = 0;
	for (const Colour c: colours_) {
		max_col = std::max(max_col, c);
	}
	num_parameters_ = static_cast<uint8_t>(max_col + 1);

	indices_by_colour_.resize(num_parameters_);
	for (size_t v = 0; v < colours_.size(); ++v) {
		indices_by_colour_[colours_[v]].push_back(static_cast<Index>(v));
	}

	const Index max_dim = base_complex_.dimension();
	flat_verts_by_dim_.resize(static_cast<size_t>(max_dim) + 1);
	ordered_ids_by_dim_.resize(static_cast<size_t>(max_dim) + 1);

	for (Index dim = 0; dim <= max_dim; ++dim) {
		const Index  count  = base_complex_.size_in_dimension(dim);
		const size_t stride = static_cast<size_t>(dim) + 1;
		auto&        flat   = flat_verts_by_dim_[static_cast<size_t>(dim)];
		flat.resize(static_cast<size_t>(count) * stride);
		for (Index id = 0; id < count; ++id) {
			base_complex_.vertex_idxs_into(
				dim,
				id,
				std::span<Index>{flat}.subspan(static_cast<size_t>(id) * stride, stride)
			);
		}

		auto& order = ordered_ids_by_dim_[static_cast<size_t>(dim)];
		order.resize(count);
		std::iota(order.begin(), order.end(), Index{0});
		std::sort(order.begin(), order.end(), [&flat, stride](const Index lhs, const Index rhs) {
			const Index* a = flat.data() + static_cast<size_t>(lhs) * stride;
			const Index* b = flat.data() + static_cast<size_t>(rhs) * stride;
			return std::lexicographical_compare(a, a + stride, b, b + stride);
		});
	}
}

void ChromaticMultifiltrationBase::validate_radii(
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const {
	if (radii.size() != static_cast<Eigen::Index>(num_parameters_)) {
		throw std::invalid_argument(
			"Expected radii of length " + std::to_string(num_parameters_) + ", got " +
			std::to_string(radii.size()) + "."
		);
	}
}

void ChromaticMultifiltrationBase::validate_grid(const std::vector<Eigen::VectorXd>& axes) const {
	if (axes.size() != static_cast<size_t>(num_parameters_)) {
		throw std::invalid_argument(
			"Expected " + std::to_string(num_parameters_) + " grid axes, got " +
			std::to_string(axes.size()) + "."
		);
	}
	for (const auto& axis: axes) {
		if (axis.size() == 0) {
			throw std::invalid_argument("Each grid axis must be a non-empty 1D array.");
		}
		for (Eigen::Index i = 1; i < axis.size(); ++i) {
			if (!(axis[i] > axis[i - 1])) {
				throw std::invalid_argument("Each grid axis must be strictly increasing.");
			}
		}
	}
}

auto ChromaticMultifiltrationBase::resolve_simplex(const std::span<const int64_t> simplex) const
	-> std::optional<std::pair<Index, Index>> {
	const size_t k = simplex.size();
	if (k == 0) {
		return std::nullopt;
	}
	const Index num_verts = base_complex_.num_vertices();
	const Index max_dim   = base_complex_.dimension();

	std::array<Index, SIMPLEX_STACK_CAP> stack_buf{};
	std::vector<Index>                   heap_buf;
	Index*                               buf_ptr = stack_buf.data();
	if (k > SIMPLEX_STACK_CAP) {
		heap_buf.resize(k);
		buf_ptr = heap_buf.data();
	}

	bool out_of_range = (k - 1 > static_cast<size_t>(max_dim));
	for (size_t i = 0; i < k; ++i) {
		const int64_t v = simplex[i];
		if (v < 0) {
			throw std::invalid_argument("Vertex label must be non-negative.");
		}
		if (static_cast<uint64_t>(v) >= static_cast<uint64_t>(num_verts)) {
			out_of_range = true;
		} else {
			buf_ptr[i] = static_cast<Index>(v);
		}
	}
	if (out_of_range) {
		// Still check duplicates on raw input for consistency with Filtration::has_simplex.
		std::vector<int64_t> sorted_raw(simplex.begin(), simplex.end());
		std::sort(sorted_raw.begin(), sorted_raw.end());
		if (std::adjacent_find(sorted_raw.begin(), sorted_raw.end()) != sorted_raw.end()) {
			throw std::invalid_argument("Vertex sequence contains duplicate vertices.");
		}
		return std::nullopt;
	}

	std::span<Index> verts(buf_ptr, k);
	std::sort(verts.begin(), verts.end());
	if (std::adjacent_find(verts.begin(), verts.end()) != verts.end()) {
		throw std::invalid_argument("Vertex sequence contains duplicate vertices.");
	}

	const Index id = base_complex_.find_simplex_sorted_unchecked(verts);
	if (id == INVALID_IDX) {
		return std::nullopt;
	}
	return std::make_pair(static_cast<Index>(k - 1), id);
}

auto ChromaticMultifiltrationBase::present_colours(
	const Index                          dim,
	const Index                          id,
	std::array<Colour, MAX_NUM_COLOURS>& buf
) const -> std::span<const Colour> {
	Colours mask  = base_complex_.colours_at(dim, id);
	size_t  count = 0;
	while (mask != 0) {
		const int c   = std::countr_zero(mask);
		buf[count++]  = static_cast<Colour>(c);
		mask         &= static_cast<Colours>(mask - 1);
	}
	return {buf.data(), count};
}

auto ChromaticMultifiltrationBase::min_dist_sq_to_colour() const -> const Eigen::MatrixXd& {
	std::call_once(min_dist_sq_once_, [this]() {
		const Eigen::Index    num_points  = points_.cols();
		const Eigen::MatrixXd pts_shifted = points_.colwise() - points_.col(0);

		min_dist_sq_to_colour_.resize(num_points, static_cast<Eigen::Index>(num_parameters_));
		for (uint8_t col = 0; col < num_parameters_; ++col) {
			const auto& col_indices = indices_by_colour_[col];
			for (Eigen::Index v = 0; v < num_points; ++v) {
				double min_d2 = std::numeric_limits<double>::infinity();
				for (const Index w: col_indices) {
					const double d2 =
						(pts_shifted.col(v) - pts_shifted.col(static_cast<Eigen::Index>(w)))
							.squaredNorm();
					if (d2 < min_d2) {
						min_d2 = d2;
					}
				}
				min_dist_sq_to_colour_(v, static_cast<Eigen::Index>(col)) = min_d2;
			}
		}
	});
	return min_dist_sq_to_colour_;
}

auto ChromaticMultifiltrationBase::is_born_boundary(
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	Index  zero_vert  = INVALID_IDX;
	size_t zero_count = 0;
	for (const Index v: verts) {
		if (radii[colours_[v]] == 0.0) {
			zero_vert = v;
			++zero_count;
		}
	}
	if (zero_count != 1) {
		return false;
	}

	const auto& min_d2  = min_dist_sq_to_colour();
	const auto  zero_pt = points_.col(static_cast<Eigen::Index>(zero_vert));
	for (const Index v: verts) {
		if (v == zero_vert) {
			continue;
		}
		const Colour col          = colours_[v];
		const double dist_to_zero = (points_.col(static_cast<Eigen::Index>(v)) - zero_pt).norm();
		if (dist_to_zero > radii[col] * (1.0 + GEOM_TOL)) {
			return false;
		}
		const double vor_thresh =
			std::sqrt(min_d2(static_cast<Eigen::Index>(zero_vert), static_cast<Eigen::Index>(col)));
		if (dist_to_zero > vor_thresh * (1.0 + GEOM_TOL)) {
			return false;
		}
	}
	return true;
}

auto ChromaticMultifiltrationBase::boundary_min_other_radius(
	const std::span<const Index> verts,
	const Colour                 zero_colour
) const -> double {
	constexpr double inf        = std::numeric_limits<double>::infinity();
	Index            zero_vert  = INVALID_IDX;
	size_t           zero_count = 0;
	for (const Index v: verts) {
		if (colours_[v] == zero_colour) {
			zero_vert = v;
			++zero_count;
		}
	}
	if (zero_count != 1) {
		return inf;
	}

	const auto& min_d2    = min_dist_sq_to_colour();
	const auto  zero_pt   = points_.col(static_cast<Eigen::Index>(zero_vert));
	double      min_other = 0.0;
	for (const Index v: verts) {
		if (v == zero_vert) {
			continue;
		}
		const Colour col          = colours_[v];
		const double dist_to_zero = (points_.col(static_cast<Eigen::Index>(v)) - zero_pt).norm();
		const double vor_thresh =
			std::sqrt(min_d2(static_cast<Eigen::Index>(zero_vert), static_cast<Eigen::Index>(col)));
		if (dist_to_zero > vor_thresh * (1.0 + GEOM_TOL)) {
			return inf;
		}
		if (col != zero_colour) {
			min_other = std::max(min_other, dist_to_zero);
		}
	}
	return min_other;
}

auto ChromaticMultifiltrationBase::is_born_unchecked(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	bool has_zero = false;
	for (const Index v: verts) {
		const double r_val = radii[colours_[v]];
		if (r_val < 0.0) {
			return false;
		}
		if (r_val == 0.0) {
			has_zero = true;
		}
	}
	if (dim == 0) {
		return true;
	}
	if (has_zero) {
		return is_born_boundary(verts, radii);
	}
	return is_born_interior(dim, id, verts, radii);
}

auto ChromaticMultifiltrationBase::is_born(
	const std::span<const int64_t>           simplex,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	validate_radii(radii);
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return false;
	}
	const auto [dim, id] = *resolved;
	return is_born_unchecked(dim, id, verts_of(dim, id), radii);
}

auto ChromaticMultifiltrationBase::filtration_at(
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> Filtration {
	validate_radii(radii);
	if ((radii.array() < 0.0).any()) {
		throw std::invalid_argument("Radii must be non-negative for `filtration_at`.");
	}

	const Index num_points = base_complex_.num_vertices();
	const Index max_dim    = base_complex_.dimension();
	const Index facet_dim  = facet_determined_above_dim();

	Filtration subcomplex(num_points, max_dim);
	for (Index v = 0; v < num_points; ++v) {
		subcomplex.set_vertex_colour(v, colours_[v]);
	}

	std::vector<uint8_t> prev_born(num_points, 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index          count = base_complex_.size_in_dimension(dim);
		std::vector<uint8_t> cur_born(count, 0);

		for (Index id = 0; id < count; ++id) {
			if (dim > facet_dim || dim >= 2) {
				bool all_facets_born = true;
				base_complex_.for_each_facet(dim, id, [&](const Index fid) {
					if (prev_born[fid] == 0) {
						all_facets_born = false;
					}
				});
				if (!all_facets_born) {
					continue;
				}
			}

			const auto verts = verts_of(dim, id);
			if (dim > facet_dim || is_born_unchecked(dim, id, verts, radii)) {
				subcomplex.add_simplex_sorted_unchecked(verts, 0.0);
				cur_born[id] = 1;
			}
		}
		prev_born = std::move(cur_born);
	}
	subcomplex.propagate_colours();
	return subcomplex;
}

auto ChromaticMultifiltrationBase::infer_ray_bound(
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir
) const -> double {
	if (points_.cols() <= 1) {
		return 1.0;
	}
	const Eigen::VectorXd spans     = points_.rowwise().maxCoeff() - points_.rowwise().minCoeff();
	const double          bbox_diag = spans.norm();
	double                min_pos   = std::numeric_limits<double>::infinity();
	for (Eigen::Index k = 0; k < ray_dir.size(); ++k) {
		if (ray_dir[k] > 0.0 && ray_dir[k] < min_pos) {
			min_pos = ray_dir[k];
		}
	}
	return std::max(1.0, (bbox_diag / min_pos) * 1.1);
}

auto ChromaticMultifiltrationBase::ray_birth_boundary(
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const std::span<const Index>             zero_dir_verts
) const -> std::optional<double> {
	if (zero_dir_verts.size() != 1) {
		return std::nullopt;
	}
	const Index zero_vert  = zero_dir_verts[0];
	const auto  zero_pt    = points_.col(static_cast<Eigen::Index>(zero_vert));
	const auto& min_d2     = min_dist_sq_to_colour();
	double      birth_time = 0.0;
	for (const Index v: verts) {
		if (v == zero_vert) {
			continue;
		}
		const Colour col          = colours_[v];
		const double dist_to_zero = (points_.col(static_cast<Eigen::Index>(v)) - zero_pt).norm();
		const double vor_thresh =
			std::sqrt(min_d2(static_cast<Eigen::Index>(zero_vert), static_cast<Eigen::Index>(col)));
		if (dist_to_zero > vor_thresh * (1.0 + GEOM_TOL)) {
			return std::nullopt;
		}
		if (ray_dir[col] > 0.0) {
			birth_time = std::max(birth_time, dist_to_zero / ray_dir[col]);
		}
	}
	return birth_time;
}

auto ChromaticMultifiltrationBase::closed_form_ray_birth_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir
) const -> std::optional<double> {
	if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
		const auto mono_r = get_mono_radius(dim, id, verts);
		if (mono_r.has_value()) {
			return *mono_r / ray_dir[colours_[verts[0]]];
		}
	}
	return std::nullopt;
}

auto ChromaticMultifiltrationBase::ray_birth_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const double                             t_bound,
	const double                             lo_bound,
	const bool                               expand,
	const double                             tol
) const -> std::optional<double> {
	const auto exact_birth = closed_form_ray_birth_interior(dim, id, verts, ray_dir);
	if (exact_birth.has_value()) {
		if (!std::isfinite(*exact_birth) ||
		    (!expand && *exact_birth > t_bound * (1.0 + GEOM_TOL))) {
			return std::nullopt;
		}
		return std::max(lo_bound, *exact_birth);
	}

	double lo_t = std::max(0.0, lo_bound);
	if (!expand && lo_t > t_bound * (1.0 + GEOM_TOL)) {
		return std::nullopt;
	}
	Eigen::VectorXd scaled = lo_t * ray_dir;
	if (is_born_unchecked(dim, id, verts, scaled)) {
		return lo_t;
	}

	double hi_t        = std::max(t_bound, lo_t);
	scaled             = hi_t * ray_dir;
	bool is_born_at_hi = is_born_unchecked(dim, id, verts, scaled);
	while (expand && !is_born_at_hi && hi_t < MAX_RAY_BOUND) {
		hi_t          = std::max(hi_t * 2.0, 1.0);
		scaled        = hi_t * ray_dir;
		is_born_at_hi = is_born_unchecked(dim, id, verts, scaled);
	}
	if (!is_born_at_hi) {
		return std::nullopt;
	}

	while (hi_t - lo_t > tol) {
		const double mid_t = 0.5 * (lo_t + hi_t);
		scaled             = mid_t * ray_dir;
		if (is_born_unchecked(dim, id, verts, scaled)) {
			hi_t = mid_t;
		} else {
			lo_t = mid_t;
		}
	}
	return hi_t;
}

auto ChromaticMultifiltrationBase::ray_birth(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const double                             t_bound,
	const double                             lo_bound,
	const std::optional<double>              t_max,
	const double                             tol
) const -> std::optional<double> {
	std::array<Index, SIMPLEX_STACK_CAP> zero_stack{};
	std::vector<Index>                   zero_heap;
	size_t                               zero_count = 0;
	for (const Index v: verts) {
		if (ray_dir[colours_[v]] == 0.0) {
			if (zero_count < SIMPLEX_STACK_CAP) {
				zero_stack[zero_count++] = v;
			} else {
				if (zero_heap.empty()) {
					zero_heap.assign(zero_stack.begin(), zero_stack.end());
				}
				zero_heap.push_back(v);
				++zero_count;
			}
		}
	}
	if (zero_count > 0) {
		const std::span<const Index> zero_span =
			zero_heap.empty() ? std::span<const Index>{zero_stack.data(), zero_count}
			                  : std::span<const Index>{zero_heap};
		const auto birth_time = ray_birth_boundary(verts, ray_dir, zero_span);
		if (!birth_time.has_value() ||
		    (t_max.has_value() && *birth_time > t_bound * (1.0 + GEOM_TOL))) {
			return std::nullopt;
		}
		return std::max(lo_bound, *birth_time);
	}
	return ray_birth_interior(dim, id, verts, ray_dir, t_bound, lo_bound, !t_max.has_value(), tol);
}

auto ChromaticMultifiltrationBase::slice_along_ray(
	const Eigen::Ref<const Eigen::VectorXd>& direction,
	const std::optional<double>              t_max,
	const double                             tol
) const -> Filtration {
	validate_radii(direction);
	if ((direction.array() < 0.0).any() || !(direction.maxCoeff() > 0.0)) {
		throw std::invalid_argument("Ray direction must be non-negative and non-zero.");
	}
	if (t_max.has_value() && *t_max < 0.0) {
		throw std::invalid_argument("`t_max` must be non-negative.");
	}

	const Index  num_points = base_complex_.num_vertices();
	const Index  max_dim    = base_complex_.dimension();
	const Index  facet_dim  = facet_determined_above_dim();
	const double t_bound    = t_max.has_value() ? *t_max : infer_ray_bound(direction);

	Filtration sliced(num_points, max_dim);
	for (Index v = 0; v < num_points; ++v) {
		sliced.set_vertex_colour(v, colours_[v]);
	}

	constexpr double    nan_val = std::numeric_limits<double>::quiet_NaN();
	std::vector<double> prev_births(num_points, 0.0);

	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index         count = base_complex_.size_in_dimension(dim);
		std::vector<double> cur_births(count, nan_val);

		for (Index id = 0; id < count; ++id) {
			double lo_birth = 0.0;
			if (dim >= 2 || dim > facet_dim) {
				bool missing_facet = false;
				base_complex_.for_each_facet(dim, id, [&](const Index fid) {
					const double fb = prev_births[fid];
					if (std::isnan(fb)) {
						missing_facet = true;
					} else if (fb > lo_birth) {
						lo_birth = fb;
					}
				});
				if (missing_facet) {
					continue;
				}
			}

			const auto            verts = verts_of(dim, id);
			std::optional<double> birth_time;
			if (dim > facet_dim) {
				birth_time = lo_birth;
			} else {
				birth_time = ray_birth(dim, id, verts, direction, t_bound, lo_birth, t_max, tol);
			}
			if (birth_time.has_value()) {
				sliced.add_simplex_sorted_unchecked(verts, *birth_time);
				cur_births[id] = *birth_time;
			}
		}
		prev_births = std::move(cur_births);
	}
	sliced.propagate_colours();
	return sliced;
}

auto ChromaticMultifiltrationBase::grid_corners_pair_generic(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	const int num_0 = static_cast<int>(axis_0.size());
	const int num_1 = static_cast<int>(axis_1.size());
	if (num_0 == 0 || num_1 == 0) {
		return {};
	}

	const auto t_diag_opt  = diagonal_birth_time(dim, id);
	const int  i_below_end = t_diag_opt.has_value()
	                             ? lower_bound_index(axis_0, (*t_diag_opt) / (1.0 + DIAG_PRUNE_TOL))
	                             : 0;
	const int  j_below_end = t_diag_opt.has_value()
	                             ? lower_bound_index(axis_1, (*t_diag_opt) / (1.0 + DIAG_PRUNE_TOL))
	                             : 0;
	const int  i_above_start =
		t_diag_opt.has_value() ? lower_bound_index(axis_0, (*t_diag_opt) * (1.0 + DIAG_PRUNE_TOL))
		                       : num_0;
	const int j_above_start =
		t_diag_opt.has_value() ? lower_bound_index(axis_1, (*t_diag_opt) * (1.0 + DIAG_PRUNE_TOL))
		                       : num_1;

	// Downward-square pruning: (-inf, t*)^2 cannot contain any born grid point.
	if (t_diag_opt.has_value() && num_0 - 1 < i_below_end && num_1 - 1 < j_below_end) {
		return {};
	}

	Eigen::VectorXd radii_buf  = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(num_parameters_));
	auto            is_born_at = [&](const int idx_i, const int idx_j) -> bool {
		radii_buf[col_0] = axis_0[idx_i];
		radii_buf[col_1] = axis_1[idx_j];
		return is_born_unchecked(dim, id, verts, radii_buf);
	};

	const bool top_right_guaranteed = (i_above_start < num_0 && j_above_start < num_1);
	if (!top_right_guaranteed && !is_born_at(num_0 - 1, num_1 - 1)) {
		return {};
	}

	const int init_lo_i = (num_1 - 1 < j_below_end) ? i_below_end : 0;
	const int init_hi_i =
		(num_1 - 1 >= j_above_start && i_above_start < num_0) ? i_above_start : (num_0 - 1);
	const auto first_i = first_true_left(
		[&](const int idx) {
			return is_born_at(idx, num_1 - 1);
		},
		init_lo_i,
		init_hi_i,
		true
	);
	if (!first_i.has_value()) {
		return {};
	}

	int                    idx_i = *first_i;
	int                    idx_j = num_1 - 1;
	std::vector<GridTuple> corners;
	while (idx_i < num_0 && idx_j >= 0) {
		// If axis_0[idx_i] >= t* and axis_1[j_above_start] >= t*, (idx_i, j_above_start) is born.
		if (idx_i >= i_above_start && j_above_start < idx_j) {
			idx_j = j_above_start;
		}
		// If axis_0[idx_i] < t*, any born j must satisfy axis_1[j] >= t* (j >= j_below_end).
		const int j_lo = (idx_i < i_below_end) ? std::min(j_below_end, idx_j) : 0;
		idx_j          = first_true_right(
			[&](const int idx) {
				return is_born_at(idx_i, idx);
			},
			j_lo,
			idx_j
		);
		corners.push_back(GridTuple::make_pair(idx_i, idx_j));
		if (idx_j == 0) {
			break;
		}
		--idx_j;
		// If axis_1[idx_j] < t*, any born next_i must satisfy axis_0[next_i] >= t* (i >=
		// i_below_end).
		const int next_lo_i =
			(idx_j < j_below_end) ? std::max(idx_i + 1, i_below_end) : (idx_i + 1);
		const bool hi_known =
			(idx_j >= j_above_start && i_above_start < num_0 && next_lo_i <= i_above_start);
		const int  next_hi_i = hi_known ? i_above_start : (num_0 - 1);
		const auto next_i    = first_true_left(
			[&](const int idx) {
				return is_born_at(idx, idx_j);
			},
			next_lo_i,
			next_hi_i,
			hi_known
		);
		if (!next_i.has_value()) {
			break;
		}
		idx_i = *next_i;
	}
	return corners;
}

auto ChromaticMultifiltrationBase::grid_corners_pair(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
}

auto ChromaticMultifiltrationBase::embed_indices(
	const std::span<const Colour> present_cols,
	const std::vector<GridTuple>& sub_corners
) const -> std::vector<GridTuple> {
	if (present_cols.size() == num_parameters_) {
		bool identity = true;
		for (uint8_t k = 0; k < num_parameters_; ++k) {
			if (present_cols[k] != k) {
				identity = false;
				break;
			}
		}
		if (identity) {
			return sub_corners;
		}
	}

	std::vector<GridTuple> embedded;
	embedded.reserve(sub_corners.size());
	for (const GridTuple& sub_corner: sub_corners) {
		GridTuple full_corner;
		full_corner.size = num_parameters_;
		for (size_t pos = 0; pos < present_cols.size(); ++pos) {
			full_corner.coords[present_cols[pos]] = sub_corner.coords[pos];
		}
		embedded.push_back(full_corner);
	}
	return embedded;
}

auto ChromaticMultifiltrationBase::drop_axis_min_index(
	const Index                                dim,
	const Index                                id,
	const std::span<const Index>               verts,
	const Colour                               drop_col,
	const Eigen::Ref<const Eigen::VectorXd>&   drop_axis,
	const std::span<const Colour>              other_cols,
	const std::array<double, MAX_NUM_COLOURS>& other_radii,
	Eigen::VectorXd&                           radii_buf,
	const int                                  lo_bound,
	const int                                  hi_bound
) const -> std::optional<int> {
	const int num_drop = static_cast<int>(drop_axis.size());
	const int min_idx  = std::max(0, lo_bound);
	const int max_idx  = std::min(hi_bound, num_drop - 1);
	if (min_idx > max_idx) {
		return std::nullopt;
	}

	auto born_on_drop = [&](const int idx_j) -> bool {
		radii_buf[drop_col] = drop_axis[idx_j];
		return is_born_unchecked(dim, id, verts, radii_buf);
	};

	for (const Colour col: other_cols) {
		if (other_radii[col] == 0.0) {
			return first_true_left(born_on_drop, min_idx, max_idx);
		}
	}

	const auto r_star_opt = min_radius_for_colour(dim, id, verts, drop_col, other_radii);
	if (!r_star_opt.has_value()) {
		return first_true_left(born_on_drop, min_idx, max_idx);
	}
	const double r_star = *r_star_opt;
	if (!std::isfinite(r_star)) {
		return std::nullopt;
	}

	int j_min = lower_bound_index(drop_axis, r_star * (1.0 - GEOM_TOL));
	if (j_min < num_drop && drop_axis[j_min] == 0.0) {
		radii_buf[drop_col] = 0.0;
		if (!is_born_unchecked(dim, id, verts, radii_buf)) {
			j_min = upper_bound_index(drop_axis, 0.0);
		}
	}
	if (j_min <= max_idx) {
		return j_min;
	}
	return std::nullopt;
}

auto ChromaticMultifiltrationBase::grid_corners_drop_axis(
	const Index                         dim,
	const Index                         id,
	const std::span<const Index>        verts,
	const std::span<const Colour>       present,
	const Colour                        drop_col,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<GridTuple> {
	std::array<Colour, MAX_NUM_COLOURS> other_cols_buf{};
	std::array<int, MAX_NUM_COLOURS>    other_lens{};
	uint8_t                             num_other = 0;
	for (const Colour col: present) {
		if (col != drop_col) {
			other_cols_buf[num_other] = col;
			other_lens[num_other]     = static_cast<int>(axes[col].size());
			if (other_lens[num_other] == 0) {
				return {};
			}
			++num_other;
		}
	}
	const std::span<const Colour> other_cols(other_cols_buf.data(), num_other);
	const auto&                   drop_axis = axes[drop_col];
	const int                     num_drop  = static_cast<int>(drop_axis.size());
	if (num_drop == 0 || num_other == 0) {
		return {};
	}

	const auto t_diag_opt = diagonal_birth_time(dim, id);
	const int  j_below_end =
		t_diag_opt.has_value()
	        ? lower_bound_index(drop_axis, (*t_diag_opt) / (1.0 + DIAG_PRUNE_TOL))
	        : 0;
	const int j_above_start =
		t_diag_opt.has_value()
	        ? lower_bound_index(drop_axis, (*t_diag_opt) * (1.0 + DIAG_PRUNE_TOL))
	        : num_drop;

	Eigen::VectorXd                     radii_buf = Eigen::VectorXd::Zero(num_parameters_);
	std::array<double, MAX_NUM_COLOURS> other_radii{};
	std::vector<GridTuple>              candidates;
	std::vector<GridTuple>              zero_frontier;

	GridTuple other_idx;
	other_idx.size = num_other;
	int j_ub       = num_drop;

	while (true) {
		if (other_idx.coords[num_other - 1] == 0) {
			j_ub = num_drop;
		}

		bool skip_row = (j_ub == 0);
		if (!skip_row && !dominated_by_frontier(other_idx, zero_frontier)) {
			bool   has_negative = false;
			double max_other    = -std::numeric_limits<double>::infinity();
			double min_other    = std::numeric_limits<double>::infinity();
			for (uint8_t pos = 0; pos < num_other; ++pos) {
				const Colour col = other_cols[pos];
				const double val = axes[col][other_idx.coords[pos]];
				if (val < 0.0) {
					has_negative = true;
					break;
				}
				other_radii[col] = val;
				radii_buf[col]   = val;
				max_other        = std::max(max_other, val);
				min_other        = std::min(min_other, val);
			}
			if (!has_negative) {
				const int max_useful_j = (j_ub < num_drop) ? (j_ub - 1) : (num_drop - 1);
				bool      pruned_diag  = false;
				int       lo_bound     = 0;
				int       hi_bound     = max_useful_j;
				if (t_diag_opt.has_value()) {
					const double t_diag = *t_diag_opt;
					// Every reachable point (other_vals, drop_axis[j]) with j <= max_useful_j lies
					// strictly inside the empty downward box (-inf, t*)^s.
					if (std::max(max_other, drop_axis[max_useful_j]) * (1.0 + DIAG_PRUNE_TOL) <
					    t_diag) {
						pruned_diag = true;
					} else {
						if (max_other * (1.0 + DIAG_PRUNE_TOL) < t_diag) {
							lo_bound = j_below_end;
						}
						if (min_other >= t_diag * (1.0 + DIAG_PRUNE_TOL) &&
						    j_above_start < hi_bound) {
							hi_bound = j_above_start;
						}
					}
				}
				if (!pruned_diag) {
					const auto j_min = drop_axis_min_index(
						dim,
						id,
						verts,
						drop_col,
						drop_axis,
						other_cols,
						other_radii,
						radii_buf,
						lo_bound,
						hi_bound
					);
					if (j_min.has_value() && *j_min < j_ub) {
						j_ub = *j_min;
						if (*j_min == 0) {
							zero_frontier.push_back(other_idx);
						}
						GridTuple full_corner;
						full_corner.size = num_parameters_;
						for (uint8_t pos = 0; pos < num_other; ++pos) {
							full_corner.coords[other_cols[pos]] = other_idx.coords[pos];
						}
						full_corner.coords[drop_col] = *j_min;
						candidates.push_back(full_corner);
					}
				}
			}
		}

		// Advance lexicographic odometer; if j_ub == 0, jump directly past the innermost row.
		int carry_pos =
			skip_row ? static_cast<int>(num_other) - 2 : static_cast<int>(num_other) - 1;
		if (skip_row) {
			other_idx.coords[num_other - 1] = 0;
		}
		while (carry_pos >= 0) {
			++other_idx.coords[static_cast<size_t>(carry_pos)];
			if (other_idx.coords[static_cast<size_t>(carry_pos)] <
			    other_lens[static_cast<size_t>(carry_pos)]) {
				break;
			}
			other_idx.coords[static_cast<size_t>(carry_pos)] = 0;
			--carry_pos;
		}
		if (carry_pos < 0) {
			break;
		}
	}
	return pareto_minimal(std::move(candidates));
}

auto ChromaticMultifiltrationBase::minimal_grid_indices_nd(
	const Index                         dim,
	const Index                         id,
	const std::span<const Index>        verts,
	const std::span<const Colour>       present,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<GridTuple> {
	const auto                       num_pres = static_cast<uint8_t>(present.size());
	std::array<int, MAX_NUM_COLOURS> lens{};
	for (uint8_t pos = 0; pos < num_pres; ++pos) {
		lens[pos] = static_cast<int>(axes[present[pos]].size());
		if (lens[pos] == 0) {
			return {};
		}
	}

	Eigen::VectorXd        radii_buf = Eigen::VectorXd::Zero(num_parameters_);
	std::vector<GridTuple> born_indices;
	GridTuple              sub_idx;
	sub_idx.size = num_pres;

	while (true) {
		for (uint8_t pos = 0; pos < num_pres; ++pos) {
			const Colour col = present[pos];
			radii_buf[col]   = axes[col][sub_idx.coords[pos]];
		}
		if (is_born_unchecked(dim, id, verts, radii_buf)) {
			born_indices.push_back(sub_idx);
		}

		int carry_pos = static_cast<int>(num_pres) - 1;
		while (carry_pos >= 0) {
			++sub_idx.coords[static_cast<size_t>(carry_pos)];
			if (sub_idx.coords[static_cast<size_t>(carry_pos)] <
			    lens[static_cast<size_t>(carry_pos)]) {
				break;
			}
			sub_idx.coords[static_cast<size_t>(carry_pos)] = 0;
			--carry_pos;
		}
		if (carry_pos < 0) {
			break;
		}
	}
	return embed_indices(present, pareto_minimal(std::move(born_indices)));
}

auto ChromaticMultifiltrationBase::grid_corners_mono(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col,
	const Eigen::Ref<const Eigen::VectorXd>& axis
) const -> std::vector<GridTuple> {
	std::optional<double> mono_threshold;
	if (dim == 0) {
		mono_threshold = 0.0;
	} else {
		mono_threshold = get_mono_radius(dim, id, verts);
	}

	std::optional<int> idx_found;
	if (!mono_threshold.has_value()) {
		Eigen::VectorXd radii_buf = Eigen::VectorXd::Zero(num_parameters_);
		idx_found                 = first_true_left(
			[&](const int idx) {
				radii_buf[col] = axis[idx];
				return is_born_unchecked(dim, id, verts, radii_buf);
			},
			0,
			static_cast<int>(axis.size()) - 1
		);
	} else {
		const int idx_c = lower_bound_index(axis, (*mono_threshold) * (1.0 - GEOM_TOL));
		if (idx_c < axis.size()) {
			idx_found = idx_c;
		}
	}

	if (!idx_found.has_value()) {
		return {};
	}
	GridTuple corner;
	corner.size        = num_parameters_;
	corner.coords[col] = *idx_found;
	return {corner};
}

auto ChromaticMultifiltrationBase::grid_corners_simplex(
	const Index                         dim,
	const Index                         id,
	const std::span<const Index>        verts,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<GridTuple> {
	std::array<Colour, MAX_NUM_COLOURS> present_buf{};
	const auto                          present = present_colours(dim, id, present_buf);

	// Downward-box pruning: if every present axis ends strictly below the 1-parameter diagonal
	// birth time t*(sigma), sigma cannot be born anywhere on the grid.
	if (const auto t_diag_opt = diagonal_birth_time(dim, id); t_diag_opt.has_value()) {
		double max_grid_r = -std::numeric_limits<double>::infinity();
		for (const Colour col: present) {
			max_grid_r = std::max(max_grid_r, axes[col][axes[col].size() - 1]);
		}
		if (max_grid_r * (1.0 + DIAG_PRUNE_TOL) < *t_diag_opt) {
			return {};
		}
	}

	if (present.size() == 1) {
		return grid_corners_mono(dim, id, verts, present[0], axes[present[0]]);
	}
	if (present.size() == 2) {
		const Colour col_0 = present[0];
		const Colour col_1 = present[1];
		const auto   sub_corners =
			grid_corners_pair(dim, id, verts, col_0, col_1, axes[col_0], axes[col_1]);
		return embed_indices(present, sub_corners);
	}

	const auto drop_col = pick_drop_colour(dim, id, verts, present, axes);
	if (drop_col.has_value()) {
		return grid_corners_drop_axis(dim, id, verts, present, *drop_col, axes);
	}
	return minimal_grid_indices_nd(dim, id, verts, present, axes);
}

auto ChromaticMultifiltrationBase::helly_grid_corners(
	const Index                                dim,
	const Index                                id,
	const std::vector<std::vector<GridTuple>>& prev_corners,
	const std::vector<Eigen::VectorXd>&        axes
) const -> std::vector<GridTuple> {
	std::array<const std::vector<GridTuple>*, SIMPLEX_STACK_CAP> facet_stack{};
	std::vector<const std::vector<GridTuple>*>                   facet_heap;
	size_t                                                       n_facets = 0;
	bool                                                         empty    = false;

	base_complex_.for_each_facet(dim, id, [&](const Index fid) {
		const auto& fc = prev_corners[fid];
		if (fc.empty()) {
			empty = true;
			return;
		}
		if (n_facets < SIMPLEX_STACK_CAP) {
			facet_stack[n_facets++] = &fc;
		} else {
			if (facet_heap.empty()) {
				facet_heap.assign(facet_stack.begin(), facet_stack.end());
			}
			facet_heap.push_back(&fc);
			++n_facets;
		}
	});
	if (empty || n_facets == 0) {
		return {};
	}

	const std::span<const std::vector<GridTuple>* const> facet_span =
		facet_heap.empty()
	        ? std::span<const std::vector<GridTuple>* const>{facet_stack.data(), n_facets}
	        : std::span<const std::vector<GridTuple>* const>{facet_heap};
	if (num_parameters_ == 2) {
		return intersect_staircases_2d(
			facet_span,
			static_cast<int>(axes[0].size()),
			static_cast<int>(axes[1].size())
		);
	}
	return intersect_upper_sets_nd(facet_span);
}

auto ChromaticMultifiltrationBase::to_multicritical_grid_indices(
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<std::vector<std::vector<GridTuple>>> {
	validate_grid(axes);
	const Index max_dim   = base_complex_.dimension();
	const Index facet_dim = facet_determined_above_dim();

	std::vector<std::vector<std::vector<GridTuple>>> corners_by_dim(
		static_cast<size_t>(max_dim) + 1
	);

	for (Index dim = 0; dim <= max_dim; ++dim) {
		const Index count = base_complex_.size_in_dimension(dim);
		auto&       cur   = corners_by_dim[static_cast<size_t>(dim)];
		cur.resize(count);

		for (Index id = 0; id < count; ++id) {
			if (dim > facet_dim) {
				cur[id] = helly_grid_corners(dim, id, corners_by_dim[dim - 1], axes);
			} else {
				cur[id] = grid_corners_simplex(dim, id, verts_of(dim, id), axes);
			}
		}
	}
	return corners_by_dim;
}

auto ChromaticMultifiltrationBase::pick_drop_colour_for_verts(
	const std::span<const int64_t>      simplex,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::optional<Colour> {
	validate_grid(axes);
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return std::nullopt;
	}
	const auto [dim, id] = *resolved;
	std::array<Colour, MAX_NUM_COLOURS> present_buf{};
	const auto                          present = present_colours(dim, id, present_buf);
	return pick_drop_colour(dim, id, verts_of(dim, id), present, axes);
}

auto ChromaticMultifiltrationBase::grid_corners_drop_axis_for_verts(
	const std::span<const int64_t>      simplex,
	const Colour                        drop_col,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<GridTuple> {
	validate_grid(axes);
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return {};
	}
	const auto [dim, id] = *resolved;
	std::array<Colour, MAX_NUM_COLOURS> present_buf{};
	const auto                          present = present_colours(dim, id, present_buf);
	return grid_corners_drop_axis(dim, id, verts_of(dim, id), present, drop_col, axes);
}

auto ChromaticMultifiltrationBase::minimal_grid_indices_nd_for_verts(
	const std::span<const int64_t>      simplex,
	const std::vector<Eigen::VectorXd>& axes
) const -> std::vector<GridTuple> {
	validate_grid(axes);
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return {};
	}
	const auto [dim, id] = *resolved;
	std::array<Colour, MAX_NUM_COLOURS> present_buf{};
	const auto                          present = present_colours(dim, id, present_buf);
	return minimal_grid_indices_nd(dim, id, verts_of(dim, id), present, axes);
}

auto ChromaticMultifiltrationBase::grid_corners_pair_for_verts(
	const std::span<const int64_t>           simplex,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return {};
	}
	const auto [dim, id] = *resolved;
	return grid_corners_pair(dim, id, verts_of(dim, id), col_0, col_1, axis_0, axis_1);
}

auto ChromaticMultifiltrationBase::grid_corners_pair_generic_for_verts(
	const std::span<const int64_t>           simplex,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	const auto resolved = resolve_simplex(simplex);
	if (!resolved.has_value()) {
		return {};
	}
	const auto [dim, id] = *resolved;
	return grid_corners_pair_generic(dim, id, verts_of(dim, id), col_0, col_1, axis_0, axis_1);
}

}  // namespace chalc::multifiltration
