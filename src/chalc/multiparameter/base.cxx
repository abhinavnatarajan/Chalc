#include <algorithm>
#include <bit>
#include <chalc/chromatic/chromatic.h>
#include <chalc/multiparameter/base.h>
#include <cmath>
#include <limits>
#include <numeric>
#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>
#include <oneapi/tbb/task_arena.h>
#include <oneapi/tbb/task_group.h>
#include <stdexcept>
#include <string>
#include <utility>

namespace chalc::multiparameter {

namespace {

// Stack buffer capacity for simplex vertex lists and facet pointer arrays
// before spilling to heap allocation (covers simplices up to dimension 63).
constexpr size_t SIMPLEX_STACK_CAP = 64;

// TBB parallelization thresholds and grain sizes for multiparameter queries.
// Because individual 3D Alpha / DelCech grid sweeps can vary sharply in cost
// (from O(1) monochromatic lookups to multi-millisecond NLopt 3-colour solves),
// the grid grain size is kept small so TBB's auto_partitioner can work-steal
// evenly without straggler tails.
constexpr Index PARALLEL_GRID_SIMPLEX_THRESHOLD = 64;
constexpr Index PARALLEL_GRID_GRAIN_SIZE        = 16;
constexpr Index PARALLEL_HELLY_THRESHOLD        = 512;
constexpr Index PARALLEL_HELLY_GRAIN_SIZE       = 256;
constexpr Index PARALLEL_RAY_THRESHOLD          = 128;
constexpr Index PARALLEL_RAY_GRAIN_SIZE         = 32;
constexpr Index PARALLEL_FILT_THRESHOLD         = 256;
constexpr Index PARALLEL_FILT_GRAIN_SIZE        = 64;

// Validate an optional thread-count cap, rejecting non-positive values.
void validate_max_num_threads(const std::optional<int> max_num_threads) {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw std::invalid_argument("`max_num_threads` must be positive.");
	}
}

// Construct a OneAPI TBB task arena matching the 1-parameter `chalc::chromatic`
// threading convention (one hardware thread per physical core to avoid SMT
// contention on floating-point and solver workloads).
[[nodiscard]]
auto make_task_arena(const std::optional<int> max_num_threads) -> oneapi::tbb::task_arena {
	return oneapi::tbb::task_arena(
		oneapi::tbb::task_arena::constraints{
			.numa_id         = oneapi::tbb::task_arena::automatic,
			.max_concurrency = max_num_threads.value_or(int{oneapi::tbb::task_arena::automatic}),
			.core_type       = oneapi::tbb::task_arena::automatic,
			.max_threads_per_core = 1,
		}
	);
}

// Validate inputs and construct the underlying 1-parameter chromatic complex
// selected by `complex_kind` (`Delaunay`, `DelCech`, or `Alpha`), honouring
// `max_num_threads` (sequential execution when `*max_num_threads == 1`).
[[nodiscard]]
auto build_base_complex(
	const Eigen::MatrixXd&     points,
	const std::vector<Colour>& colours,
	const BaseComplexKind      complex_kind,
	const std::optional<int>   max_num_threads
) -> Filtration {
	validate_point_cloud_and_colours(points, colours);
	validate_max_num_threads(max_num_threads);
	const bool force_serial = max_num_threads.has_value() && *max_num_threads == 1;
	switch (complex_kind) {
		case BaseComplexKind::Delaunay :
			if (force_serial) {
				return chalc::delaunay<CGAL::Sequential_tag>(points, colours);
			}
			if (max_num_threads.has_value()) {
				std::optional<Filtration> complex;
				make_task_arena(max_num_threads).execute([&]() -> void {
					complex.emplace(chalc::delaunay<CGAL::Parallel_tag>(points, colours));
				});
				return std::move(*complex);
			}
			return chalc::delaunay<CGAL::Parallel_tag>(points, colours);
		case BaseComplexKind::DelCech :
			if (force_serial) {
				return chalc::delaunay_cech<ArithmeticPrecision::DOUBLE>(points, colours);
			}
			return chalc::delaunay_cech_parallel<ArithmeticPrecision::DOUBLE>(
				points,
				colours,
				max_num_threads
			);
		case BaseComplexKind::Alpha :
			if (force_serial) {
				return chalc::alpha<ArithmeticPrecision::DOUBLE>(points, colours);
			}
			return chalc::alpha_parallel<ArithmeticPrecision::DOUBLE>(
				points,
				colours,
				max_num_threads
			);
	}
	throw std::invalid_argument("Unsupported BaseComplexKind.");
}

}  // namespace

void validate_point_cloud_and_colours(
	const Eigen::MatrixXd&     points,
	const std::vector<Colour>& colours
) {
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
	for (const Colour col: colours) {
		if (col >= MAX_NUM_COLOURS) {
			throw std::invalid_argument("Colour index exceeds MAX_NUM_COLOURS.");
		}
	}
}

ChromaticMultifiltrationBase::ChromaticMultifiltrationBase(
	Eigen::MatrixXd          points,
	std::vector<Colour>      colours,
	const BaseComplexKind    complex_kind,
	const std::optional<int> max_num_threads
) :
	points_(std::move(points)),
	colours_(std::move(colours)),
	base_complex_(build_base_complex(points_, colours_, complex_kind, max_num_threads)),
	default_max_num_threads_(max_num_threads) {
	Colour max_colour = 0;
	for (const Colour col: colours_) {
		max_colour = std::max(max_colour, col);
	}
	num_parameters_ = static_cast<uint8_t>(max_colour + 1);

	indices_by_colour_.resize(num_parameters_);
	for (size_t vert = 0; vert < colours_.size(); ++vert) {
		indices_by_colour_[colours_[vert]].push_back(static_cast<Index>(vert));
	}

	// Pre-flatten simplex vertex sequences per dimension for O(1) cache-friendly
	// access, and pre-sort dense IDs lexicographically by vertex tuple for
	// deterministic iteration order in Python exports.
	const Index max_dim = base_complex_.dimension();
	flat_verts_by_dim_.resize(static_cast<size_t>(max_dim) + 1);
	ordered_ids_by_dim_.resize(static_cast<size_t>(max_dim) + 1);

	for (Index dim = 0; dim <= max_dim; ++dim) {
		const Index  num_simplices = base_complex_.size_in_dimension(dim);
		const size_t stride        = static_cast<size_t>(dim) + 1;
		auto&        flat_verts    = flat_verts_by_dim_[static_cast<size_t>(dim)];
		flat_verts.resize(static_cast<size_t>(num_simplices) * stride);
		for (Index id = 0; id < num_simplices; ++id) {
			base_complex_.vertex_idxs_into(
				dim,
				id,
				std::span<Index>{flat_verts}.subspan(static_cast<size_t>(id) * stride, stride)
			);
		}

		auto& sorted_ids = ordered_ids_by_dim_[static_cast<size_t>(dim)];
		sorted_ids.resize(num_simplices);
		std::ranges::iota(sorted_ids, Index{0});
		std::ranges::sort(
			sorted_ids,
			[&flat_verts, stride](const Index lhs_id, const Index rhs_id) -> bool {
				const auto flat_span = std::span<const Index>{flat_verts};
				const auto lhs_verts =
					flat_span.subspan(static_cast<size_t>(lhs_id) * stride, stride);
				const auto rhs_verts =
					flat_span.subspan(static_cast<size_t>(rhs_id) * stride, stride);
				return std::ranges::lexicographical_compare(lhs_verts, rhs_verts);
			}
		);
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
		for (Eigen::Index idx = 1; idx < axis.size(); ++idx) {
			if (!(axis[idx] > axis[idx - 1])) {
				throw std::invalid_argument("Each grid axis must be strictly increasing.");
			}
		}
	}
}

auto ChromaticMultifiltrationBase::resolve_simplex(const std::span<const int64_t> simplex) const
	-> std::optional<std::pair<Index, Index>> {
	const size_t num_verts_in_simplex = simplex.size();
	if (num_verts_in_simplex == 0) {
		return std::nullopt;
	}
	const Index total_verts = base_complex_.num_vertices();
	const Index max_dim     = base_complex_.dimension();

	std::array<Index, SIMPLEX_STACK_CAP> stack_buf{};
	std::vector<Index>                   heap_buf;
	if (num_verts_in_simplex > SIMPLEX_STACK_CAP) {
		heap_buf.resize(num_verts_in_simplex);
	}
	const std::span<Index> sorted_verts =
		heap_buf.empty() ? std::span<Index>{stack_buf}.first(num_verts_in_simplex)
		                 : std::span<Index>{heap_buf};

	bool out_of_range = (num_verts_in_simplex - 1 > static_cast<size_t>(max_dim));
	for (size_t i = 0; i < num_verts_in_simplex; ++i) {
		const int64_t vert = simplex[i];
		if (vert < 0) {
			throw std::invalid_argument("Vertex label must be non-negative.");
		}
		if (static_cast<uint64_t>(vert) >= static_cast<uint64_t>(total_verts)) {
			out_of_range = true;
		} else {
			sorted_verts[i] = static_cast<Index>(vert);
		}
	}
	if (out_of_range) {
		// Still reject duplicate vertices even when an index is out of range,
		// matching `Filtration::has_simplex` validation semantics.
		std::vector<int64_t> sorted_raw(simplex.begin(), simplex.end());
		std::ranges::sort(sorted_raw);
		if (std::ranges::adjacent_find(sorted_raw) != sorted_raw.end()) {
			throw std::invalid_argument("Vertex sequence contains duplicate vertices.");
		}
		return std::nullopt;
	}

	std::ranges::sort(sorted_verts);
	if (std::ranges::adjacent_find(sorted_verts) != sorted_verts.end()) {
		throw std::invalid_argument("Vertex sequence contains duplicate vertices.");
	}

	const Index simplex_id = base_complex_.find_simplex_sorted_unchecked(sorted_verts);
	if (simplex_id == INVALID_IDX) {
		return std::nullopt;
	}
	return std::make_pair(static_cast<Index>(num_verts_in_simplex - 1), simplex_id);
}

auto ChromaticMultifiltrationBase::present_colours(
	const Index                          dim,
	const Index                          id,
	std::array<Colour, MAX_NUM_COLOURS>& out_colours_buf
) const -> std::span<const Colour> {
	Colours mask  = base_complex_.colours_at(dim, id);
	size_t  count = 0;
	while (mask != 0) {
		const int col             = std::countr_zero(mask);
		out_colours_buf[count++]  = static_cast<Colour>(col);
		mask                     &= static_cast<Colours>(mask - 1);
	}
	return std::span<const Colour>{out_colours_buf}.first(count);
}

auto ChromaticMultifiltrationBase::min_dist_sq_to_colour() const -> const Eigen::MatrixXd& {
	std::call_once(min_dist_sq_once_, [this]() -> void {
		const Eigen::Index num_points = points_.cols();
		// Shift by points_.col(0) before squaring to prevent far-from-origin
		// cancellation across all pairwise distances.
		const Eigen::MatrixXd shifted_pts = points_.colwise() - points_.col(0);

		min_dist_sq_to_colour_.resize(num_points, static_cast<Eigen::Index>(num_parameters_));
		for (uint8_t col = 0; col < num_parameters_; ++col) {
			const auto& colour_verts = indices_by_colour_[col];
			for (Eigen::Index vert = 0; vert < num_points; ++vert) {
				double min_sq_dist = std::numeric_limits<double>::infinity();
				for (const Index candidate: colour_verts) {
					const double sq_dist = (shifted_pts.col(vert) -
					                        shifted_pts.col(static_cast<Eigen::Index>(candidate)))
					                           .squaredNorm();
					min_sq_dist          = std::min(sq_dist, min_sq_dist);
				}
				min_dist_sq_to_colour_(vert, static_cast<Eigen::Index>(col)) = min_sq_dist;
			}
		}
	});
	return min_dist_sq_to_colour_;
}

auto ChromaticMultifiltrationBase::is_nearest_of_colour(
	const Index  zero_vert,
	const Index  other_vert,
	const double dist_to_zero
) const -> bool {
	const auto&  min_sq_dists = min_dist_sq_to_colour();
	const Colour other_col    = colours_[other_vert];
	const double voronoi_dist = std::sqrt(
		min_sq_dists(static_cast<Eigen::Index>(zero_vert), static_cast<Eigen::Index>(other_col))
	);
	return dist_to_zero <= voronoi_dist * (1.0 + GEOM_TOL);
}

auto ChromaticMultifiltrationBase::is_born_boundary(
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	// A point with radius 0 collapses its closed ball to a single point {x_u}.
	// Because distinct input points have distinct spatial coordinates, a
	// simplex with >= 2 zero-radius vertices can never have a common point.
	Index  zero_vert  = INVALID_IDX;
	size_t zero_count = 0;
	for (const Index vert: verts) {
		if (radii[colours_[vert]] == 0.0) {
			zero_vert = vert;
			++zero_count;
		}
	}
	if (zero_count != 1) {
		return false;
	}

	// The unique zero-radius point `zero_pt` is the only candidate witness; it
	// must lie inside the ball and colour-c Voronoi cell of every other vertex.
	const auto zero_pt = points_.col(static_cast<Eigen::Index>(zero_vert));
	return std::ranges::all_of(verts, [&](const Index other_vert) -> bool {
		if (other_vert == zero_vert) {
			return true;
		}
		const Colour other_col = colours_[other_vert];
		const double dist_to_zero =
			(points_.col(static_cast<Eigen::Index>(other_vert)) - zero_pt).norm();
		if (dist_to_zero > radii[other_col] * (1.0 + GEOM_TOL)) {
			return false;
		}
		return is_nearest_of_colour(zero_vert, other_vert, dist_to_zero);
	});
}

auto ChromaticMultifiltrationBase::boundary_min_other_radius(
	const std::span<const Index> verts,
	const Colour                 zero_colour
) const -> double {
	constexpr double inf        = std::numeric_limits<double>::infinity();
	Index            zero_vert  = INVALID_IDX;
	size_t           zero_count = 0;
	for (const Index vert: verts) {
		if (colours_[vert] == zero_colour) {
			zero_vert = vert;
			++zero_count;
		}
	}
	if (zero_count != 1) {
		return inf;
	}

	const auto zero_pt          = points_.col(static_cast<Eigen::Index>(zero_vert));
	double     min_other_radius = 0.0;
	for (const Index other_vert: verts) {
		if (other_vert == zero_vert) {
			continue;
		}
		const double dist_to_zero =
			(points_.col(static_cast<Eigen::Index>(other_vert)) - zero_pt).norm();
		if (!is_nearest_of_colour(zero_vert, other_vert, dist_to_zero)) {
			return inf;
		}
		if (colours_[other_vert] != zero_colour) {
			min_other_radius = std::max(min_other_radius, dist_to_zero);
		}
	}
	return min_other_radius;
}

auto ChromaticMultifiltrationBase::snap_pair_curve_to_grid(
	const std::span<const Index>             verts,
	const Colour                             col_first,
	const Colour                             col_second,
	const Eigen::Ref<const Eigen::VectorXd>& axis_first,
	const Eigen::Ref<const Eigen::VectorXd>& axis_second,
	const Eigen::Ref<const Eigen::VectorXd>& threshold_second,
	const bool                               swapped
) const -> std::vector<GridTuple> {
	constexpr double inf = std::numeric_limits<double>::infinity();
	const double     r_second_at_zero_first =
		axis_has_zero(axis_first) ? boundary_min_other_radius(verts, col_first) : inf;
	const double r_first_at_zero_second =
		axis_has_zero(axis_second) ? boundary_min_other_radius(verts, col_second) : inf;
	return corners_from_curve_2d(
		axis_first,
		axis_second,
		threshold_second,
		r_second_at_zero_first,
		r_first_at_zero_second,
		swapped
	);
}

auto ChromaticMultifiltrationBase::grid_corners_bichromatic_edge(
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1,
	const double                             edge_length
) const -> std::vector<GridTuple> {
	constexpr double inf = std::numeric_limits<double>::infinity();
	Eigen::VectorXd  r1_threshold(axis_0.size());
	for (Eigen::Index idx = 0; idx < axis_0.size(); ++idx) {
		r1_threshold[idx] = (axis_0[idx] > 0.0) ? std::max(0.0, edge_length - axis_0[idx]) : inf;
	}
	return snap_pair_curve_to_grid(verts, col_0, col_1, axis_0, axis_1, r1_threshold);
}

auto ChromaticMultifiltrationBase::is_born_unchecked(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	bool has_zero_radius = false;
	for (const Index vert: verts) {
		const double radius = radii[colours_[vert]];
		if (radius < 0.0) {
			return false;
		}
		if (radius == 0.0) {
			has_zero_radius = true;
		}
	}
	if (dim == 0) {
		return true;
	}
	if (has_zero_radius) {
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

auto ChromaticMultifiltrationBase::resolve_max_num_threads(
	const std::optional<int> override_threads
) const -> std::optional<int> {
	if (override_threads.has_value()) {
		validate_max_num_threads(override_threads);
		return override_threads;
	}
	return default_max_num_threads_;
}

auto ChromaticMultifiltrationBase::filtration_at(
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const std::optional<int>                 max_num_threads
) const -> Filtration {
	validate_radii(radii);
	if ((radii.array() < 0.0).any()) {
		throw std::invalid_argument("Radii must be non-negative for `filtration_at`.");
	}
	const std::optional<int> eff_threads  = resolve_max_num_threads(max_num_threads);
	const bool               use_parallel = !eff_threads.has_value() || *eff_threads > 1;

	const Index num_points = base_complex_.num_vertices();
	const Index max_dim    = base_complex_.dimension();
	const Index facet_dim  = facet_determined_above_dim();

	Filtration subcomplex(num_points, max_dim);
	for (Index vert = 0; vert < num_points; ++vert) {
		subcomplex.set_vertex_colour(vert, colours_[vert]);
	}

	std::optional<oneapi::tbb::task_arena> arena;

	// Sweep bottom-up by dimension so every simplex can skip geometric checks
	// if any codimension-1 facet failed to be born (downward closure), and
	// simplices above `facet_dim` are accepted directly once all facets are born.
	// Within each dimension, birth flags are evaluated independently into
	// `cur_dim_born` (optionally in parallel) and then inserted serially in
	// ascending simplex ID order so the output `Filtration` is deterministic.
	std::vector<uint8_t> prev_dim_born(num_points, 1);
	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index          num_simplices = base_complex_.size_in_dimension(dim);
		std::vector<uint8_t> cur_dim_born(num_simplices, 0);

		const auto eval_simplex = [&](const Index id) -> void {
			if (dim > facet_dim || dim >= 2) {
				bool all_facets_born = true;
				base_complex_.for_each_facet(dim, id, [&](const Index facet_id) -> void {
					if (prev_dim_born[facet_id] == 0) {
						all_facets_born = false;
					}
				});
				if (!all_facets_born) {
					return;
				}
			}

			if (dim > facet_dim || is_born_unchecked(dim, id, verts_of(dim, id), radii)) {
				cur_dim_born[id] = 1;
			}
		};

		if (use_parallel && dim <= facet_dim && num_simplices >= PARALLEL_FILT_THRESHOLD) {
			if (!arena.has_value()) {
				arena.emplace(make_task_arena(eff_threads));
			}
			arena->execute([&]() -> void {
				oneapi::tbb::parallel_for(
					oneapi::tbb::blocked_range<Index>(0, num_simplices, PARALLEL_FILT_GRAIN_SIZE),
					[&](const oneapi::tbb::blocked_range<Index>& range) -> void {
						for (Index id = range.begin(); id != range.end(); ++id) {
							eval_simplex(id);
						}
					}
				);
			});
		} else {
			for (Index id = 0; id < num_simplices; ++id) {
				eval_simplex(id);
			}
		}

		for (Index id = 0; id < num_simplices; ++id) {
			if (cur_dim_born[id] != 0) {
				subcomplex.add_simplex_sorted_unchecked(verts_of(dim, id), 0.0);
			}
		}
		prev_dim_born = std::move(cur_dim_born);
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
	const Eigen::VectorXd coord_spans = points_.rowwise().maxCoeff() - points_.rowwise().minCoeff();
	const double          bbox_diag   = coord_spans.norm();
	double                min_pos_rate = std::numeric_limits<double>::infinity();
	for (double col: ray_dir) {
		if (col > 0.0 && col < min_pos_rate) {
			min_pos_rate = col;
		}
	}
	return std::max(1.0, (bbox_diag / min_pos_rate) * 1.1);
}

auto ChromaticMultifiltrationBase::ray_birth_boundary(
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const std::span<const Index>             zero_dir_verts
) const -> std::optional<double> {
	// Along a ray r(t) = t * ray_dir with ray_dir[c] == 0 for some present
	// colour, r(t) remains on the boundary hyperplane for all t >= 0. Birth
	// requires a unique zero-speed vertex `zero_vert` lying in the colour-c
	// Voronoi cell of every other vertex v, entering at t = max_v ||v - u|| / q_{mu(v)}.
	if (zero_dir_verts.size() != 1) {
		return std::nullopt;
	}
	const Index zero_vert  = zero_dir_verts[0];
	const auto  zero_pt    = points_.col(static_cast<Eigen::Index>(zero_vert));
	double      birth_time = 0.0;
	for (const Index other_vert: verts) {
		if (other_vert == zero_vert) {
			continue;
		}
		const Colour other_col = colours_[other_vert];
		const double dist_to_zero =
			(points_.col(static_cast<Eigen::Index>(other_vert)) - zero_pt).norm();
		if (!is_nearest_of_colour(zero_vert, other_vert, dist_to_zero)) {
			return std::nullopt;
		}
		if (ray_dir[other_col] > 0.0) {
			birth_time = std::max(birth_time, dist_to_zero / ray_dir[other_col]);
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
	// A monochromatic simplex depends only on a single colour coordinate c, so
	// its exact ray birth time is simply mono_radius / ray_dir[c].
	if (std::popcount(base_complex_.colours_at(dim, id)) == 1) {
		const auto mono_radius = get_mono_radius(dim, id, verts);
		if (mono_radius.has_value()) {
			return *mono_radius / ray_dir[colours_[verts[0]]];
		}
	}
	return std::nullopt;
}

auto ChromaticMultifiltrationBase::ray_birth_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const double                             upper_ray_param,
	const double                             lower_ray_param,
	const bool                               expand_upper_bound,
	const double                             ray_param_tol
) const -> std::optional<double> {
	const auto exact_birth = closed_form_ray_birth_interior(dim, id, verts, ray_dir);
	if (exact_birth.has_value()) {
		if (!std::isfinite(*exact_birth) ||
		    (!expand_upper_bound && *exact_birth > upper_ray_param * (1.0 + GEOM_TOL))) {
			return std::nullopt;
		}
		return std::max(lower_ray_param, *exact_birth);
	}

	// Start bisection at `lower_ray_param` (the maximum birth parameter across all facets).
	double lo_param = std::max(0.0, lower_ray_param);
	if (!expand_upper_bound && lo_param > upper_ray_param * (1.0 + GEOM_TOL)) {
		return std::nullopt;
	}
	RadiiVec scaled_radii = lo_param * ray_dir;
	if (is_born_unchecked(dim, id, verts, scaled_radii)) {
		return lo_param;
	}

	// Establish an upper bracket `hi_param` where the simplex is born (doubling
	// geometrically up to MAX_RAY_BOUND if no user `t_max` was specified).
	double hi_param    = std::max(upper_ray_param, lo_param);
	scaled_radii       = hi_param * ray_dir;
	bool is_born_at_hi = is_born_unchecked(dim, id, verts, scaled_radii);
	while (expand_upper_bound && !is_born_at_hi && hi_param < MAX_RAY_BOUND) {
		hi_param      = std::max(hi_param * 2.0, 1.0);
		scaled_radii  = hi_param * ray_dir;
		is_born_at_hi = is_born_unchecked(dim, id, verts, scaled_radii);
	}
	if (!is_born_at_hi) {
		return std::nullopt;
	}

	// Standard bisection preserving invariant: not born at lo_param, born at hi_param.
	while (hi_param - lo_param > ray_param_tol) {
		const double mid_param = 0.5 * (lo_param + hi_param);
		scaled_radii           = mid_param * ray_dir;
		if (is_born_unchecked(dim, id, verts, scaled_radii)) {
			hi_param = mid_param;
		} else {
			lo_param = mid_param;
		}
	}
	return hi_param;
}

auto ChromaticMultifiltrationBase::ray_birth(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const double                             upper_ray_param,
	const double                             lower_ray_param,
	const std::optional<double>              t_max,
	const double                             ray_param_tol
) const -> std::optional<double> {
	std::array<Index, SIMPLEX_STACK_CAP> zero_stack{};
	std::vector<Index>                   zero_heap;
	size_t                               zero_count = 0;
	for (const Index vert: verts) {
		if (ray_dir[colours_[vert]] == 0.0) {
			if (zero_count < SIMPLEX_STACK_CAP) {
				zero_stack[zero_count++] = vert;
			} else {
				if (zero_heap.empty()) {
					zero_heap.assign(zero_stack.begin(), zero_stack.end());
				}
				zero_heap.push_back(vert);
				++zero_count;
			}
		}
	}
	if (zero_count > 0) {
		const std::span<const Index> zero_span =
			zero_heap.empty() ? std::span<const Index>{zero_stack}.first(zero_count)
			                  : std::span<const Index>{zero_heap};
		const auto birth_time = ray_birth_boundary(verts, ray_dir, zero_span);
		if (!birth_time.has_value() ||
		    (t_max.has_value() && *birth_time > upper_ray_param * (1.0 + GEOM_TOL))) {
			return std::nullopt;
		}
		return std::max(lower_ray_param, *birth_time);
	}
	return ray_birth_interior(
		dim,
		id,
		verts,
		ray_dir,
		upper_ray_param,
		lower_ray_param,
		!t_max.has_value(),
		ray_param_tol
	);
}

auto ChromaticMultifiltrationBase::slice_along_ray(
	const Eigen::Ref<const Eigen::VectorXd>& direction,
	const std::optional<double>              t_max,
	const double                             tol,
	const std::optional<int>                 max_num_threads
) const -> Filtration {
	validate_radii(direction);
	if ((direction.array() < 0.0).any() || !(direction.maxCoeff() > 0.0)) {
		throw std::invalid_argument("Ray direction must be non-negative and non-zero.");
	}
	if (t_max.has_value() && *t_max < 0.0) {
		throw std::invalid_argument("`t_max` must be non-negative.");
	}
	const std::optional<int> eff_threads  = resolve_max_num_threads(max_num_threads);
	const bool               use_parallel = !eff_threads.has_value() || *eff_threads > 1;

	const Index  num_points = base_complex_.num_vertices();
	const Index  max_dim    = base_complex_.dimension();
	const Index  facet_dim  = facet_determined_above_dim();
	const double t_bound    = t_max.has_value() ? *t_max : infer_ray_bound(direction);

	Filtration sliced(num_points, max_dim);
	for (Index vert = 0; vert < num_points; ++vert) {
		sliced.set_vertex_colour(vert, colours_[vert]);
	}

	std::optional<oneapi::tbb::task_arena> arena;

	// Bottom-up dimension sweep: every simplex uses the maximum birth time of
	// its codimension-1 facets as a tight lower bound (and exact birth time
	// above `facet_dim`), skipping any simplex with an unborn facet. Within each
	// dimension, birth times are computed independently into `cur_dim_births`
	// (optionally in parallel) and inserted serially in ascending ID order.
	constexpr double    nan_val = std::numeric_limits<double>::quiet_NaN();
	std::vector<double> prev_dim_births(num_points, 0.0);

	for (Index dim = 1; dim <= max_dim; ++dim) {
		const Index         num_simplices = base_complex_.size_in_dimension(dim);
		std::vector<double> cur_dim_births(num_simplices, nan_val);

		const auto eval_simplex = [&](const Index id) -> void {
			double max_facet_birth = 0.0;
			if (dim >= 2 || dim > facet_dim) {
				bool has_missing_facet = false;
				base_complex_.for_each_facet(dim, id, [&](const Index facet_id) -> void {
					const double facet_birth = prev_dim_births[facet_id];
					if (std::isnan(facet_birth)) {
						has_missing_facet = true;
					} else if (facet_birth > max_facet_birth) {
						max_facet_birth = facet_birth;
					}
				});
				if (has_missing_facet) {
					return;
				}
			}

			std::optional<double> birth_time;
			if (dim > facet_dim) {
				birth_time = max_facet_birth;
			} else {
				birth_time = ray_birth(
					dim,
					id,
					verts_of(dim, id),
					direction,
					t_bound,
					max_facet_birth,
					t_max,
					tol
				);
			}
			if (birth_time.has_value()) {
				cur_dim_births[id] = *birth_time;
			}
		};

		if (use_parallel && dim <= facet_dim && num_simplices >= PARALLEL_RAY_THRESHOLD) {
			if (!arena.has_value()) {
				arena.emplace(make_task_arena(eff_threads));
			}
			arena->execute([&]() -> void {
				oneapi::tbb::parallel_for(
					oneapi::tbb::blocked_range<Index>(0, num_simplices, PARALLEL_RAY_GRAIN_SIZE),
					[&](const oneapi::tbb::blocked_range<Index>& range) -> void {
						for (Index id = range.begin(); id != range.end(); ++id) {
							eval_simplex(id);
						}
					}
				);
			});
		} else {
			for (Index id = 0; id < num_simplices; ++id) {
				eval_simplex(id);
			}
		}

		for (Index id = 0; id < num_simplices; ++id) {
			if (!std::isnan(cur_dim_births[id])) {
				sliced.add_simplex_sorted_unchecked(verts_of(dim, id), cur_dim_births[id]);
			}
		}
		prev_dim_births = std::move(cur_dim_births);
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
	const int num_axis_0 = static_cast<int>(axis_0.size());
	const int num_axis_1 = static_cast<int>(axis_1.size());
	if (num_axis_0 == 0 || num_axis_1 == 0) {
		return {};
	}

	// Precompute 1-parameter diagonal birth bounds t*(sigma):
	//   - No point in (-inf, t*)^2 can be born: if row i has axis_0[i] < t*,
	//     any born column j must satisfy j >= j_below_end (and symmetrically).
	//   - Every point in [t*, +inf)^2 is guaranteed born: once i >= i_above_start
	//     and j >= j_above_start, we can shrink upper search brackets without
	//     extra predicate calls.
	// We partition each axis into a `below` and `above` region based on the diagonal
	// birth time, plus a tolerance band:
	// [-inf, below_end), [below_end, above_start], [above_start, inf)
	const auto diagonal_birth = diagonal_birth_time(dim, id);
	const int  i_below_end =
		diagonal_birth.has_value()
	        ? lower_bound_index(axis_0, (*diagonal_birth) / (1.0 + DIAG_PRUNE_TOL))
	        : 0;
	const int j_below_end =
		diagonal_birth.has_value()
	        ? lower_bound_index(axis_1, (*diagonal_birth) / (1.0 + DIAG_PRUNE_TOL))
	        : 0;
	const int i_above_start =
		diagonal_birth.has_value()
	        ? lower_bound_index(axis_0, (*diagonal_birth) * (1.0 + DIAG_PRUNE_TOL))
	        : num_axis_0;
	const int j_above_start =
		diagonal_birth.has_value()
	        ? lower_bound_index(axis_1, (*diagonal_birth) * (1.0 + DIAG_PRUNE_TOL))
	        : num_axis_1;

	// If the entire grid lies strictly inside (-inf, t*)^2, return empty immediately.
	if (diagonal_birth.has_value() && num_axis_0 - 1 < i_below_end &&
	    num_axis_1 - 1 < j_below_end) {
		return {};
	}

	RadiiVec radii_buf  = RadiiVec::Zero(static_cast<Eigen::Index>(num_parameters_));
	auto     is_born_at = [&](const int row_i, const int col_j) -> bool {
		radii_buf[col_0] = axis_0[row_i];
		radii_buf[col_1] = axis_1[col_j];
		return is_born_unchecked(dim, id, verts, radii_buf);
	};

	// If the top right corner is infeasible, return empty immediately.
	const bool top_right_guaranteed = (i_above_start < num_axis_0 && j_above_start < num_axis_1);
	if (!top_right_guaranteed && !is_born_at(num_axis_0 - 1, num_axis_1 - 1)) {
		return {};
	}

	// Find the first row `first_i` where the simplex is born along the right edge
	// j = num_axis_1 - 1.
	const int  init_lo_i = (num_axis_1 - 1 < j_below_end) ? i_below_end : 0;
	const int  init_hi_i = (num_axis_1 - 1 >= j_above_start && i_above_start < num_axis_0)
	                           ? i_above_start
	                           : (num_axis_0 - 1);
	const auto first_i   = first_true_left(
		[&](const int row_i) -> bool {
			return is_born_at(row_i, num_axis_1 - 1);
		},
		init_lo_i,
		init_hi_i,
		/*hi_known_true=*/true
	);
	if (!first_i.has_value()) {
		return {};
	}

	// Walk the monotone staircase from bottom-right toward top-left:
	//   1. At current `row_i`, gallop leftward from `col_j` to find the minimal
	//      born column, emitting Pareto corner (row_i, col_j).
	//   2. Step up and left to `(row_i + 1, col_j - 1)` and gallop up
	//      locate the next row where the staircase drops again.
	int                    row_i = *first_i;
	int                    col_j = num_axis_1 - 1;
	std::vector<GridTuple> corners;
	while (row_i < num_axis_0 && col_j >= 0) {
		if (row_i >= i_above_start && j_above_start < col_j) {
			col_j = j_above_start;
		}
		const int j_lo_bound = (row_i < i_below_end) ? std::min(j_below_end, col_j) : 0;
		col_j                = first_true_right(
			[&](const int cand_j) -> bool {
				return is_born_at(row_i, cand_j);
			},
			j_lo_bound,
			col_j
		);
		corners.push_back(GridTuple::make_pair(row_i, col_j));
		if (col_j == 0) {
			break;
		}

		--col_j;
		const int next_lo_i =
			(col_j < j_below_end) ? std::max(row_i + 1, i_below_end) : (row_i + 1);
		const bool hi_known =
			(col_j >= j_above_start && i_above_start < num_axis_0 && next_lo_i <= i_above_start);
		const int  next_hi_i = hi_known ? i_above_start : (num_axis_0 - 1);
		const auto next_i    = first_true_left(
			[&](const int cand_i) -> bool {
				return is_born_at(cand_i, col_j);
			},
			next_lo_i,
			next_hi_i,
			hi_known
		);
		if (!next_i.has_value()) {
			break;
		}
		row_i = *next_i;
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
		bool is_identity_map = true;
		for (uint8_t col = 0; col < num_parameters_; ++col) {
			if (present_cols[col] != col) {
				is_identity_map = false;
				break;
			}
		}
		if (is_identity_map) {
			return sub_corners;
		}
	}

	std::vector<GridTuple> embedded;
	embedded.reserve(sub_corners.size());
	for (const GridTuple& sub_corner: sub_corners) {
		GridTuple full_corner{num_parameters_};
		for (size_t pos = 0; pos < present_cols.size(); ++pos) {
			full_corner[present_cols[pos]] = sub_corner[pos];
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
	RadiiVec&                                  radii_buf,
	const int                                  min_grid_idx,
	const int                                  max_grid_idx
) const -> std::optional<int> {
	const int num_drop = static_cast<int>(drop_axis.size());
	const int min_idx  = std::max(0, min_grid_idx);
	const int max_idx  = std::min(max_grid_idx, num_drop - 1);
	if (min_idx > max_idx) {
		return std::nullopt;
	}

	auto born_on_drop = [&](const int drop_idx) -> bool {
		radii_buf[drop_col] = drop_axis[drop_idx];
		return is_born_unchecked(dim, id, verts, radii_buf);
	};

	// If any non-dropped present colour has radius 0, we are on a boundary
	// hyperplane where `min_radius_for_colour` does not apply; gallop directly.
	for (const Colour col: other_cols) {
		if (other_radii[col] == 0.0) {
			return first_true_left(born_on_drop, min_idx, max_idx);
		}
	}

	const auto min_radius_opt = min_radius_for_colour(dim, id, verts, drop_col, other_radii);
	if (!min_radius_opt.has_value()) {
		return first_true_left(born_on_drop, min_idx, max_idx);
	}
	const double min_radius = *min_radius_opt;
	if (!std::isfinite(min_radius)) {
		return std::nullopt;
	}

	int drop_idx = lower_bound_index(drop_axis, min_radius * (1.0 - GEOM_TOL));
	if (drop_idx < num_drop && drop_axis[drop_idx] == 0.0) {
		// Verify exact boundary membership when the snapped threshold hits 0.0.
		radii_buf[drop_col] = 0.0;
		if (!is_born_unchecked(dim, id, verts, radii_buf)) {
			drop_idx = upper_bound_index(drop_axis, 0.0);
		}
	}
	if (drop_idx <= max_idx) {
		return drop_idx;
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
	std::array<int, MAX_NUM_COLOURS>    other_axis_lens{};
	uint8_t                             num_other = 0;
	for (const Colour col: present) {
		if (col != drop_col) {
			other_cols_buf[num_other]  = col;
			other_axis_lens[num_other] = static_cast<int>(axes[col].size());
			if (other_axis_lens[num_other] == 0) {
				return {};
			}
			++num_other;
		}
	}
	const std::span<const Colour> other_cols =
		std::span<const Colour>{other_cols_buf}.first(num_other);
	const std::span<const int> other_lens = std::span<const int>{other_axis_lens}.first(num_other);
	const auto&                drop_axis  = axes[drop_col];
	const int                  num_drop   = static_cast<int>(drop_axis.size());
	if (num_drop == 0 || num_other == 0) {
		return {};
	}

	const auto diagonal_birth = diagonal_birth_time(dim, id);
	const int  j_below_end =
		diagonal_birth.has_value()
	        ? lower_bound_index(drop_axis, (*diagonal_birth) / (1.0 + DIAG_PRUNE_TOL))
	        : 0;
	const int j_above_start =
		diagonal_birth.has_value()
	        ? lower_bound_index(drop_axis, (*diagonal_birth) * (1.0 + DIAG_PRUNE_TOL))
	        : num_drop;

	RadiiVec                            radii_buf = RadiiVec::Zero(num_parameters_);
	std::array<double, MAX_NUM_COLOURS> other_radii{};
	std::vector<GridTuple>              candidates;
	// Tracks outer tuples that already achieved drop_idx == 0; any later tuple
	// coordinatewise >= an entry in `zero_frontier` is strictly dominated and
	// can be skipped immediately without calling `min_radius_for_colour`.
	std::vector<GridTuple> zero_frontier;

	GridTuple other_idx{num_other};
	// Running strict upper bound along the innermost outer axis: as the last
	// outer coordinate increases, the minimal `drop_idx` can only decrease, so
	// only values strictly below `j_ub` can produce non-dominated corners.
	int j_ub = num_drop;

	while (true) {
		if (other_idx[num_other - 1] == 0) {
			j_ub = num_drop;
		}

		const bool skip_innermost_row = (j_ub == 0);
		if (!skip_innermost_row && !dominated_by_frontier(other_idx, zero_frontier)) {
			bool   has_negative = false;
			double max_other_r  = -std::numeric_limits<double>::infinity();
			double min_other_r  = std::numeric_limits<double>::infinity();
			for (uint8_t pos = 0; pos < num_other; ++pos) {
				const Colour col = other_cols[pos];
				const double val = axes[col][other_idx[pos]];
				if (val < 0.0) {
					has_negative = true;
					break;
				}
				other_radii[col] = val;
				radii_buf[col]   = val;
				max_other_r      = std::max(max_other_r, val);
				min_other_r      = std::min(min_other_r, val);
			}
			if (!has_negative) {
				const int max_useful_j = (j_ub < num_drop) ? (j_ub - 1) : (num_drop - 1);
				bool      pruned_diag  = false;
				int       lo_bound     = 0;
				int       hi_bound     = max_useful_j;
				if (diagonal_birth.has_value()) {
					const double t_diag = *diagonal_birth;
					// If every remaining reachable point (other_radii, drop_axis[j])
					// with j <= max_useful_j lies strictly inside (-inf, t*)^s,
					// this tuple cannot produce a born corner.
					if (std::max(max_other_r, drop_axis[max_useful_j]) * (1.0 + DIAG_PRUNE_TOL) <
					    t_diag) {
						pruned_diag = true;
					} else {
						if (max_other_r * (1.0 + DIAG_PRUNE_TOL) < t_diag) {
							lo_bound = j_below_end;
						}
						if (min_other_r >= t_diag * (1.0 + DIAG_PRUNE_TOL) &&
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
						GridTuple full_corner{num_parameters_};
						for (uint8_t pos = 0; pos < num_other; ++pos) {
							full_corner[other_cols[pos]] = other_idx[pos];
						}
						full_corner[drop_col] = *j_min;
						candidates.push_back(full_corner);
					}
				}
			}
		}

		// When j_ub == 0, every remaining entry along the innermost axis is
		// dominated, so jump directly past that entire innermost row.
		const int carry_start =
			skip_innermost_row ? static_cast<int>(num_other) - 2 : static_cast<int>(num_other) - 1;
		if (skip_innermost_row) {
			other_idx[num_other - 1] = 0;
		}
		if (!advance_odometer(other_idx, other_lens, carry_start)) {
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
	const auto                       num_present = static_cast<uint8_t>(present.size());
	std::array<int, MAX_NUM_COLOURS> axis_lens_buf{};
	for (uint8_t pos = 0; pos < num_present; ++pos) {
		axis_lens_buf[pos] = static_cast<int>(axes[present[pos]].size());
		if (axis_lens_buf[pos] == 0) {
			return {};
		}
	}
	const std::span<const int> axis_lens = std::span<const int>{axis_lens_buf}.first(num_present);

	RadiiVec               radii_buf = RadiiVec::Zero(num_parameters_);
	std::vector<GridTuple> born_indices;
	GridTuple              sub_idx{num_present};

	do {
		for (uint8_t pos = 0; pos < num_present; ++pos) {
			const Colour col = present[pos];
			radii_buf[col]   = axes[col][sub_idx[pos]];
		}
		if (is_born_unchecked(dim, id, verts, radii_buf)) {
			born_indices.push_back(sub_idx);
		}
	} while (advance_odometer(sub_idx, axis_lens, static_cast<int>(num_present) - 1));

	return embed_indices(present, pareto_minimal(std::move(born_indices)));
}

auto ChromaticMultifiltrationBase::grid_corners_mono(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col,
	const Eigen::Ref<const Eigen::VectorXd>& axis
) const -> std::vector<GridTuple> {
	const std::optional<double> mono_threshold =
		(dim == 0) ? std::optional<double>{0.0} : get_mono_radius(dim, id, verts);

	std::optional<int> birth_idx;
	if (!mono_threshold.has_value()) {
		RadiiVec radii_buf = RadiiVec::Zero(num_parameters_);
		birth_idx          = first_true_left(
			[&](const int idx) -> bool {
				radii_buf[col] = axis[idx];
				return is_born_unchecked(dim, id, verts, radii_buf);
			},
			0,
			static_cast<int>(axis.size()) - 1
		);
	} else {
		// Snap the value returned by get_mono_radius to nearest point in the axis
		const int snapped = lower_bound_index(axis, (*mono_threshold) * (1.0 - GEOM_TOL));
		if (snapped < axis.size()) {
			birth_idx = snapped;
		}
	}

	if (!birth_idx.has_value()) {
		return {};
	}
	GridTuple corner{num_parameters_};
	corner[col] = *birth_idx;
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

	// Downward-box pruning: if every present grid axis ends strictly below
	// t*(sigma), where t*(sigma) is the birth along the diagonal, then the
	// entire grid lies inside (-inf, t*)^s and sigma is never born.
	if (const auto diagonal_birth = diagonal_birth_time(dim, id); diagonal_birth.has_value()) {
		double max_grid_radius = -std::numeric_limits<double>::infinity();
		for (const Colour col: present) {
			max_grid_radius = std::max(max_grid_radius, axes[col][axes[col].size() - 1]);
		}
		if (max_grid_radius * (1.0 + DIAG_PRUNE_TOL) < *diagonal_birth) {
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
	size_t                                                       num_facets = 0;
	bool                                                         has_empty  = false;

	base_complex_.for_each_facet(dim, id, [&](const Index facet_id) -> void {
		const auto& facet_corner_list = prev_corners[facet_id];
		if (facet_corner_list.empty()) {
			has_empty = true;
			return;
		}
		if (num_facets < SIMPLEX_STACK_CAP) {
			facet_stack[num_facets++] = &facet_corner_list;
		} else {
			if (facet_heap.empty()) {
				facet_heap.assign(facet_stack.begin(), facet_stack.end());
			}
			facet_heap.push_back(&facet_corner_list);
			++num_facets;
		}
	});
	if (has_empty || num_facets == 0) {
		return {};
	}

	const std::span<const std::vector<GridTuple>* const> facet_span =
		facet_heap.empty()
	        ? std::span<const std::vector<GridTuple>* const>{facet_stack}.first(num_facets)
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
	const std::vector<Eigen::VectorXd>& axes,
	const std::optional<int>            max_num_threads
) const -> std::vector<std::vector<std::vector<GridTuple>>> {
	validate_grid(axes);
	const std::optional<int> eff_threads = resolve_max_num_threads(max_num_threads);
	const Index              max_dim     = base_complex_.dimension();
	const Index              facet_dim   = facet_determined_above_dim();

	std::vector<std::vector<std::vector<GridTuple>>> corners_by_dim(
		static_cast<size_t>(max_dim) + 1
	);
	for (Index dim = 0; dim <= max_dim; ++dim) {
		corners_by_dim[static_cast<size_t>(dim)].resize(base_complex_.size_in_dimension(dim));
	}

	// Dimension 0 (vertices) is O(1) per point and always fast serially.
	{
		const Index num_verts = base_complex_.size_in_dimension(0);
		auto&       vert_out  = corners_by_dim[0];
		for (Index id = 0; id < num_verts; ++id) {
			vert_out[id] = grid_corners_simplex(0, id, verts_of(0, id), axes);
		}
	}

	const Index total_higher_simplices = base_complex_.size() > base_complex_.num_vertices()
	                                         ? (base_complex_.size() - base_complex_.num_vertices())
	                                         : 0;
	const bool  use_parallel           = (!eff_threads.has_value() || *eff_threads > 1) &&
	                                     total_higher_simplices >= PARALLEL_GRID_SIMPLEX_THRESHOLD;

	const Index indep_max_dim = std::min(max_dim, facet_dim);

	if (!use_parallel) {
		// Sequential path: sweep dimensions 1..max_dim bottom-up.
		for (Index dim = 1; dim <= max_dim; ++dim) {
			const Index num_simplices = base_complex_.size_in_dimension(dim);
			auto&       cur_corners   = corners_by_dim[static_cast<size_t>(dim)];
			for (Index id = 0; id < num_simplices; ++id) {
				if (dim > facet_dim) {
					cur_corners[id] = helly_grid_corners(dim, id, corners_by_dim[dim - 1], axes);
				} else {
					cur_corners[id] = grid_corners_simplex(dim, id, verts_of(dim, id), axes);
				}
			}
		}
		return corners_by_dim;
	}

	oneapi::tbb::task_arena arena = make_task_arena(eff_threads);

	// Phase 1: Dimensions 1 .. min(max_dim, facet_dim) are mutually independent
	// (each simplex solves its own geometric grid sweep into its pre-allocated
	// slot `corners_by_dim[dim][id]`). Launch all independent dimensions
	// concurrently in a task_group so workers stay saturated even when one
	// dimension has sparse expensive simplices (e.g., 3D 3-colour Alpha triangles).
	if (indep_max_dim >= 1) {
		arena.execute([&]() -> void {
			oneapi::tbb::task_group dim_group;
			for (Index dim = 1; dim <= indep_max_dim; ++dim) {
				const Index num_simplices = base_complex_.size_in_dimension(dim);
				if (num_simplices == 0) {
					continue;
				}
				dim_group.run([this, dim, num_simplices, &corners_by_dim, &axes]() -> void {
					auto& cur_corners = corners_by_dim[static_cast<size_t>(dim)];
					oneapi::tbb::parallel_for(
						oneapi::tbb::blocked_range<Index>(
							0,
							num_simplices,
							PARALLEL_GRID_GRAIN_SIZE
						),
						[this, dim, &cur_corners, &axes](
							const oneapi::tbb::blocked_range<Index>& range
						) -> void {
							for (Index id = range.begin(); id != range.end(); ++id) {
								cur_corners[id] =
									grid_corners_simplex(dim, id, verts_of(dim, id), axes);
							}
						}
					);
				});
			}
			dim_group.wait();
		});
	}

	// Phase 2: Dimensions above `facet_dim` (Helly / flag cutoff) depend on
	// codimension-1 facets, so sweep bottom-up by dimension and parallelize
	// across simplices within each large dimension.
	for (Index dim = facet_dim + 1; dim <= max_dim; ++dim) {
		const Index num_simplices = base_complex_.size_in_dimension(dim);
		auto&       cur_corners   = corners_by_dim[static_cast<size_t>(dim)];
		const auto& prev_corners  = corners_by_dim[static_cast<size_t>(dim - 1)];

		if (num_simplices >= PARALLEL_HELLY_THRESHOLD) {
			arena.execute([&]() -> void {
				oneapi::tbb::parallel_for(
					oneapi::tbb::blocked_range<Index>(0, num_simplices, PARALLEL_HELLY_GRAIN_SIZE),
					[this, dim, &cur_corners, &prev_corners, &axes](
						const oneapi::tbb::blocked_range<Index>& range
					) -> void {
						for (Index id = range.begin(); id != range.end(); ++id) {
							cur_corners[id] = helly_grid_corners(dim, id, prev_corners, axes);
						}
					}
				);
			});
		} else {
			for (Index id = 0; id < num_simplices; ++id) {
				cur_corners[id] = helly_grid_corners(dim, id, prev_corners, axes);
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

}  // namespace chalc::multiparameter
