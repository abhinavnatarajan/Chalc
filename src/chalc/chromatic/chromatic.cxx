#include "chromatic.h"
#include "chalc/filtration/filtration.h"
#include "chalc/geometry/alpha_geometry.h"
#include "chalc/geometry/cech_geometry.h"
#include <CGAL/Delaunay_triangulation.h>
#include <CGAL/Dimension.h>
#include <CGAL/Epick_d.h>
#include <CGAL/Mpzf.h>
#include <CGAL/Spatial_sort_traits_adapter_d.h>
#include <CGAL/Triangulation.h>
#include <CGAL/spatial_sort.h>
#include <CGAL/tags.h>
#include <ConstrainedMiniball/cmb.hpp>
#include <Eigen/src/Core/Matrix.h>
#include <algorithm>
#include <array>
#include <bit>
#include <boost/property_map/property_map.hpp>
#include <cassert>
#include <cmath>
#include <numeric>
#include <oneapi/tbb.h>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
using chalc::ArithmeticPrecision;
using chalc::Colour;
using chalc::Colours;
using chalc::Filtration;
using chalc::Index;
using chalc::MAX_NUM_COLOURS;
using chalc::Value;

using CGAL::Mpzf;
using CGAL::Quotient;
using CGAL::spatial_sort;

using cmb::ComputationPrecision;
using cmb::constrained_miniball;
using cmb::miniball;
using cmb::SolutionPrecision;
using cmb::utility::equidistant_subspace;
using cmb::utility::TypeConverter;

using Eigen::indexing::all;
using Eigen::MatrixX;
using Eigen::MatrixXd;
using Eigen::VectorX;
using Eigen::VectorXd;

using oneapi::tbb::blocked_range;
using oneapi::tbb::enumerable_thread_specific;
using oneapi::tbb::parallel_for;
using oneapi::tbb::task_arena;
using oneapi::tbb::task_group;
constexpr int automatic = oneapi::tbb::task_arena::automatic;
using constraints       = task_arena::constraints;

using std::array;
using std::countr_zero;
using std::domain_error;
using std::max;
using std::min;
using std::numeric_limits;
using std::ranges::any_of;
using std::ranges::iota;
using std::ranges::sort;
using std::runtime_error;
using std::span;
using std::tie;
using std::to_string;
using std::tuple;
using std::vector;

// Minimum complex/edge sizes before spawning TBB worker tasks.
constexpr size_t PARALLEL_SIMPLEX_THRESHOLD = 1000;
constexpr Index  PARALLEL_EDGE_THRESHOLD    = 10000;

// TBB `blocked_range` grain sizes tuned to the per-simplex cost of each pass:
//   - `PARALLEL_SIMPLEX_GRAIN_SIZE`:    alpha and higher-dimensional Čech solves.
//   - `PARALLEL_CECH_LIGHT_GRAIN_SIZE`: Čech edge lengths and monotonicity checks.
//   - `PARALLEL_RIPS_EDGE_GRAIN_SIZE`:  Delaunay--Rips edge length evaluations.
constexpr Index PARALLEL_SIMPLEX_GRAIN_SIZE    = 500;
constexpr Index PARALLEL_CECH_LIGHT_GRAIN_SIZE = 2000;
constexpr Index PARALLEL_RIPS_EDGE_GRAIN_SIZE  = 10000;

// Validate that all coordinates in `points` are finite and that no two columns
// share identical spatial coordinates (regardless of colour).
void validate_unique_finite_points(const MatrixXd& points) {
	const Eigen::Index num_points = points.cols();
	if (num_points == 0) {
		return;
	}
	const Eigen::Index ambient_dim = points.rows();
	if (ambient_dim <= 0) {
		throw domain_error("Ambient dimension of points must be positive.");
	}
	if (!points.allFinite()) {
		throw domain_error("Point coordinates must be finite.");
	}
	if (num_points <= 1) {
		return;
	}
	vector<Eigen::Index> order(static_cast<size_t>(num_points));
	std::ranges::iota(order, Eigen::Index{0});
	auto col_less = [&](const Eigen::Index lhs_col, const Eigen::Index rhs_col) -> bool {
		for (Eigen::Index row = 0; row < ambient_dim; ++row) {
			const double lhs_val = points(row, lhs_col);
			const double rhs_val = points(row, rhs_col);
			if (lhs_val != rhs_val) {
				return lhs_val < rhs_val;
			}
		}
		return false;
	};
	sort(order, col_less);
	for (size_t i = 1; i < order.size(); ++i) {
		if (points.col(order[i - 1]) == points.col(order[i])) {
			throw domain_error("Input point cloud must not contain duplicate points.");
		}
	}
}

// Validate point cloud dimensions and finiteness before assigning Čech
// filtration values in-place on an existing Filtration.
void validate_cech_inputs(const Filtration& filt, const MatrixXd& points) {
	if (points.cols() < 0 || !std::cmp_equal(points.cols(), filt.num_vertices())) {
		throw domain_error("Number of points must match filtration.num_vertices().");
	}
	if (points.cols() == 0) {
		return;
	}
	if (points.rows() <= 0) {
		throw domain_error("Ambient dimension of points must be positive.");
	}
	if (!points.allFinite()) {
		throw domain_error("Point coordinates must be finite.");
	}
}

// Wrapper that constructs TypeConverter<SolutionExactType, double> (and its internal GMP mpq_t
// buffers) lazily on first fallback. When a DOUBLE-precision call triggers zero exact fallbacks,
// no GMP buffers are allocated or initialised on any thread.
class LazyExactToDouble {
	std::optional<TypeConverter<cmb::SolutionExactType, double>> converter_;

  public:
	auto get() -> TypeConverter<cmb::SolutionExactType, double>& {
		if (!converter_.has_value()) {
			converter_.emplace();
		}
		return *converter_;
	}

	auto ptr_if_ready() noexcept -> TypeConverter<cmb::SolutionExactType, double>* {
		return converter_.has_value() ? &(*converter_) : nullptr;
	}
};

// Make a vector contiguous and start at zero (caller guarantees values < MAX_NUM_COLOURS).
// Returns new vector and number of distinct elements.
auto canonicalise(const span<const Colour> vec) -> tuple<vector<Colour>, size_t> {
	vector<Colour> new_vec;
	new_vec.reserve(vec.size());
	array<Colour, MAX_NUM_COLOURS> remap{};
	remap.fill(MAX_NUM_COLOURS);
	Colour next_colour = 0;
	for (const Colour c: vec) {
		if (remap[c] == MAX_NUM_COLOURS) {
			remap[c] = next_colour++;
		}
		new_vec.push_back(remap[c]);
	}
	return {std::move(new_vec), static_cast<size_t>(next_colour)};
}

// Stratify a coloured point set.
// Points are provided as columns of a matrix or matrix expression.
// Colours are provided as a span of integer colour labels in [0, MAX_NUM_COLOURS - 1].
auto chromatic_lift(const MatrixXd& points, const span<const Colour> colours) -> MatrixXd {
	if (any_of(colours, [](const Colour colour) -> bool {
			return colour >= MAX_NUM_COLOURS;
		})) {
		throw domain_error(
			"Colour labels must be in [0, " + to_string(MAX_NUM_COLOURS - 1) + "]; at most " +
			to_string(MAX_NUM_COLOURS) + " colours are supported."
		);
	}
	auto&& [new_colours, num_colours] = canonicalise(colours);
	const Eigen::Index dim            = points.rows();
	const Eigen::Index extra_rows     = static_cast<Eigen::Index>(num_colours) - 1;
	MatrixXd           result(dim + extra_rows, points.cols());
	result.topRows(dim) = points;
	if (num_colours != 1) {
		result.bottomRows(extra_rows).setZero();
		for (Eigen::Index i = 0; i < result.cols(); ++i) {
			const Colour c = new_colours[static_cast<size_t>(i)];
			if (c != 0) {
				result(dim + static_cast<Eigen::Index>(c) - 1, i) = 1.0;
			}
		}
	}
	return result;
}

template <typename DimTag, typename Concurrency_tag>
auto delaunay_impl(const MatrixXd& Y, const span<const Colour> colours) -> Filtration {
	using Kernel                     = CGAL::Epick_d<DimTag>;
	using TriangulationDataStructure = CGAL::Triangulation_data_structure<
		typename Kernel::Dimension,
		CGAL::Triangulation_vertex<Kernel, Index>,
		CGAL::Triangulation_full_cell<Kernel>>;
	using DelaunayTriangulation  = CGAL::Delaunay_triangulation<Kernel, TriangulationDataStructure>;
	using Point                  = typename Kernel::Point_d;
	using PointVectorPropertyMap = boost::iterator_property_map<
		typename vector<Point>::const_iterator,
		boost::typed_identity_property_map<Index>,
		const Point,
		const Point&>;
	using SpatialSortingTraits =
		CGAL::Spatial_sort_traits_adapter_d<Kernel, PointVectorPropertyMap>;

	vector<Point> points;
	points.reserve(static_cast<size_t>(Y.cols()));
	for (const auto& column: Y.colwise()) {
		points.emplace_back(column.cbegin(), column.cend());
	}

	// Spatial sorting for the points.
	// This makes the insertion O(nlogn) instead of O(n^{ceil(d/2) + 1}).
	vector<Index> indices(static_cast<size_t>(Y.cols()));
	iota(indices, Index{0});
	spatial_sort<Concurrency_tag>(
		indices.begin(),
		indices.end(),
		SpatialSortingTraits(PointVectorPropertyMap(points.cbegin()))
	);

	// Insert the points into the Delaunay triangulation one by one
	// and add their indexing data.
	const auto                                       max_dim = static_cast<int>(Y.rows());
	auto                                             delY    = DelaunayTriangulation(max_dim);
	typename DelaunayTriangulation::Full_cell_handle hint;
	typename DelaunayTriangulation::Vertex_handle    v;
	for (const Index idx: indices) {
		v         = delY.insert(points[static_cast<size_t>(idx)], hint);
		v->data() = idx;
		hint      = v->full_cell();
	}

	// Initialise the filtration with the actual dimension of the triangulation.
	// This way we have the correct dimension even if there are degenerate cases.
	int cur_dim = delY.current_dimension();
	cur_dim     = std::max(cur_dim, 0);
	// Safe: Y.cols() == X.cols() < INVALID_IDX and cur_dim < Y.cols().
	const auto num_verts = static_cast<Index>(Y.cols());
	const auto dim       = static_cast<Index>(cur_dim);
	Filtration result(num_verts, dim);

	// Set vertex colours BEFORE inserting cofaces so add_simplex_sorted_unchecked propagates the
	// colour bitmasks upward during insertion without requiring a post-pass propagate_colours().
	Index vertex_id = 0;
	for (const Colour c: colours) {
		// Safe: colours.size() == num_verts < INVALID_IDX.
		result.set_vertex_colour(vertex_id++, c);
	}
	if (dim >= 1) {
		result.reserve_dim(dim, delY.number_of_finite_full_cells());
	}

	vector<Index> max_cell_vertex_labels(static_cast<size_t>(dim) + 1);
	for (auto cell_it = delY.finite_full_cells_begin(); cell_it != delY.finite_full_cells_end();
	     cell_it++) {
		// Guard against CGAL full cells with fewer vertices than maximal_dimension.
		for (auto&& [label_it, vert_it] =
		         tuple{max_cell_vertex_labels.begin(), cell_it->vertices_begin()};
		     vert_it != cell_it->vertices_end() && label_it != max_cell_vertex_labels.end();
		     label_it++, vert_it++) {
			*label_it = (*vert_it)->data();
		}
		sort(max_cell_vertex_labels);
		result.add_simplex_sorted_unchecked(max_cell_vertex_labels, 0.0, false);
	}
	return result;
}

// Compute half the Euclidean length of the edge (v0, v1) in IEEE-754 double precision,
// falling back to exact Quotient<Mpzf> arithmetic (and scaled stableNorm if even the
// squared half-length exceeds double exponent range) when squaredNorm overflows to
// infinity or underflows to zero for distinct endpoints.
auto edge_half_length_double(
	const MatrixXd&    points,
	const Index        v0,
	const Index        v1,
	LazyExactToDouble& lazy_to_double
) -> double {
	const auto diff =
		points.col(static_cast<Eigen::Index>(v0)) - points.col(static_cast<Eigen::Index>(v1));
	const double sq_norm = diff.squaredNorm();
	if (std::isfinite(sq_norm) && (sq_norm > 0.0 || (diff.array() == 0.0).all())) {
		const double half_len = 0.5 * std::sqrt(sq_norm);
		if (std::isfinite(half_len) && (half_len > 0.0 || sq_norm == 0.0)) {
			return half_len;
		}
	}

	// Extreme coordinate scale caused overflow or subnormal underflow in squaredNorm;
	// recompute this edge using exact Quotient<Mpzf> arithmetic.
	const auto   p0_q = points.col(static_cast<Eigen::Index>(v0)).template cast<Quotient<Mpzf>>();
	const auto   p1_q = points.col(static_cast<Eigen::Index>(v1)).template cast<Quotient<Mpzf>>();
	const auto   one_by_four = Quotient<Mpzf>(1, 4);
	const double exact_sq    = lazy_to_double.get()((p0_q - p1_q).squaredNorm() * one_by_four);
	if (std::isfinite(exact_sq) && exact_sq > 0.0) {
		return std::sqrt(exact_sq);
	}
	// If the squared half-length itself overflows or underflows double (e.g. coordinates
	// near 1e200 or 1e-200), stableNorm rescales coordinates before squaring.
	return 0.5 * diff.stableNorm();
}

// Compute the exact minimum enclosing ball radius for a single simplex in Delaunay--Čech,
// converting only the vertices of that simplex to CGAL::Mpzf / Quotient<Mpzf>.
auto cech_simplex_exact(
	const MatrixXd&      points,
	const vector<Index>& verts,
	LazyExactToDouble&   lazy_to_double
) -> double {
	if (verts.size() == 2) {
		const auto p0_q =
			points.col(static_cast<Eigen::Index>(verts[0])).template cast<Quotient<Mpzf>>();
		const auto p1_q =
			points.col(static_cast<Eigen::Index>(verts[1])).template cast<Quotient<Mpzf>>();
		const auto one_by_four = Quotient<Mpzf>(1, 4);
		return std::sqrt(lazy_to_double.get()((p0_q - p1_q).squaredNorm() * one_by_four));
	}
	const MatrixX<Mpzf> simplex_pts_exact = points(all, verts).template cast<Mpzf>();
	auto&& [centre, sq_radius, success]   = miniball<SolutionPrecision::EXACT>(simplex_pts_exact);
	assert(success && "Exact miniball failed during Delaunay--Cech fallback.");
	return std::sqrt(lazy_to_double.get()(sq_radius));
}

// Compute the minimum filtration value across all (p + 1)-cofacets of (p, simplex_id).
auto min_cofacet_filt_value(const Filtration& delX, const Index p, const Index simplex_id) noexcept
	-> Value {
	Value min_val = numeric_limits<Value>::infinity();
	delX.for_each_cofacet(p, simplex_id, [&](const Index cofacet_id) -> void {
		min_val = min(min_val, delX.value_at(p + 1, cofacet_id));
	});
	return min_val;
}

// Check whether the p-simplex (p, simplex_id) has any (p - 1)-facet whose filtration value
// exceeds value_at(p, simplex_id). If an inversion is found, immediately recompute
// (p, simplex_id) in exact arithmetic (capped at the minimum value of its already-finalized
// (p + 1)-cofacets when p < max_dim so recomputation never violates monotonicity above
// dimension p), write the updated value into delX.value_at(p, simplex_id), and return true
// so the caller propagates the lowered value downwards after the dimension-p loop completes.
//
// Thread safety: safe to call concurrently across distinct simplex_id values in the same
// dimension p because dimensions p - 1 and p + 1 are strictly read-only during this step,
// and each call writes only to its own slot delX.value_at(p, simplex_id).
auto check_and_recompute_inverted_cech_simplex(
	const MatrixXd&    points,
	Filtration&        delX,
	const Index        p,
	const Index        max_dim,
	const Index        simplex_id,
	vector<Index>&     verts,
	LazyExactToDouble& lazy_to_double
) -> bool {
	const Value simplex_val = delX.value_at(p, simplex_id);
	bool        inverted    = false;
	delX.for_each_facet(p, simplex_id, [&](const Index facet_id) -> void {
		if (delX.value_at(p - 1, facet_id) > simplex_val) {
			inverted = true;
		}
	});
	if (!inverted) {
		return false;
	}
	delX.vertex_idxs_into(p, simplex_id, verts);
	Value exact_val = cech_simplex_exact(points, verts, lazy_to_double);
	if (p < max_dim && delX.has_cofacets(p, simplex_id)) {
		exact_val = min(exact_val, min_cofacet_filt_value(delX, p, simplex_id));
	}
	delX.value_at(p, simplex_id) = exact_val;
	return true;
}

// Enforce monotonicity across the Delaunay--Čech filtration up to `max_dim` in a single top-down
// pass (dimensions p = max_dim down to 2) after the double-precision fill completes.
void enforce_cech_monotonicity(
	const MatrixXd&    points,
	Filtration&        delX,
	const Index        max_dim,
	LazyExactToDouble& lazy_to_double
) {
	if (max_dim < 2) {
		return;
	}
	vector<Index> inverted_simplices;
	vector<Index> verts;
	for (Index p = max_dim; p >= 2; --p) {
		inverted_simplices.clear();
		verts.resize(static_cast<size_t>(p) + 1);
		for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(p))) {
			if (check_and_recompute_inverted_cech_simplex(
					points,
					delX,
					p,
					max_dim,
					simplex_id,
					verts,
					lazy_to_double
				)) {
				inverted_simplices.push_back(simplex_id);
			}
		}
		for (const Index simplex_id: inverted_simplices) {
			delX.propagate_filt_values_down(p, simplex_id);
		}
	}
}

// Parallel counterpart of enforce_cech_monotonicity for delaunay_cech_parallel<DOUBLE>.
void enforce_cech_monotonicity_parallel(
	const MatrixXd&                                points,
	Filtration&                                    delX,
	const Index                                    max_dim,
	task_arena&                                    arena,
	enumerable_thread_specific<LazyExactToDouble>& thread_local_to_double
) {
	if (max_dim < 2) {
		return;
	}
	enumerable_thread_specific<vector<Index>> thread_local_inverted;
	for (Index p = max_dim; p >= 2; --p) {
		for (auto& local_inv: thread_local_inverted) {
			local_inv.clear();
		}
		const Index num_simplices = delX.size_in_dimension(p);
		arena.execute([&] -> void {
			parallel_for(
				blocked_range<Index>(0, num_simplices, PARALLEL_CECH_LIGHT_GRAIN_SIZE),
				[&](const blocked_range<Index>& r) -> void {
					auto&         lazy_to_double = thread_local_to_double.local();
					auto&         local_inv      = thread_local_inverted.local();
					vector<Index> verts(static_cast<size_t>(p) + 1);
					for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
						if (check_and_recompute_inverted_cech_simplex(
								points,
								delX,
								p,
								max_dim,
								simplex_id,
								verts,
								lazy_to_double
							)) {
							local_inv.push_back(simplex_id);
						}
					}
				}
			);
		});
		for (const auto& local_inv: thread_local_inverted) {
			for (const Index simplex_id: local_inv) {
				delX.propagate_filt_values_down(p, simplex_id);
			}
		}
	}
}

// Reusable per-worker scratch buffers for chromatic alpha computation, avoiding repeated heap
// allocations across simplices and avoiding O(MAX_NUM_COLOURS) clearing loops.
template <int Dim> struct AlphaWorkspace {
	vector<Index>                                verts;
	array<vector<Eigen::Index>, MAX_NUM_COLOURS> local_verts_by_colour;
	array<vector<Eigen::Index>, MAX_NUM_COLOURS> global_verts_by_colour;
	array<vector<Eigen::Index>, MAX_NUM_COLOURS> ext_verts_by_colour;
	vector<Eigen::Index>                         rep_local_verts;
	vector<Eigen::Index>                         rep_global_verts;
	Colours                                      active_mask{0};
	Colours                                      ext_active_mask{0};
	Eigen::Matrix<double, Dim, Eigen::Dynamic>   shifted_pts;
	Eigen::Matrix<double, Eigen::Dynamic, Dim>   E_d;
	VectorXd                                     b_d;

	void reset_for_simplex(const Index dim) {
		verts.resize(static_cast<size_t>(dim) + 1);
		for (Colours mask = active_mask; mask != 0U;) {
			const auto c = static_cast<size_t>(countr_zero(mask));
			local_verts_by_colour[c].clear();
			global_verts_by_colour[c].clear();
			mask = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U));
		}
		for (Colours mask = ext_active_mask; mask != 0U;) {
			const auto c = static_cast<size_t>(countr_zero(mask));
			ext_verts_by_colour[c].clear();
			mask = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U));
		}
		active_mask     = 0;
		ext_active_mask = 0;
		rep_local_verts.clear();
		rep_global_verts.clear();
	}
};

// Populate ws.ext_verts_by_colour with strictly external coface vertices in O(deg) using
// CofacetNode::ext_vertex directly.
template <int Dim>
void collect_external_coface_vertices(
	const Filtration&        delX,
	const span<const Colour> colours,
	const Index              p,
	const Index              simplex_id,
	AlphaWorkspace<Dim>&     ws
) {
	if (p < delX.dimension()) {
		delX.for_each_cofacet_vertex(p, simplex_id, [&](const Index ext_vertex) -> void {
			const Colour c = colours[static_cast<size_t>(ext_vertex)];
			ws.ext_verts_by_colour[c].push_back(static_cast<Eigen::Index>(ext_vertex));
			ws.ext_active_mask |= static_cast<Colours>(1U << c);
		});
	}
}

// Populate ws.{verts, local_verts_by_colour, global_verts_by_colour, ext_verts_by_colour}
// for simplex `(p, simplex_id)`.
template <int Dim>
void prepare_alpha_simplex_workspace(
	const Filtration&        delX,
	const span<const Colour> colours,
	const Index              p,
	const Index              simplex_id,
	AlphaWorkspace<Dim>&     ws
) {
	ws.reset_for_simplex(p);
	delX.vertex_idxs_into(p, simplex_id, ws.verts);
	for (size_t local_idx = 0; local_idx < ws.verts.size(); ++local_idx) {
		const Index  v = ws.verts[local_idx];
		const Colour c = colours[static_cast<size_t>(v)];
		ws.local_verts_by_colour[c].push_back(static_cast<Eigen::Index>(local_idx));
		ws.global_verts_by_colour[c].push_back(static_cast<Eigen::Index>(v));
		ws.active_mask |= static_cast<Colours>(1U << c);
	}
	collect_external_coface_vertices(delX, colours, p, simplex_id, ws);
}

// Exact single-simplex solver for chromatic alpha, shared by alpha<EXACT>, alpha_parallel<EXACT>,
// and the single-simplex exact fallback of alpha_simplex_double.
template <typename PointsMpzfExpr, typename PointsQuotientExpr, int Dim>
void alpha_simplex_exact(
	const PointsMpzfExpr&                          points_exact,
	const PointsQuotientExpr&                      points_exact_q,
	Filtration&                                    delX,
	const Index                                    p,
	const Index                                    simplex_id,
	AlphaWorkspace<Dim>&                           ws,
	TypeConverter<cmb::SolutionExactType, double>& to_double,
	const bool                                     clamp_to_cofacets
) {
	// Because E * c = b constrains all vertices of colour j to lie at the same distance from
	// the centre, bounding all simplex vertices is algebraically equivalent to bounding one
	// representative vertex per colour present in the simplex.
	Eigen::Index total_rows = 0;
	for (Colours mask = ws.active_mask; mask != 0U;
	     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
		const auto& verts_j = ws.global_verts_by_colour[static_cast<size_t>(countr_zero(mask))];
		ws.rep_global_verts.push_back(verts_j[0]);
		if (verts_j.size() > 1) {
			total_rows += static_cast<Eigen::Index>(verts_j.size() - 1);
		}
	}

	MatrixX<Mpzf> E(total_rows, points_exact.rows());
	VectorX<Mpzf> b(total_rows);
	Eigen::Index  row_offset = 0;
	for (Colours mask = ws.active_mask; mask != 0U;
	     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
		const auto& verts_j = ws.global_verts_by_colour[static_cast<size_t>(countr_zero(mask))];
		if (verts_j.size() <= 1) {
			continue;
		}
		const auto          num_new_rows  = static_cast<Eigen::Index>(verts_j.size() - 1);
		const MatrixX<Mpzf> colour_pts    = points_exact(all, verts_j);
		auto                E_new_rows    = E.middleRows(row_offset, num_new_rows);
		auto                b_new_rows    = b.segment(row_offset, num_new_rows);
		tie(E_new_rows, b_new_rows)       = equidistant_subspace(colour_pts);
		row_offset                       += num_new_rows;
	}

	const MatrixX<Mpzf> rep_pts_exact = points_exact(all, ws.rep_global_verts);
	auto&& [centre, sq_radius, success] =
		constrained_miniball<SolutionPrecision::EXACT>(rep_pts_exact, E, b);
	assert(success && "Exact constrained miniball failed.");

	if (p == delX.dimension()) {
		delX.value_at(p, simplex_id) = std::sqrt(to_double(sq_radius));
		return;
	}

	bool stack_is_empty = true;
	for (Colours mask = ws.active_mask; mask != 0U;
	     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
		const auto  j       = static_cast<size_t>(countr_zero(mask));
		const auto& verts_j = ws.global_verts_by_colour[j];
		const auto& ext_j   = ws.ext_verts_by_colour[j];
		if (ext_j.empty()) {
			continue;
		}
		const VectorX<Quotient<Mpzf>> v0_q       = points_exact_q.col(verts_j[0]);
		const Quotient<Mpzf>          rj_squared = (v0_q - centre).squaredNorm();
		const MatrixX<Quotient<Mpzf>> ext_pts_q  = points_exact_q(all, ext_j);
		const Quotient<Mpzf>          nearest_ext_sq =
			(ext_pts_q.colwise() - centre).colwise().squaredNorm().minCoeff();
		if (nearest_ext_sq < rj_squared) {
			stack_is_empty = false;
			break;
		}
	}

	if (stack_is_empty) {
		Value val = std::sqrt(to_double(sq_radius));
		if (clamp_to_cofacets && delX.has_cofacets(p, simplex_id)) {
			val = min(val, min_cofacet_filt_value(delX, p, simplex_id));
		}
		delX.value_at(p, simplex_id) = val;
	} else if (delX.has_cofacets(p, simplex_id)) {
		delX.value_at(p, simplex_id) = min_cofacet_filt_value(delX, p, simplex_id);
	}
}

// Compute the chromatic alpha filtration value for a single simplex `(p, simplex_id)` using
// IEEE-754 double precision with exact single-simplex fallback, templated on ambient dimension
// `Dim` (`2`, `3`, or `Eigen::Dynamic`) so low-dimensional vectors live on the stack.
template <int Dim>
void alpha_simplex_double(
	const MatrixXd&          points,
	const span<const Colour> colours,
	Filtration&              delX,
	const Index              p,
	const Index              simplex_id,
	AlphaWorkspace<Dim>&     ws,
	LazyExactToDouble&       lazy_to_double
) {
	constexpr double eq_rel_tol = 1e-9;
	constexpr double stack_tol  = 1e-9;
	using VecD                  = Eigen::Matrix<double, Dim, 1>;

	prepare_alpha_simplex_workspace(delX, colours, p, simplex_id, ws);

	auto run_exact_fallback = [&]() -> void {
		// Pass lazy Eigen cast expressions so only this simplex's vertices and external coface
		// vertices are converted to CGAL::Mpzf / Quotient<Mpzf>.
		alpha_simplex_exact(
			points.template cast<Mpzf>(),
			points.template cast<Quotient<Mpzf>>(),
			delX,
			p,
			simplex_id,
			ws,
			lazy_to_double.get(),
			/*clamp_to_cofacets=*/true
		);
	};

	const VecD anchor = points.col(static_cast<Eigen::Index>(ws.verts[0]));
	VecD       centre;
	double     sq_radius = 0.0;

	if (p == 1) {
		// Fast path for edges: the constrained miniball of any 2-vertex edge (monochromatic or
		// bichromatic) is trivially the midpoint and half-length squared; still runs the full
		// external-coface empty-stack verification below.
		const VecD   diff    = points.col(static_cast<Eigen::Index>(ws.verts[1])) - anchor;
		const double edge_sq = diff.squaredNorm();
		if (!std::isfinite(edge_sq) || (edge_sq == 0.0 && (diff.array() != 0.0).any())) {
			run_exact_fallback();
			return;
		}
		ws.shifted_pts.resize(points.rows(), 2);
		ws.shifted_pts.col(0).setZero();
		ws.shifted_pts.col(1) = diff;
		centre                = 0.5 * diff;
		sq_radius             = 0.25 * edge_sq;
		if (!centre.allFinite() || !std::isfinite(sq_radius)) {
			run_exact_fallback();
			return;
		}
	} else {
		ws.shifted_pts = points(all, ws.verts).colwise() - anchor;

		if (const auto fast_sol = chalc::geometry::solve_alpha_constrained_miniball_double<Dim>(
				ws.shifted_pts,
				ws.local_verts_by_colour,
				ws.active_mask
			);
		    fast_sol.has_value()) {
			centre    = fast_sol->first;
			sq_radius = fast_sol->second;
		} else {
			Eigen::Index total_rows = 0;
			for (Colours mask = ws.active_mask; mask != 0U;
			     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
				const auto& local_verts_j =
					ws.local_verts_by_colour[static_cast<size_t>(countr_zero(mask))];
				ws.rep_local_verts.push_back(local_verts_j[0]);
				if (local_verts_j.size() > 1) {
					total_rows += static_cast<Eigen::Index>(local_verts_j.size() - 1);
				}
			}
			ws.E_d.resize(total_rows, points.rows());
			ws.b_d.resize(total_rows);
			Eigen::Index row_offset = 0;
			for (Colours mask = ws.active_mask; mask != 0U;
			     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
				const auto& local_verts_j =
					ws.local_verts_by_colour[static_cast<size_t>(countr_zero(mask))];
				if (local_verts_j.size() <= 1) {
					continue;
				}
				const auto num_new_rows = static_cast<Eigen::Index>(local_verts_j.size() - 1);
				auto       E_new_rows   = ws.E_d.middleRows(row_offset, num_new_rows);
				auto       b_new_rows   = ws.b_d.segment(row_offset, num_new_rows);
				tie(E_new_rows, b_new_rows) =
					equidistant_subspace(ws.shifted_pts(all, local_verts_j));
				row_offset += num_new_rows;
			}

			bool cmb_fell_back                      = false;
			auto [mb_centre, mb_sq_radius, success] = constrained_miniball<
				SolutionPrecision::DOUBLE,
				ComputationPrecision::DOUBLE_WITH_FALLBACK>(
				ws.shifted_pts(all, ws.rep_local_verts),
				ws.E_d,
				ws.b_d,
				&cmb_fell_back,
				lazy_to_double.ptr_if_ready()
			);
			if (!success || cmb_fell_back || !mb_centre.allFinite() ||
			    !std::isfinite(mb_sq_radius)) {
				// Re-solve from exact original coordinates so E and b have zero double-rounding
				// error.
				run_exact_fallback();
				return;
			}
			centre    = mb_centre;
			sq_radius = mb_sq_radius;
		}
	}

	// (1) Verify that for each colour, all vertices inside the simplex having that colour
	// are equidistant from the centre that we found, within acceptable tolerance.
	// (2) Also verify that maximum distance of any point from the centre is at most
	// the radius that we found.
	// Ideally both of these are always true, but floating point inaccuracies
	// in the miniball solution might cause these conditions to be violated.
	// If either of the conditions are violated we recompute the centre and radius
	// with exact arithmetic.
	// Finally, if (p < dimension of the complex), check that the stack is indeed empty.
	bool certainly_non_empty = false;
	bool has_ambiguous       = false;
	for (Colours mask = ws.active_mask; mask != 0U;
	     mask         = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U))) {
		const auto  j             = static_cast<size_t>(countr_zero(mask));
		const auto& local_verts_j = ws.local_verts_by_colour[j];
		double      r_min_sq      = numeric_limits<double>::infinity();
		double      r_max_sq      = -1.0;
		for (const Eigen::Index local_idx: local_verts_j) {
			const double d2 = (ws.shifted_pts.col(local_idx) - centre).squaredNorm();
			if (!std::isfinite(d2)) {
				run_exact_fallback();
				return;
			}
			r_min_sq = min(r_min_sq, d2);
			r_max_sq = max(r_max_sq, d2);
		}
		const double eq_scale = max(r_max_sq, sq_radius);
		// Verify enclosure directly in ambient coordinates for every colour class
		// (catching any discrepancy from projected/algebraic fast paths or SVD
		// nullspace lifting), and verify same-colour equidistance when >= 2 vertices
		// share colour `j`.
		if (r_max_sq - sq_radius > eq_rel_tol * eq_scale ||
		    (local_verts_j.size() >= 2 && r_max_sq - r_min_sq > eq_rel_tol * eq_scale)) {
			run_exact_fallback();
			return;
		}

		if (p == delX.dimension()) {
			continue;
		}
		const auto& ext_j = ws.ext_verts_by_colour[j];
		if (ext_j.empty()) {
			continue;
		}
		double min_ext_sq = numeric_limits<double>::infinity();
		for (const Eigen::Index ext_vertex: ext_j) {
			const double d2 = (points.col(ext_vertex) - anchor - centre).squaredNorm();
			if (!std::isfinite(d2)) {
				run_exact_fallback();
				return;
			}
			min_ext_sq = min(min_ext_sq, d2);
		}
		const double delta_lo = min_ext_sq - r_max_sq;
		const double delta_hi = min_ext_sq - r_min_sq;
		const double scale    = max({r_max_sq, min_ext_sq, sq_radius});
		if (delta_hi < -stack_tol * scale) {
			// At least one external vertex of colour j lies strictly inside the colour-j ball;
			// the stack is certainly non-empty regardless of other colours.
			// We don't break since the non-emptiness might be because of bad conditioning;
			// we test equidistance consistency across all remaining active colours.
			certainly_non_empty = true;
		} else if (delta_lo <= stack_tol * scale) {
			// Nearest external vertex of colour j lies within the ambiguity band around the
			// colour-j sphere; defer exact arithmetic fallback unless another colour proves
			// non-empty.
			has_ambiguous = true;
		}
	}

	if (p == delX.dimension()) {
		delX.value_at(p, simplex_id) = std::sqrt(max(0.0, sq_radius));
		return;
	}
	if (certainly_non_empty) {
		if (delX.has_cofacets(p, simplex_id)) {
			delX.value_at(p, simplex_id) = min_cofacet_filt_value(delX, p, simplex_id);
		}
		return;
	}
	if (has_ambiguous) {
		run_exact_fallback();
		return;
	}

	// Stack is certified empty for all colours. Because all (p + 1)-cofacets (and their
	// empty-stack ancestors) have already been finalized and pass all tolerance checks,
	// any slight overshoot above min_cofacet_val can only be ULP rounding when radii coincide;
	// clamp directly against min_cofacet_val to guarantee delX.is_filtration().
	Value val = std::sqrt(max(0.0, sq_radius));
	if (delX.has_cofacets(p, simplex_id)) {
		const Value min_cofacet_val = min_cofacet_filt_value(delX, p, simplex_id);
		assert(
			val <= min_cofacet_val + 1e-7 * max(1.0, val) &&
			"Alpha double filtration value unexpectedly exceeded minimum cofacet value."
		);
		val = min(val, min_cofacet_val);
	}
	delX.value_at(p, simplex_id) = val;
}

template <int Dim>
void alpha_double_serial(
	const MatrixXd&          points,
	const span<const Colour> colours,
	Filtration&              delX
) {
	if (delX.dimension() < 1) {
		return;
	}
	LazyExactToDouble   lazy_to_double;
	AlphaWorkspace<Dim> ws;
	for (Index p = delX.dimension(); p >= 1; --p) {
		for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(p))) {
			alpha_simplex_double<Dim>(points, colours, delX, p, simplex_id, ws, lazy_to_double);
		}
	}
}

template <int Dim>
void alpha_double_mt(
	const MatrixXd&          points,
	const span<const Colour> colours,
	Filtration&              delX,
	const std::optional<int> max_num_threads
) {
	if (delX.dimension() < 1) {
		return;
	}
	task_arena arena(
		constraints{
			.numa_id              = automatic,
			.max_concurrency      = max_num_threads.value_or(int{automatic}),
			.core_type            = automatic,
			.max_threads_per_core = 1,
		}
	);
	enumerable_thread_specific<LazyExactToDouble>   thread_local_to_double;
	enumerable_thread_specific<AlphaWorkspace<Dim>> thread_local_ws;

	// Iterate top-down across dimensions; every (p + 1)-simplex is finalized before
	// dimension p begins, so parallel workers safely read p + 1 and write their own slot in p.
	for (Index p = delX.dimension(); p >= 1; --p) {
		const Index num_simplices = delX.size_in_dimension(p);
		arena.execute([&] -> void {
			parallel_for(
				blocked_range<Index>(0, num_simplices, PARALLEL_SIMPLEX_GRAIN_SIZE),
				[&](const blocked_range<Index>& r) -> void {
					auto& lazy_to_double = thread_local_to_double.local();
					auto& ws             = thread_local_ws.local();
					for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
						alpha_simplex_double<
							Dim>(points, colours, delX, p, simplex_id, ws, lazy_to_double);
					}
				}
			);
		});
	}
}

template <ArithmeticPrecision Precision>
void fill_delaunay_rips_serial(const MatrixXd& points, Filtration& delX) {
	if (delX.dimension() < 1) {
		return;
	}
	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		auto            to_double      = TypeConverter<cmb::SolutionExactType, double>{};
		const auto      one_by_four    = Quotient<Mpzf>(1, 4);
		auto            points_exact_q = points.template cast<Quotient<Mpzf>>();
		array<Index, 2> verts{};
		for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
			delX.vertex_idxs_into(1, edge_id, verts);
			delX.value_at(1, edge_id) = sqrt(to_double(
				(points_exact_q.col(static_cast<Eigen::Index>(verts[0])) -
				 points_exact_q.col(static_cast<Eigen::Index>(verts[1])))
					.squaredNorm() *
				one_by_four
			));
		}
		delX.propagate_filt_values(1, true);
	} else {
		LazyExactToDouble lazy_to_double;
		array<Index, 2>   verts{};
		for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
			delX.vertex_idxs_into(1, edge_id, verts);
			delX.value_at(1, edge_id) =
				edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
		}
		delX.propagate_filt_values(1, true);
	}
}

template <ArithmeticPrecision Precision>
void fill_alpha_exact_serial(
	const MatrixXd&          points,
	const span<const Colour> colours,
	Filtration&              delX
) {
	if (delX.dimension() < 1) {
		return;
	}
	auto                           to_double      = TypeConverter<cmb::SolutionExactType, double>{};
	const MatrixX<Mpzf>            points_exact   = points.template cast<Mpzf>();
	const MatrixX<Quotient<Mpzf>>  points_exact_q = points.template cast<Quotient<Mpzf>>();
	AlphaWorkspace<Eigen::Dynamic> ws;
	for (Index p = delX.dimension(); p >= 1; --p) {
		for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(p))) {
			prepare_alpha_simplex_workspace(delX, colours, p, simplex_id, ws);
			alpha_simplex_exact(
				points_exact,
				points_exact_q,
				delX,
				p,
				simplex_id,
				ws,
				to_double,
				/*clamp_to_cofacets=*/false
			);
		}
	}
}

// Compute the minimum enclosing ball radius for a single p-simplex (p >= 2) in
// IEEE-754 double precision, templated on ambient dimension `Dim` (`2`, `3`, or
// `Eigen::Dynamic`) so low-dimensional vertex coordinates live on the stack.
//
// For 2-simplices (3 vertices) and 3-simplices (4 vertices), dispatches the
// certified KKT closed-form solvers in `chalc::geometry` using raw coordinates
// in ascending vertex order so face-supported and edge-supported radii are
// bitwise identical across dimensions 1, 2, and 3. Any near-degenerate,
// ambiguous, or higher-dimensional simplex (p >= 4) falls back transparently
// to `cmb::miniball` with exact arithmetic fallback.
template <int Dim>
auto cech_simplex_double(
	const MatrixXd&      points,
	const vector<Index>& verts,
	LazyExactToDouble&   lazy_to_double
) -> double {
	using VecD = Eigen::Matrix<double, Dim, 1>;
	if (verts.size() == 3) {
		const VecD vert_0 = points.col(static_cast<Eigen::Index>(verts[0]));
		const VecD vert_1 = points.col(static_cast<Eigen::Index>(verts[1]));
		const VecD vert_2 = points.col(static_cast<Eigen::Index>(verts[2]));
		if (const auto fast_ball =
		        chalc::geometry::miniball_3pts_double<Dim>(vert_0, vert_1, vert_2);
		    fast_ball.has_value()) {
			return std::sqrt(max(0.0, fast_ball->second));
		}
	} else if (verts.size() == 4) {
		const VecD vert_0 = points.col(static_cast<Eigen::Index>(verts[0]));
		const VecD vert_1 = points.col(static_cast<Eigen::Index>(verts[1]));
		const VecD vert_2 = points.col(static_cast<Eigen::Index>(verts[2]));
		const VecD vert_3 = points.col(static_cast<Eigen::Index>(verts[3]));
		if (const auto fast_ball =
		        chalc::geometry::miniball_4pts_double<Dim>(vert_0, vert_1, vert_2, vert_3);
		    fast_ball.has_value()) {
			return std::sqrt(max(0.0, fast_ball->second));
		}
	}
	auto&& [centre, sq_radius, success] =
		miniball<SolutionPrecision::DOUBLE, ComputationPrecision::DOUBLE_WITH_FALLBACK>(
			points(all, verts),
			nullptr,
			lazy_to_double.ptr_if_ready()
		);
	assert(success && "Miniball with exact fallback failed.");
	return std::sqrt(max(0.0, sq_radius));
}

// Fill Čech filtration values in double precision for dimensions 1 through
// `solve_max_dim` on a single thread, then run a top-down monotonicity repair
// pass (`enforce_cech_monotonicity`) that recomputes any inverted simplex in
// exact arithmetic.
template <int Dim>
void fill_delaunay_cech_double_serial(
	const MatrixXd& points,
	Filtration&     delX,
	const Index     solve_max_dim
) {
	LazyExactToDouble lazy_to_double;
	for (Index dim = solve_max_dim; dim > 1; --dim) {
		vector<Index> verts(static_cast<size_t>(dim) + 1);
		for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(dim))) {
			delX.vertex_idxs_into(dim, simplex_id, verts);
			delX.value_at(dim, simplex_id) =
				cech_simplex_double<Dim>(points, verts, lazy_to_double);
		}
	}
	array<Index, 2> edge_verts{};
	for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
		delX.vertex_idxs_into(1, edge_id, edge_verts);
		delX.value_at(1, edge_id) =
			edge_half_length_double(points, edge_verts[0], edge_verts[1], lazy_to_double);
	}
	enforce_cech_monotonicity(points, delX, solve_max_dim, lazy_to_double);
}

// Parallel counterpart of `fill_delaunay_cech_double_serial`. Because Čech
// radii for dimensions 1 .. `solve_max_dim` are completely independent of one
// another, all dimensions are launched concurrently inside a single TBB
// `task_group`, followed by a synchronized top-down monotonicity pass.
template <int Dim>
void fill_delaunay_cech_double_mt(
	const MatrixXd& points,
	Filtration&     filt,
	const Index     solve_max_dim,
	task_arena&     arena
) {
	enumerable_thread_specific<LazyExactToDouble> thread_local_to_double;
	arena.execute([&] -> void {
		task_group tg;
		for (Index dim = solve_max_dim; dim > 1; --dim) {
			const Index num_simplices = filt.size_in_dimension(dim);
			tg.run([&, dim, num_simplices] -> void {
				parallel_for(
					blocked_range<Index>(0, num_simplices, PARALLEL_SIMPLEX_GRAIN_SIZE),
					[&](const blocked_range<Index>& range) -> void {
						auto&         lazy_to_double = thread_local_to_double.local();
						vector<Index> verts(static_cast<size_t>(dim) + 1);
						for (const Index simplex_id: std::views::iota(range.begin(), range.end())) {
							filt.vertex_idxs_into(dim, simplex_id, verts);
							filt.value_at(dim, simplex_id) =
								cech_simplex_double<Dim>(points, verts, lazy_to_double);
						}
					}
				);
			});
		}
		const Index num_edges = filt.size_in_dimension(1);
		tg.run([&, num_edges] -> void {
			parallel_for(
				blocked_range<Index>(0, num_edges, PARALLEL_CECH_LIGHT_GRAIN_SIZE),
				[&](const blocked_range<Index>& range) -> void {
					auto&           lazy_to_double = thread_local_to_double.local();
					array<Index, 2> edge_verts{};
					for (const Index edge_id: std::views::iota(range.begin(), range.end())) {
						filt.vertex_idxs_into(1, edge_id, edge_verts);
						filt.value_at(1, edge_id) = edge_half_length_double(
							points,
							edge_verts[0],
							edge_verts[1],
							lazy_to_double
						);
					}
				}
			);
		});
		tg.wait();
	});

	enforce_cech_monotonicity_parallel(points, filt, solve_max_dim, arena, thread_local_to_double);
}

template <ArithmeticPrecision Precision>
void fill_delaunay_cech_serial(const MatrixXd& points, Filtration& delX) {
	if (delX.dimension() < 1) {
		return;
	}
	const auto  ambient_dim   = static_cast<Index>(points.rows());
	const Index solve_max_dim = min(delX.dimension(), ambient_dim);

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		const auto points_exact   = points.template cast<Mpzf>();
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);
		auto       to_double      = TypeConverter<cmb::SolutionExactType, double>{};
		for (Index p = solve_max_dim; p > 1; --p) {
			vector<Index> verts(static_cast<size_t>(p) + 1);
			for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(p))) {
				delX.vertex_idxs_into(p, simplex_id, verts);
				auto&& [centre, sqRadius, success] =
					miniball<SolutionPrecision::EXACT>(points_exact(all, verts));
				assert(success && "Miniball failed.");
				delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
			}
		}
		array<Index, 2> verts{};
		for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
			delX.vertex_idxs_into(1, edge_id, verts);
			delX.value_at(1, edge_id) = sqrt(to_double(
				(points_exact_q.col(static_cast<Eigen::Index>(verts[0])) -
				 points_exact_q.col(static_cast<Eigen::Index>(verts[1])))
					.squaredNorm() *
				one_by_four
			));
		}
		if (delX.dimension() > ambient_dim) {
			// By Helly's theorem in R^d, any simplex of dim > d enters at the max birth radius
			// of its codimension-1 facets.
			delX.propagate_filt_values(ambient_dim, true);
		}
	} else {
		switch (points.rows()) {
			case 2 :
				fill_delaunay_cech_double_serial<2>(points, delX, solve_max_dim);
				break;
			case 3 :
				fill_delaunay_cech_double_serial<3>(points, delX, solve_max_dim);
				break;
			default :
				fill_delaunay_cech_double_serial<Eigen::Dynamic>(points, delX, solve_max_dim);
				break;
		}
		if (delX.dimension() > ambient_dim) {
			// Apply Helly's theorem after monotonicity is finalised on 1 .. solve_max_dim.
			delX.propagate_filt_values(ambient_dim, true);
		}
	}
}

}  // namespace

namespace chalc {

// Create a Delaunay triangulation from a collection of coordinate vectors.
template <typename Concurrency_tag>
auto delaunay(const MatrixXd& points, const span<const Colour> colours) -> Filtration {
	if (points.cols() < 0 || std::cmp_greater_equal(points.cols(), INVALID_IDX)) {
		throw runtime_error("Number of points is too large.");
	}
	if (colours.size() != static_cast<size_t>(points.cols())) {
		throw domain_error("len(colours) must equal number of points.");
	}
	if (points.cols() == 0) {
		return Filtration{0, 0};
	}
	validate_unique_finite_points(points);

	// Chromatic lift of the point cloud (validates raw colour labels < MAX_NUM_COLOURS).
	const MatrixXd lifted_points(chromatic_lift(points, colours));
	if (lifted_points.rows() > static_cast<Eigen::Index>(numeric_limits<int>::max())) {
		throw runtime_error("Dimension of stratified points is too large.");
	}

	switch (lifted_points.rows()) {
		case 1 :
			return delaunay_impl<CGAL::Dimension_tag<1>, Concurrency_tag>(lifted_points, colours);
		case 2 :
			return delaunay_impl<CGAL::Dimension_tag<2>, Concurrency_tag>(lifted_points, colours);
		case 3 :
			return delaunay_impl<CGAL::Dimension_tag<3>, Concurrency_tag>(lifted_points, colours);
		case 4 :
			return delaunay_impl<CGAL::Dimension_tag<4>, Concurrency_tag>(lifted_points, colours);
		case 5 :
			return delaunay_impl<CGAL::Dimension_tag<5>, Concurrency_tag>(lifted_points, colours);
		default :
			return delaunay_impl<CGAL::Dynamic_dimension_tag, Concurrency_tag>(
				lifted_points,
				colours
			);
	}
}

// Create the chromatic Delaunay--Rips filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto delaunay_rips(const MatrixXd& points, const span<const Colour> colours) -> Filtration {
	Filtration delX = delaunay(points, colours);
	fill_delaunay_rips_serial<Precision>(points, delX);
	return delX;
}

// Create the chromatic Delaunay--Rips filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto delaunay_rips_parallel(
	const MatrixXd&          points,
	const span<const Colour> colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX = delaunay<CGAL::Parallel_tag>(points, colours);
	if (delX.dimension() < 1 || delX.size_in_dimension(1) <= PARALLEL_EDGE_THRESHOLD) {
		fill_delaunay_rips_serial<Precision>(points, delX);
		return delX;
	}

	const Index num_edges = delX.size_in_dimension(1);
	task_arena  arena(
		constraints{
			.numa_id              = automatic,
			.max_concurrency      = max_num_threads.value_or(int{automatic}),
			.core_type            = automatic,
			.max_threads_per_core = 1,
		}
	);

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
			thread_local_to_double;

		arena.execute([&] -> void {
			parallel_for(
				blocked_range<Index>(0, num_edges, PARALLEL_RIPS_EDGE_GRAIN_SIZE),
				[&](const blocked_range<Index>& r) -> void {
					auto&&          to_double = thread_local_to_double.local();
					array<Index, 2> verts{};
					for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
						delX.vertex_idxs_into(1, edge_id, verts);
						delX.value_at(1, edge_id) = sqrt(to_double(
							(points_exact_q.col(static_cast<Eigen::Index>(verts[0])) -
							 points_exact_q.col(static_cast<Eigen::Index>(verts[1])))
								.squaredNorm() *
							one_by_four
						));
					}
				}
			);
		});
		delX.propagate_filt_values(1, true);
	} else {
		enumerable_thread_specific<LazyExactToDouble> thread_local_to_double;
		arena.execute([&] -> void {
			parallel_for(
				blocked_range<Index>(0, num_edges, PARALLEL_RIPS_EDGE_GRAIN_SIZE),
				[&](const blocked_range<Index>& r) -> void {
					auto&           lazy_to_double = thread_local_to_double.local();
					array<Index, 2> verts{};
					for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
						delX.vertex_idxs_into(1, edge_id, verts);
						delX.value_at(1, edge_id) =
							edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
					}
				}
			);
		});
		delX.propagate_filt_values(1, true);
	}
	return delX;
}

// Compute the chromatic alpha filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto alpha(const MatrixXd& points, const span<const Colour> colours) -> Filtration {
	Filtration delX(delaunay(points, colours));

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		fill_alpha_exact_serial<Precision>(points, colours, delX);
	} else {
		switch (points.rows()) {
			case 2 :
				alpha_double_serial<2>(points, colours, delX);
				break;
			case 3 :
				alpha_double_serial<3>(points, colours, delX);
				break;
			default :
				alpha_double_serial<Eigen::Dynamic>(points, colours, delX);
				break;
		}
	}
	return delX;
}

// Construct the chromatic alpha filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto alpha_parallel(
	const MatrixXd&          points,
	const span<const Colour> colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));
	if (delX.dimension() < 1) {
		return delX;
	}

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		if (delX.size() < PARALLEL_SIMPLEX_THRESHOLD) {
			fill_alpha_exact_serial<Precision>(points, colours, delX);
			return delX;
		}
		task_arena arena(
			constraints{
				.numa_id              = automatic,
				.max_concurrency      = max_num_threads.value_or(int{automatic}),
				.core_type            = automatic,
				.max_threads_per_core = 1,
			}
		);

		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
																   thread_local_to_double;
		enumerable_thread_specific<AlphaWorkspace<Eigen::Dynamic>> thread_local_ws;

		const MatrixX<Mpzf>           points_exact   = points.template cast<Mpzf>();
		const MatrixX<Quotient<Mpzf>> points_exact_q = points.template cast<Quotient<Mpzf>>();

		for (Index p = delX.dimension(); p >= 1; --p) {
			const Index num_simplices = delX.size_in_dimension(p);
			arena.execute([&] -> void {
				parallel_for(
					blocked_range<Index>(0, num_simplices, PARALLEL_SIMPLEX_GRAIN_SIZE),
					[&](const blocked_range<Index>& r) -> void {
						auto&& to_double = thread_local_to_double.local();
						auto&  ws        = thread_local_ws.local();
						for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
							prepare_alpha_simplex_workspace(delX, colours, p, simplex_id, ws);
							alpha_simplex_exact(
								points_exact,
								points_exact_q,
								delX,
								p,
								simplex_id,
								ws,
								to_double,
								/*clamp_to_cofacets=*/false
							);
						}
					}
				);
			});
		}
	} else {
		if (delX.size() < PARALLEL_SIMPLEX_THRESHOLD) {
			switch (points.rows()) {
				case 2 :
					alpha_double_serial<2>(points, colours, delX);
					break;
				case 3 :
					alpha_double_serial<3>(points, colours, delX);
					break;
				default :
					alpha_double_serial<Eigen::Dynamic>(points, colours, delX);
					break;
			}
		} else {
			switch (points.rows()) {
				case 2 :
					alpha_double_mt<2>(points, colours, delX, max_num_threads);
					break;
				case 3 :
					alpha_double_mt<3>(points, colours, delX, max_num_threads);
					break;
				default :
					alpha_double_mt<Eigen::Dynamic>(points, colours, delX, max_num_threads);
					break;
			}
		}
	}

	return delX;
}

// Compute Čech filtration values in-place on an existing simplicial complex (single-threaded).
template <ArithmeticPrecision Precision>
void intersect_with_cech(Filtration& filt, const MatrixXd& points) {
	validate_cech_inputs(filt, points);
	for (const Index v: std::views::iota(Index{0}, filt.num_vertices())) {
		filt.value_at(0, v) = 0.0;
	}
	fill_delaunay_cech_serial<Precision>(points, filt);
}

// Compute Čech filtration values in-place on an existing simplicial complex with parallelisation.
template <ArithmeticPrecision Precision>
void intersect_with_cech_parallel(
	Filtration&              filt,
	const MatrixXd&          points,
	const std::optional<int> max_num_threads
) {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	validate_cech_inputs(filt, points);
	for (const Index v: std::views::iota(Index{0}, filt.num_vertices())) {
		filt.value_at(0, v) = 0.0;
	}
	if (filt.dimension() < 1 || filt.size() < PARALLEL_SIMPLEX_THRESHOLD) {
		fill_delaunay_cech_serial<Precision>(points, filt);
		return;
	}

	const Index solve_max_dim = std::cmp_less(points.rows(), filt.dimension())
	                                ? static_cast<Index>(points.rows())
	                                : filt.dimension();

	task_arena arena(
		constraints{
			.numa_id              = automatic,
			.max_concurrency      = max_num_threads.value_or(int{automatic}),
			.core_type            = automatic,
			.max_threads_per_core = 1,
		}
	);

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		auto       points_exact   = points.template cast<Mpzf>();
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
			thread_local_to_double;

		arena.execute([&] -> void {
			task_group tg;
			for (Index p = solve_max_dim; p > 1; --p) {
				const Index num_simplices = filt.size_in_dimension(p);
				tg.run([&, p, num_simplices] -> void {
					parallel_for(
						blocked_range<Index>(0, num_simplices, PARALLEL_SIMPLEX_GRAIN_SIZE),
						[&](const blocked_range<Index>& r) -> void {
							auto&&        to_double = thread_local_to_double.local();
							vector<Index> verts(static_cast<size_t>(p) + 1);
							for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
								filt.vertex_idxs_into(p, simplex_id, verts);
								auto&& [centre, sqRadius, success] =
									miniball<SolutionPrecision::EXACT>(points_exact(all, verts));
								assert(success && "Miniball failed.");
								filt.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
							}
						}
					);
				});
			}
			const Index num_edges = filt.size_in_dimension(1);
			tg.run([&, num_edges] -> void {
				parallel_for(
					blocked_range<Index>(0, num_edges, PARALLEL_CECH_LIGHT_GRAIN_SIZE),
					[&](const blocked_range<Index>& r) -> void {
						auto&&          to_double = thread_local_to_double.local();
						array<Index, 2> verts{};
						for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
							filt.vertex_idxs_into(1, edge_id, verts);
							filt.value_at(1, edge_id) = sqrt(to_double(
								(points_exact_q.col(static_cast<Eigen::Index>(verts[0])) -
								 points_exact_q.col(static_cast<Eigen::Index>(verts[1])))
									.squaredNorm() *
								one_by_four
							));
						}
					}
				);
			});
			tg.wait();
		});
		if (filt.dimension() > solve_max_dim) {
			filt.propagate_filt_values(solve_max_dim, true);
		}
	} else {
		switch (points.rows()) {
			case 2 :
				fill_delaunay_cech_double_mt<2>(points, filt, solve_max_dim, arena);
				break;
			case 3 :
				fill_delaunay_cech_double_mt<3>(points, filt, solve_max_dim, arena);
				break;
			default :
				fill_delaunay_cech_double_mt<Eigen::Dynamic>(points, filt, solve_max_dim, arena);
				break;
		}
		if (filt.dimension() > solve_max_dim) {
			filt.propagate_filt_values(solve_max_dim, true);
		}
	}
}

// Create the chromatic Delaunay--Čech filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto delaunay_cech(const MatrixXd& points, const span<const Colour> colours) -> Filtration {
	Filtration delX(delaunay(points, colours));
	intersect_with_cech<Precision>(delX, points);
	return delX;
}

// Create the chromatic Delaunay--Čech filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto delaunay_cech_parallel(
	const MatrixXd&          points,
	const span<const Colour> colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));
	intersect_with_cech_parallel<Precision>(delX, points, max_num_threads);
	return delX;
}

// Explicit template instantiations for all public chromatic builders.
template auto delaunay<CGAL::Sequential_tag>(const MatrixXd&, span<const Colour>) -> Filtration;
template auto delaunay<CGAL::Parallel_tag>(const MatrixXd&, span<const Colour>) -> Filtration;

template auto delaunay_rips<ArithmeticPrecision::EXACT>(const MatrixXd&, span<const Colour>)
	-> Filtration;
template auto delaunay_rips<ArithmeticPrecision::DOUBLE>(const MatrixXd&, span<const Colour>)
	-> Filtration;
template auto delaunay_rips_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;
template auto delaunay_rips_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;

template auto alpha<ArithmeticPrecision::EXACT>(const MatrixXd&, span<const Colour>) -> Filtration;
template auto alpha<ArithmeticPrecision::DOUBLE>(const MatrixXd&, span<const Colour>) -> Filtration;
template auto alpha_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;
template auto alpha_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;

template void intersect_with_cech<ArithmeticPrecision::EXACT>(Filtration&, const MatrixXd&);
template void intersect_with_cech<ArithmeticPrecision::DOUBLE>(Filtration&, const MatrixXd&);
template void intersect_with_cech_parallel<ArithmeticPrecision::EXACT>(
	Filtration&,
	const MatrixXd&,
	const std::optional<int>
);
template void intersect_with_cech_parallel<ArithmeticPrecision::DOUBLE>(
	Filtration&,
	const MatrixXd&,
	const std::optional<int>
);

template auto delaunay_cech<ArithmeticPrecision::EXACT>(const MatrixXd&, span<const Colour>)
	-> Filtration;
template auto delaunay_cech<ArithmeticPrecision::DOUBLE>(const MatrixXd&, span<const Colour>)
	-> Filtration;
template auto delaunay_cech_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;
template auto delaunay_cech_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	span<const Colour>,
	const std::optional<int>
) -> Filtration;

}  // namespace chalc
