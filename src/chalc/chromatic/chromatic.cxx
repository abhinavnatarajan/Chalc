#include "chromatic.h"
#include "chalc/filtration/filtration.h"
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
#ifndef NDEBUG
	#include <atomic>
#endif
#include <boost/property_map/property_map.hpp>
#include <cassert>
#include <cmath>
#include <numeric>
#include <oneapi/tbb.h>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
using chalc::ArithmeticPrecision;
using chalc::Colour;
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
constexpr int automatic = oneapi::tbb::task_arena::automatic;
using constraints       = task_arena::constraints;

using std::array;
using std::domain_error;
using std::max;
using std::min;
using std::numeric_limits;
using std::ranges::any_of;
using std::ranges::binary_search;
using std::ranges::iota;
using std::runtime_error;
using std::tie;
using std::to_string;
using std::tuple;
using std::unordered_map;
using std::vector;

// Typedefs for the CGAL Delaunay triangulation.
using Kernel                     = CGAL::Epick_d<CGAL::Dynamic_dimension_tag>;
using TriangulationDataStructure = CGAL::Triangulation_data_structure<
	Kernel::Dimension,
	CGAL::Triangulation_vertex<Kernel, Index>,
	CGAL::Triangulation_full_cell<Kernel>>;
using DelaunayTriangulation = CGAL::Delaunay_triangulation<Kernel, TriangulationDataStructure>;
using Point                 = Kernel::Point_d;

// Typedefs for spatial sorting the points before the triangulation.
using PointVectorPropertyMap = boost::iterator_property_map<
	vector<Point>::const_iterator,
	boost::typed_identity_property_map<Index>,
	const Point,
	const Point&>;
using SpatialSortingTraits = CGAL::Spatial_sort_traits_adapter_d<Kernel, PointVectorPropertyMap>;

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

#ifndef NDEBUG
struct AtomicFallbackCounters {
	std::atomic<size_t> total_checks{0};
	std::atomic<size_t> exact_fallbacks{0};
};

auto fallback_counters() noexcept -> AtomicFallbackCounters& {
	static AtomicFallbackCounters counters;
	return counters;
}

struct LocalFallbackCounter {
	size_t total_checks    = 0;
	size_t exact_fallbacks = 0;
};

void record_fallback_stats(const size_t total_checks, const size_t exact_fallbacks) noexcept {
	auto& counters = fallback_counters();
	counters.total_checks.store(total_checks, std::memory_order_relaxed);
	counters.exact_fallbacks.store(exact_fallbacks, std::memory_order_relaxed);
}
#endif

// Convert a matrix of coordinate column vectors to a vector of CGAL points.
auto matrix_columns_to_points_vec(const MatrixXd& x_arr) -> vector<Point> {
	vector<Point> points;
	points.reserve(static_cast<size_t>(x_arr.cols()));
	for (const auto& column: x_arr.colwise()) {
		points.emplace_back(column.cbegin(), column.cend());
	}
	return points;
}

// Make a vector contiguous and start at zero.
// Returns new vector and number of distinct elements.
auto canonicalise(const vector<Colour>& vec) -> tuple<vector<Colour>, size_t> {
	vector<Colour> new_vec;
	new_vec.reserve(vec.size());
	unordered_map<Colour, Colour> m;
	Colour                        next_colour = 0;
	for (const Colour c: vec) {
		const auto [it, inserted] = m.try_emplace(c, next_colour);
		if (inserted) {
			++next_colour;
		}
		new_vec.push_back(it->second);
	}
	return {std::move(new_vec), m.size()};
}

// Stratify a coloured point set.
// Points are provided as columns of a matrix or matrix expression.
// Colours are provided as a vector.
auto chromatic_lift(const MatrixXd& points, const vector<Colour>& colours) -> MatrixXd {
	// Make sure colours are contiguous and start at zero.
	auto&& [new_colours, num_colours] = canonicalise(colours);
	// Check that the number of colours is valid.
	if (any_of(new_colours, [](const Colour colour) -> bool {
			return colour >= MAX_NUM_COLOURS;
		})) {
		throw domain_error(
			"Too many colours; at most " + to_string(MAX_NUM_COLOURS - 1) +
			" colours are supported."
		);
	}
	const Eigen::Index dim        = points.rows();
	const Eigen::Index extra_rows = static_cast<Eigen::Index>(num_colours) - 1;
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

// Compute half the Euclidean length of the edge (v0, v1) in IEEE-754 double precision,
// falling back to exact Quotient<Mpzf> arithmetic (and scaled stableNorm if even the
// squared half-length exceeds double exponent range) when squaredNorm overflows to
// infinity or underflows to zero for distinct endpoints.
auto edge_half_length_double(
	const MatrixXd&    points,
	const Index        v0,
	const Index        v1,
	LazyExactToDouble& lazy_to_double,
	bool* const        fell_back = nullptr
) -> double {
	if (fell_back != nullptr) {
		*fell_back = false;
	}
	const VectorXd diff =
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
	if (fell_back != nullptr) {
		*fell_back = true;
	}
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
// exceeds value_at(p, simplex_id). If an inversion is found, immediately recompute (p, simplex_id)
// in exact arithmetic (capped at the minimum value of its already-finalized (p + 1)-cofacets
// when p < delX.dimension() so recomputation never violates monotonicity above dimension p),
// write the updated value into delX.value_at(p, simplex_id), and return true so the caller
// propagates the lowered value downwards after the dimension-p loop completes.
//
// Thread safety: safe to call concurrently across distinct simplex_id values in the same
// dimension p because dimensions p - 1 and p + 1 are strictly read-only during this step,
// and each call writes only to its own slot delX.value_at(p, simplex_id).
auto check_and_recompute_inverted_cech_simplex(
	const MatrixXd&    points,
	Filtration&        delX,
	const Index        p,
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
	if (p < delX.dimension() && delX.has_cofacets(p, simplex_id)) {
		exact_val = min(exact_val, min_cofacet_filt_value(delX, p, simplex_id));
	}
	delX.value_at(p, simplex_id) = exact_val;
	return true;
}

// Enforce monotonicity across the Delaunay--Čech filtration in a single top-down pass
// (dimensions p = dim down to 2) after the double-precision fill completes (single-threaded).
//
// For each dimension p:
//   1. Scan every p-simplex in a single fused loop, immediately recomputing any inverted
//      simplex in exact arithmetic and recording its index in inverted_simplices.
//   2. After all p-simplices have been checked (while dimension p - 1 remained read-only so
//      inversion detection is strictly independent of simplex storage order), propagate each
//      recomputed simplex's value downwards via delX.propagate_filt_values_down(p, simplex_id).
void enforce_cech_monotonicity(
	const MatrixXd&    points,
	Filtration&        delX,
	LazyExactToDouble& lazy_to_double
#ifndef NDEBUG
	,
	size_t& exact_fallbacks
#endif
) {
	if (delX.dimension() < 2) {
		return;
	}
	vector<Index> inverted_simplices;
	vector<Index> verts;
	for (Index p = delX.dimension(); p >= 2; --p) {
		inverted_simplices.clear();
		verts.resize(static_cast<size_t>(p) + 1);
		for (const Index simplex_id: std::views::iota(Index{0}, delX.size_in_dimension(p))) {
			if (check_and_recompute_inverted_cech_simplex(
					points,
					delX,
					p,
					simplex_id,
					verts,
					lazy_to_double
				)) {
				inverted_simplices.push_back(simplex_id);
#ifndef NDEBUG
				++exact_fallbacks;
#endif
			}
		}
		for (const Index simplex_id: inverted_simplices) {
			delX.propagate_filt_values_down(p, simplex_id);
		}
	}
}

// Parallel counterpart of enforce_cech_monotonicity for delaunay_cech_parallel<DOUBLE>.
// Parallelises both inversion detection and exact recomputation within each dimension p inside
// the caller's TBB task_arena, then runs the non-thread-safe downward propagation sequentially
// over the collected thread-local inverted lists. Because downward clamping applies commutative
// min(), the resulting filtration values are bitwise-identical to enforce_cech_monotonicity.
void enforce_cech_monotonicity_parallel(
	const MatrixXd&                                points,
	Filtration&                                    delX,
	task_arena&                                    arena,
	enumerable_thread_specific<LazyExactToDouble>& thread_local_to_double
#ifndef NDEBUG
	,
	enumerable_thread_specific<LocalFallbackCounter>& thread_local_stats
#endif
) {
	if (delX.dimension() < 2) {
		return;
	}
	enumerable_thread_specific<vector<Index>> thread_local_inverted;
	for (Index p = delX.dimension(); p >= 2; --p) {
		for (auto& local_inv: thread_local_inverted) {
			local_inv.clear();
		}
		const Index num_simplices = delX.size_in_dimension(p);
		arena.execute([&] -> void {
			parallel_for(
				blocked_range<Index>(0, num_simplices, 2000),
				[&](const blocked_range<Index>& r) -> void {
					auto& lazy_to_double = thread_local_to_double.local();
					auto& local_inv      = thread_local_inverted.local();
#ifndef NDEBUG
					auto& stats = thread_local_stats.local();
#endif
					vector<Index> verts(static_cast<size_t>(p) + 1);
					for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
						if (check_and_recompute_inverted_cech_simplex(
								points,
								delX,
								p,
								simplex_id,
								verts,
								lazy_to_double
							)) {
							local_inv.push_back(simplex_id);
#ifndef NDEBUG
							++stats.exact_fallbacks;
#endif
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

// Collect the strictly external coface vertices of a p-simplex partitioned by colour.
// Each (p + 1)-cofacet contains exactly one vertex not present in the sorted vertex list
// `verts`, and distinct cofacets contribute distinct external vertices (so the returned lists
// contain zero duplicates).
auto collect_external_coface_vertices(
	const Filtration&     delX,
	const vector<Colour>& colours,
	const Index           p,
	const Index           simplex_id,
	const vector<Index>&  verts,
	vector<Index>&        cofacet_verts
) -> array<vector<Eigen::Index>, MAX_NUM_COLOURS> {
	array<vector<Eigen::Index>, MAX_NUM_COLOURS> ext_verts_by_colour;
	if (p < delX.dimension()) {
		delX.for_each_cofacet(p, simplex_id, [&](const Index cofacet_id) -> void {
			delX.vertex_idxs_into(p + 1, cofacet_id, cofacet_verts);
			for (const Index v: cofacet_verts) {
				if (!binary_search(verts, v)) {
					ext_verts_by_colour.at(colours[static_cast<size_t>(v)])
						.push_back(static_cast<Eigen::Index>(v));
					break;
				}
			}
		});
	}
	return ext_verts_by_colour;
}

// Exact single-simplex solver for chromatic alpha, shared by alpha<EXACT>, alpha_parallel<EXACT>,
// and the single-simplex exact fallback of alpha_simplex_double.
//
// Template parameters PointsMpzfExpr and PointsQuotientExpr accept either pre-materialized
// exact matrices (used by EXACT mode to avoid repeated double -> Mpzf casts across simplices)
// or lazy Eigen cast expressions (used by DOUBLE mode fallback so zero Mpzf memory is allocated
// unless a simplex actually triggers fallback).
//
// When clamp_to_cofacets is true (used in DOUBLE mode fallback), an empty-stack filtration value
// at dimension p < delX.dimension() is clamped against min_cofacet_filt_value so that a 1-ULP
// downward rounding on a double-computed (p + 1)-cofacet cannot violate delX.is_filtration().
template <typename PointsMpzfExpr, typename PointsQuotientExpr>
void alpha_simplex_exact(
	const PointsMpzfExpr&                               points_exact,
	const PointsQuotientExpr&                           points_exact_q,
	Filtration&                                         delX,
	const Index                                         p,
	const Index                                         simplex_id,
	const array<vector<Eigen::Index>, MAX_NUM_COLOURS>& global_verts_by_colour,
	const array<vector<Eigen::Index>, MAX_NUM_COLOURS>& ext_verts_by_colour,
	TypeConverter<cmb::SolutionExactType, double>&      to_double,
	const bool                                          clamp_to_cofacets
) {
	// Because E * c = b constrains all vertices of colour j to lie at the same distance from
	// the centre, bounding all simplex vertices is algebraically equivalent to bounding one
	// representative vertex per colour present in the simplex.
	vector<Eigen::Index> rep_global_verts;
	rep_global_verts.reserve(MAX_NUM_COLOURS);
	Eigen::Index total_rows = 0;
	for (const auto& verts_j: global_verts_by_colour) {
		if (!verts_j.empty()) {
			rep_global_verts.push_back(verts_j[0]);
			if (verts_j.size() > 1) {
				total_rows += static_cast<Eigen::Index>(verts_j.size() - 1);
			}
		}
	}
	MatrixX<Mpzf> E(total_rows, points_exact.rows());
	VectorX<Mpzf> b(total_rows);
	Eigen::Index  row_offset = 0;
	for (const auto& verts_j: global_verts_by_colour) {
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

	const MatrixX<Mpzf> rep_pts_exact = points_exact(all, rep_global_verts);
	auto&& [centre, sq_radius, success] =
		constrained_miniball<SolutionPrecision::EXACT>(rep_pts_exact, E, b);
	assert(success && "Exact constrained miniball failed.");

	if (p == delX.dimension()) {
		delX.value_at(p, simplex_id) = std::sqrt(to_double(sq_radius));
		return;
	}

	bool stack_is_empty = true;
	for (const size_t j: std::views::iota(size_t{0}, size_t{MAX_NUM_COLOURS})) {
		const auto& verts_j = global_verts_by_colour.at(j);
		const auto& ext_j   = ext_verts_by_colour.at(j);
		if (verts_j.empty() || ext_j.empty()) {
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

// Compute the chromatic alpha filtration value for a single simplex (p, simplex_id) using
// IEEE-754 double precision with exact single-simplex fallback.
//
// Preconditions:
//   - All (p + 1)-simplices (when p < delX.dimension()) have already had their filtration
//     values finalized and will not be modified during dimension p.
//   - verts has size (p + 1); cofacet_verts has size (p + 2).
//
// Numerical steps:
//   1. Partition simplex vertices by colour (storing both global vertex indices and local
//      column indices into the anchor-shifted simplex matrix).
//   2. For p < dim, extract strictly external coface vertices (each (p + 1)-cofacet contributes
//      exactly one vertex not belonging to the current p-simplex). Excluding the simplex's own
//      vertices avoids false empty-stack failures from 1-ULP differences among vertices of the
//      same colour within the simplex.
//   3. Shift the simplex vertices by anchor = points.col(verts[0]) before calling
//      equidistant_subspace in double, eliminating squared-norm cancellation when the point
//      cloud lies far from the origin.
//   4. Solve constrained_miniball<DOUBLE, DOUBLE_WITH_FALLBACK> on the shifted system. If the
//      solver reports failure or triggers internal exact fallback on the double-rounded (E, b),
//      fall back to alpha_simplex_exact so (E, b) is rebuilt exactly from original coordinates.
//   5. Check equidistant consistency in the same anchor-shifted frame across all vertices of
//      each colour in the simplex.
//   6. For p < dim, apply a three-way filtered empty-stack test in the anchor-shifted frame:
//      clearly non-empty -> min cofacet value; clearly empty -> sqrt(sq_radius) directly
//      clamped against min cofacet value; ambiguous -> fall back to alpha_simplex_exact.
void alpha_simplex_double(
	const MatrixXd&       points,
	const vector<Colour>& colours,
	Filtration&           delX,
	const Index           p,
	const Index           simplex_id,
	vector<Index>&        verts,
	vector<Index>&        cofacet_verts,
	LazyExactToDouble&    lazy_to_double
#ifndef NDEBUG
	,
	size_t& exact_fallbacks
#endif
) {
	constexpr double eq_rel_tol  = 1e-9;
	constexpr double stack_tol   = 1e-9;
	constexpr double scale_floor = 1e-30;

	delX.vertex_idxs_into(p, simplex_id, verts);

	array<vector<Eigen::Index>, MAX_NUM_COLOURS> local_verts_by_colour;
	array<vector<Eigen::Index>, MAX_NUM_COLOURS> global_verts_by_colour;
	for (size_t local_idx = 0; local_idx < verts.size(); ++local_idx) {
		const Index  v = verts[local_idx];
		const Colour c = colours[static_cast<size_t>(v)];
		local_verts_by_colour.at(c).push_back(static_cast<Eigen::Index>(local_idx));
		global_verts_by_colour.at(c).push_back(static_cast<Eigen::Index>(v));
	}

	// Collect strictly external coface vertices (unique per (p + 1)-cofacet).
	const auto ext_verts_by_colour =
		collect_external_coface_vertices(delX, colours, p, simplex_id, verts, cofacet_verts);

	auto run_exact_fallback = [&]() -> void {
#ifndef NDEBUG
		++exact_fallbacks;
#endif
		// Pass lazy Eigen cast expressions so only this simplex's vertices and external coface
		// vertices are converted to CGAL::Mpzf / Quotient<Mpzf>.
		alpha_simplex_exact(
			points.template cast<Mpzf>(),
			points.template cast<Quotient<Mpzf>>(),
			delX,
			p,
			simplex_id,
			global_verts_by_colour,
			ext_verts_by_colour,
			lazy_to_double.get(),
			/*clamp_to_cofacets=*/true
		);
	};

	// Translate simplex vertices by anchor = points.col(verts[0]) before constructing the
	// equidistant-subspace constraints (E_d, b_d) so that squared norms remain O(diameter^2).
	const VectorXd anchor      = points.col(static_cast<Eigen::Index>(verts[0]));
	const MatrixXd shifted_pts = points(all, verts).colwise() - anchor;

	// Collect one representative local vertex index per colour present in this simplex.
	// Because E_d * c = b_d constrains all vertices of colour j to lie at the exact same
	// distance from the centre, bounding all vertices of the simplex is mathematically
	// equivalent to bounding one representative vertex per colour. Passing only one
	// representative per colour avoids redundant equal-distance vertices triggering the
	// near-boundary Welzl fallback and shrinks the constrained miniball problem size.
	vector<Eigen::Index> rep_local_verts;
	rep_local_verts.reserve(MAX_NUM_COLOURS);
	Eigen::Index total_rows = 0;
	for (const auto& local_verts_j: local_verts_by_colour) {
		if (!local_verts_j.empty()) {
			rep_local_verts.push_back(local_verts_j[0]);
			if (local_verts_j.size() > 1) {
				total_rows += static_cast<Eigen::Index>(local_verts_j.size() - 1);
			}
		}
	}
	MatrixXd     E_d(total_rows, points.rows());
	VectorXd     b_d(total_rows);
	Eigen::Index row_offset = 0;
	for (const auto& local_verts_j: local_verts_by_colour) {
		if (local_verts_j.size() <= 1) {
			continue;
		}
		const auto num_new_rows      = static_cast<Eigen::Index>(local_verts_j.size() - 1);
		auto       E_new_rows        = E_d.middleRows(row_offset, num_new_rows);
		auto       b_new_rows        = b_d.segment(row_offset, num_new_rows);
		tie(E_new_rows, b_new_rows)  = equidistant_subspace(shifted_pts(all, local_verts_j));
		row_offset                  += num_new_rows;
	}

	bool cmb_fell_back = false;
	auto [centre, sq_radius, success] =
		constrained_miniball<SolutionPrecision::DOUBLE, ComputationPrecision::DOUBLE_WITH_FALLBACK>(
			shifted_pts(all, rep_local_verts),
			E_d,
			b_d,
			&cmb_fell_back,
			lazy_to_double.ptr_if_ready()
		);
	if (!success || cmb_fell_back || !centre.allFinite() || !std::isfinite(sq_radius)) {
		// Re-solve from exact original coordinates so E and b have zero double-rounding error.
		run_exact_fallback();
		return;
	}

	// Verify colour-equidistance consistency and (for p < dim) evaluate the three-way filtered
	// empty-stack predicate in the same anchor-shifted coordinate frame.
	bool certainly_non_empty = false;
	bool has_ambiguous       = false;
	for (const size_t j: std::views::iota(size_t{0}, size_t{MAX_NUM_COLOURS})) {
		const auto& local_verts_j = local_verts_by_colour.at(j);
		if (local_verts_j.empty()) {
			continue;
		}
		double r_min_sq = numeric_limits<double>::infinity();
		double r_max_sq = -1.0;
		for (const Eigen::Index local_idx: local_verts_j) {
			const double d2 = (shifted_pts.col(local_idx) - centre).squaredNorm();
			if (!std::isfinite(d2)) {
				run_exact_fallback();
				return;
			}
			r_min_sq = min(r_min_sq, d2);
			r_max_sq = max(r_max_sq, d2);
		}
		if (local_verts_j.size() >= 2) {
			const double eq_scale = max({r_max_sq, sq_radius, scale_floor});
			if (r_max_sq - r_min_sq > eq_rel_tol * eq_scale ||
			    r_max_sq > sq_radius * (1.0 + eq_rel_tol) + 1e-15) {
				run_exact_fallback();
				return;
			}
		}

		if (p == delX.dimension()) {
			continue;
		}
		const auto& ext_j = ext_verts_by_colour.at(j);
		if (ext_j.empty()) {
			continue;
		}
		double min_ext_sq = numeric_limits<double>::infinity();
		for (const Eigen::Index ext_vertex: ext_j) {
			const double d2 = ((points.col(ext_vertex) - anchor) - centre).squaredNorm();
			if (!std::isfinite(d2)) {
				run_exact_fallback();
				return;
			}
			min_ext_sq = min(min_ext_sq, d2);
		}
		const double delta_lo = min_ext_sq - r_max_sq;
		const double delta_hi = min_ext_sq - r_min_sq;
		const double scale    = max({r_max_sq, min_ext_sq, sq_radius, scale_floor});
		if (delta_hi < -stack_tol * scale) {
			// At least one external vertex of colour j lies strictly inside the colour-j ball;
			// the stack is certainly non-empty regardless of other colours.
			certainly_non_empty = true;
			break;
		}
		if (delta_lo <= stack_tol * scale) {
			// Nearest external vertex of colour j lies within the ambiguity band around the
			// colour-j sphere; defer exact fallback unless another colour proves non-empty.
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

}  // namespace

namespace chalc {

#ifndef NDEBUG
auto last_fallback_stats() noexcept -> FallbackStats {
	const auto& counters = fallback_counters();
	return FallbackStats{
		.total_checks    = counters.total_checks.load(std::memory_order_relaxed),
		.exact_fallbacks = counters.exact_fallbacks.load(std::memory_order_relaxed),
	};
}
#endif

// Create a Delaunay triangulation from a collection of coordinate vectors.
template <typename Concurrency_tag>
auto delaunay(const MatrixXd& X, const vector<Colour>& colours) -> Filtration {
	if (X.cols() < 0 || std::cmp_greater_equal(X.cols(), INVALID_IDX)) {
		throw runtime_error("Number of points is too large.");
	}
	if (colours.size() != static_cast<size_t>(X.cols())) {
		throw domain_error("len(colours) must equal number of points.");
	}
	if (X.cols() == 0) {
		return Filtration{0, 0};
	}

	// Chromatic lift of the point cloud.
	MatrixXd Y(chromatic_lift(X, colours));
	if (Y.rows() > static_cast<Eigen::Index>(numeric_limits<int>::max())) {
		throw runtime_error("Dimension of stratified points is too large.");
	}
	auto points = matrix_columns_to_points_vec(Y);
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
	const auto                              max_dim = static_cast<int>(Y.rows());
	auto                                    delY    = DelaunayTriangulation(max_dim);
	DelaunayTriangulation::Full_cell_handle hint;
	DelaunayTriangulation::Vertex_handle    v;
	for (const Index idx: indices) {
		v         = delY.insert(points[static_cast<size_t>(idx)], hint);
		v->data() = idx;
		hint      = v->full_cell();
	}

	// Initialise the filtration with the actual dimension of the triangulation.
	// This way we have the correct dimension even if there are degenerate cases.
	int cur_dim = delY.current_dimension();
	// cur_dim = -2 -> empty triangulation, not possible in our case
	// cur_dim = -1 -> only one point, corner case
	// cur_dim = 0  -> only two points but no 1-simplex, impossible in our case
	// cur_dim > 0  -> at least one edge
	if (cur_dim < 0) {
		cur_dim = 0;
	}
	// Safe: Y.cols() == X.cols() < INVALID_IDX and cur_dim < Y.cols().
	const auto    num_verts = static_cast<Index>(Y.cols());
	const auto    dim       = static_cast<Index>(cur_dim);
	Filtration    result(num_verts, dim);
	vector<Index> max_cell_vertex_labels(static_cast<size_t>(dim) + 1);
	for (auto cell_it = delY.finite_full_cells_begin(); cell_it != delY.finite_full_cells_end();
	     cell_it++) {
		// Iterate over the vertices of the cell and get their labels.
		for (auto&& [label_it, vert_it] =
		         tuple{max_cell_vertex_labels.begin(), cell_it->vertices_begin()};
		     // vert_it != cell_it->vertices_end();
			 // vert_it++) { // BUG IN CGAL: vertices_end segfaults for cells with less vertices
			 // than maximal_dimension
		     vert_it != cell_it->vertices_end() && label_it != max_cell_vertex_labels.end();
		     label_it++, vert_it++) {
			*label_it = (*vert_it)->data();
		}
		result.add_simplex(max_cell_vertex_labels, 0.0);
	}

	// Modify the colours of the vertices.
	Index vertex_id = 0;
	for (const Colour c: colours) {
		// Safe: colours.size() == num_verts < INVALID_IDX.
		result.set_vertex_colour(vertex_id++, c);
	}
	result.propagate_colours();
	return result;
}

// Create the chromatic Delaunay--Rips filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto delaunay_rips(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX = delaunay(points, colours);

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		if (delX.dimension() >= 1) {
			auto            to_double      = TypeConverter<cmb::SolutionExactType, double>{};
			const auto      one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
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
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			LazyExactToDouble lazy_to_double;
			array<Index, 2>   verts{};
			for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
				delX.vertex_idxs_into(1, edge_id, verts);
#ifndef NDEBUG
				bool fell_back = false;
				delX.value_at(1, edge_id) =
					edge_half_length_double(points, verts[0], verts[1], lazy_to_double, &fell_back);
				++total_checks;
				if (fell_back) {
					++exact_fallbacks;
				}
#else
				delX.value_at(1, edge_id) =
					edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
#endif
			}
			delX.propagate_filt_values(1, true);
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}
	return delX;
}

// Create the chromatic Delaunay--Rips filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto delaunay_rips_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX = delaunay<CGAL::Parallel_tag>(points, colours);

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		if (delX.dimension() >= 1) {
			auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
			const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.

			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
				thread_local_to_double;

			const Index num_edges = delX.size_in_dimension(1);
			arena.execute([&] -> void {
				parallel_for(
					blocked_range<Index>(0, num_edges, 10000),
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
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<LazyExactToDouble> thread_local_to_double;
#ifndef NDEBUG
			enumerable_thread_specific<LocalFallbackCounter> thread_local_stats;
#endif
			const Index num_edges = delX.size_in_dimension(1);
			arena.execute([&] -> void {
				parallel_for(
					blocked_range<Index>(0, num_edges, 10000),
					[&](const blocked_range<Index>& r) -> void {
						auto& lazy_to_double = thread_local_to_double.local();
#ifndef NDEBUG
						auto& stats = thread_local_stats.local();
#endif
						array<Index, 2> verts{};
						for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
							delX.vertex_idxs_into(1, edge_id, verts);
#ifndef NDEBUG
							bool fell_back            = false;
							delX.value_at(1, edge_id) = edge_half_length_double(
								points,
								verts[0],
								verts[1],
								lazy_to_double,
								&fell_back
							);
							++stats.total_checks;
							if (fell_back) {
								++stats.exact_fallbacks;
							}
#else
							delX.value_at(1, edge_id) =
								edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
#endif
						}
					}
				);
			});
			delX.propagate_filt_values(1, true);
#ifndef NDEBUG
			for (const auto& stats: thread_local_stats) {
				total_checks    += stats.total_checks;
				exact_fallbacks += stats.exact_fallbacks;
			}
#endif
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}
	return delX;
}

// Compute the chromatic alpha filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto alpha(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX(delaunay(points, colours));

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		if (delX.dimension() >= 1) {
			auto                to_double    = TypeConverter<cmb::SolutionExactType, double>{};
			const MatrixX<Mpzf> points_exact = points.template cast<Mpzf>();
			const MatrixX<Quotient<Mpzf>> points_exact_q = points.template cast<Quotient<Mpzf>>();

			for (Index p = delX.dimension(); p >= 1; --p) {
				vector<Index> verts(static_cast<size_t>(p) + 1);
				vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
				for (const Index simplex_id:
				     std::views::iota(Index{0}, delX.size_in_dimension(p))) {
					delX.vertex_idxs_into(p, simplex_id, verts);
					array<vector<Eigen::Index>, MAX_NUM_COLOURS> verts_by_colour;
					for (const Index v: verts) {
						verts_by_colour.at(colours[static_cast<size_t>(v)])
							.push_back(static_cast<Eigen::Index>(v));
					}
					const auto ext_verts_by_colour = collect_external_coface_vertices(
						delX,
						colours,
						p,
						simplex_id,
						verts,
						cofacet_verts
					);
					alpha_simplex_exact(
						points_exact,
						points_exact_q,
						delX,
						p,
						simplex_id,
						verts_by_colour,
						ext_verts_by_colour,
						to_double,
						/*clamp_to_cofacets=*/false
					);
				}
			}
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			LazyExactToDouble lazy_to_double;
			for (Index p = delX.dimension(); p >= 1; --p) {
				vector<Index> verts(static_cast<size_t>(p) + 1);
				vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
				for (const Index simplex_id:
				     std::views::iota(Index{0}, delX.size_in_dimension(p))) {
#ifndef NDEBUG
					++total_checks;
					alpha_simplex_double(
						points,
						colours,
						delX,
						p,
						simplex_id,
						verts,
						cofacet_verts,
						lazy_to_double,
						exact_fallbacks
					);
#else
					alpha_simplex_double(
						points,
						colours,
						delX,
						p,
						simplex_id,
						verts,
						cofacet_verts,
						lazy_to_double
					);
#endif
				}
			}
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}
	return delX;
}

// Construct the chromatic alpha filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto alpha_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		if (delX.dimension() >= 1) {
			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
				thread_local_to_double;

			const MatrixX<Mpzf>           points_exact   = points.template cast<Mpzf>();
			const MatrixX<Quotient<Mpzf>> points_exact_q = points.template cast<Quotient<Mpzf>>();

			for (Index p = delX.dimension(); p >= 1; --p) {
				const Index num_simplices = delX.size_in_dimension(p);
				arena.execute([&] -> void {
					parallel_for(
						blocked_range<Index>(0, num_simplices, 500),
						[&](const blocked_range<Index>& r) -> void {
							auto&&        to_double = thread_local_to_double.local();
							vector<Index> verts(static_cast<size_t>(p) + 1);
							vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
							for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
								delX.vertex_idxs_into(p, simplex_id, verts);
								array<vector<Eigen::Index>, MAX_NUM_COLOURS> verts_by_colour;
								for (const Index v: verts) {
									verts_by_colour.at(colours[static_cast<size_t>(v)])
										.push_back(static_cast<Eigen::Index>(v));
								}
								const auto ext_verts_by_colour = collect_external_coface_vertices(
									delX,
									colours,
									p,
									simplex_id,
									verts,
									cofacet_verts
								);
								alpha_simplex_exact(
									points_exact,
									points_exact_q,
									delX,
									p,
									simplex_id,
									verts_by_colour,
									ext_verts_by_colour,
									to_double,
									/*clamp_to_cofacets=*/false
								);
							}
						}
					);
				});
			}
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<LazyExactToDouble> thread_local_to_double;
#ifndef NDEBUG
			enumerable_thread_specific<LocalFallbackCounter> thread_local_stats;
#endif

			// Iterate top-down across dimensions; every (p + 1)-simplex is finalized before
			// dimension p begins, so parallel workers safely read p + 1 and write their own slot in
			// p.
			for (Index p = delX.dimension(); p >= 1; --p) {
				const Index num_simplices = delX.size_in_dimension(p);
				arena.execute([&] -> void {
					parallel_for(
						blocked_range<Index>(0, num_simplices, 500),
						[&](const blocked_range<Index>& r) -> void {
							auto& lazy_to_double = thread_local_to_double.local();
#ifndef NDEBUG
							auto& stats = thread_local_stats.local();
#endif
							vector<Index> verts(static_cast<size_t>(p) + 1);
							vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
							for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
#ifndef NDEBUG
								++stats.total_checks;
								alpha_simplex_double(
									points,
									colours,
									delX,
									p,
									simplex_id,
									verts,
									cofacet_verts,
									lazy_to_double,
									stats.exact_fallbacks
								);
#else
								alpha_simplex_double(
									points,
									colours,
									delX,
									p,
									simplex_id,
									verts,
									cofacet_verts,
									lazy_to_double
								);
#endif
							}
						}
					);
				});
			}
#ifndef NDEBUG
			for (const auto& stats: thread_local_stats) {
				total_checks    += stats.total_checks;
				exact_fallbacks += stats.exact_fallbacks;
			}
#endif
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}

	return delX;
}

// Create the chromatic Delaunay--Čech filtration (single-threaded).
template <ArithmeticPrecision Precision>
auto delaunay_cech(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX(delaunay(points, colours));

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		const auto points_exact   = points.template cast<Mpzf>();
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
		auto       to_double      = TypeConverter<cmb::SolutionExactType, double>{};
		if (delX.dimension() >= 1) {
			for (Index p = delX.dimension(); p > 1; --p) {
				vector<Index> verts(static_cast<size_t>(p) + 1);
				for (const Index simplex_id:
				     std::views::iota(Index{0}, delX.size_in_dimension(p))) {
					delX.vertex_idxs_into(p, simplex_id, verts);
					auto&& [centre, sqRadius, success] =
						miniball<SolutionPrecision::EXACT>(points_exact(all, verts));
					assert(success && "Miniball failed.");
					delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
				}
			}
			// Fast version for dimension 1.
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
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			LazyExactToDouble lazy_to_double;
			for (Index p = delX.dimension(); p > 1; --p) {
				vector<Index> verts(static_cast<size_t>(p) + 1);
				for (const Index simplex_id:
				     std::views::iota(Index{0}, delX.size_in_dimension(p))) {
					delX.vertex_idxs_into(p, simplex_id, verts);
#ifndef NDEBUG
					bool fell_back                      = false;
					auto&& [centre, sq_radius, success] = miniball<
						SolutionPrecision::DOUBLE,
						ComputationPrecision::DOUBLE_WITH_FALLBACK>(
						points(all, verts),
						&fell_back,
						lazy_to_double.ptr_if_ready()
					);
					++total_checks;
					if (fell_back) {
						++exact_fallbacks;
					}
#else
					auto&& [centre, sq_radius, success] = miniball<
						SolutionPrecision::DOUBLE,
						ComputationPrecision::DOUBLE_WITH_FALLBACK>(
						points(all, verts),
						nullptr,
						lazy_to_double.ptr_if_ready()
					);
#endif
					assert(success && "Miniball with exact fallback failed.");
					delX.value_at(p, simplex_id) = std::sqrt(max(0.0, sq_radius));
				}
			}
			// Fast path for dimension 1 edges.
			array<Index, 2> verts{};
			for (const Index edge_id: std::views::iota(Index{0}, delX.size_in_dimension(1))) {
				delX.vertex_idxs_into(1, edge_id, verts);
#ifndef NDEBUG
				bool fell_back = false;
				delX.value_at(1, edge_id) =
					edge_half_length_double(points, verts[0], verts[1], lazy_to_double, &fell_back);
				++total_checks;
				if (fell_back) {
					++exact_fallbacks;
				}
#else
				delX.value_at(1, edge_id) =
					edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
#endif
			}

			// Single top-down pass verifying monotonicity and repairing any rare rounding
			// inversion.
#ifndef NDEBUG
			enforce_cech_monotonicity(points, delX, lazy_to_double, exact_fallbacks);
#else
			enforce_cech_monotonicity(points, delX, lazy_to_double);
#endif
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}
	return delX;
}

// Create the chromatic Delaunay--Čech filtration with parallelisation.
template <ArithmeticPrecision Precision>
auto delaunay_cech_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));

	if constexpr (Precision == ArithmeticPrecision::EXACT) {
		auto       points_exact   = points.template cast<Mpzf>();
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
		if (delX.dimension() >= 1) {
			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
				thread_local_to_double;

			arena.execute([&] -> void {
				for (Index p = delX.dimension(); p > 1; --p) {
					const Index num_simplices = delX.size_in_dimension(p);
					parallel_for(
						blocked_range<Index>(0, num_simplices, 500),
						[&](const blocked_range<Index>& r) -> void {
							auto&&        to_double = thread_local_to_double.local();
							vector<Index> verts(static_cast<size_t>(p) + 1);
							for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
								delX.vertex_idxs_into(p, simplex_id, verts);
								auto&& [centre, sqRadius, success] =
									miniball<SolutionPrecision::EXACT>(
										points_exact(all, verts).eval()
									);
								assert(success && "Miniball failed.");
								delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
							}
						}
					);
				}
				const Index num_edges = delX.size_in_dimension(1);
				parallel_for(
					blocked_range<Index>(0, num_edges, 2000),
					[&](const blocked_range<Index>& r) -> void {
						auto&&          to_double = thread_local_to_double.local();
						array<Index, 2> verts{};
						for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
							delX.vertex_idxs_into(1, edge_id, verts);
							delX.value_at(1, edge_id) = sqrt(to_double(
								(points_exact_q.col(static_cast<Eigen::Index>(verts[0])).eval() -
								 points_exact_q.col(static_cast<Eigen::Index>(verts[1])).eval())
									.squaredNorm() *
								one_by_four
							));
						}
					}
				);
			});
		}
	} else {
#ifndef NDEBUG
		size_t total_checks    = 0;
		size_t exact_fallbacks = 0;
#endif
		if (delX.dimension() >= 1) {
			task_arena arena(
				constraints{
					.numa_id              = automatic,
					.max_concurrency      = max_num_threads.value_or(int{automatic}),
					.core_type            = automatic,
					.max_threads_per_core = 1
				}
			);

			enumerable_thread_specific<LazyExactToDouble> thread_local_to_double;
#ifndef NDEBUG
			enumerable_thread_specific<LocalFallbackCounter> thread_local_stats;
#endif
			arena.execute([&] -> void {
				for (Index p = delX.dimension(); p > 1; --p) {
					const Index num_simplices = delX.size_in_dimension(p);
					parallel_for(
						blocked_range<Index>(0, num_simplices, 500),
						[&](const blocked_range<Index>& r) -> void {
							auto& lazy_to_double = thread_local_to_double.local();
#ifndef NDEBUG
							auto& stats = thread_local_stats.local();
#endif
							vector<Index> verts(static_cast<size_t>(p) + 1);
							for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
								delX.vertex_idxs_into(p, simplex_id, verts);
#ifndef NDEBUG
								bool fell_back                      = false;
								auto&& [centre, sq_radius, success] = miniball<
									SolutionPrecision::DOUBLE,
									ComputationPrecision::DOUBLE_WITH_FALLBACK>(
									points(all, verts).eval(),
									&fell_back,
									lazy_to_double.ptr_if_ready()
								);
								++stats.total_checks;
								if (fell_back) {
									++stats.exact_fallbacks;
								}
#else
								auto&& [centre, sq_radius, success] = miniball<
									SolutionPrecision::DOUBLE,
									ComputationPrecision::DOUBLE_WITH_FALLBACK>(
									points(all, verts).eval(),
									nullptr,
									lazy_to_double.ptr_if_ready()
								);
#endif
								assert(success && "Miniball with exact fallback failed.");
								delX.value_at(p, simplex_id) = std::sqrt(max(0.0, sq_radius));
							}
						}
					);
				}
				const Index num_edges = delX.size_in_dimension(1);
				parallel_for(
					blocked_range<Index>(0, num_edges, 2000),
					[&](const blocked_range<Index>& r) -> void {
						auto& lazy_to_double = thread_local_to_double.local();
#ifndef NDEBUG
						auto& stats = thread_local_stats.local();
#endif
						array<Index, 2> verts{};
						for (const Index edge_id: std::views::iota(r.begin(), r.end())) {
							delX.vertex_idxs_into(1, edge_id, verts);
#ifndef NDEBUG
							bool fell_back            = false;
							delX.value_at(1, edge_id) = edge_half_length_double(
								points,
								verts[0],
								verts[1],
								lazy_to_double,
								&fell_back
							);
							++stats.total_checks;
							if (fell_back) {
								++stats.exact_fallbacks;
							}
#else
							delX.value_at(1, edge_id) =
								edge_half_length_double(points, verts[0], verts[1], lazy_to_double);
#endif
						}
					}
				);
			});

			// Parallel top-down verification and exact recomputation of any inverted simplices,
			// with sequential downward propagation per dimension.
#ifndef NDEBUG
			enforce_cech_monotonicity_parallel(
				points,
				delX,
				arena,
				thread_local_to_double,
				thread_local_stats
			);
			for (const auto& stats: thread_local_stats) {
				total_checks    += stats.total_checks;
				exact_fallbacks += stats.exact_fallbacks;
			}
#else
			enforce_cech_monotonicity_parallel(points, delX, arena, thread_local_to_double);
#endif
		}
#ifndef NDEBUG
		record_fallback_stats(total_checks, exact_fallbacks);
#endif
	}

	return delX;
}

// Explicit template instantiations for all public chromatic builders.
template auto delaunay<CGAL::Sequential_tag>(const MatrixXd&, const vector<Colour>&) -> Filtration;
template auto delaunay<CGAL::Parallel_tag>(const MatrixXd&, const vector<Colour>&) -> Filtration;

template auto delaunay_rips<ArithmeticPrecision::EXACT>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto delaunay_rips<ArithmeticPrecision::DOUBLE>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto delaunay_rips_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;
template auto delaunay_rips_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;

template auto alpha<ArithmeticPrecision::EXACT>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto alpha<ArithmeticPrecision::DOUBLE>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto alpha_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;
template auto alpha_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;

template auto delaunay_cech<ArithmeticPrecision::EXACT>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto delaunay_cech<ArithmeticPrecision::DOUBLE>(const MatrixXd&, const vector<Colour>&)
	-> Filtration;
template auto delaunay_cech_parallel<ArithmeticPrecision::EXACT>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;
template auto delaunay_cech_parallel<ArithmeticPrecision::DOUBLE>(
	const MatrixXd&,
	const vector<Colour>&,
	const std::optional<int>
) -> Filtration;

}  // namespace chalc
