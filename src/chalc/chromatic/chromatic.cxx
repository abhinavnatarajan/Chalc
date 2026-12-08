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
#include <boost/property_map/property_map.hpp>
#include <numeric>
#include <oneapi/tbb.h>
#include <ranges>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
using chalc::Colour;
using chalc::Filtration;
using chalc::Index;
using chalc::MAX_NUM_COLOURS;

using CGAL::Mpzf;
using CGAL::Quotient;
using CGAL::spatial_sort;

using cmb::constrained_miniball;
using cmb::miniball;
using cmb::SolutionPrecision;
using cmb::utility::equidistant_subspace;
using cmb::utility::TypeConverter;

using Eigen::indexing::all;
using Eigen::MatrixX;
using Eigen::MatrixXd;
using Eigen::VectorX;

using oneapi::tbb::blocked_range;
using oneapi::tbb::enumerable_thread_specific;
using oneapi::tbb::parallel_for;
using oneapi::tbb::task_arena;
auto& automatic   = oneapi::tbb::task_arena::automatic;
using constraints = task_arena::constraints;

using std::array;
using std::domain_error;
using std::min;
using std::numeric_limits;
using std::ranges::any_of;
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

}  // namespace

namespace chalc {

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

// Create the chromatic Delaunay--Rips filtration.
auto delaunay_rips(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX = delaunay(points, colours);

	if (delX.dimension() >= 1) {
		auto            to_double      = TypeConverter<cmb::SolutionExactType, double>{};
		const auto      one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
		auto            points_exact_q = points.template cast<Quotient<Mpzf>>();
		array<Index, 2> verts{};
		for (const Index edge_id: std::views::iota(Index{0}, delX.dim_size(1))) {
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
	return delX;
}

// Create the chromatic Delaunay--Rips filtration with parallelisation.
auto delaunay_rips_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX = delaunay<CGAL::Parallel_tag>(points, colours);

	if (delX.dimension() >= 1) {
		auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
		const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.

		task_arena arena(
			constraints{
				.numa_id              = automatic,
				.max_concurrency      = max_num_threads.value_or(task_arena::automatic),
				.core_type            = automatic,
				.max_threads_per_core = 1
			}
		);

		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
			thread_local_to_double;

		const Index num_edges = delX.dim_size(1);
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
	return delX;
}

// Compute the chromatic alpha complex.
auto alpha(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX(delaunay(points, colours));

	if (delX.dimension() >= 1) {
		auto to_double = TypeConverter<cmb::SolutionExactType, double>{};

		auto&& points_exact   = points.template cast<Mpzf>();
		auto&& points_exact_q = points.template cast<Quotient<Mpzf>>();

		for (Index p = delX.dimension(); p >= 1; --p) {
			vector<Index> verts(static_cast<size_t>(p) + 1);
			vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
			for (const Index simplex_id: std::views::iota(Index{0}, delX.dim_size(p))) {
				delX.vertex_idxs_into(p, simplex_id, verts);

				// Partition the vertices of this simplex by colour.
				array<vector<Eigen::Index>, MAX_NUM_COLOURS> verts_by_colour_in_simplex;
				for (const Index v: verts) {
					verts_by_colour_in_simplex.at(colours[static_cast<size_t>(v)])
						.push_back(static_cast<Eigen::Index>(v));
				}

				// Partition the vertices of all cofaces of the simplex by colour.
				// verts_by_colour_all_cofaces[j] will have duplicates but this
				// does not affect correctness.
				array<vector<Eigen::Index>, MAX_NUM_COLOURS> verts_by_colour_all_cofaces;
				delX.for_each_cofacet(p, simplex_id, [&](const Index cofacet_id) -> void {
					delX.vertex_idxs_into(p + 1, cofacet_id, cofacet_verts);
					for (const Index v: cofacet_verts) {
						verts_by_colour_all_cofaces.at(colours[static_cast<size_t>(v)])
							.push_back(static_cast<Eigen::Index>(v));
					}
				});

				// Pre-size E and b once for all colour equidistant-subspace constraints.
				Eigen::Index total_rows = 0;
				for (const auto& verts_j: verts_by_colour_in_simplex) {
					if (verts_j.size() > 1) {
						total_rows += static_cast<Eigen::Index>(verts_j.size() - 1);
					}
				}
				MatrixX<Mpzf> E(total_rows, points.rows());
				VectorX<Mpzf> b(total_rows);
				Eigen::Index  row_offset = 0;
				for (const auto& verts_j: verts_by_colour_in_simplex) {
					if (verts_j.size() <= 1) {
						continue;
					}
					const auto num_new_rows      = static_cast<Eigen::Index>(verts_j.size() - 1);
					auto       E_new_rows        = E.middleRows(row_offset, num_new_rows);
					auto       b_new_rows        = b.segment(row_offset, num_new_rows);
					tie(E_new_rows, b_new_rows)  = equidistant_subspace(points_exact(all, verts_j));
					row_offset                  += num_new_rows;
				}

				// Get the smallest bounding ball of the points in the simplex,
				// constrained to the affine subspace E * x = b.
				auto&& [centre, sqRadius, success] =
					constrained_miniball<SolutionPrecision::EXACT>(points_exact(all, verts), E, b);
				assert(success && "Constrained miniball failed.");
				bool stack_is_empty = true;
				if (p == delX.dimension()) {
					delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
				} else {
					for (const size_t j: std::views::iota(size_t{0}, size_t{MAX_NUM_COLOURS})) {
						const auto& verts_j = verts_by_colour_in_simplex.at(j);
						if (verts_j.empty()) {
							continue;
						}
						const auto rj_squared =
							(points_exact_q(all, verts_j[0]) - centre).squaredNorm();
						const auto squared_dist_to_nearest_pt_of_colour_j =
							(points_exact_q(all, verts_by_colour_all_cofaces.at(j)).colwise() -
							 centre)
								.colwise()
								.squaredNorm()
								.minCoeff();
						stack_is_empty &= (squared_dist_to_nearest_pt_of_colour_j >= rj_squared);
					}
					if (stack_is_empty) {
						delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
					} else if (delX.has_cofacets(p, simplex_id)) {
						Value min_val = numeric_limits<Value>::infinity();
						delX.for_each_cofacet(p, simplex_id, [&](const Index cofacet_id) -> void {
							min_val = min(min_val, delX.value_at(p + 1, cofacet_id));
						});
						delX.value_at(p, simplex_id) = min_val;
					}
				}
			}
		}
	}
	return delX;
}

// Construct the chromatic alpha filtration with parallelisation.
auto alpha_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));

	if (delX.dimension() >= 1) {
		task_arena arena(
			constraints{
				.numa_id              = automatic,
				.max_concurrency      = max_num_threads.value_or(task_arena::automatic),
				.core_type            = automatic,
				.max_threads_per_core = 1
			}
		);

		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
			thread_local_to_double;

		auto&& points_exact   = points.template cast<Mpzf>();
		auto&& points_exact_q = points.template cast<Quotient<Mpzf>>();

		for (Index p = delX.dimension(); p >= 1; --p) {
			const Index num_simplices = delX.dim_size(p);
			arena.execute([&] -> void {
				parallel_for(
					blocked_range<Index>(0, num_simplices, 500),
					[&](const blocked_range<Index>& r) -> void {
						auto&&        to_double = thread_local_to_double.local();
						vector<Index> verts(static_cast<size_t>(p) + 1);
						vector<Index> cofacet_verts(static_cast<size_t>(p) + 2);
						for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
							delX.vertex_idxs_into(p, simplex_id, verts);

							array<vector<Eigen::Index>, MAX_NUM_COLOURS> verts_by_colour_in_simplex;
							for (const Index v: verts) {
								verts_by_colour_in_simplex.at(colours[static_cast<size_t>(v)])
									.push_back(static_cast<Eigen::Index>(v));
							}

							array<vector<Eigen::Index>, MAX_NUM_COLOURS>
								verts_by_colour_all_cofaces;
							delX.for_each_cofacet(
								p,
								simplex_id,
								[&](const Index cofacet_id) -> void {
									delX.vertex_idxs_into(p + 1, cofacet_id, cofacet_verts);
									for (const Index v: cofacet_verts) {
										verts_by_colour_all_cofaces
											.at(colours[static_cast<size_t>(v)])
											.push_back(static_cast<Eigen::Index>(v));
									}
								}
							);

							Eigen::Index total_rows = 0;
							for (const auto& verts_j: verts_by_colour_in_simplex) {
								if (verts_j.size() > 1) {
									total_rows += static_cast<Eigen::Index>(verts_j.size() - 1);
								}
							}
							MatrixX<Mpzf> E(total_rows, points.rows());
							VectorX<Mpzf> b(total_rows);
							Eigen::Index  row_offset = 0;
							for (const auto& verts_j: verts_by_colour_in_simplex) {
								if (verts_j.size() <= 1) {
									continue;
								}
								const auto num_new_rows =
									static_cast<Eigen::Index>(verts_j.size() - 1);
								auto E_new_rows = E.middleRows(row_offset, num_new_rows);
								auto b_new_rows = b.segment(row_offset, num_new_rows);
								tie(E_new_rows, b_new_rows) =
									equidistant_subspace(points_exact(all, verts_j));
								row_offset += num_new_rows;
							}

							auto&& [centre, sqRadius, success] =
								constrained_miniball<SolutionPrecision::EXACT>(
									points_exact(all, verts),
									E,
									b
								);
							bool stack_is_empty = true;
							if (p == delX.dimension()) {
								delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
							} else {
								for (const size_t j:
								     std::views::iota(size_t{0}, size_t{MAX_NUM_COLOURS})) {
									const auto& verts_j = verts_by_colour_in_simplex.at(j);
									if (verts_j.empty()) {
										continue;
									}
									const auto rj_squared =
										(points_exact_q(all, verts_j[0]) - centre).squaredNorm();
									const auto squared_dist_to_nearest_pt_of_colour_j =
										(points_exact_q(all, verts_by_colour_all_cofaces.at(j))
										     .colwise() -
										 centre)
											.colwise()
											.squaredNorm()
											.minCoeff();
									stack_is_empty &=
										(squared_dist_to_nearest_pt_of_colour_j >= rj_squared);
								}
								if (stack_is_empty) {
									delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
								} else if (delX.has_cofacets(p, simplex_id)) {
									Value min_val = numeric_limits<Value>::infinity();
									delX.for_each_cofacet(
										p,
										simplex_id,
										[&](const Index cofacet_id) -> void {
											min_val =
												min(min_val, delX.value_at(p + 1, cofacet_id));
										}
									);
									delX.value_at(p, simplex_id) = min_val;
								}
							}
						}
					}
				);
			});
		}
	}

	return delX;
}

// Create the chromatic Delaunay-Čech complex.
auto delaunay_cech(const MatrixXd& points, const vector<Colour>& colours) -> Filtration {
	Filtration delX(delaunay(points, colours));
	const auto points_exact   = points.template cast<Mpzf>();
	auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
	const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
	auto       to_double      = TypeConverter<cmb::SolutionExactType, double>{};
	if (delX.dimension() >= 1) {
		for (Index p = delX.dimension(); p > 1; --p) {
			vector<Index> verts(static_cast<size_t>(p) + 1);
			for (const Index simplex_id: std::views::iota(Index{0}, delX.dim_size(p))) {
				delX.vertex_idxs_into(p, simplex_id, verts);
				auto&& [centre, sqRadius, success] =
					miniball<SolutionPrecision::EXACT>(points_exact(all, verts));
				assert(success && "Miniball failed.");
				delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
			}
		}
		// Fast version for dimension 1.
		array<Index, 2> verts{};
		for (const Index edge_id: std::views::iota(Index{0}, delX.dim_size(1))) {
			delX.vertex_idxs_into(1, edge_id, verts);
			delX.value_at(1, edge_id) = sqrt(to_double(
				(points_exact_q.col(static_cast<Eigen::Index>(verts[0])) -
				 points_exact_q.col(static_cast<Eigen::Index>(verts[1])))
					.squaredNorm() *
				one_by_four
			));
		}
	}
	return delX;
}

// Create the chromatic Delaunay--Čech complex.
auto delaunay_cech_parallel(
	const MatrixXd&          points,
	const vector<Colour>&    colours,
	const std::optional<int> max_num_threads
) -> Filtration {
	if (max_num_threads.has_value() && *max_num_threads <= 0) {
		throw domain_error("max_num_threads must be positive.");
	}
	Filtration delX(delaunay<CGAL::Parallel_tag>(points, colours));
	auto       points_exact   = points.template cast<Mpzf>();
	auto       points_exact_q = points.template cast<Quotient<Mpzf>>();
	const auto one_by_four    = Quotient<Mpzf>(1, 4);  // Used for the edge lengths.
	if (delX.dimension() >= 1) {
		task_arena arena(
			constraints{
				.numa_id              = automatic,
				.max_concurrency      = max_num_threads.value_or(task_arena::automatic),
				.core_type            = automatic,
				.max_threads_per_core = 1
			}
		);

		enumerable_thread_specific<TypeConverter<cmb::SolutionExactType, double>>
			thread_local_to_double;

		arena.execute([&] -> void {
			for (Index p = delX.dimension(); p > 1; --p) {
				const Index num_simplices = delX.dim_size(p);
				parallel_for(
					blocked_range<Index>(0, num_simplices, 500),
					[&](const blocked_range<Index>& r) -> void {
						auto&&        to_double = thread_local_to_double.local();
						vector<Index> verts(static_cast<size_t>(p) + 1);
						for (const Index simplex_id: std::views::iota(r.begin(), r.end())) {
							delX.vertex_idxs_into(p, simplex_id, verts);
							auto&& [centre, sqRadius, success] =
								miniball<SolutionPrecision::EXACT>(points_exact(all, verts).eval());
							delX.value_at(p, simplex_id) = sqrt(to_double(sqRadius));
						}
					}
				);
			}
			const Index num_edges = delX.dim_size(1);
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

	return delX;
}

}  // namespace chalc
