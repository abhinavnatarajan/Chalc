#include <algorithm>
#include <array>
#include <chalc/multiparameter/_solver.h>
#include <chalc/multiparameter/alpha.h>
#include <chalc/multiparameter/base.h>
#include <chalc/multiparameter/delaunay_cech.h>
#include <chalc/multiparameter/delaunay_rips.h>
#include <chalc/multiparameter/grid.h>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <pybind11/eigen.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <span>
#include <stdexcept>
#include <vector>

namespace {

namespace py = pybind11;
using chalc::Colour;
using chalc::Index;
using chalc::multiparameter::ChromaticMultifiltrationBase;
using chalc::multiparameter::GridTuple;

// Convert a Python sequence of integer vertex labels into a contiguous int64
// vector so downstream C++ code can release the GIL before validating/resolving.
[[nodiscard]]
auto sequence_to_int64(const py::sequence& seq) -> std::vector<int64_t> {
	const size_t         num_items = seq.size();
	std::vector<int64_t> result;
	result.reserve(num_items);
	for (const py::handle item: seq) {
		result.push_back(py::cast<int64_t>(item));
	}
	return result;
}

// Validate a raw Python integer colour index and convert it to `chalc::Colour`.
[[nodiscard]]
auto validate_colour_index(const int raw_colour, const char* arg_name) -> Colour {
	if (raw_colour < 0 || raw_colour >= chalc::MAX_NUM_COLOURS) {
		throw std::invalid_argument(std::string("Invalid colour index for `") + arg_name + "`.");
	}
	return static_cast<Colour>(raw_colour);
}

// Convert a stack-allocated `GridTuple` of integer grid indices into a Python
// tuple of `int`.
[[nodiscard]]
auto grid_tuple_to_py_int(const GridTuple& corner) -> py::tuple {
	py::tuple tuple(corner.size());
	for (uint8_t pos = 0; pos < corner.size(); ++pos) {
		tuple[pos] = py::int_(corner[pos]);
	}
	return tuple;
}

// Convert a vector of `GridTuple` corners into a Python list of int tuples.
[[nodiscard]]
auto grid_tuples_to_py_list(const std::vector<GridTuple>& corners) -> py::list {
	py::list out(corners.size());
	for (size_t i = 0; i < corners.size(); ++i) {
		out[i] = grid_tuple_to_py_int(corners[i]);
	}
	return out;
}

// Convert a Python sequence of integer grid indices into a `GridTuple`.
[[nodiscard]]
auto py_tuple_to_grid_tuple(const py::sequence& seq) -> GridTuple {
	const size_t len = seq.size();
	if (len > chalc::MAX_NUM_COLOURS) {
		throw std::invalid_argument("Grid tuple length exceeds MAX_NUM_COLOURS.");
	}
	GridTuple tuple(static_cast<uint8_t>(len));
	for (size_t pos = 0; pos < len; ++pos) {
		tuple[pos] = py::cast<int>(seq[pos]);
	}
	return tuple;
}

// Convert a Python sequence of grid index tuples into a vector of `GridTuple`.
[[nodiscard]]
auto py_list_to_grid_tuples(const py::sequence& seq) -> std::vector<GridTuple> {
	std::vector<GridTuple> tuples;
	tuples.reserve(seq.size());
	for (const py::handle item: seq) {
		tuples.push_back(py_tuple_to_grid_tuple(py::reinterpret_borrow<py::sequence>(item)));
	}
	return tuples;
}

// Convert a Python sequence of facet corner lists into nested C++ vectors.
[[nodiscard]]
auto py_facets_to_grid_tuples(const py::sequence& facet_corners)
	-> std::vector<std::vector<GridTuple>> {
	std::vector<std::vector<GridTuple>> facets;
	facets.reserve(facet_corners.size());
	for (const py::handle item: facet_corners) {
		facets.push_back(py_list_to_grid_tuples(py::reinterpret_borrow<py::sequence>(item)));
	}
	return facets;
}

// Generic constructor helper for concrete multifiltration engines: copies the
// contiguous `uint8` colour array before releasing the GIL for C++ construction.
template <typename EngineT>
[[nodiscard]]
auto make_engine_from_py(
	const Eigen::MatrixXd&                          points,
	const Eigen::Ref<const Eigen::VectorX<Colour>>& colours_arr,
	const std::optional<int>                        max_num_threads
) -> std::unique_ptr<EngineT> {
	std::vector<Colour>    colours(colours_arr.begin(), colours_arr.end());
	py::gil_scoped_release release;
	return std::make_unique<EngineT>(points, std::move(colours), max_num_threads);
}

// Execute `engine.to_multicritical_grid_indices(axes, max_num_threads)` with
// the GIL released and pack the resulting born simplices and Pareto-minimal
// corners into flat Compressed Sparse Row (CSR) NumPy arrays:
//   (vertices, simplex_offsets, corners, corner_offsets, dim_offsets)
// where:
//   - `vertices`:        uint32 (V,) concatenated sorted vertex indices in
//                        canonical order (ascending dimension, lexicographic
//                        within each dimension).
//   - `simplex_offsets`: int64 (M + 1,) CSR offsets into `vertices`.
//   - `corners`:         int32 (K, s) if `as_indices` else float64 (K, s).
//   - `corner_offsets`:  int64 (M + 1,) CSR offsets into `corners`.
//   - `dim_offsets`:     int64 (max_dim + 2,) simplex index range per dim.
[[nodiscard]]
auto engine_to_multicritical_grid_py(
	const ChromaticMultifiltrationBase& engine,
	const std::vector<Eigen::VectorXd>& axes,
	const bool                          as_indices,
	const std::optional<int>            max_num_threads
) -> py::tuple {
	std::vector<std::vector<std::vector<GridTuple>>> corners_by_dim;
	const Index                                      max_dim         = engine.dimension();
	const size_t                                     num_params      = engine.num_parameters();
	size_t                                           total_simplices = 0;
	size_t                                           total_verts     = 0;
	size_t                                           total_corners   = 0;
	{
		py::gil_scoped_release release;
		corners_by_dim = engine.to_multicritical_grid_indices(axes, max_num_threads);
		for (Index dim = 0; dim <= max_dim; ++dim) {
			const auto&  dim_corners = corners_by_dim[static_cast<size_t>(dim)];
			const size_t width       = static_cast<size_t>(dim) + 1;
			for (const auto& corners: dim_corners) {
				if (corners.empty()) {
					continue;
				}
				++total_simplices;
				total_verts   += width;
				total_corners += corners.size();
			}
		}
	}

	py::array_t<uint32_t> vertices(static_cast<py::ssize_t>(total_verts));
	py::array_t<int64_t>  simplex_offsets(static_cast<py::ssize_t>(total_simplices + 1));
	py::array_t<int64_t>  corner_offsets(static_cast<py::ssize_t>(total_simplices + 1));
	py::array_t<int64_t>  dim_offsets(static_cast<py::ssize_t>(max_dim) + 2);

	const std::span<uint32_t> verts_out{vertices.mutable_data(), total_verts};
	const std::span<int64_t>  s_off_out{simplex_offsets.mutable_data(), total_simplices + 1};
	const std::span<int64_t>  c_off_out{corner_offsets.mutable_data(), total_simplices + 1};
	const std::span<int64_t>  d_off_out{
		dim_offsets.mutable_data(),
		static_cast<size_t>(max_dim) + 2,
	};

	const std::array<py::ssize_t, 2> corners_shape{
		static_cast<py::ssize_t>(total_corners),
		static_cast<py::ssize_t>(num_params),
	};

	py::array corners_arr;
	if (as_indices) {
		py::array_t<int32_t>     corners_i32(corners_shape);
		const std::span<int32_t> c_out{corners_i32.mutable_data(), total_corners * num_params};
		{
			py::gil_scoped_release release;
			size_t                 s_idx = 0;
			size_t                 v_pos = 0;
			size_t                 c_pos = 0;
			d_off_out[0]                 = 0;
			for (Index dim = 0; dim <= max_dim; ++dim) {
				const auto& dim_corners = corners_by_dim[static_cast<size_t>(dim)];
				for (const Index id: engine.ordered_ids_in_dim(dim)) {
					const auto& corners = dim_corners[id];
					if (corners.empty()) {
						continue;
					}
					s_off_out[s_idx] = static_cast<int64_t>(v_pos);
					c_off_out[s_idx] = static_cast<int64_t>(c_pos);
					for (const Index v: engine.verts_of(dim, id)) {
						verts_out[v_pos++] = static_cast<uint32_t>(v);
					}
					for (const GridTuple& corner: corners) {
						const size_t base = c_pos * num_params;
						for (size_t p = 0; p < num_params; ++p) {
							c_out[base + p] = static_cast<int32_t>(corner[p]);
						}
						++c_pos;
					}
					++s_idx;
				}
				d_off_out[static_cast<size_t>(dim) + 1] = static_cast<int64_t>(s_idx);
			}
			s_off_out[total_simplices] = static_cast<int64_t>(v_pos);
			c_off_out[total_simplices] = static_cast<int64_t>(c_pos);
		}
		corners_arr = std::move(corners_i32);
	} else {
		py::array_t<double>     corners_f64(corners_shape);
		const std::span<double> c_out{corners_f64.mutable_data(), total_corners * num_params};
		{
			py::gil_scoped_release release;
			size_t                 s_idx = 0;
			size_t                 v_pos = 0;
			size_t                 c_pos = 0;
			d_off_out[0]                 = 0;
			for (Index dim = 0; dim <= max_dim; ++dim) {
				const auto& dim_corners = corners_by_dim[static_cast<size_t>(dim)];
				for (const Index id: engine.ordered_ids_in_dim(dim)) {
					const auto& corners = dim_corners[id];
					if (corners.empty()) {
						continue;
					}
					s_off_out[s_idx] = static_cast<int64_t>(v_pos);
					c_off_out[s_idx] = static_cast<int64_t>(c_pos);
					for (const Index v: engine.verts_of(dim, id)) {
						verts_out[v_pos++] = static_cast<uint32_t>(v);
					}
					for (const GridTuple& corner: corners) {
						const size_t base = c_pos * num_params;
						for (size_t p = 0; p < num_params; ++p) {
							c_out[base + p] = axes[p][corner[p]];
						}
						++c_pos;
					}
					++s_idx;
				}
				d_off_out[static_cast<size_t>(dim) + 1] = static_cast<int64_t>(s_idx);
			}
			s_off_out[total_simplices] = static_cast<int64_t>(v_pos);
			c_off_out[total_simplices] = static_cast<int64_t>(c_pos);
		}
		corners_arr = std::move(corners_f64);
	}

	return py::make_tuple(
		std::move(vertices),
		std::move(simplex_offsets),
		std::move(corners_arr),
		std::move(corner_offsets),
		std::move(dim_offsets)
	);
}

// Execute `engine.to_multicritical_grid_indices(axes, max_num_threads)` and
// pack the resulting filtered chain complex directly into the five CSR NumPy
// arrays consumed by `multipers.slicer._from_packed`:
//   (boundary_indptr, boundary_flat, generator_dimensions, grade_indptr, grades_flat)
// Generators are ordered by ascending dimension (and lexicographically within
// each dimension), ensuring every boundary column references strictly earlier
// generator IDs sorted in ascending order.
[[nodiscard]]
auto engine_to_multipers_packed_py(
	const ChromaticMultifiltrationBase& engine,
	const std::vector<Eigen::VectorXd>& axes,
	const std::optional<int>            max_num_threads
) -> py::tuple {
	constexpr size_t                                 FACET_STACK_CAP = 64;
	std::vector<std::vector<std::vector<GridTuple>>> corners_by_dim;
	const Index                                      max_dim    = engine.dimension();
	const size_t                                     num_params = engine.num_parameters();
	const auto&                                      complex    = engine.base_complex();

	std::vector<std::vector<int32_t>> gen_id_by_dim(static_cast<size_t>(max_dim) + 1);
	size_t                            num_generators = 0;
	size_t                            total_boundary = 0;
	size_t                            total_corners  = 0;

	{
		py::gil_scoped_release release;
		corners_by_dim = engine.to_multicritical_grid_indices(axes, max_num_threads);

		for (Index dim = 0; dim <= max_dim; ++dim) {
			const auto dim_sz      = static_cast<size_t>(dim);
			auto&      dim_corners = corners_by_dim[dim_sz];
			auto&      gen_ids     = gen_id_by_dim[dim_sz];
			gen_ids.assign(dim_corners.size(), -1);

			for (const Index id: engine.ordered_ids_in_dim(dim)) {
				auto& corners = dim_corners[id];
				if (corners.empty()) {
					continue;
				}
				if (dim >= 1) {
					bool        all_facets_present = true;
					bool        needs_repair       = false;
					const auto& prev_gen_ids       = gen_id_by_dim[dim_sz - 1];
					const auto& prev_corners       = corners_by_dim[dim_sz - 1];
					complex.for_each_facet(dim, id, [&](const Index facet_id) -> void {
						if (prev_gen_ids[facet_id] < 0) {
							all_facets_present = false;
							return;
						}
						if (!needs_repair) {
							const auto& facet_cs = prev_corners[facet_id];
							for (const GridTuple& c: corners) {
								if (!chalc::multiparameter::dominated_by_frontier(c, facet_cs)) {
									needs_repair = true;
									break;
								}
							}
						}
					});
					if (!all_facets_present) {
						continue;
					}
					if (needs_repair) {
						std::vector<const std::vector<GridTuple>*> sets;
						sets.reserve(dim_sz + 2);
						sets.push_back(&corners);
						complex.for_each_facet(dim, id, [&](const Index facet_id) -> void {
							sets.push_back(&prev_corners[facet_id]);
						});
						auto repaired = (num_params == 2)
						                    ? chalc::multiparameter::intersect_staircases_2d(
												  sets,
												  static_cast<int>(axes[0].size()),
												  static_cast<int>(axes[1].size())
											  )
						                    : chalc::multiparameter::intersect_upper_sets_nd(sets);
						corners       = std::move(repaired);
						if (corners.empty()) {
							continue;
						}
					}
					total_boundary += dim_sz + 1;
				}
				if (num_generators >= static_cast<size_t>(std::numeric_limits<int32_t>::max())) {
					throw std::overflow_error(
						"Number of born simplices exceeds int32 limit for multipers Slicer."
					);
				}
				gen_ids[id]    = static_cast<int32_t>(num_generators++);
				total_corners += corners.size();
			}
		}
	}

	py::array_t<int64_t> boundary_indptr(static_cast<py::ssize_t>(num_generators + 1));
	py::array_t<int32_t> boundary_flat(static_cast<py::ssize_t>(total_boundary));
	py::array_t<int32_t> generator_dimensions(static_cast<py::ssize_t>(num_generators));
	py::array_t<int64_t> grade_indptr(static_cast<py::ssize_t>(num_generators + 1));
	py::array_t<double>  grades_flat(
		std::array<py::ssize_t, 2>{
			static_cast<py::ssize_t>(total_corners),
			static_cast<py::ssize_t>(num_params),
		}
	);

	const std::span<int64_t> b_ptr_out{boundary_indptr.mutable_data(), num_generators + 1};
	const std::span<int32_t> b_flat_out{boundary_flat.mutable_data(), total_boundary};
	const std::span<int32_t> dims_out{generator_dimensions.mutable_data(), num_generators};
	const std::span<int64_t> g_ptr_out{grade_indptr.mutable_data(), num_generators + 1};
	const std::span<double>  g_flat_out{grades_flat.mutable_data(), total_corners * num_params};

	{
		py::gil_scoped_release               release;
		size_t                               gen_idx = 0;
		size_t                               b_pos   = 0;
		size_t                               c_pos   = 0;
		std::array<int32_t, FACET_STACK_CAP> facet_stack{};
		std::vector<int32_t>                 facet_heap;

		for (Index dim = 0; dim <= max_dim; ++dim) {
			const auto  dim_sz      = static_cast<size_t>(dim);
			const auto& dim_corners = corners_by_dim[dim_sz];
			const auto& gen_ids     = gen_id_by_dim[dim_sz];

			for (const Index id: engine.ordered_ids_in_dim(dim)) {
				if (gen_ids[id] < 0) {
					continue;
				}
				dims_out[gen_idx]  = static_cast<int32_t>(dim);
				b_ptr_out[gen_idx] = static_cast<int64_t>(b_pos);
				g_ptr_out[gen_idx] = static_cast<int64_t>(c_pos);

				if (dim >= 1) {
					const auto&  prev_gen_ids = gen_id_by_dim[dim_sz - 1];
					const size_t num_facets   = dim_sz + 1;
					if (num_facets <= FACET_STACK_CAP) {
						size_t k = 0;
						complex.for_each_facet(dim, id, [&](const Index facet_id) -> void {
							facet_stack[k++] = prev_gen_ids[facet_id];
						});
						const std::span<int32_t> col{facet_stack.data(), num_facets};
						std::ranges::sort(col);
						for (const int32_t fid: col) {
							b_flat_out[b_pos++] = fid;
						}
					} else {
						facet_heap.clear();
						facet_heap.reserve(num_facets);
						complex.for_each_facet(dim, id, [&](const Index facet_id) -> void {
							facet_heap.push_back(prev_gen_ids[facet_id]);
						});
						std::ranges::sort(facet_heap);
						for (const int32_t fid: facet_heap) {
							b_flat_out[b_pos++] = fid;
						}
					}
				}

				for (const GridTuple& corner: dim_corners[id]) {
					const size_t base = c_pos * num_params;
					for (size_t p = 0; p < num_params; ++p) {
						g_flat_out[base + p] = axes[p][corner[p]];
					}
					++c_pos;
				}
				++gen_idx;
			}
		}
		b_ptr_out[num_generators] = static_cast<int64_t>(b_pos);
		g_ptr_out[num_generators] = static_cast<int64_t>(c_pos);
	}

	return py::make_tuple(
		std::move(boundary_indptr),
		std::move(boundary_flat),
		std::move(generator_dimensions),
		std::move(grade_indptr),
		std::move(grades_flat)
	);
}

// Export all simplices of `engine.base_complex()` grouped by dimension as a
// Python list of lists of sorted integer vertex tuples in canonical order.
[[nodiscard]]
auto engine_simplices_by_dim_py(const ChromaticMultifiltrationBase& engine) -> py::list {
	const Index max_dim = engine.dimension();
	py::list    by_dim(static_cast<size_t>(max_dim) + 1);
	for (Index dim = 0; dim <= max_dim; ++dim) {
		const auto ordered_ids = engine.ordered_ids_in_dim(dim);
		py::list   dim_list(ordered_ids.size());
		for (size_t pos = 0; pos < ordered_ids.size(); ++pos) {
			const auto verts = engine.verts_of(dim, ordered_ids[pos]);
			py::tuple  simplex_tuple(verts.size());
			for (size_t k = 0; k < verts.size(); ++k) {
				simplex_tuple[k] = py::int_(verts[k]);
			}
			dim_list[pos] = std::move(simplex_tuple);
		}
		by_dim[dim] = std::move(dim_list);
	}
	return by_dim;
}

}  // namespace

PYBIND11_MODULE(_core, m, pybind11::mod_gil_not_used()) {  // NOLINT
	// Ensure `chalc::Filtration` is registered in pybind11's global type map
	// before exposing methods returning `Filtration` objects.
	py::module_::import("chalc.filtration");

	using chalc::multiparameter::AlphaEngine;
	using chalc::multiparameter::corners_from_curve_2d;
	using chalc::multiparameter::delcech_three_ball_dist_nd;
	using chalc::multiparameter::delcech_three_equal_ball_dist_nd;
	using chalc::multiparameter::delcech_two_ball_dist_nd;
	using chalc::multiparameter::DelCechEngine;
	using chalc::multiparameter::DelRipsEngine;
	using chalc::multiparameter::disks_intersect_2d;
	using chalc::multiparameter::find_feasible_point_nd;
	using chalc::multiparameter::intersect_halfplanes_2d;
	using chalc::multiparameter::intersect_staircases_2d;
	using chalc::multiparameter::intersect_upper_sets_nd;
	using chalc::multiparameter::is_feasible_point;
	using chalc::multiparameter::LinearConstraints;
	using chalc::multiparameter::pairwise_disks_compatible;
	using chalc::multiparameter::pareto_minimal;
	using chalc::multiparameter::problem_scale;
	using chalc::multiparameter::project_onto_ball_poly_nd;
	using chalc::multiparameter::project_onto_ball_poly_nd_with_point;
	using chalc::multiparameter::solve_affine_subspace;
	using chalc::multiparameter::solve_ball_feasibility_nd;

	m.doc() = "C++ core geometry kernels and engines for chalc.multiparameter.";

	auto make_linear_view = [](const std::optional<Eigen::MatrixXd>& eq_a,
	                           const std::optional<Eigen::VectorXd>& eq_b,
	                           const std::optional<Eigen::MatrixXd>& ineq_a,
	                           const std::optional<Eigen::VectorXd>& ineq_b) -> LinearConstraints {
		return LinearConstraints{
			.eq_a   = eq_a.has_value() ? &(*eq_a) : nullptr,
			.eq_b   = eq_b.has_value() ? &(*eq_b) : nullptr,
			.ineq_a = ineq_a.has_value() ? &(*ineq_a) : nullptr,
			.ineq_b = ineq_b.has_value() ? &(*ineq_b) : nullptr,
		};
	};

	// --- Convex ball-and-polyhedron feasibility and Euclidean projection kernels ---
	m.def(
		 "pairwise_disks_compatible",
		 [](const Eigen::MatrixXd& centers, const Eigen::VectorXd& radii) -> bool {
			 return pairwise_disks_compatible(centers, radii);
		 },
		 py::arg("centers"),
		 py::arg("radii"),
		 py::call_guard<py::gil_scoped_release>()
	)
		.def(
			"problem_scale",
			[make_linear_view](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const std::optional<Eigen::VectorXd>& extra_pt
			) -> double {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return problem_scale(
					centers,
					radii,
					linear,
					extra_pt.has_value() ? &(*extra_pt) : nullptr
				);
			},
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")     = std::nullopt,
			py::arg("eq_b")     = std::nullopt,
			py::arg("ineq_a")   = std::nullopt,
			py::arg("ineq_b")   = std::nullopt,
			py::arg("extra_pt") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"is_feasible_point",
			[make_linear_view](
				const Eigen::VectorXd&                point,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const double                          tol
			) -> bool {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return is_feasible_point(point, centers, radii, linear, tol);
			},
			py::arg("point"),
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")   = std::nullopt,
			py::arg("eq_b")   = std::nullopt,
			py::arg("ineq_a") = std::nullopt,
			py::arg("ineq_b") = std::nullopt,
			py::arg("tol"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"find_feasible_point_nd",
			[make_linear_view](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> std::optional<Eigen::VectorXd> {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return find_feasible_point_nd(centers, radii, linear);
			},
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")   = std::nullopt,
			py::arg("eq_b")   = std::nullopt,
			py::arg("ineq_a") = std::nullopt,
			py::arg("ineq_b") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"solve_ball_feasibility_nd",
			[make_linear_view](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> bool {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return solve_ball_feasibility_nd(centers, radii, linear);
			},
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")   = std::nullopt,
			py::arg("eq_b")   = std::nullopt,
			py::arg("ineq_a") = std::nullopt,
			py::arg("ineq_b") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"project_onto_ball_poly_nd_with_point",
			[make_linear_view](
				const Eigen::VectorXd&                target,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const std::optional<Eigen::VectorXd>& x0_hint
			) -> std::pair<double, std::optional<Eigen::VectorXd>> {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return project_onto_ball_poly_nd_with_point(
					target,
					centers,
					radii,
					linear,
					x0_hint.has_value() ? &(*x0_hint) : nullptr
				);
			},
			py::arg("target"),
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")    = std::nullopt,
			py::arg("eq_b")    = std::nullopt,
			py::arg("ineq_a")  = std::nullopt,
			py::arg("ineq_b")  = std::nullopt,
			py::arg("x0_hint") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"project_onto_ball_poly_nd",
			[make_linear_view](
				const Eigen::VectorXd&                target,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> double {
				const LinearConstraints linear = make_linear_view(eq_a, eq_b, ineq_a, ineq_b);
				return project_onto_ball_poly_nd(target, centers, radii, linear);
			},
			py::arg("target"),
			py::arg("centers"),
			py::arg("radii"),
			py::kw_only(),
			py::arg("eq_a")   = std::nullopt,
			py::arg("eq_b")   = std::nullopt,
			py::arg("ineq_a") = std::nullopt,
			py::arg("ineq_b") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		// --- Grid discretization primitives ---
		.def(
			"pareto_minimal",
			[](const py::iterable& points) -> py::list {
				std::vector<GridTuple> tuples;
				for (const py::handle item: points) {
					tuples.push_back(
						py_tuple_to_grid_tuple(py::reinterpret_borrow<py::sequence>(item))
					);
				}
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = pareto_minimal(std::move(tuples));
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("points")
		)
		.def(
			"intersect_staircases_2d",
			[](const py::sequence& facet_corners,
			   const int           num_axis_0,
			   const int           num_axis_1) -> py::list {
				auto                   facets = py_facets_to_grid_tuples(facet_corners);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = intersect_staircases_2d(facets, num_axis_0, num_axis_1);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("facet_corners"),
			py::arg("num_axis_0"),
			py::arg("num_axis_1")
		)
		.def(
			"intersect_upper_sets_nd",
			[](const py::sequence& facet_corners) -> py::list {
				auto                   facets = py_facets_to_grid_tuples(facet_corners);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = intersect_upper_sets_nd(facets);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("facet_corners")
		)
		.def(
			"corners_from_curve_2d",
			[](const Eigen::VectorXd& axis_0,
			   const Eigen::VectorXd& axis_1,
			   const Eigen::VectorXd& r1_threshold,
			   const double           r1_at_zero_r0,
			   const double           r0_at_zero_r1,
			   const bool             swapped) -> py::list {
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = corners_from_curve_2d(
						axis_0,
						axis_1,
						r1_threshold,
						r1_at_zero_r0,
						r0_at_zero_r1,
						swapped
					);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("axis_0"),
			py::arg("axis_1"),
			py::arg("r1_threshold"),
			py::arg("r1_at_zero_r0"),
			py::arg("r0_at_zero_r1"),
			py::kw_only(),
			py::arg("swapped") = false
		)
		// --- Closed-form Delaunay--Čech and Alpha geometry kernels ---
		.def(
			"disks_intersect_2d",
			[](const Eigen::MatrixXd& centers, const Eigen::VectorXd& radii) -> bool {
				return disks_intersect_2d(centers, radii);
			},
			py::arg("centers"),
			py::arg("radii"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"delcech_two_ball_dist_nd",
			[](const Eigen::VectorXd& center_a,
			   const Eigen::VectorXd& center_b,
			   const Eigen::VectorXd& target,
			   const Eigen::VectorXd& radii_a,
			   const Eigen::VectorXd& radii_b) -> Eigen::VectorXd {
				return delcech_two_ball_dist_nd(center_a, center_b, target, radii_a, radii_b);
			},
			py::arg("center_a"),
			py::arg("center_b"),
			py::arg("target"),
			py::arg("radii_a"),
			py::arg("radii_b"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"delcech_three_ball_dist_nd",
			[](const Eigen::MatrixXd& centers,
			   const Eigen::VectorXd& radii,
			   const Eigen::VectorXd& target) -> double {
				return delcech_three_ball_dist_nd(centers, radii, target);
			},
			py::arg("centers"),
			py::arg("radii"),
			py::arg("target"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"delcech_three_equal_ball_dist_nd",
			[](const Eigen::MatrixXd& centers,
			   const Eigen::VectorXd& radii_arr,
			   const Eigen::VectorXd& target) -> Eigen::VectorXd {
				return delcech_three_equal_ball_dist_nd(centers, radii_arr, target);
			},
			py::arg("centers"),
			py::arg("radii_arr"),
			py::arg("target"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"solve_affine_subspace",
			[](const Eigen::MatrixXd& eq_a,
			   const Eigen::VectorXd& eq_b,
			   const int              ambient_dim,
			   const double           local_scale)
				-> std::optional<std::tuple<int, Eigen::VectorXd, std::optional<Eigen::MatrixXd>>> {
				auto solved = solve_affine_subspace(eq_a, eq_b, ambient_dim, local_scale);
				if (!solved.has_value()) {
					return std::nullopt;
				}
				return std::make_tuple(
					solved->rank,
					std::move(solved->y0),
					std::move(solved->q_basis)
				);
			},
			py::arg("eq_a"),
			py::arg("eq_b"),
			py::arg("ambient_dim"),
			py::arg("local_scale"),
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"intersect_halfplanes_2d",
			[](const Eigen::MatrixXd& normals, const Eigen::VectorXd& rhs)
				-> std::optional<std::tuple<Eigen::MatrixXd, Eigen::VectorXd, Eigen::MatrixXd>> {
				auto polygon = intersect_halfplanes_2d(normals, rhs);
				if (!polygon.has_value()) {
					return std::nullopt;
				}
				return std::make_tuple(
					Eigen::MatrixXd(polygon->normals),
					std::move(polygon->rhs),
					Eigen::MatrixXd(polygon->vertices)
				);
			},
			py::arg("normals"),
			py::arg("rhs"),
			py::call_guard<py::gil_scoped_release>()
		);

	// --- C++ Multifiltration Engines ---
	py::class_<ChromaticMultifiltrationBase>(m, "ChromaticMultifiltrationBase")
		.def_property_readonly(
			"base_complex",
			static_cast<chalc::Filtration& (ChromaticMultifiltrationBase::*)() noexcept>(
				&ChromaticMultifiltrationBase::base_complex
			),
			py::return_value_policy::reference_internal
		)
		.def_property_readonly("num_parameters", &ChromaticMultifiltrationBase::num_parameters)
		.def_property_readonly("dimension", &ChromaticMultifiltrationBase::dimension)
		.def_property_readonly("max_num_threads", &ChromaticMultifiltrationBase::max_num_threads)
		.def("simplices_by_dim", &engine_simplices_by_dim_py)
		.def(
			"is_born",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const Eigen::VectorXd&              radii) -> bool {
				const auto             verts = sequence_to_int64(simplex);
				py::gil_scoped_release release;
				return self.is_born(verts, radii);
			},
			py::arg("simplex"),
			py::arg("radii")
		)
		.def(
			"filtration_at",
			[](const ChromaticMultifiltrationBase& self,
			   const Eigen::VectorXd&              radii,
			   const std::optional<int>            max_num_threads) -> chalc::Filtration {
				return self.filtration_at(radii, max_num_threads);
			},
			py::arg("radii"),
			py::kw_only(),
			py::arg("max_num_threads") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"slice_along_ray",
			[](const ChromaticMultifiltrationBase& self,
			   const Eigen::VectorXd&              direction,
			   const std::optional<double>         t_max,
			   const double                        tol,
			   const std::optional<int>            max_num_threads) -> chalc::Filtration {
				return self.slice_along_ray(direction, t_max, tol, max_num_threads);
			},
			py::arg("direction"),
			py::kw_only(),
			py::arg("t_max")           = std::nullopt,
			py::arg("tol")             = chalc::multiparameter::DEFAULT_RAY_BISECT_TOL,
			py::arg("max_num_threads") = std::nullopt,
			py::call_guard<py::gil_scoped_release>()
		)
		.def(
			"to_multicritical_grid",
			&engine_to_multicritical_grid_py,
			py::arg("axes"),
			py::kw_only(),
			py::arg("as_indices")      = false,
			py::arg("max_num_threads") = std::nullopt
		)
		.def(
			"to_multipers_packed",
			&engine_to_multipers_packed_py,
			py::arg("axes"),
			py::kw_only(),
			py::arg("max_num_threads") = std::nullopt
		)
		.def(
			"pick_drop_colour",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const std::vector<Eigen::VectorXd>& axes) -> std::optional<int> {
				const auto            verts = sequence_to_int64(simplex);
				std::optional<Colour> result;
				{
					py::gil_scoped_release release;
					result = self.pick_drop_colour_for_verts(verts, axes);
				}
				if (!result.has_value()) {
					return std::nullopt;
				}
				return static_cast<int>(*result);
			},
			py::arg("simplex"),
			py::arg("axes")
		)
		.def(
			"grid_corners_drop_axis",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const int                           drop_col,
			   const std::vector<Eigen::VectorXd>& axes) -> py::list {
				const Colour           col   = validate_colour_index(drop_col, "drop_col");
				const auto             verts = sequence_to_int64(simplex);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = self.grid_corners_drop_axis_for_verts(verts, col, axes);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("simplex"),
			py::arg("drop_col"),
			py::arg("axes")
		)
		.def(
			"minimal_grid_indices_nd",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const std::vector<Eigen::VectorXd>& axes) -> py::list {
				const auto             verts = sequence_to_int64(simplex);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = self.minimal_grid_indices_nd_for_verts(verts, axes);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("simplex"),
			py::arg("axes")
		)
		.def(
			"grid_corners_pair",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const int                           col_0,
			   const int                           col_1,
			   const Eigen::VectorXd&              axis_0,
			   const Eigen::VectorXd&              axis_1) -> py::list {
				const Colour           c0    = validate_colour_index(col_0, "col_0");
				const Colour           c1    = validate_colour_index(col_1, "col_1");
				const auto             verts = sequence_to_int64(simplex);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result = self.grid_corners_pair_for_verts(verts, c0, c1, axis_0, axis_1);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("simplex"),
			py::arg("col_0"),
			py::arg("col_1"),
			py::arg("axis_0"),
			py::arg("axis_1")
		)
		.def(
			"grid_corners_pair_generic",
			[](const ChromaticMultifiltrationBase& self,
			   const py::sequence&                 simplex,
			   const int                           col_0,
			   const int                           col_1,
			   const Eigen::VectorXd&              axis_0,
			   const Eigen::VectorXd&              axis_1) -> py::list {
				const Colour           c0    = validate_colour_index(col_0, "col_0");
				const Colour           c1    = validate_colour_index(col_1, "col_1");
				const auto             verts = sequence_to_int64(simplex);
				std::vector<GridTuple> result;
				{
					py::gil_scoped_release release;
					result =
						self.grid_corners_pair_generic_for_verts(verts, c0, c1, axis_0, axis_1);
				}
				return grid_tuples_to_py_list(result);
			},
			py::arg("simplex"),
			py::arg("col_0"),
			py::arg("col_1"),
			py::arg("axis_0"),
			py::arg("axis_1")
		);

	py::class_<DelRipsEngine, ChromaticMultifiltrationBase>(m, "DelRipsEngine")
		.def(
			py::init(&make_engine_from_py<DelRipsEngine>),
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = std::nullopt
		);

	py::class_<DelCechEngine, ChromaticMultifiltrationBase>(m, "DelCechEngine")
		.def(
			py::init(&make_engine_from_py<DelCechEngine>),
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = std::nullopt
		);

	py::class_<AlphaEngine, ChromaticMultifiltrationBase>(m, "AlphaEngine")
		.def(
			py::init(&make_engine_from_py<AlphaEngine>),
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = std::nullopt
		)
		.def(
			"poly_aff_dim",
			[](const AlphaEngine& self, const py::sequence& simplex) -> int {
				const auto             verts = sequence_to_int64(simplex);
				py::gil_scoped_release release;
				return self.poly_aff_dim_for_verts(verts);
			},
			py::arg("simplex")
		);
}
