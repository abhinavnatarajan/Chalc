#include <chalc/multiparameter/_solver.h>
#include <chalc/multiparameter/alpha.h>
#include <chalc/multiparameter/base.h>
#include <chalc/multiparameter/delaunay_cech.h>
#include <chalc/multiparameter/delaunay_rips.h>
#include <chalc/multiparameter/grid.h>
#include <cstdint>
#include <memory>
#include <optional>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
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
	py::tuple tuple(corner.size);
	for (uint8_t pos = 0; pos < corner.size; ++pos) {
		tuple[pos] = py::int_(corner.coords[pos]);
	}
	return tuple;
}

// Convert a `GridTuple` of grid indices into a Python tuple of floating-point
// parameter coordinates by looking up each index on its corresponding axis.
[[nodiscard]]
auto grid_tuple_to_py_float(const GridTuple& corner, const std::vector<Eigen::VectorXd>& axes)
	-> py::tuple {
	py::tuple tuple(corner.size);
	for (uint8_t pos = 0; pos < corner.size; ++pos) {
		tuple[pos] = py::float_(axes[pos][corner.coords[pos]]);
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
	GridTuple tuple;
	tuple.size = static_cast<uint8_t>(len);
	for (size_t pos = 0; pos < len; ++pos) {
		tuple.coords[pos] = py::cast<int>(seq[pos]);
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
// the GIL released and pack the resulting Pareto-minimal corners into a Python
// dict mapping sorted simplex vertex tuples to lists of grid index or
// coordinate tuples in canonical lexicographic order per dimension.
[[nodiscard]]
auto engine_to_multicritical_grid_py(
	const ChromaticMultifiltrationBase& engine,
	const std::vector<Eigen::VectorXd>& axes,
	const bool                          as_indices,
	const std::optional<int>            max_num_threads
) -> py::dict {
	std::vector<std::vector<std::vector<GridTuple>>> corners_by_dim;
	{
		py::gil_scoped_release release;
		corners_by_dim = engine.to_multicritical_grid_indices(axes, max_num_threads);
	}

	py::dict    result;
	const Index max_dim = engine.dimension();
	for (Index dim = 0; dim <= max_dim; ++dim) {
		const auto& dim_corners = corners_by_dim[static_cast<size_t>(dim)];
		for (const Index id: engine.ordered_ids_in_dim(dim)) {
			const auto& corners = dim_corners[id];
			if (corners.empty()) {
				continue;
			}

			const auto verts = engine.verts_of(dim, id);
			py::tuple  simplex_key(verts.size());
			for (size_t pos = 0; pos < verts.size(); ++pos) {
				simplex_key[pos] = py::int_(verts[pos]);
			}

			py::list corner_list(corners.size());
			if (as_indices) {
				for (size_t i = 0; i < corners.size(); ++i) {
					corner_list[i] = grid_tuple_to_py_int(corners[i]);
				}
			} else {
				for (size_t i = 0; i < corners.size(); ++i) {
					corner_list[i] = grid_tuple_to_py_float(corners[i], axes);
				}
			}
			result[simplex_key] = std::move(corner_list);
		}
	}
	return result;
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
