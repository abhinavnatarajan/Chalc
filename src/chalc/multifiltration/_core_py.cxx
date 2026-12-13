#include <chalc/multifiltration/_solver.h>
#include <optional>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

PYBIND11_MODULE(_core, m, pybind11::mod_gil_not_used()) {  // NOLINT
	namespace py = pybind11;
	using chalc::multifiltration::find_feasible_point_nd;
	using chalc::multifiltration::is_feasible_point;
	using chalc::multifiltration::LinearConstraints;
	using chalc::multifiltration::pairwise_disks_compatible;
	using chalc::multifiltration::problem_scale;
	using chalc::multifiltration::project_onto_ball_poly_nd;
	using chalc::multifiltration::project_onto_ball_poly_nd_with_point;
	using chalc::multifiltration::solve_ball_feasibility_nd;

	m.doc() = "C++ core kernels for chalc.multifiltration.";

	auto make_linear = [](const std::optional<Eigen::MatrixXd>& eq_a,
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
			[make_linear](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const std::optional<Eigen::VectorXd>& extra_pt
			) -> double {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return problem_scale(
					centers,
					radii,
					lin,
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
			[make_linear](
				const Eigen::VectorXd&                point,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const double                          tol
			) -> bool {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return is_feasible_point(point, centers, radii, lin, tol);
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
			[make_linear](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> std::optional<Eigen::VectorXd> {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return find_feasible_point_nd(centers, radii, lin);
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
			[make_linear](
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> bool {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return solve_ball_feasibility_nd(centers, radii, lin);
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
			[make_linear](
				const Eigen::VectorXd&                target,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b,
				const std::optional<Eigen::VectorXd>& x0_hint
			) -> std::pair<double, std::optional<Eigen::VectorXd>> {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return project_onto_ball_poly_nd_with_point(
					target,
					centers,
					radii,
					lin,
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
			[make_linear](
				const Eigen::VectorXd&                target,
				const Eigen::MatrixXd&                centers,
				const Eigen::VectorXd&                radii,
				const std::optional<Eigen::MatrixXd>& eq_a,
				const std::optional<Eigen::VectorXd>& eq_b,
				const std::optional<Eigen::MatrixXd>& ineq_a,
				const std::optional<Eigen::VectorXd>& ineq_b
			) -> double {
				const LinearConstraints lin = make_linear(eq_a, eq_b, ineq_a, ineq_b);
				return project_onto_ball_poly_nd(target, centers, radii, lin);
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
		);
}
