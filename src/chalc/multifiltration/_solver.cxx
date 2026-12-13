#include <algorithm>
#include <chalc/multifiltration/_solver.h>
#include <cmath>
#include <limits>
#include <nlopt.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace chalc::multifiltration {

namespace {

// Maximum objective evaluations per SLSQP attempt.
constexpr int NLOPT_MAXEVAL = 500;

// RAII owner for an nlopt_opt handle so NLopt resources are always freed even on exceptions.
struct NloptHandle {
	nlopt_opt ptr = nullptr;

	explicit NloptHandle(nlopt_algorithm alg, unsigned n) :
		ptr(nlopt_create(alg, n)) {
		if (ptr == nullptr) {
			throw std::runtime_error("Failed to create NLopt SLSQP optimizer.");
		}
	}

	~NloptHandle() {
		if (ptr != nullptr) {
			nlopt_destroy(ptr);
		}
	}

	NloptHandle(const NloptHandle&)                    = delete;
	auto operator=(const NloptHandle&) -> NloptHandle& = delete;
	NloptHandle(NloptHandle&&)                         = delete;
	auto operator=(NloptHandle&&) -> NloptHandle&      = delete;
};

// Return true if linear constraint matrix/vector pointers are both non-null and non-empty.
auto has_rows(const Eigen::MatrixXd* mat, const Eigen::VectorXd* rhs) -> bool {
	return mat != nullptr && rhs != nullptr && mat->rows() > 0;
}

// Validate matrix and vector dimensions for ball and linear constraints in ambient dimension d.
void validate_constraints(
	const Eigen::Index                       ambient_dim,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) {
	if (ambient_dim <= 0) {
		throw std::invalid_argument("Ambient dimension must be positive.");
	}
	if (centers.rows() != ambient_dim) {
		throw std::invalid_argument("`centers` row count must match ambient dimension.");
	}
	if (radii.size() != centers.cols()) {
		throw std::invalid_argument("Length of `radii` must equal number of columns in `centers`.");
	}
	if ((linear.eq_a == nullptr) != (linear.eq_b == nullptr)) {
		throw std::invalid_argument("`eq_a` and `eq_b` must both be provided or both be null.");
	}
	if (linear.eq_a != nullptr) {
		if (linear.eq_a->rows() != linear.eq_b->size()) {
			throw std::invalid_argument("`eq_a` row count must equal length of `eq_b`.");
		}
		if (linear.eq_a->rows() > 0 && linear.eq_a->cols() != ambient_dim) {
			throw std::invalid_argument("`eq_a` column count must match ambient dimension.");
		}
	}
	if ((linear.ineq_a == nullptr) != (linear.ineq_b == nullptr)) {
		throw std::invalid_argument("`ineq_a` and `ineq_b` must both be provided or both be null.");
	}
	if (linear.ineq_a != nullptr) {
		if (linear.ineq_a->rows() != linear.ineq_b->size()) {
			throw std::invalid_argument("`ineq_a` row count must equal length of `ineq_b`.");
		}
		if (linear.ineq_a->rows() > 0 && linear.ineq_a->cols() != ambient_dim) {
			throw std::invalid_argument("`ineq_a` column count must match ambient dimension.");
		}
	}
}

// Precomputed ball data (centers and squared radii) passed into NLopt C callbacks.
struct BallConstraintData {
	const Eigen::MatrixXd* centers = nullptr;
	Eigen::VectorXd        radii_sq;
	Eigen::Index           dim = 0;
};

// Precomputed linear system data passed into NLopt C callbacks.
struct LinearConstraintData {
	const Eigen::MatrixXd* mat = nullptr;
	const Eigen::VectorXd* rhs = nullptr;
	Eigen::Index           dim = 0;
};

// --- NLopt callbacks for Phase-I squared-slack feasibility on x = (y, s) in R^{d + 1} ---

// Objective f(y, s) = s with gradient (0, ..., 0, 1).
auto phase1_objective(unsigned n, const double* x, double* grad, void* /*data*/) -> double {
	if (grad != nullptr) {
		std::fill(grad, grad + n - 1, 0.0);
		grad[n - 1] = 1.0;
	}
	return x[n - 1];
}

// Vector ball constraints c_k(y, s) = ||y - c_k||_2^2 - r_k^2 - s <= 0.
void phase1_ball_mconstraint(
	unsigned      m,
	double*       result,
	unsigned      n,
	const double* x,
	double*       grad,
	void*         raw_data
) {
	const auto*                             data = static_cast<const BallConstraintData*>(raw_data);
	const Eigen::Index                      d    = data->dim;
	const Eigen::Map<const Eigen::VectorXd> y(x, d);
	const double                            slack = x[n - 1];
	for (unsigned k = 0; k < m; ++k) {
		const auto idx = static_cast<Eigen::Index>(k);
		double     sq  = 0.0;
		for (Eigen::Index j = 0; j < d; ++j) {
			const double diff  = y[j] - (*data->centers)(j, idx);
			sq                += diff * diff;
			if (grad != nullptr) {
				grad[static_cast<size_t>(k) * n + static_cast<size_t>(j)] = 2.0 * diff;
			}
		}
		if (grad != nullptr) {
			grad[static_cast<size_t>(k) * n + static_cast<size_t>(n - 1)] = -1.0;
		}
		result[k] = sq - data->radii_sq[idx] - slack;
	}
}

// Vector linear inequality constraints c_i(y, s) = (A * y - b)_i - s <= 0.
// Including -s on linear inequalities keeps Phase-I strictly feasible even when P is empty.
void phase1_ineq_mconstraint(
	unsigned      m,
	double*       result,
	unsigned      n,
	const double* x,
	double*       grad,
	void*         raw_data
) {
	const auto*        data = static_cast<const LinearConstraintData*>(raw_data);
	const Eigen::Index d    = data->dim;
	const Eigen::Map<const Eigen::VectorXd> y(x, d);
	const double                            slack = x[n - 1];
	for (unsigned i = 0; i < m; ++i) {
		const auto idx = static_cast<Eigen::Index>(i);
		double     dot = 0.0;
		for (Eigen::Index j = 0; j < d; ++j) {
			const double a_ij  = (*data->mat)(idx, j);
			dot               += a_ij * y[j];
			if (grad != nullptr) {
				grad[static_cast<size_t>(i) * n + static_cast<size_t>(j)] = a_ij;
			}
		}
		if (grad != nullptr) {
			grad[static_cast<size_t>(i) * n + static_cast<size_t>(n - 1)] = -1.0;
		}
		result[i] = dot - (*data->rhs)[idx] - slack;
	}
}

// Vector linear equality constraints c_i(y, s) = (E * y - b)_i == 0.
void phase1_eq_mconstraint(
	unsigned      m,
	double*       result,
	unsigned      n,
	const double* x,
	double*       grad,
	void*         raw_data
) {
	const auto*        data = static_cast<const LinearConstraintData*>(raw_data);
	const Eigen::Index d    = data->dim;
	const Eigen::Map<const Eigen::VectorXd> y(x, d);
	for (unsigned i = 0; i < m; ++i) {
		const auto idx = static_cast<Eigen::Index>(i);
		double     dot = 0.0;
		for (Eigen::Index j = 0; j < d; ++j) {
			const double e_ij  = (*data->mat)(idx, j);
			dot               += e_ij * y[j];
			if (grad != nullptr) {
				grad[static_cast<size_t>(i) * n + static_cast<size_t>(j)] = e_ij;
			}
		}
		if (grad != nullptr) {
			grad[static_cast<size_t>(i) * n + static_cast<size_t>(n - 1)] = 0.0;
		}
		result[i] = dot - (*data->rhs)[idx];
	}
}

// --- NLopt callbacks for Euclidean projection on u in R^d ---

// Objective f(u) = 0.5 * ||u||_2^2 with gradient u.
auto projection_objective(unsigned n, const double* u, double* grad, void* /*data*/) -> double {
	double sq = 0.0;
	for (unsigned j = 0; j < n; ++j) {
		sq += u[j] * u[j];
		if (grad != nullptr) {
			grad[j] = u[j];
		}
	}
	return 0.5 * sq;
}

// Vector ball constraints c_k(u) = ||u - c_k||_2^2 - r_k^2 <= 0.
void projection_ball_mconstraint(
	unsigned      m,
	double*       result,
	unsigned      n,
	const double* u,
	double*       grad,
	void*         raw_data
) {
	const auto*        data = static_cast<const BallConstraintData*>(raw_data);
	const Eigen::Index d    = data->dim;
	for (unsigned k = 0; k < m; ++k) {
		const auto idx = static_cast<Eigen::Index>(k);
		double     sq  = 0.0;
		for (Eigen::Index j = 0; j < d; ++j) {
			const double diff  = u[j] - (*data->centers)(j, idx);
			sq                += diff * diff;
			if (grad != nullptr) {
				grad[static_cast<size_t>(k) * n + static_cast<size_t>(j)] = 2.0 * diff;
			}
		}
		result[k] = sq - data->radii_sq[idx];
	}
}

// Vector linear constraints c_i(u) = (M * u - b)_i (<= 0 for inequalities, == 0 for equalities).
void projection_linear_mconstraint(
	unsigned      m,
	double*       result,
	unsigned      n,
	const double* u,
	double*       grad,
	void*         raw_data
) {
	const auto*        data = static_cast<const LinearConstraintData*>(raw_data);
	const Eigen::Index d    = data->dim;
	for (unsigned i = 0; i < m; ++i) {
		const auto idx = static_cast<Eigen::Index>(i);
		double     dot = 0.0;
		for (Eigen::Index j = 0; j < d; ++j) {
			const double m_ij  = (*data->mat)(idx, j);
			dot               += m_ij * u[j];
			if (grad != nullptr) {
				grad[static_cast<size_t>(i) * n + static_cast<size_t>(j)] = m_ij;
			}
		}
		result[i] = dot - (*data->rhs)[idx];
	}
}

// Solve convex squared-slack Phase-I feasibility in O(1)-rescaled coordinates.
// Returns a feasible point in scaled coordinates, or std::nullopt if infeasibility is certified.
auto find_feasible_point_scaled(
	const Eigen::MatrixXd&   centers,
	const Eigen::VectorXd&   radii,
	const LinearConstraints& linear
) -> std::optional<Eigen::VectorXd> {
	const Eigen::Index d = centers.rows();
	const Eigen::Index m = centers.cols();

	// Cheap witness check at the centroid of ball centers (or origin when m == 0).
	Eigen::VectorXd centroid =
		(m > 0) ? Eigen::VectorXd(centers.rowwise().mean()) : Eigen::VectorXd::Zero(d);
	if (is_feasible_point(centroid, centers, radii, linear, SOLVER_GEOM_TOL)) {
		return centroid;
	}

	const auto         n_vars = static_cast<unsigned>(d + 1);
	BallConstraintData ball_data{
		.centers  = &centers,
		.radii_sq = radii.array().square().matrix(),
		.dim      = d,
	};
	LinearConstraintData eq_data{.mat = linear.eq_a, .rhs = linear.eq_b, .dim = d};
	LinearConstraintData ineq_data{.mat = linear.ineq_a, .rhs = linear.ineq_b, .dim = d};

	const bool use_eq   = has_rows(linear.eq_a, linear.eq_b);
	const bool use_ineq = has_rows(linear.ineq_a, linear.ineq_b);

	std::vector<double> lb(n_vars, -HUGE_VAL);
	// Lower bound s >= -SOLVER_TOL stops SLSQP early on any strictly interior witness.
	lb[n_vars - 1] = -SOLVER_TOL;

	Eigen::VectorXd     y_start = centroid;
	std::vector<double> x(n_vars, 0.0);
	nlopt_result        last_status = NLOPT_FAILURE;
	double              last_min_f  = std::numeric_limits<double>::infinity();

	for (int attempt = 0; attempt <= SOLVER_MAX_RETRIES; ++attempt) {
		// Initialize slack strictly above the worst ball and linear-inequality violation at
		// y_start.
		double slack_init = -SOLVER_TOL;
		if (m > 0) {
			const double max_ball_viol =
				((centers.colwise() - y_start).colwise().squaredNorm().transpose() -
				 ball_data.radii_sq)
					.maxCoeff();
			slack_init = std::max(slack_init, max_ball_viol + 1e-3);
		}
		if (use_ineq) {
			const double max_ineq_viol = ((*linear.ineq_a) * y_start - (*linear.ineq_b)).maxCoeff();
			slack_init                 = std::max(slack_init, max_ineq_viol + 1e-3);
		}
		for (Eigen::Index j = 0; j < d; ++j) {
			x[static_cast<size_t>(j)] = y_start[j];
		}
		x[n_vars - 1] = slack_init;

		const double ftol    = SOLVER_FTOL * std::pow(10.0, static_cast<double>(attempt));
		const double con_tol = 10.0 * ftol;

		NloptHandle opt(NLOPT_LD_SLSQP, n_vars);
		nlopt_set_lower_bounds(opt.ptr, lb.data());
		nlopt_set_min_objective(opt.ptr, phase1_objective, nullptr);
		if (m > 0) {
			const std::vector<double> ball_tol(static_cast<size_t>(m), con_tol);
			nlopt_add_inequality_mconstraint(
				opt.ptr,
				static_cast<unsigned>(m),
				phase1_ball_mconstraint,
				&ball_data,
				ball_tol.data()
			);
		}
		if (use_ineq) {
			const auto                q = static_cast<unsigned>(linear.ineq_a->rows());
			const std::vector<double> ineq_tol(q, con_tol);
			nlopt_add_inequality_mconstraint(
				opt.ptr,
				q,
				phase1_ineq_mconstraint,
				&ineq_data,
				ineq_tol.data()
			);
		}
		if (use_eq) {
			const auto                p = static_cast<unsigned>(linear.eq_a->rows());
			const std::vector<double> eq_tol(p, con_tol);
			nlopt_add_equality_mconstraint(
				opt.ptr,
				p,
				phase1_eq_mconstraint,
				&eq_data,
				eq_tol.data()
			);
		}

		nlopt_set_ftol_abs(opt.ptr, ftol);
		nlopt_set_xtol_rel(opt.ptr, ftol);
		nlopt_set_maxeval(opt.ptr, NLOPT_MAXEVAL);

		double             min_f  = std::numeric_limits<double>::infinity();
		const nlopt_result status = nlopt_optimize(opt.ptr, x.data(), &min_f);
		last_status               = status;
		last_min_f                = min_f;

		const Eigen::Map<const Eigen::VectorXd> y_opt(x.data(), d);
		if (is_feasible_point(y_opt, centers, radii, linear, SOLVER_TOL)) {
			return Eigen::VectorXd(y_opt);
		}
		// Converged with strictly positive minimum slack (feasible set is empty).
		if (status > 0) {
			return std::nullopt;
		}
		// Incompatible equality constraints (SLSQP mode 4 maps to NLOPT_FAILURE when eq_a is set).
		if (status == NLOPT_FAILURE && use_eq && attempt == SOLVER_MAX_RETRIES) {
			return std::nullopt;
		}
		if (y_opt.allFinite()) {
			y_start = y_opt;
		} else if (m > 0) {
			y_start = centers.col(attempt % m);
		}
	}

	// If SLSQP hit floating-point roundoff on a globally convex Phase-I problem with a finite,
	// strictly positive minimum slack, infeasibility is still certified.
	if (last_status == NLOPT_ROUNDOFF_LIMITED && std::isfinite(last_min_f) &&
	    last_min_f > SOLVER_TOL) {
		return std::nullopt;
	}

	throw std::runtime_error(
		"NLopt SLSQP feasibility solver failed to converge after " +
		std::to_string(SOLVER_MAX_RETRIES) +
		" retries (status=" + std::to_string(static_cast<int>(last_status)) + ")."
	);
}

// Local-origin shift and O(1) rescaling of balls and linear constraints.
struct ScaledProblem {
	double          scale = 1.0;
	Eigen::MatrixXd centers;
	Eigen::VectorXd radii;
	Eigen::VectorXd eq_b;
	Eigen::VectorXd ineq_b;
	bool            has_eq   = false;
	bool            has_ineq = false;

	[[nodiscard]]
	auto linear_view(const LinearConstraints& orig) const -> LinearConstraints {
		return LinearConstraints{
			.eq_a   = has_eq ? orig.eq_a : nullptr,
			.eq_b   = has_eq ? &eq_b : nullptr,
			.ineq_a = has_ineq ? orig.ineq_a : nullptr,
			.ineq_b = has_ineq ? &ineq_b : nullptr,
		};
	}
};

auto scale_problem(
	const Eigen::Ref<const Eigen::VectorXd>& origin,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) -> ScaledProblem {
	ScaledProblem out;
	out.centers  = (centers.cols() > 0) ? Eigen::MatrixXd(centers.colwise() - origin)
	                                    : Eigen::MatrixXd(centers);
	out.has_eq   = has_rows(linear.eq_a, linear.eq_b);
	out.has_ineq = has_rows(linear.ineq_a, linear.ineq_b);
	if (out.has_eq) {
		out.eq_b = (*linear.eq_b) - (*linear.eq_a) * origin;
	}
	if (out.has_ineq) {
		out.ineq_b = (*linear.ineq_b) - (*linear.ineq_a) * origin;
	}
	const LinearConstraints shifted_lin  = out.linear_view(linear);
	out.scale                            = problem_scale(out.centers, radii, shifted_lin, nullptr);
	const double inv_scale               = 1.0 / out.scale;
	out.centers                         *= inv_scale;
	out.radii                            = radii * inv_scale;
	if (out.has_eq) {
		out.eq_b *= inv_scale;
	}
	if (out.has_ineq) {
		out.ineq_b *= inv_scale;
	}
	return out;
}

}  // namespace

auto pairwise_disks_compatible(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool {
	if (radii.size() != centers.cols()) {
		throw std::invalid_argument("Length of `radii` must equal number of columns in `centers`.");
	}
	const Eigen::Index m = centers.cols();
	for (Eigen::Index i = 0; i < m; ++i) {
		const double r_i = radii[i];
		for (Eigen::Index j = i + 1; j < m; ++j) {
			const double dist = (centers.col(i) - centers.col(j)).norm();
			if (dist > (r_i + radii[j]) * (1.0 + SOLVER_GEOM_TOL)) {
				return false;
			}
		}
	}
	return true;
}

auto problem_scale(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear,
	const Eigen::VectorXd*                   extra_pt
) -> double {
	double scale = 0.0;
	if (centers.cols() > 0) {
		scale = std::max(scale, centers.colwise().norm().maxCoeff());
	}
	if (radii.size() > 0) {
		scale = std::max(scale, radii.cwiseAbs().maxCoeff());
	}
	if (linear.eq_b != nullptr && linear.eq_b->size() > 0) {
		scale = std::max(scale, linear.eq_b->cwiseAbs().maxCoeff());
	}
	if (linear.ineq_b != nullptr && linear.ineq_b->size() > 0) {
		scale = std::max(scale, linear.ineq_b->cwiseAbs().maxCoeff());
	}
	if (extra_pt != nullptr && extra_pt->size() > 0) {
		scale = std::max(scale, extra_pt->norm());
	}
	return (scale > 0.0) ? scale : 1.0;
}

auto is_feasible_point(
	const Eigen::Ref<const Eigen::VectorXd>& point,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear,
	const double                             tol
) -> bool {
	if (!point.allFinite()) {
		return false;
	}
	const Eigen::Index m = centers.cols();
	for (Eigen::Index k = 0; k < m; ++k) {
		if ((centers.col(k) - point).norm() > radii[k] + tol) {
			return false;
		}
	}
	if (has_rows(linear.eq_a, linear.eq_b)) {
		if (((*linear.eq_a) * point - (*linear.eq_b)).cwiseAbs().maxCoeff() > tol) {
			return false;
		}
	}
	if (has_rows(linear.ineq_a, linear.ineq_b)) {
		if (((*linear.ineq_a) * point - (*linear.ineq_b)).maxCoeff() > tol) {
			return false;
		}
	}
	return true;
}

auto find_feasible_point_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) -> std::optional<Eigen::VectorXd> {
	const Eigen::Index d = centers.rows();
	validate_constraints(d, centers, radii, linear);
	if (centers.cols() > 1 && !pairwise_disks_compatible(centers, radii)) {
		return std::nullopt;
	}

	const Eigen::VectorXd origin =
		(centers.cols() > 0) ? Eigen::VectorXd(centers.col(0)) : Eigen::VectorXd::Zero(d);
	const ScaledProblem     scaled     = scale_problem(origin, centers, radii, linear);
	const LinearConstraints scaled_lin = scaled.linear_view(linear);

	const auto y_scaled = find_feasible_point_scaled(scaled.centers, scaled.radii, scaled_lin);
	if (!y_scaled.has_value()) {
		return std::nullopt;
	}
	return origin + scaled.scale * (*y_scaled);
}

auto solve_ball_feasibility_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) -> bool {
	return find_feasible_point_nd(centers, radii, linear).has_value();
}

auto project_onto_ball_poly_nd_with_point(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear,
	const Eigen::VectorXd*                   x0_hint
) -> std::pair<double, std::optional<Eigen::VectorXd>> {
	const Eigen::Index d = target.size();
	validate_constraints(d, centers, radii, linear);
	if (x0_hint != nullptr && x0_hint->size() != d) {
		throw std::invalid_argument("Length of `x0_hint` must match ambient dimension.");
	}
	const double inf = std::numeric_limits<double>::infinity();
	if (centers.cols() > 1 && !pairwise_disks_compatible(centers, radii)) {
		return {inf, std::nullopt};
	}

	const ScaledProblem     scaled     = scale_problem(target, centers, radii, linear);
	const LinearConstraints scaled_lin = scaled.linear_view(linear);
	const Eigen::VectorXd   zero_pt    = Eigen::VectorXd::Zero(d);

	// Zero-SLSQP fast accept: target itself already lies in the feasible region.
	if (is_feasible_point(zero_pt, scaled.centers, scaled.radii, scaled_lin, SOLVER_GEOM_TOL)) {
		return {0.0, Eigen::VectorXd(target)};
	}

	const Eigen::Index m        = scaled.centers.cols();
	const bool         use_eq   = scaled.has_eq;
	const bool         use_ineq = scaled.has_ineq;

	BallConstraintData ball_data{
		.centers  = &scaled.centers,
		.radii_sq = scaled.radii.array().square().matrix(),
		.dim      = d,
	};
	LinearConstraintData eq_data{.mat = scaled_lin.eq_a, .rhs = scaled_lin.eq_b, .dim = d};
	LinearConstraintData ineq_data{.mat = scaled_lin.ineq_a, .rhs = scaled_lin.ineq_b, .dim = d};

	Eigen::VectorXd u_start;
	if (x0_hint != nullptr) {
		u_start = ((*x0_hint) - target) / scaled.scale;
	} else if (m > 0) {
		u_start = scaled.centers.rowwise().mean();
	} else {
		u_start = zero_pt;
	}

	const auto          n_vars = static_cast<unsigned>(d);
	std::vector<double> u(n_vars, 0.0);
	nlopt_result        last_status = NLOPT_FAILURE;

	for (int attempt = 0; attempt <= SOLVER_MAX_RETRIES; ++attempt) {
		for (Eigen::Index j = 0; j < d; ++j) {
			u[static_cast<size_t>(j)] = u_start[j];
		}

		const double ftol    = SOLVER_FTOL * std::pow(10.0, static_cast<double>(attempt));
		const double con_tol = 10.0 * ftol;

		NloptHandle opt(NLOPT_LD_SLSQP, n_vars);
		nlopt_set_min_objective(opt.ptr, projection_objective, nullptr);
		if (m > 0) {
			const std::vector<double> ball_tol(static_cast<size_t>(m), con_tol);
			nlopt_add_inequality_mconstraint(
				opt.ptr,
				static_cast<unsigned>(m),
				projection_ball_mconstraint,
				&ball_data,
				ball_tol.data()
			);
		}
		if (use_ineq) {
			const auto                q = static_cast<unsigned>(scaled_lin.ineq_a->rows());
			const std::vector<double> ineq_tol(q, con_tol);
			nlopt_add_inequality_mconstraint(
				opt.ptr,
				q,
				projection_linear_mconstraint,
				&ineq_data,
				ineq_tol.data()
			);
		}
		if (use_eq) {
			const auto                p = static_cast<unsigned>(scaled_lin.eq_a->rows());
			const std::vector<double> eq_tol(p, con_tol);
			nlopt_add_equality_mconstraint(
				opt.ptr,
				p,
				projection_linear_mconstraint,
				&eq_data,
				eq_tol.data()
			);
		}

		nlopt_set_ftol_abs(opt.ptr, ftol);
		nlopt_set_xtol_rel(opt.ptr, ftol);
		nlopt_set_maxeval(opt.ptr, NLOPT_MAXEVAL);

		double             min_f  = inf;
		const nlopt_result status = nlopt_optimize(opt.ptr, u.data(), &min_f);
		last_status               = status;

		const Eigen::Map<const Eigen::VectorXd> u_opt(u.data(), d);
		const bool                              is_feas =
			is_feasible_point(u_opt, scaled.centers, scaled.radii, scaled_lin, SOLVER_TOL);
		if (status > 0 && is_feas) {
			Eigen::VectorXd y_opt = target + scaled.scale * u_opt;
			return {scaled.scale * u_opt.norm(), std::move(y_opt)};
		}
		if (is_feas) {
			// Feasible iterate hit roundoff or step limit; retry from u_opt with relaxed ftol.
			u_start = u_opt;
		} else {
			// Infeasible iterate: run Phase-I either to certify emptiness or supply a feasible
			// start.
			const auto u_feas =
				find_feasible_point_scaled(scaled.centers, scaled.radii, scaled_lin);
			if (!u_feas.has_value()) {
				return {inf, std::nullopt};
			}
			u_start = *u_feas;
		}
	}

	throw std::runtime_error(
		"NLopt SLSQP projection failed to converge after " + std::to_string(SOLVER_MAX_RETRIES) +
		" retries (status=" + std::to_string(static_cast<int>(last_status)) + ")."
	);
}

auto project_onto_ball_poly_nd(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) -> double {
	return project_onto_ball_poly_nd_with_point(target, centers, radii, linear, nullptr).first;
}

}  // namespace chalc::multifiltration
