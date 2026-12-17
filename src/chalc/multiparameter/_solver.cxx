#include <algorithm>
#include <chalc/multiparameter/_solver.h>
#include <cmath>
#include <limits>
#include <nlopt.h>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace chalc::multiparameter {

namespace {

// Upper bound on objective/constraint evaluations per SLSQP attempt.
constexpr int NLOPT_MAX_EVALUATIONS = 500;

// Strict-interior margin added to the worst initial inequality violation (in
// O(1)-rescaled coordinates) when initializing the Phase-I slack variable s,
// ensuring SLSQP's starting iterate is strictly feasible for all inequalities.
constexpr double PHASE1_SLACK_INIT_MARGIN = 1e-3;

// RAII wrapper owning an `nlopt_opt` handle so NLopt memory is always released
// cleanly, including when exceptions are thrown.
struct NloptHandle {
	nlopt_opt handle = nullptr;

	explicit NloptHandle(const nlopt_algorithm algorithm, const unsigned num_vars) :
		handle(nlopt_create(algorithm, num_vars)) {
		if (handle == nullptr) {
			throw std::runtime_error("Failed to create NLopt SLSQP optimizer.");
		}
	}

	~NloptHandle() {
		if (handle != nullptr) {
			nlopt_destroy(handle);
		}
	}

	NloptHandle(const NloptHandle&)                    = delete;
	auto operator=(const NloptHandle&) -> NloptHandle& = delete;
	NloptHandle(NloptHandle&&)                         = delete;
	auto operator=(NloptHandle&&) -> NloptHandle&      = delete;
};

// Return true iff both linear constraint pointers are non-null and the matrix
// contains at least one constraint row.
[[nodiscard]]
auto has_linear_rows(const Eigen::MatrixXd* matrix, const Eigen::VectorXd* rhs) noexcept -> bool {
	return matrix != nullptr && rhs != nullptr && matrix->rows() > 0;
}

// Validate a single linear constraint block (either equalities or inequalities)
// against `ambient_dim`, checking paired nullness and row/column dimensions.
void validate_linear_block(
	const Eigen::MatrixXd* matrix,
	const Eigen::VectorXd* rhs,
	const Eigen::Index     ambient_dim,
	const char*            matrix_name,
	const char*            rhs_name
) {
	if ((matrix == nullptr) != (rhs == nullptr)) {
		throw std::invalid_argument(
			std::string("`") + matrix_name + "` and `" + rhs_name +
			"` must both be provided or both be null."
		);
	}
	if (matrix != nullptr) {
		if (matrix->rows() != rhs->size()) {
			throw std::invalid_argument(
				std::string("`") + matrix_name + "` row count must equal length of `" + rhs_name +
				"`."
			);
		}
		if (matrix->rows() > 0 && matrix->cols() != ambient_dim) {
			throw std::invalid_argument(
				std::string("`") + matrix_name + "` column count must match ambient dimension."
			);
		}
	}
}

// Validate ambient dimension, ball shapes, and optional linear constraint
// dimensions before solving.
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
	validate_linear_block(linear.eq_a, linear.eq_b, ambient_dim, "eq_a", "eq_b");
	validate_linear_block(linear.ineq_a, linear.ineq_b, ambient_dim, "ineq_a", "ineq_b");
}

// Precomputed ball data (centers and squared radii) passed into NLopt C callbacks.
struct BallConstraintData {
	const Eigen::MatrixXd* centers = nullptr;
	Eigen::VectorXd        radii_sq;
	Eigen::Index           ambient_dim = 0;
};

// Precomputed linear system data (M * y - rhs) passed into NLopt C callbacks.
struct LinearConstraintData {
	const Eigen::MatrixXd* matrix      = nullptr;
	const Eigen::VectorXd* rhs         = nullptr;
	Eigen::Index           ambient_dim = 0;
};

// -----------------------------------------------------------------------------
// NLopt callbacks for Phase-I squared-slack feasibility on x = (y, s) in R^{d+1}
// -----------------------------------------------------------------------------
//
// In Phase-I we minimize the scalar slack variable `s = x[d]` subject to:
//   - ||y - c_k||_2^2 - r_k^2 - s <= 0   for each ball k,
//   - (ineq_a * y - ineq_b)_i - s <= 0   for each linear inequality i,
//   - (eq_a * y - eq_b)_i         == 0   for each linear equality i,
//   - s >= -SOLVER_TOL.
// Including `-s` on both ball and linear inequalities ensures that any point y
// with sufficiently large `s` satisfies all inequality constraints, so Phase-I
// starts strictly feasible for all inequalities even when the target set is empty.

// Phase-I objective f(y, s) = s with gradient (0, ..., 0, 1).
auto phase1_objective(
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void* /*unused*/
) -> double {
	const std::span<const double> vars_span(vars, num_vars);
	if (grad != nullptr) {
		const std::span<double> grad_span(grad, num_vars);
		std::ranges::fill(grad_span.first(num_vars - 1), 0.0);
		grad_span.back() = 1.0;
	}
	return vars_span.back();
}

// Evaluate Phase-I ball inequality constraints:
//     result[k] = ||y - c_k||_2^2 - r_k^2 - s <= 0,
// with Jacobian row [2 * (y - c_k)^T, -1].
void phase1_ball_mconstraint(
	const unsigned num_balls,
	double*        result,
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void*          raw_data
) {
	const auto*                   data = static_cast<const BallConstraintData*>(raw_data);
	const Eigen::Index            dim  = data->ambient_dim;
	const std::span<const double> vars_span(vars, num_vars);
	const std::span<double>       result_span(result, num_balls);
	const std::span<double>       grad_span(
		grad,
		grad != nullptr ? static_cast<size_t>(num_balls) * num_vars : 0
	);
	const Eigen::Map<const Eigen::VectorXd> point(vars, dim);
	const double                            slack = vars_span.back();

	for (unsigned k = 0; k < num_balls; ++k) {
		const auto   ball_idx = static_cast<Eigen::Index>(k);
		const size_t row_off  = static_cast<size_t>(k) * num_vars;
		double       dist_sq  = 0.0;
		for (Eigen::Index coord = 0; coord < dim; ++coord) {
			const double diff  = point[coord] - (*data->centers)(coord, ball_idx);
			dist_sq           += diff * diff;
			if (!grad_span.empty()) {
				grad_span[row_off + static_cast<size_t>(coord)] = 2.0 * diff;
			}
		}
		if (!grad_span.empty()) {
			grad_span[row_off + static_cast<size_t>(num_vars - 1)] = -1.0;
		}
		result_span[k] = dist_sq - data->radii_sq[ball_idx] - slack;
	}
}

// Shared implementation for evaluating linear constraints M * y - rhs (+ slack_coeff * s)
// across Phase-I inequalities (slack_coeff = -1), Phase-I equalities (slack_coeff = 0),
// and projection linear constraints (no slack variable when num_vars == ambient_dim).
void evaluate_linear_mconstraint(
	const unsigned              num_rows,
	double*                     result,
	const unsigned              num_vars,
	const double*               vars,
	double*                     grad,
	const LinearConstraintData& data,
	const bool                  has_slack_var,
	const double                slack_coeff
) {
	const Eigen::Index            dim = data.ambient_dim;
	const std::span<const double> vars_span(vars, num_vars);
	const std::span<double>       result_span(result, num_rows);
	const std::span<double>       grad_span(
		grad,
		grad != nullptr ? static_cast<size_t>(num_rows) * num_vars : 0
	);
	const double slack = has_slack_var ? vars_span.back() : 0.0;

	for (unsigned row = 0; row < num_rows; ++row) {
		const auto   row_idx = static_cast<Eigen::Index>(row);
		const size_t row_off = static_cast<size_t>(row) * num_vars;
		double       dot_val = 0.0;
		for (Eigen::Index coord = 0; coord < dim; ++coord) {
			const double entry  = (*data.matrix)(row_idx, coord);
			dot_val            += entry * vars_span[static_cast<size_t>(coord)];
			if (!grad_span.empty()) {
				grad_span[row_off + static_cast<size_t>(coord)] = entry;
			}
		}
		if (has_slack_var && !grad_span.empty()) {
			grad_span[row_off + static_cast<size_t>(num_vars - 1)] = slack_coeff;
		}
		result_span[row] = dot_val - (*data.rhs)[row_idx] + (slack_coeff * slack);
	}
}

// Phase-I linear inequality constraints: (ineq_a * y - ineq_b)_i - s <= 0.
void phase1_ineq_mconstraint(
	const unsigned num_rows,
	double*        result,
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void*          raw_data
) {
	evaluate_linear_mconstraint(
		num_rows,
		result,
		num_vars,
		vars,
		grad,
		*static_cast<const LinearConstraintData*>(raw_data),
		/*has_slack_var=*/true,
		/*slack_coeff=*/-1.0
	);
}

// Phase-I linear equality constraints: (eq_a * y - eq_b)_i == 0.
void phase1_eq_mconstraint(
	const unsigned num_rows,
	double*        result,
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void*          raw_data
) {
	evaluate_linear_mconstraint(
		num_rows,
		result,
		num_vars,
		vars,
		grad,
		*static_cast<const LinearConstraintData*>(raw_data),
		/*has_slack_var=*/true,
		/*slack_coeff=*/0.0
	);
}

// -----------------------------------------------------------------------------
// NLopt callbacks for Euclidean projection on shifted u = (y - target) / scale
// -----------------------------------------------------------------------------

// Projection objective f(u) = 0.5 * ||u||_2^2 with gradient u.
auto projection_objective(
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void* /*unused*/
) -> double {
	const std::span<const double> vars_span(vars, num_vars);
	const std::span<double>       grad_span(grad, grad != nullptr ? num_vars : 0);
	double                        norm_sq = 0.0;
	for (unsigned coord = 0; coord < num_vars; ++coord) {
		const double val  = vars_span[coord];
		norm_sq          += val * val;
		if (!grad_span.empty()) {
			grad_span[coord] = val;
		}
	}
	return 0.5 * norm_sq;
}

// Projection ball constraints: ||u - c_k||_2^2 - r_k^2 <= 0.
void projection_ball_mconstraint(
	const unsigned num_balls,
	double*        result,
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void*          raw_data
) {
	const auto*                   data = static_cast<const BallConstraintData*>(raw_data);
	const Eigen::Index            dim  = data->ambient_dim;
	const std::span<const double> vars_span(vars, num_vars);
	const std::span<double>       result_span(result, num_balls);
	const std::span<double>       grad_span(
		grad,
		grad != nullptr ? static_cast<size_t>(num_balls) * num_vars : 0
	);

	for (unsigned k = 0; k < num_balls; ++k) {
		const auto   ball_idx = static_cast<Eigen::Index>(k);
		const size_t row_off  = static_cast<size_t>(k) * num_vars;
		double       dist_sq  = 0.0;
		for (Eigen::Index coord = 0; coord < dim; ++coord) {
			const double diff =
				vars_span[static_cast<size_t>(coord)] - (*data->centers)(coord, ball_idx);
			dist_sq += diff * diff;
			if (!grad_span.empty()) {
				grad_span[row_off + static_cast<size_t>(coord)] = 2.0 * diff;
			}
		}
		result_span[k] = dist_sq - data->radii_sq[ball_idx];
	}
}

// Projection linear constraints (used for both inequalities <= 0 and equalities == 0).
void projection_linear_mconstraint(
	const unsigned num_rows,
	double*        result,
	const unsigned num_vars,
	const double*  vars,
	double*        grad,
	void*          raw_data
) {
	evaluate_linear_mconstraint(
		num_rows,
		result,
		num_vars,
		vars,
		grad,
		*static_cast<const LinearConstraintData*>(raw_data),
		/*has_slack_var=*/false,
		/*slack_coeff=*/0.0
	);
}

// Attach ball inequalities, optional linear inequalities, optional linear
// equalities, and stopping tolerances to an NLopt SLSQP handle. Shared by both
// Phase-I feasibility and Euclidean projection to avoid repeating boilerplate.
void attach_slsqp_constraints_and_tolerances(
	nlopt_opt             opt_handle,
	const Eigen::Index    num_balls,
	BallConstraintData&   ball_data,
	const nlopt_mfunc     ball_cb,
	const bool            use_ineq,
	LinearConstraintData& ineq_data,
	const nlopt_mfunc     ineq_cb,
	const bool            use_eq,
	LinearConstraintData& eq_data,
	const nlopt_mfunc     eq_cb,
	const double          ftol
) {
	// Constraint tolerance is kept looser than `ftol` by
	// `SOLVER_CONSTRAINT_TOL_FACTOR` so SLSQP does not abort with
	// NLOPT_ROUNDOFF_LIMITED while refining 3D quadratic ball boundaries.
	const double constraint_tol = SOLVER_CONSTRAINT_TOL_FACTOR * ftol;
	if (num_balls > 0) {
		const std::vector<double> ball_tols(static_cast<size_t>(num_balls), constraint_tol);
		nlopt_add_inequality_mconstraint(
			opt_handle,
			static_cast<unsigned>(num_balls),
			ball_cb,
			&ball_data,
			ball_tols.data()
		);
	}
	if (use_ineq) {
		const auto                num_ineq = static_cast<unsigned>(ineq_data.matrix->rows());
		const std::vector<double> ineq_tols(num_ineq, constraint_tol);
		nlopt_add_inequality_mconstraint(
			opt_handle,
			num_ineq,
			ineq_cb,
			&ineq_data,
			ineq_tols.data()
		);
	}
	if (use_eq) {
		const auto                num_eq = static_cast<unsigned>(eq_data.matrix->rows());
		const std::vector<double> eq_tols(num_eq, constraint_tol);
		nlopt_add_equality_mconstraint(opt_handle, num_eq, eq_cb, &eq_data, eq_tols.data());
	}

	nlopt_set_ftol_abs(opt_handle, ftol);
	nlopt_set_xtol_rel(opt_handle, ftol);
	nlopt_set_maxeval(opt_handle, NLOPT_MAX_EVALUATIONS);
}

// Run Phase-I squared-slack feasibility in locally shifted, O(1)-rescaled
// coordinates. Returns a feasible point in those scaled coordinates, or
// std::nullopt when infeasibility is certified.
[[nodiscard]]
auto find_feasible_point_scaled(
	const Eigen::MatrixXd&   centers,
	const Eigen::VectorXd&   radii,
	const LinearConstraints& linear
) -> std::optional<Eigen::VectorXd> {
	const Eigen::Index ambient_dim = centers.rows();
	const Eigen::Index num_balls   = centers.cols();

	// Fast accept: check the centroid of all ball centers (or the local origin
	// when no balls are supplied) before constructing an NLopt problem.
	Eigen::VectorXd centroid = (num_balls > 0) ? Eigen::VectorXd(centers.rowwise().mean())
	                                           : Eigen::VectorXd::Zero(ambient_dim);
	if (is_feasible_point(centroid, centers, radii, linear, SOLVER_GEOM_TOL)) {
		return centroid;
	}

	const auto         num_vars = static_cast<unsigned>(ambient_dim + 1);
	BallConstraintData ball_data{
		.centers     = &centers,
		.radii_sq    = radii.array().square().matrix(),
		.ambient_dim = ambient_dim,
	};
	LinearConstraintData eq_data{
		.matrix      = linear.eq_a,
		.rhs         = linear.eq_b,
		.ambient_dim = ambient_dim,
	};
	LinearConstraintData ineq_data{
		.matrix      = linear.ineq_a,
		.rhs         = linear.ineq_b,
		.ambient_dim = ambient_dim,
	};

	const bool use_eq   = has_linear_rows(linear.eq_a, linear.eq_b);
	const bool use_ineq = has_linear_rows(linear.ineq_a, linear.ineq_b);

	// Coordinate variables y are unbounded; the slack variable s is bounded
	// below by -SOLVER_TOL so SLSQP stops early once a strictly feasible point
	// is reached.
	std::vector<double> lower_bounds(num_vars, -HUGE_VAL);
	lower_bounds[num_vars - 1] = -SOLVER_TOL;

	Eigen::VectorXd     warm_start = centroid;
	std::vector<double> decision_vars(num_vars, 0.0);
	nlopt_result        last_status = NLOPT_FAILURE;
	double              last_min_s  = std::numeric_limits<double>::infinity();

	for (int attempt = 0; attempt <= SOLVER_MAX_RETRIES; ++attempt) {
		// Initialize slack strictly above the worst ball and linear-inequality
		// violation at `warm_start` so the initial iterate is strictly feasible
		// for all inequality constraints.
		double slack_init = -SOLVER_TOL;
		if (num_balls > 0) {
			const double max_ball_viol =
				((centers.colwise() - warm_start).colwise().squaredNorm().transpose() -
				 ball_data.radii_sq)
					.maxCoeff();
			slack_init = std::max(slack_init, max_ball_viol + PHASE1_SLACK_INIT_MARGIN);
		}
		if (use_ineq) {
			const double max_ineq_viol =
				((*linear.ineq_a) * warm_start - (*linear.ineq_b)).maxCoeff();
			slack_init = std::max(slack_init, max_ineq_viol + PHASE1_SLACK_INIT_MARGIN);
		}
		for (Eigen::Index coord = 0; coord < ambient_dim; ++coord) {
			decision_vars[static_cast<size_t>(coord)] = warm_start[coord];
		}
		decision_vars[num_vars - 1] = slack_init;

		const double ftol = SOLVER_FTOL * std::pow(10.0, static_cast<double>(attempt));

		NloptHandle opt(NLOPT_LD_SLSQP, num_vars);
		nlopt_set_lower_bounds(opt.handle, lower_bounds.data());
		nlopt_set_min_objective(opt.handle, phase1_objective, nullptr);
		attach_slsqp_constraints_and_tolerances(
			opt.handle,
			num_balls,
			ball_data,
			phase1_ball_mconstraint,
			use_ineq,
			ineq_data,
			phase1_ineq_mconstraint,
			use_eq,
			eq_data,
			phase1_eq_mconstraint,
			ftol
		);

		double             min_slack = std::numeric_limits<double>::infinity();
		const nlopt_result status    = nlopt_optimize(opt.handle, decision_vars.data(), &min_slack);
		last_status                  = status;
		last_min_s                   = min_slack;

		const Eigen::Map<const Eigen::VectorXd> candidate_y(decision_vars.data(), ambient_dim);
		if (is_feasible_point(candidate_y, centers, radii, linear, SOLVER_FEAS_TOL)) {
			return Eigen::VectorXd(candidate_y);
		}
		// SLSQP converged cleanly with a strictly positive minimum slack
		// exceeding `SOLVER_FEAS_TOL`, certifying that the intersection is empty.
		if (status > 0) {
			return std::nullopt;
		}
		// Incompatible linear equality constraints map to NLOPT_FAILURE in
		// SLSQP (internal mode 4); after exhausting retries, certify emptiness.
		if (status == NLOPT_FAILURE && use_eq && attempt == SOLVER_MAX_RETRIES) {
			return std::nullopt;
		}
		if (candidate_y.allFinite()) {
			warm_start = candidate_y;
		} else if (num_balls > 0) {
			warm_start = centers.col(attempt % num_balls);
		}
	}

	// If SLSQP hit floating-point roundoff on this globally convex Phase-I
	// program with a finite minimum slack exceeding `SOLVER_FEAS_TOL`,
	// emptiness is still certified.
	if (last_status == NLOPT_ROUNDOFF_LIMITED && std::isfinite(last_min_s) &&
	    last_min_s > SOLVER_FEAS_TOL) {
		return std::nullopt;
	}

	throw std::runtime_error(
		"NLopt SLSQP feasibility solver failed to converge after " +
		std::to_string(SOLVER_MAX_RETRIES) +
		" retries (status=" + std::to_string(static_cast<int>(last_status)) + ")."
	);
}

// Container holding a locally translated and O(1)-rescaled copy of ball centers,
// ball radii, and linear constraint right-hand sides. Constraint matrices
// `eq_a` and `ineq_a` are unchanged under translation and uniform rescaling, so
// `linear_view` borrows them without copying.
struct ScaledProblem {
	double          scale = 1.0;
	Eigen::MatrixXd centers;
	Eigen::VectorXd radii;
	Eigen::VectorXd eq_b;
	Eigen::VectorXd ineq_b;
	bool            has_eq   = false;
	bool            has_ineq = false;

	[[nodiscard]]
	auto linear_view(const LinearConstraints& original) const noexcept -> LinearConstraints {
		return LinearConstraints{
			.eq_a   = has_eq ? original.eq_a : nullptr,
			.eq_b   = has_eq ? &eq_b : nullptr,
			.ineq_a = has_ineq ? original.ineq_a : nullptr,
			.ineq_b = has_ineq ? &ineq_b : nullptr,
		};
	}
};

// Translate all balls and linear constraints by `-origin` and divide by
// `problem_scale` so every length and right-hand side is O(1).
[[nodiscard]]
auto shift_and_scale_problem(
	const Eigen::Ref<const Eigen::VectorXd>& origin,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear
) -> ScaledProblem {
	ScaledProblem scaled;
	scaled.centers  = (centers.cols() > 0) ? Eigen::MatrixXd(centers.colwise() - origin)
	                                       : Eigen::MatrixXd(centers);
	scaled.has_eq   = has_linear_rows(linear.eq_a, linear.eq_b);
	scaled.has_ineq = has_linear_rows(linear.ineq_a, linear.ineq_b);
	if (scaled.has_eq) {
		scaled.eq_b = (*linear.eq_b) - (*linear.eq_a) * origin;
	}
	if (scaled.has_ineq) {
		scaled.ineq_b = (*linear.ineq_b) - (*linear.ineq_a) * origin;
	}

	const LinearConstraints shifted_linear = scaled.linear_view(linear);
	scaled.scale = problem_scale(scaled.centers, radii, shifted_linear, nullptr);

	const double inv_scale  = 1.0 / scaled.scale;
	scaled.centers         *= inv_scale;
	scaled.radii            = radii * inv_scale;
	if (scaled.has_eq) {
		scaled.eq_b *= inv_scale;
	}
	if (scaled.has_ineq) {
		scaled.ineq_b *= inv_scale;
	}
	return scaled;
}

}  // namespace

auto pairwise_disks_compatible(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool {
	if (radii.size() != centers.cols()) {
		throw std::invalid_argument("Length of `radii` must equal number of columns in `centers`.");
	}
	const Eigen::Index num_balls = centers.cols();
	for (Eigen::Index i = 0; i < num_balls; ++i) {
		const double radius_i = radii[i];
		for (Eigen::Index j = i + 1; j < num_balls; ++j) {
			const double center_dist = (centers.col(i) - centers.col(j)).norm();
			if (center_dist > (radius_i + radii[j]) * (1.0 + SOLVER_GEOM_TOL)) {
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
	const Eigen::VectorXd*                   extra_point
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
	if (extra_point != nullptr && extra_point->size() > 0) {
		scale = std::max(scale, extra_point->norm());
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
	const Eigen::Index num_balls = centers.cols();
	for (Eigen::Index k = 0; k < num_balls; ++k) {
		if ((centers.col(k) - point).norm() > radii[k] + tol) {
			return false;
		}
	}
	if (has_linear_rows(linear.eq_a, linear.eq_b)) {
		if (((*linear.eq_a) * point - (*linear.eq_b)).cwiseAbs().maxCoeff() > tol) {
			return false;
		}
	}
	if (has_linear_rows(linear.ineq_a, linear.ineq_b)) {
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
	const Eigen::Index ambient_dim = centers.rows();
	validate_constraints(ambient_dim, centers, radii, linear);
	if (centers.cols() > 1 && !pairwise_disks_compatible(centers, radii)) {
		return std::nullopt;
	}

	const Eigen::VectorXd local_origin =
		(centers.cols() > 0) ? Eigen::VectorXd(centers.col(0)) : Eigen::VectorXd::Zero(ambient_dim);
	const ScaledProblem     scaled = shift_and_scale_problem(local_origin, centers, radii, linear);
	const LinearConstraints scaled_linear = scaled.linear_view(linear);

	const auto scaled_witness =
		find_feasible_point_scaled(scaled.centers, scaled.radii, scaled_linear);
	if (!scaled_witness.has_value()) {
		return std::nullopt;
	}
	return local_origin + scaled.scale * (*scaled_witness);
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
	const Eigen::Index ambient_dim = target.size();
	validate_constraints(ambient_dim, centers, radii, linear);
	if (x0_hint != nullptr && x0_hint->size() != ambient_dim) {
		throw std::invalid_argument("Length of `x0_hint` must match ambient dimension.");
	}

	constexpr double inf = std::numeric_limits<double>::infinity();
	if (centers.cols() > 1 && !pairwise_disks_compatible(centers, radii)) {
		return {inf, std::nullopt};
	}

	// Shift origin to `target` so the projection objective becomes 0.5 * ||u||_2^2.
	const ScaledProblem     scaled        = shift_and_scale_problem(target, centers, radii, linear);
	const LinearConstraints scaled_linear = scaled.linear_view(linear);
	const Eigen::VectorXd   origin_zero   = Eigen::VectorXd::Zero(ambient_dim);

	// Zero-SLSQP fast accept: `target` already lies inside the feasible region.
	if (is_feasible_point(
			origin_zero,
			scaled.centers,
			scaled.radii,
			scaled_linear,
			SOLVER_GEOM_TOL
		)) {
		return {0.0, Eigen::VectorXd(target)};
	}

	const Eigen::Index num_balls = scaled.centers.cols();
	const bool         use_eq    = scaled.has_eq;
	const bool         use_ineq  = scaled.has_ineq;

	BallConstraintData ball_data{
		.centers     = &scaled.centers,
		.radii_sq    = scaled.radii.array().square().matrix(),
		.ambient_dim = ambient_dim,
	};
	LinearConstraintData eq_data{
		.matrix      = scaled_linear.eq_a,
		.rhs         = scaled_linear.eq_b,
		.ambient_dim = ambient_dim,
	};
	LinearConstraintData ineq_data{
		.matrix      = scaled_linear.ineq_a,
		.rhs         = scaled_linear.ineq_b,
		.ambient_dim = ambient_dim,
	};

	Eigen::VectorXd warm_start;
	if (x0_hint != nullptr) {
		warm_start = ((*x0_hint) - target) / scaled.scale;
	} else if (num_balls > 0) {
		warm_start = scaled.centers.rowwise().mean();
	} else {
		warm_start = origin_zero;
	}

	// Lazily populated only on retries (`attempt > 0`) after exact-constraint
	// SLSQP fails near a degenerate tangency (where Kraft's inner QP subproblem
	// can report incompatible linearized inequalities even when Phase-I
	// certified feasibility within `SOLVER_FEAS_TOL`). Relaxing the inequality
	// bounds by `constraint_tol` (leaving `eq_b` untouched) restores Slater's
	// condition so SLSQP converges cleanly to the KKT optimum of the perturbed
	// feasible set, with zero overhead on the `attempt == 0` fast path.
	Eigen::VectorXd relaxed_ineq_b;

	const auto          num_vars = static_cast<unsigned>(ambient_dim);
	std::vector<double> decision_vars(num_vars, 0.0);
	nlopt_result        last_status = NLOPT_FAILURE;

	for (int attempt = 0; attempt <= SOLVER_MAX_RETRIES; ++attempt) {
		for (Eigen::Index coord = 0; coord < ambient_dim; ++coord) {
			decision_vars[static_cast<size_t>(coord)] = warm_start[coord];
		}

		const double ftol           = SOLVER_FTOL * std::pow(10.0, static_cast<double>(attempt));
		const double constraint_tol = SOLVER_CONSTRAINT_TOL_FACTOR * ftol;
		if (attempt > 0) {
			if (num_balls > 0) {
				ball_data.radii_sq = (scaled.radii.array() + constraint_tol).square().matrix();
			}
			if (use_ineq) {
				relaxed_ineq_b = scaled_linear.ineq_b->array() + constraint_tol;
				ineq_data.rhs  = &relaxed_ineq_b;
			}
		}

		NloptHandle opt(NLOPT_LD_SLSQP, num_vars);
		nlopt_set_min_objective(opt.handle, projection_objective, nullptr);
		attach_slsqp_constraints_and_tolerances(
			opt.handle,
			num_balls,
			ball_data,
			projection_ball_mconstraint,
			use_ineq,
			ineq_data,
			projection_linear_mconstraint,
			use_eq,
			eq_data,
			projection_linear_mconstraint,
			ftol
		);

		double             min_obj = inf;
		const nlopt_result status  = nlopt_optimize(opt.handle, decision_vars.data(), &min_obj);
		last_status                = status;

		const Eigen::Map<const Eigen::VectorXd> candidate_u(decision_vars.data(), ambient_dim);
		if (status > 0 && is_feasible_point(
							  candidate_u,
							  scaled.centers,
							  scaled.radii,
							  scaled_linear,
							  SOLVER_TOL
						  )) {
			Eigen::VectorXd projected_point = target + scaled.scale * candidate_u;
			return {scaled.scale * candidate_u.norm(), std::move(projected_point)};
		}
		// Only skip Phase-I if `candidate_u` already satisfies the original
		// (unrelaxed) constraints within `std::min(constraint_tol, SOLVER_FEAS_TOL)`;
		// otherwise invoke Phase-I to either certify emptiness before any
		// Slater-relaxed retry or supply a certified feasible warm start.
		const double retry_feas_tol = std::min(constraint_tol, SOLVER_FEAS_TOL);
		if (is_feasible_point(
				candidate_u,
				scaled.centers,
				scaled.radii,
				scaled_linear,
				retry_feas_tol
			)) {
			warm_start = candidate_u;
		} else {
			const auto feasible_start =
				find_feasible_point_scaled(scaled.centers, scaled.radii, scaled_linear);
			if (!feasible_start.has_value()) {
				return {inf, std::nullopt};
			}
			warm_start = *feasible_start;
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

}  // namespace chalc::multiparameter
