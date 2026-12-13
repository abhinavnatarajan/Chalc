#pragma once

#include <Eigen/Core>
#include <optional>
#include <utility>

namespace chalc::multifiltration {

// Relative geometric tolerance for closed-form distance and feasibility pre-checks.
inline constexpr double SOLVER_GEOM_TOL = 1e-11;
// Feasibility tolerance (and negated squared-slack lower bound) in O(1)-rescaled coordinates.
inline constexpr double SOLVER_TOL = 1e-7;
// Initial SLSQP stopping tolerance; relaxed by 10x on each retry to avoid linesearch roundoff.
inline constexpr double SOLVER_FTOL = 1e-11;
// Maximum number of warm-started SLSQP retries after an unconverged solve attempt.
inline constexpr int SOLVER_MAX_RETRIES = 2;

// Non-owning view of optional linear equality (eq_a * y == eq_b) and linear inequality
// (ineq_a * y <= ineq_b) constraints in R^d. Null pointers indicate no constraints of that kind.
struct LinearConstraints {
	const Eigen::MatrixXd* eq_a   = nullptr;
	const Eigen::VectorXd* eq_b   = nullptr;
	const Eigen::MatrixXd* ineq_a = nullptr;
	const Eigen::VectorXd* ineq_b = nullptr;
};

// Check the necessary condition that every pair of closed Euclidean balls D(c_k, r_k) overlaps:
// ||c_i - c_j||_2 <= (r_i + r_j) * (1 + SOLVER_GEOM_TOL) for all i < j.
// `centers` has shape (d, m) and `radii` has length m.
[[nodiscard]]
auto pairwise_disks_compatible(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool;

// Compute a positive local characteristic length scale across shifted ball centers, radii,
// optional linear right-hand sides, and an optional extra point. Returns 1.0 if all inputs are
// zero or empty.
[[nodiscard]]
auto problem_scale(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear   = {},
	const Eigen::VectorXd*                   extra_pt = nullptr
) -> double;

// Return true iff `point` is finite and satisfies all ball constraints ||y - c_k||_2 <= r_k + tol,
// linear equalities |eq_a * y - eq_b| <= tol, and linear inequalities ineq_a * y <= ineq_b + tol.
[[nodiscard]]
auto is_feasible_point(
	const Eigen::Ref<const Eigen::VectorXd>& point,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear,
	double                                   tol
) -> bool;

// Find a witness point y in R^d lying in the intersection of closed balls D(c_k, r_k) and optional
// linear polyhedron P = {y : eq_a * y == eq_b, ineq_a * y <= ineq_b}, or std::nullopt if empty.
// Shifts and rescales the problem locally to O(1) before solving a convex squared-slack Phase-I
// program with NLopt LD_SLSQP. Throws std::invalid_argument on dimension mismatch and
// std::runtime_error if SLSQP fails to converge after SOLVER_MAX_RETRIES retries.
[[nodiscard]]
auto find_feasible_point_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> std::optional<Eigen::VectorXd>;

// Return true iff there exists y in R^d satisfying ||y - c_k||_2 <= r_k and the optional linear
// constraints in `linear`.
[[nodiscard]]
auto solve_ball_feasibility_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> bool;

// Compute the Euclidean projection of `target` onto the convex set
// K = {y in R^d : ||y - c_k||_2 <= r_k (forall k), eq_a * y == eq_b, ineq_a * y <= ineq_b}.
// Returns {min ||y - target||_2, y_opt}, or {+inf, std::nullopt} if K is empty.
// If `x0_hint` is non-null, uses it as the initial guess in the caller's coordinate frame.
// Throws std::invalid_argument on dimension mismatch and std::runtime_error if SLSQP fails to
// converge after SOLVER_MAX_RETRIES retries.
[[nodiscard]]
auto project_onto_ball_poly_nd_with_point(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear  = {},
	const Eigen::VectorXd*                   x0_hint = nullptr
) -> std::pair<double, std::optional<Eigen::VectorXd>>;

// Return min ||y - target||_2 over y in K, or +inf if K is empty.
[[nodiscard]]
auto project_onto_ball_poly_nd(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> double;

}  // namespace chalc::multifiltration
