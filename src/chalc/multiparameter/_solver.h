#pragma once

#include <Eigen/Core>
#include <optional>
#include <utility>

namespace chalc::multiparameter {

// -----------------------------------------------------------------------------
// Tolerances for the convex ball-and-polyhedron feasibility / projection solver
// -----------------------------------------------------------------------------

// Relative geometric tolerance used in closed-form overlap pre-checks and
// cheap zero-SLSQP witness checks (such as testing the centroid or target
// directly before invoking the nonlinear optimizer).
inline constexpr double SOLVER_GEOM_TOL = 1e-11;

// Strict feasibility certification tolerance in locally shifted, O(1)-rescaled
// coordinates used by Phase-I (`find_feasible_point_scaled`) to decide whether
// the intersection K is non-empty. Chosen strictly tighter than the final
// SLSQP retry's constraint tolerance (`10 * SOLVER_FTOL * 10^SOLVER_MAX_RETRIES
// = 1e-8`) by a factor of 10 so that any witness accepted by Phase-I lies
// strictly inside SLSQP's constraint tolerance on the final retry (even after
// accounting for the factor of up to ~2 between unsquared distance violation
// and squared ball constraint violation in O(1)-scaled coordinates).
inline constexpr double SOLVER_FEAS_TOL = 1e-9;

// Post-convergence feasibility sanity tolerance in locally shifted, O(1)-rescaled
// coordinates for verifying iterates where NLopt SLSQP already converged
// (`status > 0`). Kept looser than the final SLSQP constraint tolerance (`1e-8`)
// because SLSQP enforces squared ball constraints `||u - c||^2 - r^2 <= ctol`
// whereas `is_feasible_point` checks unsquared Euclidean distance
// `||u - c|| - r <= tol`, which amplifies small-radius residuals by `1 / (2r)`.
// Also used as the negated lower bound on the Phase-I slack variable
// (`s >= -SOLVER_TOL`) so SLSQP terminates promptly once a strictly interior
// point is found instead of pushing `s` deeper below zero.
inline constexpr double SOLVER_TOL = 1e-7;

// Initial SLSQP stopping tolerance (`ftol_abs` and `xtol_rel`) on attempt 0.
// Relaxed by a factor of 10 on each retry so slightly ill-conditioned quadratic
// constraints do not trap SLSQP in linesearch roundoff limits.
inline constexpr double SOLVER_FTOL = 1e-11;

// Ratio between each SLSQP attempt's constraint tolerance and its stopping
// tolerance (`constraint_tol = SOLVER_CONSTRAINT_TOL_FACTOR * ftol`), giving a
// small margin for quadratic boundary linearization drift so `feasible_cur`
// turns true as objective and step size converge.
inline constexpr double SOLVER_CONSTRAINT_TOL_FACTOR = 10.0;

// Maximum number of warm-started SLSQP retries after an unconverged attempt.
inline constexpr int SOLVER_MAX_RETRIES = 2;

// Non-owning view of optional linear equality constraints (eq_a * y == eq_b)
// and linear inequality constraints (ineq_a * y <= ineq_b) in R^d.
// Setting a matrix/vector pair to nullptr indicates that no constraints of
// that type are present. All rows of `eq_a` and `ineq_a` are expected to be
// unit-normalized (or similarly scaled) so that `SOLVER_TOL` in rescaled
// coordinates corresponds uniformly to Euclidean distance.
struct LinearConstraints {
	const Eigen::MatrixXd* eq_a   = nullptr;
	const Eigen::VectorXd* eq_b   = nullptr;
	const Eigen::MatrixXd* ineq_a = nullptr;
	const Eigen::VectorXd* ineq_b = nullptr;
};

// Check the necessary pairwise overlap condition for a family of closed
// Euclidean balls D(c_k, r_k) in R^d:
//     ||c_i - c_j||_2 <= (r_i + r_j) * (1 + SOLVER_GEOM_TOL)   for all i < j.
//
// If any pair fails this inequality, the common intersection is guaranteed
// empty and callers can reject immediately without constructing a solver.
//
// Parameters:
//   centers: matrix of shape (ambient_dim, num_balls) whose k-th column is c_k.
//   radii:   vector of length `num_balls` containing the ball radii r_k.
//
// Throws std::invalid_argument if radii.size() != centers.cols().
[[nodiscard]]
auto pairwise_disks_compatible(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool;

// Compute a positive local characteristic length scale across shifted ball
// centers, ball radii, optional linear right-hand sides, and an optional extra
// point (such as a projection target).
//
// Used to normalize coordinates to O(1) before passing a problem to NLopt
// SLSQP, making every solver call invariant under uniform rescaling of the
// input point cloud. Returns 1.0 when all supplied inputs are empty or zero.
[[nodiscard]]
auto problem_scale(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear      = {},
	const Eigen::VectorXd*                   extra_point = nullptr
) -> double;

// Test whether `point` in R^d is finite and satisfies every ball and linear
// constraint within absolute tolerance `tol`:
//   - ||point - c_k||_2 <= r_k + tol              for all balls k,
//   - |(eq_a * point - eq_b)_i| <= tol            for all equality rows i,
//   - (ineq_a * point - ineq_b)_i <= tol          for all inequality rows i.
//
// Typically called in O(1)-rescaled coordinates with tol = SOLVER_GEOM_TOL
// (for fast exact witness acceptance) or tol = SOLVER_TOL (for post-SLSQP
// feasibility verification).
[[nodiscard]]
auto is_feasible_point(
	const Eigen::Ref<const Eigen::VectorXd>& point,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear,
	double                                   tol
) -> bool;

// Find a witness point y in R^d belonging to the convex intersection
//     K = ( \bigcap_k D(c_k, r_k) ) \cap { y : eq_a * y == eq_b, ineq_a * y <= ineq_b },
// or return std::nullopt if K is empty.
//
// Internally shifts coordinates to a local origin (centers.col(0)) and rescales
// by `problem_scale` to O(1), checks the centroid as a cheap witness, and then
// solves the convex Phase-I squared-slack program
//     min_{y in R^d, s >= -SOLVER_TOL}  s
//     s.t.  ||y - c_k||_2^2 - r_k^2 <= s,
//           ineq_a * y - ineq_b     <= s,
//           eq_a * y - eq_b         == 0
// with NLopt LD_SLSQP and up to SOLVER_MAX_RETRIES warm-started retries.
//
// Throws std::invalid_argument on dimension mismatch, and std::runtime_error
// if SLSQP fails to converge or certify infeasibility after all retries.
[[nodiscard]]
auto find_feasible_point_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> std::optional<Eigen::VectorXd>;

// Return true if and only if the convex intersection of closed Euclidean balls
// D(c_k, r_k) and optional linear constraints in `linear` is non-empty.
// Equivalent to `find_feasible_point_nd(centers, radii, linear).has_value()`.
[[nodiscard]]
auto solve_ball_feasibility_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> bool;

// Compute the Euclidean projection of `target` in R^d onto the convex set
//     K = { y in R^d : ||y - c_k||_2 <= r_k (for all k),
//                      eq_a * y == eq_b,  ineq_a * y <= ineq_b }.
//
// Shifts the origin to `target`, rescales to O(1), checks whether `target` is
// already feasible (returning {0.0, target} without invoking SLSQP), and
// otherwise minimizes 0.5 * ||u||_2^2 over the rescaled feasible set with
// NLopt LD_SLSQP. If an iterate fails feasibility, Phase-I is invoked to either
// certify that K is empty or supply a feasible warm start.
//
// Parameters:
//   target:  query point in R^d to project onto K.
//   centers: ball centers of shape (d, num_balls).
//   radii:   ball radii of length `num_balls`.
//   linear:  optional linear equality and inequality constraints defining P.
//   x0_hint: optional warm-start point in the caller's original coordinate frame.
//
// Returns {min ||y - target||_2, y_opt}, or {+inf, std::nullopt} if K is empty.
// Throws std::invalid_argument on dimension mismatch, and std::runtime_error
// if SLSQP fails to converge after SOLVER_MAX_RETRIES retries.
[[nodiscard]]
auto project_onto_ball_poly_nd_with_point(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear  = {},
	const Eigen::VectorXd*                   x0_hint = nullptr
) -> std::pair<double, std::optional<Eigen::VectorXd>>;

// Return the Euclidean distance min_{y in K} ||y - target||_2 from `target` to
// the ball-and-polyhedron intersection K, or +inf if K is empty.
[[nodiscard]]
auto project_onto_ball_poly_nd(
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const LinearConstraints&                 linear = {}
) -> double;

}  // namespace chalc::multiparameter
