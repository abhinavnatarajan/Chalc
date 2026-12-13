from __future__ import annotations

import numpy as np

def pairwise_disks_compatible(centers: np.ndarray, radii: np.ndarray) -> bool: ...
def problem_scale(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	extra_pt: np.ndarray | None = None,
) -> float: ...
def is_feasible_point(
	point: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	tol: float,
) -> bool: ...
def find_feasible_point_nd(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> np.ndarray | None: ...
def solve_ball_feasibility_nd(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> bool: ...
def project_onto_ball_poly_nd_with_point(
	target: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	x0_hint: np.ndarray | None = None,
) -> tuple[float, np.ndarray | None]: ...
def project_onto_ball_poly_nd(
	target: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> float: ...
