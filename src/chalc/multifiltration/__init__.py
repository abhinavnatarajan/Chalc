r"""Multiparameter chromatic alpha, Delaunay--Čech, and Delaunay--Rips filtrations.

This package implements the continuous multiparameter filtrations defined in
Sections 2 and 4 of *Multiparameter Chromatic Filtrations* for a finite point cloud
:math:`X \subset \mathbb{R}^d` equipped with a colour assignment
:math:`\mu : X \to \{0, \dots, s - 1\}`:

* :class:`ChromaticAlphaMultifiltration`:
  :math:`\mathcal{A}_{\mathbf{r}}(X, \mu) =
  \mathrm{Nerve}\{D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})\}_{x \in X}`,
  where :math:`D(x, r)` is the closed Euclidean ball of radius :math:`r` centered at
  :math:`x`, :math:`X_c = \mu^{-1}(c)` is the subset of points of colour :math:`c`, and
  :math:`\mathrm{Vor}(x, X_c)` is the Voronoi cell of :math:`x` within :math:`X_c`.
* :class:`ChromaticDelCechMultifiltration`:
  :math:`\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
  \check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu)`,
  where :math:`\check{C}_{\mathbf{r}}(X, \mu) = \mathrm{Nerve}\{D(x, r_{\mu(x)})\}_{x \in X}`
  and :math:`\mathcal{A}_{\infty \mathbf{q}}(X, \mu)` restricts the boundary
  (:math:`r_c = 0` for some colour :math:`c`) to match the chromatic alpha complex.
* :class:`ChromaticDelRipsMultifiltration`:
  :math:`\mathrm{DelVR}_{\mathbf{r}}(X, \mu) =
  \mathrm{VR}^{\mathrm{rad}}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu)`,
  using the radius convention (matching :func:`chalc.chromatic.delaunay_rips`) in which an
  edge :math:`\{x, y\}` enters when :math:`\|x - y\|_2 \le r_{\mu(x)} + r_{\mu(y)}`.

Because polychromatic simplices have continuously multi-critical birth regions in
:math:`\mathbb{R}_{\ge 0}^s`, each filtration exposes two complementary interfaces:

1. **Exact continuous oracle:** :meth:`ChromaticMultifiltration.is_born`,
   :meth:`ChromaticMultifiltration.filtration_at`, and
   :meth:`ChromaticMultifiltration.slice_along_ray` evaluate membership at arbitrary
   parameter vectors :math:`\mathbf{r} \in \mathbb{R}^s` or along rays
   :math:`t \mapsto t\mathbf{q}`.
2. **Grid discretization for multiparameter persistence:**
   :meth:`ChromaticMultifiltration.to_multicritical_grid` extracts the exact
   Pareto-minimal critical birth corners on a finite coordinate grid, and
   :meth:`ChromaticMultifiltration.to_multipers` /
   :meth:`ChromaticMultifiltration.to_rivet_bifiltration` export directly to
   ``multipers`` (``kcritical=True`` ``SimplexTreeMulti``) or RIVET.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from typing import TYPE_CHECKING, Any

import numpy as np

from chalc import chromatic
from chalc.filtration import Filtration

if TYPE_CHECKING:
	from collections.abc import Callable, Iterable, Iterator, Sequence

	from numpy.typing import ArrayLike

__all__ = [
	"ChromaticAlphaMultifiltration",
	"ChromaticDelCechMultifiltration",
	"ChromaticDelRipsMultifiltration",
	"ChromaticMultifiltration",
]

# Relative geometric tolerance for closed-form distance and discriminant comparisons.
_TOL = 1e-11
# Relative determinant and Gram-matrix conditioning threshold for detecting near-degeneracy.
_DET_TOL = 1e-12
# Relative tolerance for 2D halfplane feasibility, tightness, and vertex deduplication.
_HP_TOL = 1e-9
# Relative singular-value cutoff used to determine numerical rank in SVD solves.
_RANK_TOL = 1e-10
# Positive floor used when computing characteristic local length scales to prevent division by zero.
_MIN_SCALE = 1e-30
# Feasibility tolerance (and negated squared-slack lower bound) in O(1)-rescaled SLSQP problems.
_SOLVER_TOL = 1e-7
# Initial SLSQP objective tolerance; relaxed by 10x on each retry to avoid linesearch roundoff.
_SOLVER_FTOL = 1e-11
# Maximum number of warm-started SLSQP retries after an unconverged solve attempt.
_SOLVER_MAX_RETRIES = 2
# SciPy SLSQP status code indicating "Inequality constraints incompatible" (infeasible).
_SLSQP_INCOMPATIBLE_STATUS = 4
# Safety cap when geometrically doubling the upper bracket for unbounded ray bisection.
_MAX_RAY_BOUND = 1e12

# Small integer dimension and cardinality constants used for fast-path dispatch.
_DIM_2D = 2
_DIM_3D = 3
_BIPARAM = 2
_EDGE_VERTS = 2
_TRI_VERTS = 3
_TET_VERTS = 4

# A (d, n) float64 array whose columns are n points in R^d.
type PointArray = np.ndarray[tuple[int, int], np.dtype[np.float64]]
# A 1D float64 vector (e.g., a point in R^d, a parameter vector in R^s, or a 1D grid axis).
type Vector = np.ndarray[tuple[int], np.dtype[np.float64]]
# Sorted tuple of integer vertex indices uniquely identifying a simplex in Del(X, mu).
type SimplexTuple = tuple[int, ...]


def _validate_points_and_colours(
	points: ArrayLike,
	colours: Sequence[int] | np.ndarray,
) -> tuple[PointArray, tuple[int, ...], np.ndarray[tuple[int], np.dtype[np.uint8]]]:
	"""Validate a coloured point cloud and remap colour labels to contiguous indices.

	The input colour labels may be arbitrary integers (for example ``[10, 20, 10]``).
	This helper sorts the distinct labels to obtain ``unique_colours`` and remaps every
	point's label into ``0, 1, ..., s - 1``, where ``s = len(unique_colours)`` is the
	number of filtration parameters.

	Args:
		points: Array-like of shape ``(d, n)`` whose columns are ``n`` points in
			Euclidean space of positive ambient dimension ``d``.
		colours: One-dimensional sequence or NumPy array of length ``n`` assigning an
			integer colour label to each point.

	Returns:
		A tuple ``(points_f64, unique_colours, canonical_colours)`` where:
		* ``points_f64`` is a ``float64`` array of shape ``(d, n)``.
		* ``unique_colours`` is the sorted tuple of distinct original colour labels.
		* ``canonical_colours`` is a ``uint8`` array of length ``n`` with entries in
			``0, ..., len(unique_colours) - 1``.

	Raises:
		ValueError: If ``points`` is not 2D, has zero ambient dimension, has zero points,
			or ``colours`` is not 1D of length ``points.shape[1]``.
	"""
	points_f64 = np.asarray(points, dtype=np.float64)
	if points_f64.ndim != _DIM_2D:
		msg = f"Expected 2D points array of shape (d, n), got shape {points_f64.shape}."
		raise ValueError(msg)
	if points_f64.shape[0] == 0:
		msg = "Ambient dimension of `points` must be positive."
		raise ValueError(msg)
	raw_colours = np.asarray(colours, dtype=np.int64)
	if raw_colours.ndim != 1 or raw_colours.shape[0] != points_f64.shape[1]:
		msg = "Length of `colours` must equal number of columns in `points`."
		raise ValueError(msg)

	unique_colours = tuple(int(label) for label in np.unique(raw_colours))
	if not unique_colours:
		msg = "Point cloud must be non-empty."
		raise ValueError(msg)
	label_to_param = {label: param_idx for param_idx, label in enumerate(unique_colours)}
	canonical_colours = np.array(
		[label_to_param[int(label)] for label in raw_colours],
		dtype=np.uint8,
	)
	return points_f64, unique_colours, canonical_colours


def _axis_has_zero(axis: Vector) -> bool:
	"""Test whether the coordinate ``0.0`` appears in a strictly increasing grid axis.

	Boundary rules for zero-radius parameters (:math:`r_c = 0`) only need to be
	evaluated on a grid discretization when ``0.0`` is an actual grid sample.

	Args:
		axis: Strictly increasing 1D ``float64`` array of grid coordinates.

	Returns:
		``True`` if ``0.0`` is an element of ``axis``, ``False`` otherwise.
	"""
	zero_idx = int(np.searchsorted(axis, 0.0, side="left"))
	return zero_idx < axis.shape[0] and float(axis[zero_idx]) == 0.0


def _circle_intersections_2d(
	center_0: Vector,
	radius_0: float,
	center_1: Vector,
	radius_1: float,
) -> list[Vector]:
	r"""Compute all intersection points of two circles in the Euclidean plane.

	Given circles :math:`S_0 = \partial D(c_0, r_0)` and
	:math:`S_1 = \partial D(c_1, r_1)` in :math:`\mathbb{R}^2`, computes the radical
	axis foot ``mid = c_0 + (a / d) * (c_1 - c_0)`` where
	``a = (r_0^2 - r_1^2 + d^2) / (2 d)`` and ``d = ||c_1 - c_0||_2``, and offsets
	perpendicularly by ``h = sqrt(r_0^2 - a^2)``.

	Args:
		center_0: Length-2 ``float64`` center of the first circle.
		radius_0: Non-negative radius of the first circle.
		center_1: Length-2 ``float64`` center of the second circle.
		radius_1: Non-negative radius of the second circle.

	Returns:
		A list of 0, 1 (tangent circles), or 2 (transversely intersecting circles)
		length-2 ``float64`` intersection points. Returns an empty list for concentric
		or disjoint circles, or when one circle lies strictly inside the other.
	"""
	center_diff = center_1 - center_0
	center_dist = float(np.hypot(center_diff[0], center_diff[1]))
	radius_sum = radius_0 + radius_1
	radius_diff = abs(radius_0 - radius_1)
	if center_dist <= _TOL * max(radius_sum, _MIN_SCALE):
		return []
	if center_dist > radius_sum * (1.0 + _TOL) or center_dist < radius_diff * (1.0 - _TOL):
		return []

	# Signed distance from center_0 along (center_1 - center_0) to the radical chord.
	chord_offset = (radius_0 * radius_0 - radius_1 * radius_1 + center_dist * center_dist) / (
		2.0 * center_dist
	)
	r0_sq = radius_0 * radius_0
	offset_sq = chord_offset * chord_offset
	half_chord_sq = r0_sq - offset_sq
	chord_mid = center_0 + (chord_offset / center_dist) * center_diff
	if half_chord_sq <= _TOL * max(r0_sq, offset_sq):
		return [chord_mid]

	half_chord = math.sqrt(half_chord_sq)
	perp_offset = np.array([-center_diff[1], center_diff[0]], dtype=np.float64) * (
		half_chord / center_dist
	)
	return [chord_mid + perp_offset, chord_mid - perp_offset]


def _pairwise_disks_compatible(centers: PointArray, radii: Vector) -> bool:
	r"""Check the necessary condition that every pair of closed Euclidean balls intersects.

	For a collection of closed balls :math:`D(c_k, r_k)` in :math:`\mathbb{R}^d`, a
	non-empty common intersection requires :math:`\|c_i - c_j\|_2 \le r_i + r_j` for
	every pair :math:`i < j`. Running this :math:`O(m^2 d)` check before invoking
	nonlinear optimization rejects disjoint ball configurations immediately.

	Args:
		centers: Array of shape ``(d, m)`` whose columns are the ``m`` ball centers.
		radii: Length-``m`` array of non-negative ball radii.

	Returns:
		``True`` if every pair of balls overlaps within relative tolerance ``_TOL``,
		``False`` if any pair is strictly disjoint.
	"""
	num_balls = centers.shape[1]
	for idx_i in range(num_balls):
		radius_i = float(radii[idx_i])
		for idx_j in range(idx_i + 1, num_balls):
			pair_dist = float(np.linalg.norm(centers[:, idx_i] - centers[:, idx_j]))
			if pair_dist > (radius_i + float(radii[idx_j])) * (1.0 + _TOL):
				return False
	return True


def _disk_candidates_2d(centers: PointArray, radii: Vector) -> Iterator[Vector]:
	r"""Yield all disk centers and pairwise circle-circle intersections in the plane.

	If a finite family of closed disks in :math:`\mathbb{R}^2` has non-empty
	intersection :math:`U`, then :math:`U` must contain either one of the disk centers
	(when the disk boundary is inactive because a disk is contained in all others) or a
	boundary intersection point of two circles (a corner of the circular-arc lens
	:math:`U`). Yielding all such points provides a finite exact witness set for 2D disk
	intersection tests.

	Args:
		centers: Array of shape ``(2, m)`` whose columns are the ``m`` disk centers.
		radii: Length-``m`` array of non-negative disk radii.

	Yields:
		Length-2 ``float64`` candidate witness points in :math:`\mathbb{R}^2`.
	"""
	num_disks = centers.shape[1]
	for idx_i in range(num_disks):
		yield centers[:, idx_i]
	for idx_i in range(num_disks):
		for idx_j in range(idx_i + 1, num_disks):
			yield from _circle_intersections_2d(
				centers[:, idx_i],
				float(radii[idx_i]),
				centers[:, idx_j],
				float(radii[idx_j]),
			)


def _problem_scale(
	centers: PointArray,
	radii: Vector,
	*,
	eq_b: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	extra_pt: Vector | None = None,
) -> float:
	"""Compute a positive characteristic length scale for local coordinate normalization.

	Used to rescale shifted geometric constraints (ball centers, ball radii, linear
	right-hand sides, and optional target point) to order :math:`O(1)` before solving
	with SLSQP or evaluating linear feasibility tolerances.

	Args:
		centers: Shifted ball centers of shape ``(d, m)`` (may have ``m == 0``).
		radii: Length-``m`` array of ball radii.
		eq_b: Optional 1D right-hand side vector for unit-normal equality constraints
			``eq_a @ y == eq_b``.
		ineq_b: Optional 1D right-hand side vector for unit-normal inequality constraints
			``ineq_a @ y <= ineq_b``.
		extra_pt: Optional length-``d`` point (such as a projection target) whose norm
			should also contribute to the characteristic scale.

	Returns:
		A strictly positive ``float`` equal to the maximum Euclidean norm or absolute
		value across all supplied quantities, falling back to ``1.0`` if all inputs are
		zero or empty.
	"""
	scale = 0.0
	if centers.shape[1] > 0:
		scale = max(scale, float(np.max(np.linalg.norm(centers, axis=0))))
	if radii.shape[0] > 0:
		scale = max(scale, float(np.max(np.abs(radii))))
	if eq_b is not None and eq_b.shape[0] > 0:
		scale = max(scale, float(np.max(np.abs(eq_b))))
	if ineq_b is not None and ineq_b.shape[0] > 0:
		scale = max(scale, float(np.max(np.abs(ineq_b))))
	if extra_pt is not None:
		scale = max(scale, float(np.linalg.norm(extra_pt)))
	return scale if scale > 0.0 else 1.0


def _build_slsqp_constraints(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None,
	eq_b: np.ndarray | None,
	ineq_a: np.ndarray | None,
	ineq_b: np.ndarray | None,
) -> list[dict[str, Any]]:
	r"""Construct SciPy SLSQP constraint dictionaries for squared-slack feasibility.

	The decision vector is ``x = (y, s)`` in :math:`\mathbb{R}^{d + 1}`, where
	``y = x[:-1]`` is a candidate point in :math:`\mathbb{R}^d` and ``s = x[-1]`` is a
	scalar squared-radius slack variable. Minimizing ``s`` subject to these constraints
	is globally convex:

	* Ball constraints: ``s + r_k^2 - ||y - c_k||_2^2 >= 0`` for each ball ``k``.
	* Linear equalities: ``eq_a @ y - eq_b == 0`` (if supplied).
	* Linear inequalities: ``ineq_b - ineq_a @ y >= 0`` (if supplied).

	Args:
		centers: Ball centers of shape ``(d, m)`` in locally scaled coordinates.
		radii: Length-``m`` array of non-negative ball radii in locally scaled units.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional equality right-hand side vector of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side vector of length ``q``.

	Returns:
		List of SciPy constraint dictionaries with analytic Jacobians ready for
		``scipy.optimize.minimize(..., method="SLSQP")``.
	"""
	ambient_dim = centers.shape[0]
	constraints: list[dict[str, Any]] = []
	for ball_idx in range(centers.shape[1]):
		center_k = centers[:, ball_idx]
		radius_k_sq = float(radii[ball_idx]) ** 2

		def _ball_con(
			decision_vec: Vector,
			ck: Vector = center_k,
			rk_sq: float = radius_k_sq,
		) -> float:
			# Enforce ||y - c_k||_2^2 <= r_k^2 + s for decision_vec = (y, s).
			diff = decision_vec[:-1] - ck
			return float(decision_vec[-1] + rk_sq - np.dot(diff, diff))

		def _ball_jac(decision_vec: Vector, ck: Vector = center_k) -> Vector:
			grad = np.empty(ambient_dim + 1, dtype=np.float64)
			grad[:-1] = -2.0 * (decision_vec[:-1] - ck)
			grad[-1] = 1.0
			return grad

		constraints.append({"type": "ineq", "fun": _ball_con, "jac": _ball_jac})

	if eq_a is not None and eq_b is not None and eq_a.shape[0] > 0:
		# Pad Jacobian with a zero column because linear equalities do not depend on slack s.
		eq_a_padded = np.hstack([eq_a, np.zeros((eq_a.shape[0], 1), dtype=np.float64)])
		constraints.append(
			{
				"type": "eq",
				"fun": lambda x, mat=eq_a, rhs=eq_b: mat @ x[:-1] - rhs,
				"jac": lambda _x, mat_pad=eq_a_padded: mat_pad,
			}
		)

	if ineq_a is not None and ineq_b is not None and ineq_a.shape[0] > 0:
		# SciPy inequality constraints require fun(x) >= 0, so encode ineq_b - ineq_a @ y >= 0.
		ineq_a_padded = np.hstack([-ineq_a, np.zeros((ineq_a.shape[0], 1), dtype=np.float64)])
		constraints.append(
			{
				"type": "ineq",
				"fun": lambda x, mat=ineq_a, rhs=ineq_b: rhs - mat @ x[:-1],
				"jac": lambda _x, mat_pad=ineq_a_padded: mat_pad,
			}
		)
	return constraints


def _is_feasible_point(
	point: Vector,
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None,
	eq_b: np.ndarray | None,
	ineq_a: np.ndarray | None,
	ineq_b: np.ndarray | None,
	tol: float,
) -> bool:
	"""Verify whether a candidate point satisfies all ball and linear constraints.

	This check operates in whatever coordinate scale the caller supplies (typically
	:math:`O(1)`-rescaled coordinates where ``tol`` is a dimensionless tolerance).

	Args:
		point: Candidate length-``d`` point ``y`` to test.
		centers: Ball centers of shape ``(d, m)`` (may have ``m == 0``).
		radii: Length-``m`` array of non-negative ball radii.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional equality right-hand side vector of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side vector of length ``q``.
		tol: Maximum permitted violation on ball radii, linear equalities, and linear
			inequalities.

	Returns:
		``True`` if ``point`` is finite and satisfies ``||y - c_k||_2 <= r_k + tol``,
		``|eq_a @ y - eq_b| <= tol``, and ``ineq_a @ y <= ineq_b + tol``; ``False``
		otherwise.
	"""
	if not np.all(np.isfinite(point)):
		return False
	if centers.shape[1] > 0 and np.any(
		np.linalg.norm(centers - point[:, None], axis=0) > radii + tol
	):
		return False
	if (
		eq_a is not None
		and eq_b is not None
		and eq_a.shape[0] > 0
		and np.any(np.abs(eq_a @ point - eq_b) > tol)
	):
		return False
	return not (
		ineq_a is not None
		and ineq_b is not None
		and ineq_a.shape[0] > 0
		and np.any(ineq_a @ point - ineq_b > tol)
	)


def _find_feasible_point_scaled(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> Vector | None:
	"""Find a feasible witness point in :math:`O(1)`-scaled coordinates using SLSQP.

	Solves the convex Phase-I problem of minimizing squared-radius slack ``s`` over
	``(y, s)`` with lower bound ``s >= -_SOLVER_TOL``, subject to
	``||y - c_k||_2^2 <= r_k^2 + s``, ``eq_a @ y == eq_b``, and ``ineq_a @ y <= ineq_b``.
	First checks the ball-center centroid ``y0`` in closed form to bypass SciPy whenever
	the centroid is already feasible. If SLSQP fails to converge on the initial call,
	retries up to ``_SOLVER_MAX_RETRIES`` times with progressively relaxed ``ftol``.

	Args:
		centers: Locally shifted and :math:`O(1)`-scaled ball centers of shape ``(d, m)``.
		radii: Length-``m`` array of :math:`O(1)`-scaled ball radii.
		eq_a: Optional unit-normal equality matrix of shape ``(p, d)``.
		eq_b: Optional :math:`O(1)`-scaled equality right-hand side of length ``p``.
		ineq_a: Optional unit-normal inequality matrix of shape ``(q, d)``.
		ineq_b: Optional :math:`O(1)`-scaled inequality right-hand side of length ``q``.

	Returns:
		A feasible length-``d`` point ``y`` in scaled coordinates if the intersection is
		non-empty, or ``None`` if infeasibility is certified.

	Raises:
		ImportError: If ``scipy`` is not installed.
		RuntimeError: If SLSQP fails to certify feasibility or infeasibility after all
			retries.
	"""
	# Cheap O(m d) witness check at the centroid of ball centers (or origin when m == 0).
	centroid = np.mean(centers, axis=1) if centers.shape[1] > 0 else np.zeros(centers.shape[0])
	if _is_feasible_point(
		centroid, centers, radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b, tol=_TOL
	):
		return centroid

	try:
		from scipy.optimize import minimize  # noqa: PLC0415  # pyrefly: ignore [missing-import]
	except ImportError as err:
		msg = "scipy is required for multiparameter geometric predicates in dimension >= 3."
		raise ImportError(msg) from err

	ambient_dim = centers.shape[0]
	# Bound slack s >= -_SOLVER_TOL so SLSQP stops early on any strictly interior witness.
	bounds = [(None, None)] * ambient_dim + [(-_SOLVER_TOL, None)]

	def objective_jac(_decision_vec: Vector) -> Vector:
		grad = np.zeros(ambient_dim + 1, dtype=np.float64)
		grad[-1] = 1.0
		return grad

	constraints = _build_slsqp_constraints(
		centers, radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
	)

	y_start = centroid.copy()
	last_res: Any = None
	for attempt in range(_SOLVER_MAX_RETRIES + 1):
		if centers.shape[1] > 0:
			# Pick initial slack slightly above the worst ball violation at y_start.
			max_sq_violation = float(
				np.max(np.sum((centers - y_start[:, None]) ** 2, axis=0) - radii**2)
			)
			slack_init = max(max_sq_violation + 1e-3, -_SOLVER_TOL)
		else:
			slack_init = 0.0
		initial_guess = np.concatenate([y_start, [slack_init]])
		res = minimize(
			lambda x: float(x[-1]),
			initial_guess,
			method="SLSQP",
			jac=objective_jac,
			bounds=bounds,
			constraints=constraints,
			options={"ftol": _SOLVER_FTOL * (10.0**attempt), "maxiter": 500},
		)
		last_res = res
		y_opt = res.x[:-1]
		if _is_feasible_point(
			y_opt,
			centers,
			radii,
			eq_a=eq_a,
			eq_b=eq_b,
			ineq_a=ineq_a,
			ineq_b=ineq_b,
			tol=_SOLVER_TOL,
		):
			return y_opt
		# Converged with positive minimum slack, or linear constraints are incompatible: empty set.
		if res.success or res.status == _SLSQP_INCOMPATIBLE_STATUS:
			return None
		if np.all(np.isfinite(y_opt)):
			y_start = y_opt.copy()
		elif centers.shape[1] > 0:
			y_start = centers[:, attempt % centers.shape[1]].copy()

	msg = (
		f"SLSQP feasibility solver failed to converge after {_SOLVER_MAX_RETRIES} retries "
		f"(status={last_res.status}: {last_res.message})."
	)
	raise RuntimeError(msg)


def _find_feasible_point_nd(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> Vector | None:
	r"""Find a point lying in the intersection of closed balls and a linear polyhedron.

	Given closed Euclidean balls :math:`D(c_k, r_k)` and an optional linear polyhedron
	:math:`P = \{y \in \mathbb{R}^d : E y = b,\; A y \le d\}`, shifts coordinates
	to a local origin, normalizes by the local length scale so SLSQP solves a
	scale-invariant :math:`O(1)` problem, and maps any returned witness back into the
	caller's coordinate frame.

	Args:
		centers: Array of shape ``(d, m)`` whose columns are the ``m`` ball centers.
		radii: Length-``m`` array of non-negative ball radii.
		eq_a: Optional equality constraint matrix ``E`` of shape ``(p, d)``.
		eq_b: Optional equality right-hand side ``b`` of length ``p``.
		ineq_a: Optional inequality constraint matrix ``A`` of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side ``d`` of length ``q``.

	Returns:
		A feasible length-``d`` witness point ``y`` in the caller's coordinate frame, or
		``None`` if the intersection is empty.
	"""
	if centers.shape[1] > 1 and not _pairwise_disks_compatible(centers, radii):
		return None

	origin = centers[:, 0] if centers.shape[1] > 0 else np.zeros(centers.shape[0], dtype=np.float64)
	shifted_centers = centers - origin[:, None] if centers.shape[1] > 0 else centers
	shifted_eq_b = (
		eq_b - eq_a @ origin
		if (eq_a is not None and eq_b is not None and eq_a.shape[0] > 0)
		else eq_b
	)
	shifted_ineq_b = (
		ineq_b - ineq_a @ origin
		if (ineq_a is not None and ineq_b is not None and ineq_a.shape[0] > 0)
		else ineq_b
	)
	scale = _problem_scale(shifted_centers, radii, eq_b=shifted_eq_b, ineq_b=shifted_ineq_b)
	scaled_centers = shifted_centers / scale
	scaled_radii = radii / scale
	scaled_eq_b = shifted_eq_b / scale if shifted_eq_b is not None else None
	scaled_ineq_b = shifted_ineq_b / scale if shifted_ineq_b is not None else None

	y_scaled = _find_feasible_point_scaled(
		scaled_centers,
		scaled_radii,
		eq_a=eq_a,
		eq_b=scaled_eq_b,
		ineq_a=ineq_a,
		ineq_b=scaled_ineq_b,
	)
	if y_scaled is None:
		return None
	return origin + scale * y_scaled


def _solve_ball_feasibility_nd(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> bool:
	r"""Test whether the intersection of closed balls and a linear polyhedron is non-empty.

	Args:
		centers: Array of shape ``(d, m)`` whose columns are the ``m`` ball centers.
		radii: Length-``m`` array of non-negative ball radii.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional equality right-hand side vector of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side vector of length ``q``.

	Returns:
		``True`` if there exists ``y`` in :math:`\mathbb{R}^d` satisfying
		``||y - centers[:, k]||_2 <= radii[k]`` for all ``k`` as well as the supplied
		linear equalities and inequalities; ``False`` otherwise.
	"""
	return (
		_find_feasible_point_nd(centers, radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b)
		is not None
	)


def _build_projection_constraints(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None,
	eq_b: np.ndarray | None,
	ineq_a: np.ndarray | None,
	ineq_b: np.ndarray | None,
) -> list[dict[str, Any]]:
	"""Build SLSQP constraints in ``y`` alone (without slack) for Euclidean projection.

	Encodes the convex feasible set defined by closed balls
	``r_k^2 - ||y - c_k||_2^2 >= 0``, linear equalities ``eq_a @ y - eq_b == 0``, and
	linear inequalities ``ineq_b - ineq_a @ y >= 0``.

	Args:
		centers: Ball centers of shape ``(d, m)`` in locally scaled coordinates.
		radii: Length-``m`` array of locally scaled ball radii.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional locally scaled equality right-hand side of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional locally scaled inequality right-hand side of length ``q``.

	Returns:
		List of SciPy SLSQP constraint dictionaries with analytic Jacobians.
	"""
	constraints: list[dict[str, Any]] = []
	for ball_idx in range(centers.shape[1]):
		center_k = centers[:, ball_idx]
		radius_k_sq = float(radii[ball_idx]) ** 2

		def _ball_con(y: Vector, ck: Vector = center_k, rk_sq: float = radius_k_sq) -> float:
			diff = y - ck
			return float(rk_sq - np.dot(diff, diff))

		def _ball_jac(y: Vector, ck: Vector = center_k) -> Vector:
			return -2.0 * (y - ck)

		constraints.append({"type": "ineq", "fun": _ball_con, "jac": _ball_jac})

	if eq_a is not None and eq_b is not None and eq_a.shape[0] > 0:
		constraints.append(
			{
				"type": "eq",
				"fun": lambda y, mat=eq_a, rhs=eq_b: mat @ y - rhs,
				"jac": lambda _y, mat=eq_a: mat,
			}
		)
	if ineq_a is not None and ineq_b is not None and ineq_a.shape[0] > 0:
		constraints.append(
			{
				"type": "ineq",
				"fun": lambda y, mat=ineq_a, rhs=ineq_b: rhs - mat @ y,
				"jac": lambda _y, mat=ineq_a: -mat,
			}
		)
	return constraints


def _scale_projection_problem(
	target: Vector,
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None,
	eq_b: np.ndarray | None,
	ineq_a: np.ndarray | None,
	ineq_b: np.ndarray | None,
) -> tuple[float, PointArray, Vector, np.ndarray | None, np.ndarray | None]:
	"""Translate coordinates to ``target`` and rescale by local length scale.

	After shifting by ``target`` and dividing by ``scale``, minimizing
	``0.5 * ||y - target||_2^2`` becomes minimizing ``0.5 * ||u||_2^2`` over an
	:math:`O(1)`-conditioned convex set.

	Args:
		target: Length-``d`` target point being projected.
		centers: Ball centers of shape ``(d, m)`` (may have ``m == 0``).
		radii: Length-``m`` array of ball radii.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional equality right-hand side of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side of length ``q``.

	Returns:
		A tuple ``(scale, scaled_centers, scaled_radii, scaled_eq_b, scaled_ineq_b)``.
	"""
	shifted_centers = centers - target[:, None] if centers.shape[1] > 0 else centers
	shifted_eq_b = (
		eq_b - eq_a @ target
		if (eq_a is not None and eq_b is not None and eq_a.shape[0] > 0)
		else eq_b
	)
	shifted_ineq_b = (
		ineq_b - ineq_a @ target
		if (ineq_a is not None and ineq_b is not None and ineq_a.shape[0] > 0)
		else ineq_b
	)
	scale = _problem_scale(shifted_centers, radii, eq_b=shifted_eq_b, ineq_b=shifted_ineq_b)
	scaled_centers = shifted_centers / scale
	scaled_radii = radii / scale
	scaled_eq_b = shifted_eq_b / scale if shifted_eq_b is not None else None
	scaled_ineq_b = shifted_ineq_b / scale if shifted_ineq_b is not None else None
	return scale, scaled_centers, scaled_radii, scaled_eq_b, scaled_ineq_b


def _project_onto_ball_poly_nd_with_point(
	target: Vector,
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	x0_hint: Vector | None = None,
) -> tuple[float, Vector | None]:
	r"""Compute the Euclidean projection of ``target`` onto a ball-polyhedron intersection.

	Solves the strictly convex quadratic program:

	.. math::

		\min_{y \in \mathbb{R}^d} \; \|y - \text{target}\|_2
		\qquad \text{s.t.} \quad
		\|y - c_k\|_2 \le r_k \; (\forall k), \quad
		E y = b, \quad A y \le d.

	If ``target`` is already feasible, returns ``(0.0, target.copy())`` without calling
	SciPy. Otherwise solves in :math:`O(1)`-rescaled coordinates with SLSQP; if an
	iterate is infeasible, runs Phase-I feasibility (:func:`_find_feasible_point_scaled`)
	either to certify emptiness or to supply a feasible warm-start for the next retry.

	Args:
		target: Length-``d`` point to project.
		centers: Ball centers ``c_k`` of shape ``(d, m)`` (may have ``m == 0`` for a pure
			linear polyhedron projection).
		radii: Length-``m`` array of non-negative ball radii ``r_k``.
		eq_a: Optional equality constraint matrix ``E`` of shape ``(p, d)``.
		eq_b: Optional equality right-hand side ``b`` of length ``p``.
		ineq_a: Optional inequality constraint matrix ``A`` of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side ``d`` of length ``q``.
		x0_hint: Optional length-``d`` warm-start point in the caller's coordinate frame
			(for example, the optimal projection from an adjacent grid radius).

	Returns:
		A pair ``(distance, y_opt)`` where ``distance`` is the minimum Euclidean distance
		and ``y_opt`` is the closest feasible point, or ``(math.inf, None)`` when the
		feasible set is empty.

	Raises:
		ImportError: If ``scipy`` is not installed.
		RuntimeError: If SLSQP fails to converge after ``_SOLVER_MAX_RETRIES`` retries.
	"""
	if centers.shape[1] > 1 and not _pairwise_disks_compatible(centers, radii):
		return math.inf, None

	origin = target
	scale, scaled_centers, scaled_radii, scaled_eq_b, scaled_ineq_b = _scale_projection_problem(
		origin, centers, radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
	)
	zero_pt = np.zeros(target.shape[0], dtype=np.float64)

	# Zero-SLSQP fast accept: target itself already lies in the feasible region.
	if _is_feasible_point(
		zero_pt,
		scaled_centers,
		scaled_radii,
		eq_a=eq_a,
		eq_b=scaled_eq_b,
		ineq_a=ineq_a,
		ineq_b=scaled_ineq_b,
		tol=_TOL,
	):
		return 0.0, target.copy()

	try:
		from scipy.optimize import minimize  # noqa: PLC0415  # pyrefly: ignore [missing-import]
	except ImportError as err:
		msg = "scipy is required for multiparameter geometric predicates in dimension >= 3."
		raise ImportError(msg) from err

	constraints = _build_projection_constraints(
		scaled_centers,
		scaled_radii,
		eq_a=eq_a,
		eq_b=scaled_eq_b,
		ineq_a=ineq_a,
		ineq_b=scaled_ineq_b,
	)

	def _obj(u_vec: Vector) -> float:
		return 0.5 * float(np.dot(u_vec, u_vec))

	def _jac(u_vec: Vector) -> Vector:
		return u_vec

	y_start = (
		(x0_hint - origin) / scale
		if x0_hint is not None
		else (np.mean(scaled_centers, axis=1) if scaled_centers.shape[1] > 0 else zero_pt.copy())
	)

	last_res: Any = None
	for attempt in range(_SOLVER_MAX_RETRIES + 1):
		res = minimize(
			_obj,
			y_start,
			method="SLSQP",
			jac=_jac,
			constraints=constraints,
			options={"ftol": _SOLVER_FTOL * (10.0**attempt), "maxiter": 500},
		)
		last_res = res
		is_feas = _is_feasible_point(
			res.x,
			scaled_centers,
			scaled_radii,
			eq_a=eq_a,
			eq_b=scaled_eq_b,
			ineq_a=ineq_a,
			ineq_b=scaled_ineq_b,
			tol=_SOLVER_TOL,
		)
		if res.success and is_feas:
			y_opt = origin + scale * res.x
			return float(scale * np.linalg.norm(res.x)), y_opt
		# If feasible but linesearch stopped early, retry from res.x with relaxed ftol;
		# if infeasible, run Phase-I either to prove emptiness or to obtain a feasible start.
		y_next = (
			res.x.copy()
			if is_feas
			else _find_feasible_point_scaled(
				scaled_centers,
				scaled_radii,
				eq_a=eq_a,
				eq_b=scaled_eq_b,
				ineq_a=ineq_a,
				ineq_b=scaled_ineq_b,
			)
		)
		if y_next is None:
			return math.inf, None
		y_start = y_next

	msg = (
		f"SLSQP projection failed to converge after {_SOLVER_MAX_RETRIES} retries "
		f"(status={last_res.status}: {last_res.message})."
	)
	raise RuntimeError(msg)


def _project_onto_ball_poly_nd(
	target: Vector,
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> float:
	"""Compute the minimum Euclidean distance from ``target`` to a ball-polyhedron set.

	Convenience wrapper around :func:`_project_onto_ball_poly_nd_with_point` that
	discards the optimal witness point and returns only the scalar distance.

	Args:
		target: Length-``d`` point to project.
		centers: Ball centers of shape ``(d, m)`` (may have ``m == 0``).
		radii: Length-``m`` array of non-negative ball radii.
		eq_a: Optional equality constraint matrix of shape ``(p, d)``.
		eq_b: Optional equality right-hand side of length ``p``.
		ineq_a: Optional inequality constraint matrix of shape ``(q, d)``.
		ineq_b: Optional inequality right-hand side of length ``q``.

	Returns:
		Minimum Euclidean distance from ``target`` to the intersection of the closed
		balls and linear polyhedron, or ``math.inf`` if the intersection is empty.
	"""
	dist, _ = _project_onto_ball_poly_nd_with_point(
		target,
		centers,
		radii,
		eq_a=eq_a,
		eq_b=eq_b,
		ineq_a=ineq_a,
		ineq_b=ineq_b,
	)
	return dist


def _first_true_left(
	predicate: Callable[[int], bool],
	lo_start: int,
	hi_max: int,
	*,
	hi_known_true: bool = False,
) -> int | None:
	r"""Find the smallest index where a monotone predicate becomes ``True``, scanning left-to-right.

	Assumes ``predicate(k)`` is monotone non-decreasing on the integer range
	``[lo_start, hi_max]`` (once ``True``, it remains ``True`` for all larger indices).
	Uses exponential (galloping) search starting from ``lo_start`` followed by binary
	search, requiring only :math:`O(\log(k^* - \text{lo\_start} + 1))` evaluations
	when the transition index :math:`k^*` lies close to ``lo_start``.

	Args:
		predicate: Monotone non-decreasing Boolean function on integers.
		lo_start: Inclusive lower end of the search interval.
		hi_max: Inclusive upper end of the search interval.
		hi_known_true: If ``True``, caller guarantees ``predicate(hi_max)`` is already
			known to hold, saving one evaluation at ``hi_max``.

	Returns:
		The smallest integer ``k`` in ``[lo_start, hi_max]`` satisfying ``predicate(k)``,
		or ``None`` if ``predicate`` is ``False`` on the entire interval.
	"""
	if lo_start > hi_max:
		return None
	if lo_start == hi_max:
		return lo_start if (hi_known_true or predicate(lo_start)) else None
	if predicate(lo_start):
		return lo_start

	# Gallop right with doubling steps until predicate(lo_idx) is False and predicate(hi_idx) True.
	lo_idx = lo_start
	step = 1
	while True:
		cand_idx = lo_idx + step
		if cand_idx >= hi_max:
			if not hi_known_true and not predicate(hi_max):
				return None
			hi_idx = hi_max
			break
		if predicate(cand_idx):
			hi_idx = cand_idx
			break
		lo_idx = cand_idx
		step *= 2

	while hi_idx - lo_idx > 1:
		mid_idx = (lo_idx + hi_idx) // 2
		if predicate(mid_idx):
			hi_idx = mid_idx
		else:
			lo_idx = mid_idx
	return hi_idx


def _first_true_right(
	predicate: Callable[[int], bool],
	lo_min: int,
	hi_known: int,
) -> int:
	r"""Find the smallest index where a monotone predicate is ``True``, scanning right-to-left.

	Assumes ``predicate(k)`` is monotone non-decreasing on ``[lo_min, hi_known]`` and
	that ``predicate(hi_known)`` is already known to be ``True``. Uses exponential
	(galloping) search leftward from ``hi_known`` followed by binary search, requiring
	only :math:`O(\log(\text{hi\_known} - k^* + 1))` evaluations when the transition
	:math:`k^*` is close to ``hi_known`` (such as along a 2D staircase walk).

	Args:
		predicate: Monotone non-decreasing Boolean function on integers.
		lo_min: Inclusive lower end of the search interval.
		hi_known: Inclusive upper end where ``predicate(hi_known)`` is guaranteed ``True``.

	Returns:
		The smallest integer ``k`` in ``[lo_min, hi_known]`` satisfying ``predicate(k)``.
	"""
	if hi_known <= lo_min:
		return lo_min

	# Gallop left with doubling steps until predicate(lo_idx) is False and predicate(hi_idx) True.
	hi_idx = hi_known
	step = 1
	while True:
		cand_idx = hi_idx - step
		if cand_idx <= lo_min:
			if predicate(lo_min):
				return lo_min
			lo_idx = lo_min
			break
		if not predicate(cand_idx):
			lo_idx = cand_idx
			break
		hi_idx = cand_idx
		step *= 2

	while hi_idx - lo_idx > 1:
		mid_idx = (lo_idx + hi_idx) // 2
		if predicate(mid_idx):
			hi_idx = mid_idx
		else:
			lo_idx = mid_idx
	return hi_idx


def _pareto_minimal(points: Iterable[tuple[int, ...]]) -> list[tuple[int, ...]]:
	"""Extract the incomparable coordinatewise-minimal elements of a set of integer tuples.

	A tuple ``a`` dominates ``b`` if ``a[k] <= b[k]`` for every coordinate ``k``.
	Sorting unique tuples lexicographically guarantees that any tuple dominating a
	candidate must appear earlier in the sorted order, so a single pass checking only
	against the already accepted minimal frontier suffices.

	Args:
		points: Iterable of equal-length integer coordinate tuples.

	Returns:
		Lexicographically sorted list of all Pareto-minimal tuples in ``points``.
	"""
	unique_pts = sorted(set(points))
	if not unique_pts:
		return []
	num_coords = len(unique_pts[0])
	frontier: list[tuple[int, ...]] = []
	for cand in unique_pts:
		if not any(all(prev[k] <= cand[k] for k in range(num_coords)) for prev in frontier):
			frontier.append(cand)
	return frontier


def _dominated_by_frontier(
	query_idx: tuple[int, ...],
	zero_frontier: list[tuple[int, ...]],
) -> bool:
	"""Check whether ``query_idx`` is coordinatewise dominated by any frontier tuple.

	Used during axis-elimination grid discretization
	(:meth:`ChromaticMultifiltration._grid_corners_drop_axis`):
	if an earlier grid point ``z`` in ``zero_frontier`` already achieved index ``0`` on
	the eliminated axis and ``z[k] <= query_idx[k]`` for every remaining axis ``k``,
	then ``(z, 0)`` dominates ``(query_idx, j)`` for every non-negative index ``j``.

	Args:
		query_idx: Tuple of grid indices over the non-eliminated axes.
		zero_frontier: List of previously discovered tuples that achieved index ``0`` on
			the eliminated axis.

	Returns:
		``True`` if some tuple in ``zero_frontier`` is coordinatewise ``<= query_idx``,
		``False`` otherwise.
	"""
	return any(
		all(z_coord <= q_coord for z_coord, q_coord in zip(z_pt, query_idx, strict=True))
		for z_pt in zero_frontier
	)


def _max_facet_birth(
	verts: SimplexTuple,
	prev_births: dict[SimplexTuple, float],
) -> float | None:
	"""Return the maximum birth time across all codimension-1 facets of a simplex.

	Because every filtration subcomplex is downward closed, a simplex cannot enter before
	all of its codimension-1 facets have entered. If any facet is absent from
	``prev_births``, the simplex itself cannot enter within the current ray bound.

	Args:
		verts: Sorted vertex tuple of a simplex of dimension ``d >= 1``.
		prev_births: Mapping from ``(d - 1)``-simplex vertex tuples to their finite birth
			times along the current ray.

	Returns:
		The maximum birth time over all ``len(verts)`` codimension-1 facets, or ``None``
		if at least one facet is absent from ``prev_births``.
	"""
	max_birth = 0.0
	for omit_pos in range(len(verts)):
		facet = verts[:omit_pos] + verts[omit_pos + 1 :]
		facet_birth = prev_births.get(facet)
		if facet_birth is None:
			return None
		max_birth = max(max_birth, facet_birth)
	return max_birth


def _intersect_staircases_2d(
	facet_corners: list[list[tuple[int, ...]]],
	num_axis_0: int,
	num_axis_1: int,
) -> list[tuple[int, ...]]:
	r"""Intersect 2D grid upper sets represented by sorted Pareto-minimal corner lists.

	Each element of ``facet_corners`` defines an upper set (staircase) on the finite
	2D grid ``{0, ..., num_axis_0 - 1} x {0, ..., num_axis_1 - 1}``. Representing each
	upper set as the step function ``j_min(i)`` (the smallest second-axis index present
	at first-axis index ``i``, or ``num_axis_1`` if absent), the intersection of the
	upper sets has step function ``max_f j_min_f(i)``, computed in
	:math:`O(k \cdot \text{num\_axis\_0})` integer operations for ``k`` facets.

	Args:
		facet_corners: Non-empty list of facet corner lists; each facet corner list must
			contain 2-tuples ``(i, j)`` sorted with strictly increasing ``i`` and
			strictly decreasing ``j``.
		num_axis_0: Length of the first grid axis.
		num_axis_1: Length of the second grid axis.

	Returns:
		Sorted list of Pareto-minimal ``(i, j)`` grid index corners generating the
		intersection of all facet upper sets.
	"""
	if not facet_corners or any(not corners for corners in facet_corners):
		return []
	# max_j[i] stores the minimum valid second-axis index at first-axis index i across all facets.
	max_j = [0] * num_axis_0
	for corners in facet_corners:
		first_i = corners[0][0]
		for idx_i in range(first_i):
			max_j[idx_i] = num_axis_1
		for corner_pos, (corner_i, corner_j) in enumerate(corners):
			next_i = corners[corner_pos + 1][0] if corner_pos + 1 < len(corners) else num_axis_0
			for idx_i in range(corner_i, next_i):
				max_j[idx_i] = max(max_j[idx_i], corner_j)

	result: list[tuple[int, ...]] = []
	prev_j = num_axis_1
	for idx_i in range(num_axis_0):
		cur_j = max_j[idx_i]
		if cur_j < prev_j:
			result.append((idx_i, cur_j))
			prev_j = cur_j
	return result


def _intersect_upper_sets_nd(
	facet_corners: list[list[tuple[int, ...]]],
) -> list[tuple[int, ...]]:
	r"""Intersect :math:`s`-parameter grid upper sets via coordinatewise joins.

	For two finitely generated upper sets :math:`\uparrow A` and :math:`\uparrow B` in
	:math:`\mathbb{Z}^s`, their intersection is generated by the pairwise coordinatewise
	maxima (joins) :math:`\{a \vee b : a \in A,\; b \in B\}`. Filtering to
	Pareto-minimal elements after each facet keeps the generator set minimal.

	Args:
		facet_corners: List of minimal generator lists, one per codimension-1 facet,
			where each generator is an ``s``-tuple of grid indices.

	Returns:
		Lexicographically sorted list of Pareto-minimal ``s``-tuples generating the
		intersection of all facet upper sets.
	"""
	if not facet_corners or any(not corners for corners in facet_corners):
		return []
	accumulated = facet_corners[0]
	num_params = len(accumulated[0])
	for corners in facet_corners[1:]:
		joins = [
			tuple(max(pt_a[k], pt_b[k]) for k in range(num_params))
			for pt_a in accumulated
			for pt_b in corners
		]
		accumulated = _pareto_minimal(joins)
		if not accumulated:
			return []
	return accumulated


def _corners_from_curve_2d(
	axis_0: Vector,
	axis_1: Vector,
	r1_threshold: Vector,
	r1_at_zero_r0: float,
	r0_at_zero_r1: float,
	*,
	swapped: bool = False,
) -> list[tuple[int, ...]]:
	r"""Snap a continuous 2-parameter threshold curve onto Pareto-minimal grid indices.

	Given a non-increasing threshold function :math:`r_1^*(r_0)` evaluated at every
	sample of ``axis_0`` (meaning the simplex is born on the interior :math:`r_0, r_1 > 0`
	whenever :math:`r_1 \ge r_1^*(r_0)`), maps each sample ``axis_0[i]`` to the
	smallest index ``j`` with ``axis_1[j] >= r1_threshold[i]``, enforces the exact
	zero-radius boundary conditions along ``axis_0 == 0`` and ``axis_1 == 0``, and
	extracts the Pareto-minimal staircase corners.

	Args:
		axis_0: Strictly increasing 1D array of grid coordinates for the swept parameter.
		axis_1: Strictly increasing 1D array of grid coordinates for the dependent
			parameter.
		r1_threshold: Length-``len(axis_0)`` array containing :math:`r_1^*(r_0)` for
			positive ``r_0`` (and ``math.inf`` where the simplex is not born for any
			finite ``r_1``).
		r1_at_zero_r0: Exact minimum value of ``r_1`` required when ``r_0 == 0.0``
			(``math.inf`` if the simplex never enters along ``r_0 == 0.0``).
		r0_at_zero_r1: Exact minimum value of ``r_0`` required when ``r_1 == 0.0``
			(``math.inf`` if the simplex never enters along ``r_1 == 0.0``).
		swapped: If ``True``, ``axis_0`` and ``axis_1`` were passed in reversed order
			relative to the caller's ``(c0, c1)`` convention, so output corners are
			transposed back to ``(j, i)`` and reversed to stay sorted by the first index.

	Returns:
		List of Pareto-minimal ``(i, j)`` integer index pairs sorted by increasing first
		coordinate.
	"""
	num_0 = axis_0.shape[0]
	num_1 = axis_1.shape[0]
	j_nonneg = int(np.searchsorted(axis_1, 0.0, side="left"))
	j_pos = int(np.searchsorted(axis_1, 0.0, side="right"))
	has_zero_axis_1 = j_nonneg < j_pos

	j_indices = np.searchsorted(axis_1, r1_threshold * (1.0 - _TOL), side="left")
	if has_zero_axis_1:
		# A threshold of 0.0 on the interior lands on axis_1 == 0.0; verify the exact
		# boundary Voronoi condition (r_0 >= r0_at_zero_r1) and bump to the first strictly
		# positive grid value if boundary membership does not hold.
		lands_on_zero_1 = (axis_0 > 0.0) & (j_indices == j_nonneg)
		if np.any(lands_on_zero_1):
			invalid_boundary = lands_on_zero_1 & (axis_0 * (1.0 + _TOL) < r0_at_zero_r1)
			j_indices = np.where(invalid_boundary, j_pos, j_indices)

	# Override the row axis_0 == 0.0 (when present on the grid) with the exact boundary birth.
	i_nonneg = int(np.searchsorted(axis_0, 0.0, side="left"))
	i_pos = int(np.searchsorted(axis_0, 0.0, side="right"))
	if i_nonneg < i_pos:
		if math.isfinite(r1_at_zero_r0):
			j_indices[i_nonneg] = int(
				np.searchsorted(axis_1, r1_at_zero_r0 * (1.0 - _TOL), side="left")
			)
		else:
			j_indices[i_nonneg] = num_1

	corners: list[tuple[int, ...]] = []
	prev_j = num_1
	for idx_i in range(num_0):
		cur_j = int(j_indices[idx_i])
		if cur_j < prev_j:
			corners.append((idx_i, cur_j))
			prev_j = cur_j
	if swapped:
		return [(idx_j, idx_i) for idx_i, idx_j in reversed(corners)]
	return corners


class ChromaticMultifiltration(ABC):
	r"""Abstract base class for multiparameter chromatic filtrations on ``Del(X, mu)``.

	Given a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` distinct colours, the underlying simplicial complex at infinite radii is
	the chromatic Delaunay triangulation :math:`\mathrm{Del}(X, \mu)`. Subclasses
	specialize the interior membership predicate (:meth:`_is_born_interior`) and optional
	closed-form fast paths for monochromatic radii, ray births, and grid curves, while
	inheriting boundary support (:math:`\mathcal{A}_{\infty \mathbf{q}}`), bottom-up
	Helly/flag facet reduction, ray slicing, grid discretization, and ``multipers``/RIVET
	export from this base class.
	"""

	def __init__(
		self,
		points: ArrayLike,
		colours: Sequence[int] | np.ndarray,
		*,
		_base_complex: Filtration | None = None,
	) -> None:
		r"""Construct the underlying chromatic Delaunay complex for ``(points, colours)``.

		Input colour labels are canonicalised to contiguous parameter indices
		``0, ..., num_parameters - 1`` ordered by ``sorted(set(colours))`` (preserved in
		:attr:`colour_values`).

		Args:
			points: Array of shape ``(d, n)`` whose columns are ``n`` distinct finite
				points in :math:`\mathbb{R}^d` with :math:`d \ge 1`.
			colours: Sequence or 1D NumPy array of length ``n`` assigning an integer
				colour label to each point.
			_base_complex: Internal hook allowing subclasses (such as
				:class:`ChromaticAlphaMultifiltration`) to supply a prebuilt chromatic
				Delaunay filtration and avoid running CGAL Delaunay twice.

		Raises:
			ValueError: If ``points`` is not 2D, has zero ambient dimension, is empty,
				contains duplicate or non-finite coordinates, or
				``len(colours) != points.shape[1]``.
		"""
		points_f64, unique_colours, canonical_colours = _validate_points_and_colours(
			points, colours
		)

		self._points: PointArray = points_f64
		self._colour_values: tuple[int, ...] = unique_colours
		self._colours: np.ndarray[tuple[int], np.dtype[np.uint8]] = canonical_colours
		self._num_parameters: int = len(unique_colours)
		# Vertex index arrays grouped by canonical colour c in {0, ..., s - 1}.
		self._indices_by_colour: list[np.ndarray[tuple[int], np.dtype[np.int64]]] = [
			np.flatnonzero(canonical_colours == col) for col in range(self._num_parameters)
		]
		# Lazily allocated (n, s) cache of min_{w in X_c} ||x_v - x_w||_2^2 for boundary checks.
		self._min_dist_sq_to_colour: np.ndarray | None = None

		# Underlying simplicial complex Alpha_infty(X, mu) = Del(X, mu).
		self._base_complex: Filtration = (
			chromatic.delaunay(points_f64, canonical_colours)
			if _base_complex is None
			else _base_complex
		)
		self._simplices_by_dim: list[list[SimplexTuple]] = [
			[] for _ in range(self._base_complex.dimension + 1)
		]
		for simplex in self._base_complex:
			self._simplices_by_dim[simplex.dimension].append(tuple(simplex.vertices))
		for dim_list in self._simplices_by_dim:
			dim_list.sort()

	@property
	def points(self) -> PointArray:
		r"""Point cloud array of shape ``(d, n)`` with columns in :math:`\mathbb{R}^d`."""
		return self._points

	@property
	def colours(self) -> np.ndarray[tuple[int], np.dtype[np.uint8]]:
		"""Canonicalised vertex colour indices in ``{0, ..., num_parameters - 1}``."""
		return self._colours

	@property
	def colour_values(self) -> tuple[int, ...]:
		"""Sorted original colour labels corresponding to parameter axes ``0, ..., s - 1``."""
		return self._colour_values

	@property
	def num_parameters(self) -> int:
		"""Number of distinct colours (filtration parameters)."""
		return self._num_parameters

	@property
	def dimension(self) -> int:
		"""Maximum simplex dimension of the underlying chromatic Delaunay complex."""
		return self._base_complex.dimension

	@property
	def base_complex(self) -> Filtration:
		r"""Underlying chromatic Delaunay triangulation :math:`\mathcal{A}_{\infty}(X, \mu)`."""
		return self._base_complex

	@property
	def simplices_by_dim(self) -> list[list[SimplexTuple]]:
		"""Sorted lists of canonical vertex tuples grouped by simplex dimension."""
		return self._simplices_by_dim

	def _validate_radii(self, radii: Sequence[float] | np.ndarray) -> Vector:
		"""Convert ``radii`` to a 1D ``float64`` vector of length ``num_parameters``."""
		radii_vec = np.asarray(radii, dtype=np.float64)
		if radii_vec.ndim != 1 or radii_vec.shape[0] != self._num_parameters:
			msg = f"Expected radii of length {self._num_parameters}, got shape {radii_vec.shape}."
			raise ValueError(msg)
		return radii_vec

	def _get_min_dist_sq_to_colour(self) -> np.ndarray:
		r"""Lazily compute the ``(n, s)`` matrix of minimum squared distances to each colour class.

		Entry ``(v, c)`` equals :math:`\min_{w \in X_c} \|x_v - x_w\|_2^2`. Coordinates
		are shifted by ``points[:, 0]`` before squaring to prevent far-from-origin
		cancellation, and vertices are processed in blocks of 256 to bound temporary
		memory.

		Returns:
			A ``float64`` array of shape ``(num_points, num_parameters)``.
		"""
		cached = self._min_dist_sq_to_colour
		if cached is not None:
			return cached
		num_points = self._points.shape[1]
		num_params = self._num_parameters
		anchor = self._points[:, 0]
		pts_shifted = self._points - anchor[:, None]
		min_d2 = np.empty((num_points, num_params), dtype=np.float64)
		block_size = 256
		for col in range(num_params):
			pts_col = pts_shifted[:, self._indices_by_colour[col]]
			for start in range(0, num_points, block_size):
				end = min(start + block_size, num_points)
				diffs = pts_shifted[:, start:end, None] - pts_col[:, None, :]
				min_d2[start:end, col] = np.min(np.sum(diffs * diffs, axis=0), axis=1)
		self._min_dist_sq_to_colour = min_d2
		return min_d2

	def _is_born_boundary(self, verts: SimplexTuple, radii: Vector) -> bool:
		r"""Evaluate exact boundary membership when at least one colour in ``verts`` has radius 0.

		Under the boundary convention :math:`\mathcal{A}_{\infty \mathbf{q}}(X, \mu)` from
		Section 4 of the paper, if :math:`r_{\mu(x_0)} = 0` for some :math:`x_0 \in \sigma`,
		then :math:`D(x_0, 0) = \{x_0\}`, so :math:`y = x_0` is the only possible witness
		point. Because all input points are spatially distinct, :math:`x_0` must be the
		unique zero-radius vertex of :math:`\sigma` and must satisfy
		:math:`x_0 \in D(x_v, r_{\mu(v)}) \cap \mathrm{Vor}(x_v, X_{\mu(v)})` for every
		other vertex :math:`v \in \sigma`.

		Args:
			verts: Sorted vertex tuple of a simplex with ``len(verts) >= 2``.
			radii: Non-negative parameter vector of length ``num_parameters`` with at least
				one zero entry among the colours present in ``verts``.

		Returns:
			``True`` if the simplex is born at ``radii``, ``False`` otherwise.
		"""
		zero_verts = [v for v in verts if radii[self._colours[v]] == 0.0]
		if len(zero_verts) != 1:
			return False
		zero_vert = zero_verts[0]
		zero_pt = self._points[:, zero_vert]
		min_d2 = self._get_min_dist_sq_to_colour()
		for vert in verts:
			if vert == zero_vert:
				continue
			col = int(self._colours[vert])
			dist_to_zero = float(np.linalg.norm(self._points[:, vert] - zero_pt))
			if dist_to_zero > float(radii[col]) * (1.0 + _TOL):
				return False
			# Voronoi check: zero_pt lies in Vor(x_vert, X_col) iff ||x_vert - zero_pt|| is minimal
			# among all points of colour col.
			if dist_to_zero > math.sqrt(float(min_d2[zero_vert, col])) * (1.0 + _TOL):
				return False
		return True

	@abstractmethod
	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Test membership for a simplex of size ``>= 2`` when all its colour radii are positive.

		Args:
			verts: Sorted vertex tuple of a simplex in :attr:`base_complex` with
				``len(verts) >= 2``.
			radii: Parameter vector of length ``num_parameters`` whose entries at every
				colour present in ``verts`` are strictly positive.

		Returns:
			``True`` if the simplex is present in the filtration at ``radii``, ``False``
			otherwise.
		"""

	def _is_born_unchecked(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Evaluate membership for a simplex known to belong to :attr:`base_complex`.

		Skips radii shape validation, vertex sorting, and C++ hash-trie membership checks
		for use inside hot internal loops.

		Args:
			verts: Sorted vertex tuple drawn from :attr:`simplices_by_dim`.
			radii: Validated ``float64`` parameter vector of length ``num_parameters``.

		Returns:
			``True`` if ``verts`` is born at ``radii``, ``False`` otherwise.
		"""
		has_zero = False
		for vert in verts:
			radius_val = float(radii[self._colours[vert]])
			if radius_val < 0.0:
				return False
			if radius_val == 0.0:
				has_zero = True
		if len(verts) == 1:
			return True
		if has_zero:
			return self._is_born_boundary(verts, radii)
		return self._is_born_interior(verts, radii)

	def is_born(self, simplex: Sequence[int], radii: Sequence[float] | np.ndarray) -> bool:
		r"""Check whether ``simplex`` is present in the filtration at parameter ``radii``.

		Args:
			simplex: Vertex indices of a candidate simplex.
			radii: Parameter vector :math:`\mathbf{r} \in \mathbb{R}^s` ordered by
				canonical colour index (matching :attr:`colour_values`).

		Returns:
			``True`` if ``simplex`` belongs to :attr:`base_complex` and is born by
			parameter ``radii``, ``False`` otherwise.

		Raises:
			ValueError: If ``radii`` does not have length :attr:`num_parameters`.
		"""
		radii_vec = self._validate_radii(radii)
		verts = tuple(sorted(int(v) for v in simplex))
		if not verts or verts not in self._base_complex:
			return False
		return self._is_born_unchecked(verts, radii_vec)

	@property
	def _facet_determined_above_dim(self) -> int:
		r"""Simplex dimension above which membership is determined purely by codimension-1 facets.

		By Helly's theorem in :math:`\mathbb{R}^d`, this equals the ambient dimension
		``d`` for convex-nerve filtrations (Chromatic Alpha and Chromatic Delaunay--Čech).
		Flag filtrations (Chromatic Delaunay--Rips) override this property to ``1``.
		"""
		return self._points.shape[0]

	def filtration_at(self, radii: Sequence[float] | np.ndarray) -> Filtration:
		"""Return the simplicial complex at non-negative parameter ``radii`` as a ``Filtration``.

		Vertex colours on the returned ``Filtration`` are set to canonicalised parameter
		indices ``0, ..., num_parameters - 1`` (matching :attr:`colours`, where index
		``k`` corresponds to the original input colour ``colour_values[k]``). Filtration
		values of all present simplices are set to ``0.0`` so the result can be passed
		directly to :func:`chalc.plotting.draw_filtration`.

		Args:
			radii: Non-negative parameter vector of length :attr:`num_parameters`.

		Returns:
			A :class:`chalc.filtration.Filtration` containing all simplices born at
			``radii``.

		Raises:
			ValueError: If ``radii`` has wrong length or contains any negative entry.
		"""
		radii_vec = self._validate_radii(radii)
		if bool(np.any(radii_vec < 0.0)):
			msg = "Radii must be non-negative for `filtration_at`."
			raise ValueError(msg)
		num_points = self._points.shape[1]
		facet_dim = self._facet_determined_above_dim
		subcomplex = Filtration(num_points, max(0, self.dimension))
		for vert in range(num_points):
			subcomplex.get_simplex(0, vert).set_colour(int(self._colours[vert]))

		prev_born: set[SimplexTuple] = {(vert,) for vert in range(num_points)}
		for dim in range(1, self.dimension + 1):
			cur_born: set[SimplexTuple] = set()
			if dim > facet_dim:
				# By Helly's theorem (dim > ambient_dim) or flag property (dim > 1 for DelRips),
				# a simplex of dimension > facet_dim is born iff all codim-1 facets are born.
				for verts in self._simplices_by_dim[dim]:
					if all(verts[:k] + verts[k + 1 :] in prev_born for k in range(len(verts))):
						subcomplex.add_simplex(verts, 0.0)
						cur_born.add(verts)
			else:
				for verts in self._simplices_by_dim[dim]:
					# Downward closure: skip any simplex whose codim-1 facet is missing.
					if dim >= _DIM_2D and not all(
						verts[:k] + verts[k + 1 :] in prev_born for k in range(len(verts))
					):
						continue
					if self._is_born_unchecked(verts, radii_vec):
						subcomplex.add_simplex(verts, 0.0)
						cur_born.add(verts)
			prev_born = cur_born
		subcomplex.propagate_colours()
		return subcomplex

	def _ray_birth_boundary(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
		zero_dir_verts: list[int],
	) -> float | None:
		r"""Compute the exact birth time along a boundary ray where some :math:`q_c = 0`.

		Along the ray :math:`\mathbf{r}(t) = t \mathbf{q}`, any vertex ``v`` with
		``ray_dir[colour(v)] == 0.0`` always has radius 0. Because all input points are
		spatially distinct, ``verts`` can only enter along ``ray_dir`` when a unique
		vertex ``v0`` has zero ray speed and lies in :math:`\mathrm{Vor}(x_v, X_{\mu(v)})`
		for every other vertex ``v`` in ``verts``. In that case the exact birth time is
		:math:`\max_{v \ne v_0} \|x_v - x_{v_0}\|_2 / q_{\mu(v)}`.

		Args:
			verts: Sorted vertex tuple of a simplex with ``len(verts) >= 2``.
			ray_dir: Non-negative, non-zero ray direction vector of length ``num_parameters``.
			zero_dir_verts: Non-empty list of vertices in ``verts`` whose colour has
				``ray_dir[colour] == 0.0``.

		Returns:
			Exact non-negative birth time along ``ray_dir``, or ``None`` if the simplex
			never enters along ``ray_dir``.
		"""
		if len(zero_dir_verts) != 1:
			return None
		zero_vert = zero_dir_verts[0]
		zero_pt = self._points[:, zero_vert]
		min_d2 = self._get_min_dist_sq_to_colour()
		birth_time = 0.0
		for vert in verts:
			if vert == zero_vert:
				continue
			col = int(self._colours[vert])
			dist_to_zero = float(np.linalg.norm(self._points[:, vert] - zero_pt))
			if dist_to_zero > math.sqrt(float(min_d2[zero_vert, col])) * (1.0 + _TOL):
				return None
			if ray_dir[col] > 0.0:
				birth_time = max(birth_time, dist_to_zero / float(ray_dir[col]))
		return birth_time

	def _closed_form_ray_birth_interior(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
	) -> float | None:
		r"""Return an exact closed-form birth time along an interior ray if available.

		On a monochromatic simplex of colour ``c``, membership at :math:`t \mathbf{q}`
		depends solely on :math:`t q_c \ge R_{\mathrm{mono}}(\sigma)`, giving the exact
		birth time :math:`t^* = R_{\mathrm{mono}}(\sigma) / q_c`. Subclasses may extend
		this hook with additional closed-form cases (such as bichromatic edges in
		Delaunay--Čech or zero-dimensional Voronoi polyhedra in Alpha).

		Args:
			verts: Sorted vertex tuple of a simplex with ``len(verts) >= 2``.
			ray_dir: Ray direction vector whose entries at every colour present in
				``verts`` are strictly positive.

		Returns:
			Exact birth time along ``ray_dir`` if a closed-form formula applies,
			``math.inf`` if the simplex is provably never born along ``ray_dir``, or
			``None`` to fall back to binary search.
		"""
		first_col = int(self._colours[verts[0]])
		if all(int(self._colours[v]) == first_col for v in verts[1:]):
			try:
				mono_radius = self._get_mono_radius(verts)
			except NotImplementedError:
				return None
			if mono_radius is not None:
				return mono_radius / float(ray_dir[first_col])
		return None

	def _ray_birth_interior(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
		t_bound: float,
		*,
		lo_bound: float = 0.0,
		expand: bool,
		tol: float,
	) -> float | None:
		r"""Compute birth time along an interior ray where all present :math:`q_{\mu(v)} > 0`.

		First attempts :meth:`_closed_form_ray_birth_interior`; otherwise bisects on
		``[lo_bound, hi]`` after testing whether the simplex is already born at
		``lo_bound`` (the maximum birth time of its codimension-1 facets).

		Args:
			verts: Sorted vertex tuple of a simplex with ``len(verts) >= 2``.
			ray_dir: Ray direction vector positive on all colours present in ``verts``.
			t_bound: Initial upper bracket for binary search (or hard cutoff when
				``expand`` is ``False``).
			lo_bound: Known non-negative lower bound on birth time (from facets).
			expand: If ``True``, double the upper bracket up to ``_MAX_RAY_BOUND`` when
				the simplex is not yet born at ``t_bound``.
			tol: Stopping width for binary search.

		Returns:
			Birth time along ``ray_dir``, or ``None`` if the simplex is not born within
			the search bound.
		"""
		exact_birth = self._closed_form_ray_birth_interior(verts, ray_dir)
		if exact_birth is not None:
			if not math.isfinite(exact_birth) or (
				not expand and exact_birth > t_bound * (1.0 + _TOL)
			):
				return None
			return max(lo_bound, exact_birth)

		lo_t = max(0.0, lo_bound)
		if not expand and lo_t > t_bound * (1.0 + _TOL):
			return None
		# Many simplices (e.g. obtuse triangles) enter immediately with their latest facet.
		if self._is_born_unchecked(verts, lo_t * ray_dir):
			return lo_t

		hi_t = max(t_bound, lo_t)
		is_born_at_hi = self._is_born_unchecked(verts, hi_t * ray_dir)
		while expand and not is_born_at_hi and hi_t < _MAX_RAY_BOUND:
			# In chromatic alpha complexes, circumradii of skinny simplices can exceed
			# the point-cloud bounding-box diameter.
			hi_t = max(hi_t * 2.0, 1.0)
			is_born_at_hi = self._is_born_unchecked(verts, hi_t * ray_dir)
		if not is_born_at_hi:
			return None
		while hi_t - lo_t > tol:
			mid_t = 0.5 * (lo_t + hi_t)
			if self._is_born_unchecked(verts, mid_t * ray_dir):
				hi_t = mid_t
			else:
				lo_t = mid_t
		return hi_t

	def _infer_ray_bound(self, ray_dir: Vector) -> float:
		"""Estimate an :math:`O(d n)` initial upper bracket along ``ray_dir``.

		Uses the axis-aligned bounding-box diagonal of the point cloud divided by the
		smallest positive coordinate of ``ray_dir`` (with a 10% safety factor).

		Args:
			ray_dir: Non-negative, non-zero ray direction vector of length ``num_parameters``.

		Returns:
			Positive initial upper bound for ray bisection.
		"""
		if self._points.shape[1] <= 1:
			return 1.0
		bbox_diag = float(np.linalg.norm(np.ptp(self._points, axis=1)))
		min_pos_speed = float(np.min(ray_dir[ray_dir > 0.0]))
		return max(1.0, (bbox_diag / min_pos_speed) * 1.1)

	def _ray_birth(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
		t_bound: float,
		*,
		lo_bound: float = 0.0,
		t_max: float | None,
		tol: float,
	) -> float | None:
		"""Dispatch boundary vs. interior ray birth computation for a single simplex."""
		zero_dir_verts = [v for v in verts if ray_dir[self._colours[v]] == 0.0]
		if zero_dir_verts:
			birth_time = self._ray_birth_boundary(verts, ray_dir, zero_dir_verts)
			if birth_time is None or (t_max is not None and birth_time > t_bound * (1.0 + _TOL)):
				return None
			return max(lo_bound, birth_time)
		return self._ray_birth_interior(
			verts, ray_dir, t_bound, lo_bound=lo_bound, expand=(t_max is None), tol=tol
		)

	def slice_along_ray(
		self,
		direction: Sequence[float] | np.ndarray,
		*,
		t_max: float | None = None,
		tol: float = 1e-10,
	) -> Filtration:
		r"""Compute the 1-parameter slice :math:`t \mapsto K_{t \mathbf{q}}` along ``direction``.

		Vertex colours on the returned ``Filtration`` use canonicalised parameter indices
		``0, ..., num_parameters - 1`` (matching :attr:`colours`, where index ``k``
		corresponds to the original input colour ``colour_values[k]``).

		Args:
			direction: Non-negative, non-zero ray direction
				:math:`\mathbf{q} \in \mathbb{R}_{\ge 0}^s`.
			t_max: Optional non-negative cutoff for birth times. If ``None``, all
				simplices that eventually enter along ``direction`` are included.
			tol: Binary-search tolerance for non-closed-form simplex birth times.

		Returns:
			A 1-parameter :class:`chalc.filtration.Filtration` recording the birth time
			of every simplex that enters along ``direction`` (up to ``t_max`` if given).

		Raises:
			ValueError: If ``direction`` has wrong length, has any negative entry, is the
				zero vector, or ``t_max < 0``.
		"""
		ray_dir = self._validate_radii(direction)
		if np.any(ray_dir < 0.0) or float(np.max(ray_dir)) <= 0.0:
			msg = "Ray direction must be non-negative and non-zero."
			raise ValueError(msg)
		if t_max is not None and t_max < 0.0:
			msg = "`t_max` must be non-negative."
			raise ValueError(msg)
		num_points = self._points.shape[1]
		t_bound = self._infer_ray_bound(ray_dir) if t_max is None else float(t_max)

		sliced = Filtration(num_points, max(0, self.dimension))
		for vert in range(num_points):
			sliced.get_simplex(0, vert).set_colour(int(self._colours[vert]))

		facet_dim = self._facet_determined_above_dim
		prev_births: dict[SimplexTuple, float] = {(vert,): 0.0 for vert in range(num_points)}
		for dim in range(1, self.dimension + 1):
			cur_births: dict[SimplexTuple, float] = {}
			for verts in self._simplices_by_dim[dim]:
				lo_birth = 0.0
				if dim >= _DIM_2D or dim > facet_dim:
					facet_max = _max_facet_birth(verts, prev_births)
					if facet_max is None:
						continue
					lo_birth = facet_max
				# By Helly's theorem (dim > ambient_dim) or flag property (dim > 1 for DelRips),
				# birth(sigma) equals the maximum birth time of its codimension-1 facets.
				birth_time = (
					lo_birth
					if dim > facet_dim
					else self._ray_birth(
						verts, ray_dir, t_bound, lo_bound=lo_birth, t_max=t_max, tol=tol
					)
				)
				if birth_time is not None:
					sliced.add_simplex(verts, birth_time)
					cur_births[verts] = birth_time
			prev_births = cur_births
		sliced.propagate_colours()
		return sliced

	def _boundary_min_other_radius(self, verts: SimplexTuple, zero_colour: int) -> float:
		r"""Return the minimum radius on the remaining colour when ``r[zero_colour] == 0``.

		Applies to 2-colour simplices when one colour parameter is pinned to ``0.0``.
		Membership requires a unique vertex ``v0`` of ``zero_colour`` in ``verts`` such
		that :math:`x_{v_0} \in \mathrm{Vor}(x_v, X_{\mu(v)})` for every other vertex
		``v`` in ``verts``; the minimum radius on the non-zero colour is then
		:math:`\max_{v \ne v_0} \|x_v - x_{v_0}\|_2`.

		Args:
			verts: Sorted vertex tuple of a 2-colour simplex.
			zero_colour: Canonical colour index whose radius is held at ``0.0``.

		Returns:
			Minimum radius required for the other colour, or ``math.inf`` if ``verts``
			cannot enter along ``r[zero_colour] == 0.0``.
		"""
		zero_verts = [v for v in verts if int(self._colours[v]) == zero_colour]
		if len(zero_verts) != 1:
			return math.inf
		zero_vert = zero_verts[0]
		zero_pt = self._points[:, zero_vert]
		min_d2 = self._get_min_dist_sq_to_colour()
		min_other = 0.0
		for vert in verts:
			if vert == zero_vert:
				continue
			col = int(self._colours[vert])
			dist_to_zero = float(np.linalg.norm(self._points[:, vert] - zero_pt))
			if dist_to_zero > math.sqrt(float(min_d2[zero_vert, col])) * (1.0 + _TOL):
				return math.inf
			if col != zero_colour:
				min_other = max(min_other, dist_to_zero)
		return min_other

	def _get_mono_radius(self, verts: SimplexTuple) -> float | None:
		"""Return the precomputed 1-parameter birth radius of a monochromatic simplex.

		Subclasses with precomputed monochromatic radii override this method; the base
		implementation raises :exc:`NotImplementedError` so callers fall back cleanly to
		generic binary search without masking missing implementations.

		Args:
			verts: Sorted vertex tuple of a monochromatic simplex with ``len(verts) >= 2``.

		Returns:
			The exact 1-parameter birth radius, or ``None`` if ``verts`` is not
			monochromatic.

		Raises:
			NotImplementedError: Always raised on the base class.
		"""
		msg = f"{type(self).__name__} does not implement `_get_mono_radius`."
		raise NotImplementedError(msg)

	def _pick_drop_colour(
		self,
		verts: SimplexTuple,  # noqa: ARG002
		present: list[int],  # noqa: ARG002
		axes: list[Vector],  # noqa: ARG002
	) -> int | None:
		"""Choose a present colour axis to eliminate via exact projection/distance, or ``None``.

		Subclasses override this method to drop one colour axis during ``s >= 3`` grid
		discretization whenever exact minimum-radius evaluation (:meth:`_min_radius_for_colour`)
		is available for that colour.

		Args:
			verts: Sorted vertex tuple of the simplex being discretized.
			present: Sorted list of canonical colour indices occurring in ``verts``.
			axes: Full list of ``num_parameters`` grid coordinate arrays.

		Returns:
			Canonical colour index to eliminate, or ``None`` to use brute-force grid
			enumeration over ``present``.
		"""
		return None

	def _min_radius_for_colour(
		self,
		verts: SimplexTuple,
		target_col: int,
		other_radii: dict[int, float],
	) -> float:
		"""Compute the minimum radius on ``target_col`` needed for ``verts`` to be born.

		Subclasses that support axis elimination override this method; the base
		implementation raises :exc:`NotImplementedError` so callers fall back to binary
		search along the dropped grid axis.

		Args:
			verts: Sorted vertex tuple of a simplex.
			target_col: Canonical colour index whose minimum radius is requested.
			other_radii: Mapping from every other colour present in ``verts`` to a
				strictly positive radius value.

		Returns:
			Minimum non-negative radius for ``target_col``, or ``math.inf`` if no finite
			radius makes ``verts`` born given ``other_radii``.

		Raises:
			NotImplementedError: Always raised on the base class.
		"""
		msg = f"{type(self).__name__} does not implement `_min_radius_for_colour`."
		raise NotImplementedError(msg)

	def _grid_corners_pair_generic(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract 2D Pareto-minimal birth indices via a galloping + binary-search staircase walk.

		Walks the monotone boundary separating absent and born points on the 2D subgrid
		``axis_0 x axis_1`` (with all other parameter entries pinned to ``0.0``). Uses
		:func:`_first_true_left` and :func:`_first_true_right` so each step along a
		45-degree diagonal takes one probe and long flat jumps take logarithmic probes.

		Args:
			verts: Sorted vertex tuple of a 2-colour simplex.
			col_0: First canonical colour index present in ``verts``.
			col_1: Second canonical colour index present in ``verts``.
			axis_0: Strictly increasing 1D grid coordinates for ``col_0``.
			axis_1: Strictly increasing 1D grid coordinates for ``col_1``.

		Returns:
			List of Pareto-minimal ``(i, j)`` index pairs over ``axis_0 x axis_1``.
		"""
		num_0 = axis_0.shape[0]
		num_1 = axis_1.shape[0]
		if num_0 == 0 or num_1 == 0:
			return []
		radii_buf = np.zeros(self._num_parameters, dtype=np.float64)

		def is_born_at(idx_i: int, idx_j: int) -> bool:
			radii_buf[col_0] = axis_0[idx_i]
			radii_buf[col_1] = axis_1[idx_j]
			return self._is_born_unchecked(verts, radii_buf)

		if not is_born_at(num_0 - 1, num_1 - 1):
			return []

		idx_i = _first_true_left(
			lambda idx: is_born_at(idx, num_1 - 1), 0, num_0 - 1, hi_known_true=True
		)
		if idx_i is None:
			return []

		idx_j = num_1 - 1
		corners: list[tuple[int, ...]] = []
		while idx_i < num_0 and idx_j >= 0:
			idx_j = _first_true_right(lambda idx, cur_i=idx_i: is_born_at(cur_i, idx), 0, idx_j)
			corners.append((idx_i, idx_j))
			if idx_j == 0:
				break
			idx_j -= 1
			next_i = _first_true_left(
				lambda idx, cur_j=idx_j: is_born_at(idx, cur_j), idx_i + 1, num_0 - 1
			)
			if next_i is None:
				break
			idx_i = next_i
		return corners

	def _grid_corners_pair(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract exact Pareto-minimal 2D birth indices for a 2-colour simplex.

		Subclasses override this method with vectorized closed-form or projection-based
		curve evaluators; the base implementation delegates to the generic staircase walk.
		"""
		return self._grid_corners_pair_generic(verts, col_0, col_1, axis_0, axis_1)

	def _validate_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
	) -> list[Vector]:
		"""Validate that ``grid`` consists of ``num_parameters`` strictly increasing 1D arrays."""
		if len(grid) != self._num_parameters:
			msg = f"Expected {self._num_parameters} grid axes, got {len(grid)}."
			raise ValueError(msg)
		axes = [np.asarray(axis, dtype=np.float64) for axis in grid]
		for axis in axes:
			if axis.ndim != 1 or axis.shape[0] == 0:
				msg = "Each grid axis must be a non-empty 1D array."
				raise ValueError(msg)
			if np.any(np.diff(axis) <= 0.0):
				msg = "Each grid axis must be strictly increasing."
				raise ValueError(msg)
		return axes

	def _embed_indices(
		self,
		present_cols: Sequence[int],
		sub_corners: list[tuple[int, ...]],
	) -> list[tuple[int, ...]]:
		"""Embed grid index tuples over ``present_cols`` into full ``num_parameters`` tuples.

		Any colour absent from ``present_cols`` has no effect on the simplex's membership,
		so its minimal grid birth index is always ``0``.
		"""
		num_params = self._num_parameters
		if len(present_cols) == num_params and all(present_cols[k] == k for k in range(num_params)):
			return sub_corners
		embedded: list[tuple[int, ...]] = []
		for sub_corner in sub_corners:
			full_corner = [0] * num_params
			for pos, col in enumerate(present_cols):
				full_corner[col] = sub_corner[pos]
			embedded.append(tuple(full_corner))
		return embedded

	def _drop_axis_min_index(
		self,
		verts: SimplexTuple,
		drop_col: int,
		drop_axis: Vector,
		other_map: dict[int, float],
		radii_buf: Vector,
		*,
		hi_bound: int | None = None,
	) -> int | None:
		"""Find the smallest grid index on ``drop_axis`` where ``verts`` is born.

		When every value in ``other_map`` is strictly positive, attempts the exact
		threshold :meth:`_min_radius_for_colour` followed by ``np.searchsorted`` (with an
		exact boundary check if the snapped index lands on ``0.0``). Falls back to
		:func:`_first_true_left` on boundary tuples (where some other radius is ``0.0``)
		or when the subclass does not implement :meth:`_min_radius_for_colour`.

		Args:
			verts: Sorted vertex tuple of the simplex being discretized.
			drop_col: Canonical colour index of the eliminated axis.
			drop_axis: Strictly increasing 1D grid array for ``drop_col``.
			other_map: Mapping from each remaining present colour to its current grid
				coordinate value.
			radii_buf: Pre-allocated parameter vector with ``radii_buf[c] == other_map[c]``
				already populated for every ``c`` in ``other_map``.
			hi_bound: Optional inclusive upper index bound (from monotonicity pruning)
				restricting binary search fallbacks.

		Returns:
			Smallest valid index in ``drop_axis``, or ``None`` if ``verts`` is not born
			anywhere along ``drop_axis`` (within ``hi_bound`` for fallback search).
		"""
		num_drop = drop_axis.shape[0]
		max_idx = num_drop - 1 if hi_bound is None else min(hi_bound, num_drop - 1)
		if max_idx < 0:
			return None

		def _born_on_drop(idx_j: int) -> bool:
			radii_buf[drop_col] = drop_axis[idx_j]
			return self._is_born_unchecked(verts, radii_buf)

		if any(val == 0.0 for val in other_map.values()):
			return _first_true_left(_born_on_drop, 0, max_idx)

		try:
			r_star = self._min_radius_for_colour(verts, drop_col, other_map)
		except NotImplementedError:
			return _first_true_left(_born_on_drop, 0, max_idx)

		if not math.isfinite(r_star):
			return None
		j_min = int(np.searchsorted(drop_axis, r_star * (1.0 - _TOL), side="left"))
		if j_min < num_drop and drop_axis[j_min] == 0.0:
			# Verify exact boundary support when interior threshold r_star == 0.0 lands on 0.0.
			radii_buf[drop_col] = 0.0
			if not self._is_born_unchecked(verts, radii_buf):
				j_min = int(np.searchsorted(drop_axis, 0.0, side="right"))
		return j_min if j_min < num_drop else None

	def _grid_corners_drop_axis(
		self,
		verts: SimplexTuple,
		present: list[int],
		drop_col: int,
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Compute minimal birth indices over ``present`` by eliminating axis ``drop_col``.

		Iterates over the Cartesian product of the remaining ``len(present) - 1`` grid
		axes in lexicographic order and exploits coordinatewise monotonicity to prune
		dominated work in two ways:

		1. Along each innermost row (fixed ``other_idx[:-1]``), tracks the running best
			dropped-axis index ``j_ub``. Any subsequent tuple with ``j_min >= j_ub`` is
			dominated, and once ``j_ub == 0`` the remainder of the row is skipped.
		2. Whenever ``j_min == 0``, appends ``other_idx`` to ``zero_frontier`` so that
			any later tuple coordinatewise ``>=`` an entry of ``zero_frontier`` is skipped
			before calling :meth:`_min_radius_for_colour`.

		Args:
			verts: Sorted vertex tuple of a simplex with ``len(present) >= 3``.
			present: Sorted list of canonical colour indices occurring in ``verts``.
			drop_col: Canonical colour index chosen for elimination.
			axes: Full list of ``num_parameters`` grid coordinate arrays.

		Returns:
			Lexicographically sorted list of Pareto-minimal full-grid index tuples.
		"""
		other_cols = [col for col in present if col != drop_col]
		drop_axis = axes[drop_col]
		num_drop = drop_axis.shape[0]
		radii_buf = np.zeros(self._num_parameters, dtype=np.float64)

		candidates: list[tuple[int, ...]] = []
		zero_frontier: list[tuple[int, ...]] = []
		prev_prefix: tuple[int, ...] | None = None
		j_ub = num_drop

		for other_idx in np.ndindex(*(axes[col].shape[0] for col in other_cols)):
			row_prefix = other_idx[:-1]
			if row_prefix != prev_prefix:
				prev_prefix = row_prefix
				j_ub = num_drop
			# Monotonicity pruning: skip if already saturated on this row or dominated by a
			# previously discovered (other_idx', j_min == 0) corner.
			if j_ub == 0 or _dominated_by_frontier(other_idx, zero_frontier):
				continue

			other_vals = [
				float(axes[col][idx]) for col, idx in zip(other_cols, other_idx, strict=True)
			]
			if any(val < 0.0 for val in other_vals):
				continue
			other_map = dict(zip(other_cols, other_vals, strict=True))
			for col, val in other_map.items():
				radii_buf[col] = val

			hi_bound = j_ub if j_ub < num_drop else num_drop - 1
			j_min = self._drop_axis_min_index(
				verts, drop_col, drop_axis, other_map, radii_buf, hi_bound=hi_bound
			)
			if j_min is None or j_min >= j_ub:
				continue
			j_ub = j_min
			if j_min == 0:
				zero_frontier.append(other_idx)
			full_corner = [0] * self._num_parameters
			for col, idx_c in zip(other_cols, other_idx, strict=True):
				full_corner[col] = idx_c
			full_corner[drop_col] = j_min
			candidates.append(tuple(full_corner))
		return _pareto_minimal(candidates)

	def _minimal_grid_indices_nd(
		self,
		verts: SimplexTuple,
		present: list[int],
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Brute-force Pareto-minimal grid birth indices over the axes in ``present``."""
		radii_buf = np.zeros(self._num_parameters, dtype=np.float64)
		born_indices: list[tuple[int, ...]] = []
		for sub_idx in np.ndindex(*(axes[col].shape[0] for col in present)):
			for col, idx_c in zip(present, sub_idx, strict=True):
				radii_buf[col] = axes[col][idx_c]
			if self._is_born_unchecked(verts, radii_buf):
				born_indices.append(sub_idx)
		return self._embed_indices(present, _pareto_minimal(born_indices))

	def _grid_corners_mono(
		self,
		verts: SimplexTuple,
		col: int,
		axis: Vector,
	) -> list[tuple[int, ...]]:
		"""Compute the unique minimal grid birth corner for a monochromatic simplex.

		A monochromatic simplex of colour ``col`` depends only on parameter ``col`` and
		has at most one critical birth corner (with index ``0`` on every other axis).
		"""
		if len(verts) == 1:
			mono_threshold: float | None = 0.0
		else:
			try:
				mono_threshold = self._get_mono_radius(verts)
			except NotImplementedError:
				mono_threshold = None

		if mono_threshold is None:
			radii_buf = np.zeros(self._num_parameters, dtype=np.float64)

			def _born_mono(idx: int) -> bool:
				radii_buf[col] = axis[idx]
				return self._is_born_unchecked(verts, radii_buf)

			idx_found = _first_true_left(_born_mono, 0, axis.shape[0] - 1)
		else:
			idx_c = int(np.searchsorted(axis, mono_threshold * (1.0 - _TOL), side="left"))
			idx_found = idx_c if idx_c < axis.shape[0] else None

		if idx_found is None:
			return []
		return [tuple(idx_found if k == col else 0 for k in range(self._num_parameters))]

	def _grid_corners_simplex(
		self,
		verts: SimplexTuple,
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Dispatch grid birth corner extraction for a simplex by its set of present colours."""
		present = sorted({int(self._colours[v]) for v in verts})
		if len(present) == 1:
			return self._grid_corners_mono(verts, present[0], axes[present[0]])

		if len(present) == _BIPARAM:
			col_0, col_1 = present
			sub_corners = self._grid_corners_pair(verts, col_0, col_1, axes[col_0], axes[col_1])
			return self._embed_indices(present, sub_corners)

		drop_col = self._pick_drop_colour(verts, present, axes)
		if drop_col is not None:
			return self._grid_corners_drop_axis(verts, present, drop_col, axes)
		return self._minimal_grid_indices_nd(verts, present, axes)

	def _helly_grid_corners(
		self,
		verts: SimplexTuple,
		corners_idx: dict[SimplexTuple, list[tuple[int, ...]]],
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Derive grid birth corners for a high-dimensional simplex from its codim-1 facets.

		Applies whenever ``dim(verts) > _facet_determined_above_dim`` (Helly's theorem for
		convex nerves or the flag property for Delaunay--Rips), intersecting the already
		computed upper sets of all ``len(verts)`` codimension-1 facets.
		"""
		facet_corners: list[list[tuple[int, ...]]] = []
		for omit_pos in range(len(verts)):
			facet = verts[:omit_pos] + verts[omit_pos + 1 :]
			fc = corners_idx.get(facet)
			if not fc:
				return []
			facet_corners.append(fc)
		if self._num_parameters == _BIPARAM:
			return _intersect_staircases_2d(facet_corners, axes[0].shape[0], axes[1].shape[0])
		return _intersect_upper_sets_nd(facet_corners)

	def to_multicritical_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		as_indices: bool = False,
	) -> dict[SimplexTuple, list[tuple[float, ...]] | list[tuple[int, ...]]]:
		"""Discretize the multifiltration onto a finite grid as Pareto-minimal critical grades.

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays, ordered by canonical colour index (matching :attr:`colour_values`).
			as_indices: If ``True``, return integer grid index tuples instead of floating-point
				coordinate tuples.

		Returns:
			Dictionary mapping each simplex (sorted vertex tuple) born somewhere on
			``grid`` to its list of incomparable Pareto-minimal critical birth points.

		Raises:
			ValueError: If ``grid`` has wrong length or any axis is empty or not strictly
				increasing.
		"""
		axes = self._validate_grid(grid)
		facet_dim = self._facet_determined_above_dim
		corners_idx: dict[SimplexTuple, list[tuple[int, ...]]] = {}
		result: dict[SimplexTuple, Any] = {}

		for dim in range(self.dimension + 1):
			for verts in self._simplices_by_dim[dim]:
				if dim > facet_dim:
					# By Helly's theorem (dim > ambient_dim) or flag property (dim > 1 for
					# DelRips), the birth upper set of verts is the intersection of the birth
					# upper sets of its codimension-1 facets.
					corners = self._helly_grid_corners(verts, corners_idx, axes)
				else:
					corners = self._grid_corners_simplex(verts, axes)
				if not corners:
					continue
				corners_idx[verts] = corners
				if as_indices:
					result[verts] = corners
				else:
					result[verts] = [
						tuple(float(axes[k][idx[k]]) for k in range(self._num_parameters))
						for idx in corners
					]
		return result

	def to_multipers(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		squeeze: bool = False,
	) -> Any:
		"""Export the grid-discretized multifiltration to a ``multipers.SimplexTreeMulti``.

		Requires the optional ``multipers`` package (prebuilt wheels are available on
		Python <= 3.13).

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays.
			squeeze: If ``True``, squeeze filtration values to integer grid coordinates
				via ``SimplexTreeMulti.grid_squeeze``.

		Returns:
			A ``kcritical=True`` ``multipers.SimplexTreeMulti`` instance ready for
			``mp.Slicer``, ``mp.signed_measure``, and ``mp.module_approximation``.

		Raises:
			ImportError: If ``multipers`` is not installed.
			ValueError: If ``grid`` is invalid.
		"""
		try:
			import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]
		except ImportError as err:
			msg = (
				"The `multipers` package is required for `to_multipers()`. "
				"Install it in a Python <= 3.13 environment with `pip install multipers`."
			)
			raise ImportError(msg) from err

		axes = [np.asarray(axis, dtype=np.float64) for axis in grid]
		critical = self.to_multicritical_grid(axes, as_indices=False)
		simplex_tree = mp.SimplexTreeMulti(num_parameters=self._num_parameters, kcritical=True)
		for dim in range(self.dimension + 1):
			for verts in self._simplices_by_dim[dim]:
				births = critical.get(verts)
				if births:
					simplex_tree.insert(list(verts), [list(pt) for pt in births])
		simplex_tree.make_filtration_non_decreasing()
		if squeeze:
			simplex_tree = simplex_tree.grid_squeeze(axes)
		return simplex_tree

	def to_rivet_bifiltration(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		axis_labels: tuple[str, str] = ("r_0", "r_1"),
	) -> str:
		"""Format a 2-parameter grid discretization as a RIVET ``bifiltration`` text file.

		Args:
			grid: Pair of strictly increasing 1D coordinate arrays.
			axis_labels: Two axis names written into the RIVET header lines.

		Returns:
			UTF-8 text string formatted in the RIVET ``bifiltration`` file format.

		Raises:
			ValueError: If :attr:`num_parameters` is not equal to 2 or ``grid`` is invalid.
		"""
		if self._num_parameters != _BIPARAM:
			msg = "RIVET bifiltration export requires exactly 2 parameters (colours)."
			raise ValueError(msg)
		critical = self.to_multicritical_grid(grid, as_indices=False)
		lines = ["bifiltration", axis_labels[0], axis_labels[1]]
		for dim in range(self.dimension + 1):
			for verts in self._simplices_by_dim[dim]:
				births = critical.get(verts)
				if not births:
					continue
				verts_str = " ".join(str(v) for v in verts)
				grades_str = " ".join(f"{pt[0]:.12g} {pt[1]:.12g}" for pt in births)
				lines.append(f"{verts_str} ; {grades_str}")
		return "\n".join(lines) + "\n"


from .alpha import ChromaticAlphaMultifiltration  # noqa: E402
from .delaunay_cech import ChromaticDelCechMultifiltration  # noqa: E402
from .delaunay_rips import ChromaticDelRipsMultifiltration  # noqa: E402
