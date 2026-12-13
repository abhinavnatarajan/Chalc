r"""Multiparameter chromatic Delaunay--Čech filtration and closed-form ball helpers.

Implements :class:`ChromaticDelCechMultifiltration` for Section 4.3 of
*Multiparameter Chromatic Filtrations*:

.. math::

	\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
	\check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu).

On the strict interior (:math:`r_c > 0` for every colour :math:`c` present in a simplex
:math:`\sigma \in \mathrm{Del}(X, \mu)`), :math:`\sigma` is born iff the closed
Euclidean balls :math:`\{D(x_v, r_{\mu(v)})\}_{v \in \sigma}` have non-empty common
intersection. All helpers in this module are specific to ball intersections for
Delaunay--Čech complexes.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np

from chalc import chromatic
from chalc.filtration import Filtration
from chalc.multifiltration import (
	_DET_TOL,
	_DIM_2D,
	_DIM_3D,
	_EDGE_VERTS,
	_MIN_SCALE,
	_TET_VERTS,
	_TOL,
	_TRI_VERTS,
	ChromaticMultifiltration,
	PointArray,
	SimplexTuple,
	Vector,
	_axis_has_zero,
	_corners_from_curve_2d,
	_disk_candidates_2d,
	_pairwise_disks_compatible,
	_project_onto_ball_poly_nd,
	_solve_ball_feasibility_nd,
)

if TYPE_CHECKING:
	from collections.abc import Sequence

	from numpy.typing import ArrayLike

__all__ = ["ChromaticDelCechMultifiltration"]


def _disks_intersect_2d(centers: PointArray, radii: Vector) -> bool:
	r"""Test whether a finite family of closed Euclidean disks in the plane has common overlap.

	By convexity, if a finite family of closed disks :math:`D(c_k, r_k)` in
	:math:`\mathbb{R}^2` has non-empty intersection :math:`U`, then :math:`U` contains
	either one of the disk centers :math:`c_k` (when some disk is contained inside all
	others) or an intersection point of two boundary circles
	:math:`\partial D(c_i, r_i) \cap \partial D(c_j, r_j)`. This function tests that
	exact finite witness set after a fast pairwise-overlap rejection check.

	Args:
		centers: Array of shape ``(2, m)`` whose columns are the ``m`` disk centers in
			:math:`\mathbb{R}^2`.
		radii: Length-``m`` array of non-negative disk radii.

	Returns:
		``True`` if there exists a point lying in all ``m`` closed disks within relative
		tolerance ``_TOL``, ``False`` otherwise.
	"""
	if not _pairwise_disks_compatible(centers, radii):
		return False
	for cand_pt in _disk_candidates_2d(centers, radii):
		if bool(np.all(np.linalg.norm(centers - cand_pt[:, None], axis=0) <= radii * (1.0 + _TOL))):
			return True
	return False


def _delcech_two_ball_dist_nd(
	center_a: Vector,
	center_b: Vector,
	target: Vector,
	radii_a: Vector,
	radii_b: Vector,
) -> Vector:
	r"""Compute exact distance from ``target`` to a 2-ball intersection in :math:`\mathbb{R}^d`.

	Vectorized over paired 1D radius arrays ``(radii_a, radii_b)``. By the Pythagorean
	theorem, any point :math:`y \in \mathbb{R}^d` minimizing :math:`\|y - \text{target}\|_2`
	subject to :math:`y \in D(a, r_a) \cap D(b, r_b)` must lie in the 2D affine plane
	:math:`\Pi = \mathrm{aff}(a, b, \text{target})`. Projecting isometrically into
	:math:`\Pi` with coordinates ``a = (0, 0)``, ``b = (d_ab, 0)``, and
	``target = (target_x, target_y)`` (``target_y >= 0``) reduces the problem to distance
	from a point to a 2D circular lens, whose KKT candidates are:

	1. ``target`` itself (distance ``0`` when inside both disks),
	2. radial projections onto circle ``a`` or circle ``b`` (single active circle), and
	3. the two lens corners where both boundary circles cross.

	Args:
		center_a: Length-``d`` center of the first ball.
		center_b: Length-``d`` center of the second ball.
		target: Length-``d`` query point (the singleton-colour vertex of a triangle).
		radii_a: 1D array of radii for the first ball (non-positive entries yield ``inf``).
		radii_b: 1D array of matching length for the second ball.

	Returns:
		1D ``float64`` array of length ``len(radii_a)`` containing the exact minimum
		Euclidean distance from ``target`` to :math:`D(a, r_a) \cap D(b, r_b)`, or
		``np.inf`` wherever the two balls are disjoint or either radius is non-positive.
	"""
	out = np.full(radii_a.shape[0], np.inf, dtype=np.float64)
	diff_ab = center_b - center_a
	dist_ab = float(np.linalg.norm(diff_ab))
	valid = (radii_a > 0.0) & (radii_b > 0.0) & ((radii_a + radii_b) * (1.0 + _TOL) >= dist_ab)
	if not np.any(valid):
		return out

	# Project (center_a, center_b, target) isometrically into aff(center_a, center_b, target)
	# with local coordinates center_a -> (0, 0), center_b -> (dist_ab, 0), target -> (tx, ty).
	diff_at = target - center_a
	if dist_ab <= _TOL * max(float(np.linalg.norm(diff_at)), _MIN_SCALE):
		dist_to_a = float(np.linalg.norm(diff_at))
		r_min = np.minimum(radii_a[valid], radii_b[valid])
		out[valid] = np.maximum(0.0, dist_to_a - r_min)
		return out

	axis_e1 = diff_ab / dist_ab
	target_x = float(np.dot(diff_at, axis_e1))
	target_y = float(np.linalg.norm(diff_at - target_x * axis_e1))
	dist_to_a = math.hypot(target_x, target_y)
	dist_to_b = math.hypot(target_x - dist_ab, target_y)

	ra = radii_a[valid]
	rb = radii_b[valid]

	# Check zero-active-constraint (target inside both disks) and nested-disk containment cases.
	target_inside = (dist_to_a <= ra * (1.0 + _TOL)) & (dist_to_b <= rb * (1.0 + _TOL))
	b_inside_a = ra * (1.0 + _TOL) >= dist_ab + rb
	a_inside_b = rb * (1.0 + _TOL) >= dist_ab + ra
	best = np.where(target_inside, 0.0, np.inf)
	best = np.where(b_inside_a, np.minimum(best, np.maximum(0.0, dist_to_b - rb)), best)
	best = np.where(a_inside_b, np.minimum(best, np.maximum(0.0, dist_to_a - ra)), best)

	# Transverse or tangent intersection of the two circles in the local 2D plane.
	crossing = (~b_inside_a) & (~a_inside_b)
	if np.any(crossing):
		# Radical chord x-coordinate t and half-height h of the two circle intersections (t, +-h).
		chord_x = (ra * ra - rb * rb + dist_ab * dist_ab) / (2.0 * dist_ab)
		chord_h = np.sqrt(np.maximum(0.0, ra * ra - chord_x * chord_x))
		dist_corners = np.minimum(
			np.hypot(target_x - chord_x, target_y - chord_h),
			np.hypot(target_x - chord_x, target_y + chord_h),
		)
		best = np.where(crossing, np.minimum(best, dist_corners), best)
		# Single-circle radial projection onto circle a (feasible iff inside disk b).
		if dist_to_a > _TOL * dist_ab:
			proj_x = ra * (target_x / dist_to_a)
			proj_y = ra * (target_y / dist_to_a)
			in_disk_b = np.hypot(proj_x - dist_ab, proj_y) <= rb * (1.0 + _TOL)
			best = np.where(crossing & in_disk_b, np.minimum(best, np.abs(dist_to_a - ra)), best)
		# Single-circle radial projection onto circle b (feasible iff inside disk a).
		if dist_to_b > _TOL * dist_ab:
			proj_x = dist_ab + rb * ((target_x - dist_ab) / dist_to_b)
			proj_y = rb * (target_y / dist_to_b)
			in_disk_a = np.hypot(proj_x, proj_y) <= ra * (1.0 + _TOL)
			best = np.where(crossing & in_disk_a, np.minimum(best, np.abs(dist_to_b - rb)), best)

	out[valid] = best
	return out


def _three_ball_circle_cand(
	center_i: Vector,
	center_j: Vector,
	center_k: Vector,
	target: Vector,
	*,
	radius_i: float,
	radius_j: float,
) -> Vector | None:
	r"""Find closest point to ``target`` on a 2-sphere intersection in :math:`\mathbb{R}^d`.

	Given spheres :math:`S_i = \partial D(a_i, r_i)` and :math:`S_j = \partial D(a_j, r_j)`
	in :math:`\mathbb{R}^d` (:math:`d \ge 3`), their intersection :math:`S_i \cap S_j`
	is a :math:`(d - 2)`-sphere centered at ``circle_mid = a_i + t * n_hat`` with radius
	``rho = sqrt(r_i^2 - t^2)`` in the hyperplane orthogonal to
	``n_hat = (a_j - a_i) / ||a_j - a_i||_2``. The closest point on that sphere to
	``target`` moves from ``circle_mid`` by distance ``rho`` along the component of
	``target - circle_mid`` orthogonal to ``n_hat``. When ``target`` lies on the symmetry
	axis through ``a_i`` and ``a_j``, every point on :math:`S_i \cap S_j` is equidistant
	from ``target``, so we tie-break toward ``center_k`` to maximize feasibility in the
	third ball :math:`D(a_k, r_k)`.

	Args:
		center_i: Length-``d`` center of the first active sphere.
		center_j: Length-``d`` center of the second active sphere.
		center_k: Length-``d`` center of the third (inactive) ball used for axis tie-breaking.
		target: Length-``d`` query point whose distance is being minimized.
		radius_i: Positive radius of the first active sphere.
		radius_j: Positive radius of the second active sphere.

	Returns:
		Length-``d`` optimal point on :math:`S_i \cap S_j`, or ``None`` if the two
		spheres do not intersect (disjoint, concentric, or strictly nested).
	"""
	axis_vec = center_j - center_i
	dist_ij = float(np.linalg.norm(axis_vec))
	radius_sum = radius_i + radius_j
	radius_diff = abs(radius_i - radius_j)
	if dist_ij <= _TOL * max(radius_sum, _MIN_SCALE):
		return None
	if dist_ij > radius_sum * (1.0 + _TOL) or dist_ij < radius_diff * (1.0 - _TOL):
		return None

	axis_unit = axis_vec / dist_ij
	plane_offset = (radius_i * radius_i - radius_j * radius_j + dist_ij * dist_ij) / (2.0 * dist_ij)
	r_i_sq = radius_i * radius_i
	offset_sq = plane_offset * plane_offset
	rho_sq = r_i_sq - offset_sq
	circle_mid = center_i + plane_offset * axis_unit
	if rho_sq <= _TOL * max(r_i_sq, offset_sq):
		return circle_mid

	rho = math.sqrt(rho_sq)
	diff_target = target - circle_mid
	perp_target = diff_target - float(np.dot(diff_target, axis_unit)) * axis_unit
	perp_target_norm = float(np.linalg.norm(perp_target))
	if perp_target_norm > _TOL * max(rho, float(np.linalg.norm(diff_target))):
		return circle_mid + (rho / perp_target_norm) * perp_target

	# Target lies on the axis of S_i cap S_j: all points on the (d-2)-sphere are equidistant
	# from target, so pick the point closest to the third ball center center_k.
	diff_k = center_k - circle_mid
	perp_k = diff_k - float(np.dot(diff_k, axis_unit)) * axis_unit
	perp_k_norm = float(np.linalg.norm(perp_k))
	if perp_k_norm > _TOL * max(rho, float(np.linalg.norm(diff_k))):
		return circle_mid + (rho / perp_k_norm) * perp_k

	# center_k also lies on the symmetry axis: pick any unit vector orthogonal to axis_unit.
	min_coord_idx = int(np.argmin(np.abs(axis_unit)))
	coord_basis = np.zeros_like(axis_unit)
	coord_basis[min_coord_idx] = 1.0
	orth_vec = coord_basis - float(np.dot(coord_basis, axis_unit)) * axis_unit
	return circle_mid + (rho / float(np.linalg.norm(orth_vec))) * orth_vec


def _three_ball_triple_dist(
	center_0: Vector,
	center_1: Vector,
	center_2: Vector,
	target: Vector,
	radii: tuple[float, float, float],
) -> float:
	r"""Compute exact distance from ``target`` to a 3-sphere intersection in :math:`\mathbb{R}^d`.

	Solves for the orthogonal projection ``p0`` of :math:`S_0 \cap S_1 \cap S_2` onto
	the 2D plane :math:`\mathrm{aff}(a_0, a_1, a_2)` via the 2x2 Gram system on edge
	vectors ``e1 = a_1 - a_0`` and ``e2 = a_2 - a_0``:

	.. math::

		(p_0 - a_0) \cdot e_i = \tfrac{1}{2}(\|e_i\|_2^2 + r_0^2 - r_i^2)
		\qquad (i = 1, 2).

	The triple intersection is the :math:`(d - 3)`-sphere of radius
	``rho3 = sqrt(r_0^2 - ||p0 - a_0||_2^2)`` centered at ``p0`` in the orthogonal
	complement of ``span(e1, e2)``. Decomposing ``target - p0 = v_par + w_perp`` gives
	the cancellation-free distance ``hypot(||v_par||_2, ||w_perp||_2 - rho3)``.

	Args:
		center_0: Length-``d`` center of the first sphere (:math:`d \ge 3`).
		center_1: Length-``d`` center of the second sphere.
		center_2: Length-``d`` center of the third sphere.
		target: Length-``d`` query point whose distance is being minimized.
		radii: Triple ``(r0, r1, r2)`` of positive sphere radii.

	Returns:
		Exact minimum Euclidean distance from ``target`` to
		:math:`S_0 \cap S_1 \cap S_2`, or ``math.inf`` if the three centers are
		collinear or the triple intersection is empty.
	"""
	r0, r1, r2 = radii
	e1 = center_1 - center_0
	e2 = center_2 - center_0
	# Entries of the symmetric 2x2 Gram matrix G = [[g11, g12], [g12, g22]].
	g11 = float(np.dot(e1, e1))
	g12 = float(np.dot(e1, e2))
	g22 = float(np.dot(e2, e2))
	gram_det = g11 * g22 - g12 * g12
	# Scale-invariant conditioning test via the largest eigenvalue of the 2x2 Gram matrix.
	lambda_max = 0.5 * (g11 + g22 + math.hypot(g11 - g22, 2.0 * g12))
	if lambda_max <= 0.0 or gram_det <= _DET_TOL * lambda_max * lambda_max:
		return math.inf

	rhs_1 = 0.5 * (g11 + r0 * r0 - r1 * r1)
	rhs_2 = 0.5 * (g22 + r0 * r0 - r2 * r2)
	alpha_1 = (g22 * rhs_1 - g12 * rhs_2) / gram_det
	alpha_2 = (-g12 * rhs_1 + g11 * rhs_2) / gram_det
	# p0 is the radical-axis foot lying in aff(center_0, center_1, center_2).
	p0 = center_0 + alpha_1 * e1 + alpha_2 * e2
	r0_sq = r0 * r0
	foot_dist_sq = float(np.dot(p0 - center_0, p0 - center_0))
	rho3_sq = r0_sq - foot_dist_sq
	if rho3_sq < -_TOL * max(r0_sq, foot_dist_sq):
		return math.inf

	rho3 = math.sqrt(max(0.0, rho3_sq))
	offset = target - p0
	dot_1 = float(np.dot(offset, e1))
	dot_2 = float(np.dot(offset, e2))
	# Orthogonal decomposition offset = v_par (in span(e1, e2)) + w_perp (orthogonal to plane).
	v_par = ((g22 * dot_1 - g12 * dot_2) / gram_det) * e1 + (
		(-g12 * dot_1 + g11 * dot_2) / gram_det
	) * e2
	w_perp = offset - v_par
	return math.hypot(float(np.linalg.norm(v_par)), float(np.linalg.norm(w_perp)) - rho3)


def _delcech_three_ball_dist_nd(
	centers: PointArray,
	radii: Vector,
	target: Vector,
) -> float:
	r"""Compute exact closed-form distance from ``target`` to the intersection of three balls.

	Used for singleton-colour tetrahedra in :math:`\mathbb{R}^d` (:math:`d \ge 3`),
	covering ``(3, 1)``, ``(1, 3)``, ``(2, 1, 1)``, and ``(1, 1, 1, 1)`` colourings.
	Enumerates all four KKT active-set groups for minimizing ``||y - target||_2`` over
	:math:`D(a_0, r_0) \cap D(a_1, r_1) \cap D(a_2, r_2)`:

	* Group 0 (0 active spheres): ``target`` itself if inside all three balls.
	* Group 1 (1 active sphere): radial projection of ``target`` onto each sphere ``S_i``.
	* Group 2 (2 active spheres): closest point on each pairwise sphere intersection
		:math:`S_i \cap S_j` (:func:`_three_ball_circle_cand`).
	* Group 3 (3 active spheres): closest point on :math:`S_0 \cap S_1 \cap S_2`
		(:func:`_three_ball_triple_dist`).

	Args:
		centers: Array of shape ``(d, 3)`` whose columns are the three ball centers.
		radii: Length-3 array of positive ball radii.
		target: Length-``d`` query point (the singleton-colour vertex).

	Returns:
		Exact minimum Euclidean distance from ``target`` to the 3-ball intersection, or
		``math.inf`` if the intersection is empty or any radius is non-positive.
	"""
	if np.any(radii <= 0.0) or not _pairwise_disks_compatible(centers, radii):
		return math.inf
	if bool(np.all(np.linalg.norm(centers - target[:, None], axis=0) <= radii * (1.0 + _TOL))):
		return 0.0

	def _inside_all_balls(cand_pt: Vector) -> bool:
		return bool(
			np.all(np.linalg.norm(centers - cand_pt[:, None], axis=0) <= radii * (1.0 + _TOL))
		)

	best_dist = math.inf
	# Group 1: single-sphere radial projections (1 active sphere).
	for idx_i in range(3):
		center_i = centers[:, idx_i]
		diff = target - center_i
		dist_to_i = float(np.linalg.norm(diff))
		radius_i = float(radii[idx_i])
		if dist_to_i > _TOL * max(radius_i, _MIN_SCALE):
			cand_pt = center_i + (radius_i / dist_to_i) * diff
			if _inside_all_balls(cand_pt):
				best_dist = min(best_dist, abs(dist_to_i - radius_i))

	# Group 2: pairwise circle intersections (2 active spheres).
	for idx_i, idx_j, idx_k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
		cand_pt = _three_ball_circle_cand(
			centers[:, idx_i],
			centers[:, idx_j],
			centers[:, idx_k],
			target,
			radius_i=float(radii[idx_i]),
			radius_j=float(radii[idx_j]),
		)
		if cand_pt is not None and _inside_all_balls(cand_pt):
			best_dist = min(best_dist, float(np.linalg.norm(cand_pt - target)))

	# Group 3: triple-sphere intersection S_0 cap S_1 cap S_2 (3 active spheres).
	triple_dist = _three_ball_triple_dist(
		centers[:, 0],
		centers[:, 1],
		centers[:, 2],
		target,
		(float(radii[0]), float(radii[1]), float(radii[2])),
	)
	return min(best_dist, triple_dist)


def _equal_circle_radial_dir(
	midpoint: Vector,
	axis_unit: Vector,
	target: Vector,
	third_center: Vector,
	scale: float,
) -> Vector:
	r"""Compute the constant unit radial direction on :math:`S_i \cap S_j` when :math:`r_i = r_j`.

	When two balls share an identical radius :math:`r`, their intersection
	:math:`(d - 2)`-sphere always lies in the perpendicular bisector hyperplane through
	``midpoint = 0.5 * (a_i + a_j)`` with normal ``axis_unit = (a_j - a_i) / ||a_j - a_i||``.
	Consequently, the unit vector ``w_hat`` pointing from ``midpoint`` toward the closest
	point to ``target`` (with tie-breaking toward ``third_center`` when ``target`` lies
	on the symmetry axis) is independent of :math:`r` and can be computed once before
	vectorizing over an entire grid axis.

	Args:
		midpoint: Length-``d`` midpoint of the two equal-radius ball centers.
		axis_unit: Length-``d`` unit vector pointing from center ``i`` to center ``j``.
		target: Length-``d`` query point whose distance is being minimized.
		third_center: Length-``d`` center of the third equal-radius ball (for tie-breaking).
		scale: Positive characteristic distance ``||a_j - a_i||_2`` for degeneracy checks.

	Returns:
		Length-``d`` unit vector orthogonal to ``axis_unit``.
	"""
	diff_target = target - midpoint
	perp_target = diff_target - float(np.dot(diff_target, axis_unit)) * axis_unit
	perp_target_norm = float(np.linalg.norm(perp_target))
	if perp_target_norm > _TOL * max(scale, float(np.linalg.norm(diff_target))):
		return perp_target / perp_target_norm

	diff_third = third_center - midpoint
	perp_third = diff_third - float(np.dot(diff_third, axis_unit)) * axis_unit
	perp_third_norm = float(np.linalg.norm(perp_third))
	if perp_third_norm > _TOL * max(scale, float(np.linalg.norm(diff_third))):
		return perp_third / perp_third_norm

	min_coord_idx = int(np.argmin(np.abs(axis_unit)))
	coord_basis = np.zeros_like(axis_unit)
	coord_basis[min_coord_idx] = 1.0
	orth_vec = coord_basis - float(np.dot(coord_basis, axis_unit)) * axis_unit
	return orth_vec / float(np.linalg.norm(orth_vec))


def _three_equal_balls_group1(
	centers: PointArray,
	target: Vector,
	dists_to_target: Vector,
	radii: Vector,
	max_pair_dist: float,
) -> Vector:
	r"""Evaluate vectorized Group 1 KKT candidates (1 active sphere) for three equal balls.

	For each center :math:`a_i`, the radial projection of ``target`` onto
	:math:`\partial D(a_i, r)` is ``q_i(r) = a_i + r * u_i`` where the unit direction
	``u_i = (target - a_i) / ||target - a_i||_2`` is independent of ``r``. Feasibility
	in each remaining ball :math:`D(a_j, r)` expands to
	``||a_i - a_j||_2^2 + 2 r (a_i - a_j) . u_i + r^2 <= r^2 * (1 + _TOL)^2``.

	Args:
		centers: Array of shape ``(d, 3)`` containing the three equal-radius centers.
		target: Length-``d`` query point.
		dists_to_target: Length-3 array ``||target - centers[:, i]||_2``.
		radii: 1D array of strictly positive candidate radii.
		max_pair_dist: Maximum pairwise distance among the three centers.

	Returns:
		1D ``float64`` array of length ``len(radii)`` with the minimum feasible Group 1
		distance (or ``np.inf`` where no Group 1 candidate is feasible).
	"""
	r_sq = radii * radii
	r_tol_sq = r_sq * (1.0 + _TOL) ** 2
	best = np.full(radii.shape[0], np.inf, dtype=np.float64)
	for idx_i in range(3):
		dist_i = float(dists_to_target[idx_i])
		if dist_i <= _TOL * max(max_pair_dist, _MIN_SCALE):
			continue
		radial_unit = (target - centers[:, idx_i]) / dist_i
		feasible_all = np.ones(radii.shape[0], dtype=bool)
		for idx_j in range(3):
			if idx_j == idx_i:
				continue
			delta_ij = centers[:, idx_i] - centers[:, idx_j]
			d_ij_sq = float(np.dot(delta_ij, delta_ij))
			dot_ij = float(np.dot(delta_ij, radial_unit))
			feasible_all &= d_ij_sq + 2.0 * radii * dot_ij + r_sq <= r_tol_sq
		best = np.where(feasible_all, np.minimum(best, np.abs(dist_i - radii)), best)
	return best


def _three_equal_balls_group2(
	centers: PointArray,
	target: Vector,
	radii: Vector,
	max_pair_dist: float,
) -> Vector:
	r"""Evaluate vectorized Group 2 KKT candidates (2 active spheres) for three equal balls.

	For each pair ``(i, j)`` with equal radii ``r``, the intersection sphere
	:math:`S_i \cap S_j` has constant center ``mid = 0.5 * (a_i + a_j)``, constant unit
	radial direction ``w_hat`` (:func:`_equal_circle_radial_dir`), and radius
	``rho(r) = sqrt(r^2 - 0.25 * ||a_j - a_i||_2^2)``. Feasibility of
	``mid + rho(r) * w_hat`` inside the third ball :math:`D(a_k, r)` and its distance
	``hypot(h_par, h_perp - rho(r))`` to ``target`` are both evaluated vectorized over
	``radii``.

	Args:
		centers: Array of shape ``(d, 3)`` containing the three equal-radius centers.
		target: Length-``d`` query point.
		radii: 1D array of strictly positive candidate radii.
		max_pair_dist: Maximum pairwise distance among the three centers.

	Returns:
		1D ``float64`` array of length ``len(radii)`` with the minimum feasible Group 2
		distance (or ``np.inf`` where no Group 2 candidate is feasible).
	"""
	r_sq = radii * radii
	r_tol_sq = r_sq * (1.0 + _TOL) ** 2
	best = np.full(radii.shape[0], np.inf, dtype=np.float64)
	for idx_i, idx_j, idx_k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
		axis_vec = centers[:, idx_j] - centers[:, idx_i]
		dist_ij = float(np.linalg.norm(axis_vec))
		if dist_ij <= _TOL * max(max_pair_dist, _MIN_SCALE):
			continue
		half_d_sq = 0.25 * dist_ij * dist_ij
		midpoint = 0.5 * (centers[:, idx_i] + centers[:, idx_j])
		axis_unit = axis_vec / dist_ij
		radial_unit = _equal_circle_radial_dir(
			midpoint, axis_unit, target, centers[:, idx_k], dist_ij
		)
		rho_sq = r_sq - half_d_sq
		spheres_hit = rho_sq >= -_TOL * np.maximum(r_sq, half_d_sq)
		rho = np.sqrt(np.maximum(0.0, rho_sq))

		# Test feasibility of y_ij(r) = midpoint + rho(r) * radial_unit in the third ball D(a_k, r).
		diff_mid_k = midpoint - centers[:, idx_k]
		diff_mid_k_sq = float(np.dot(diff_mid_k, diff_mid_k))
		diff_mid_k_dot_w = float(np.dot(diff_mid_k, radial_unit))
		in_third_ball = spheres_hit & (
			diff_mid_k_sq + 2.0 * rho * diff_mid_k_dot_w + rho * rho <= r_tol_sq
		)

		# Decompose target - midpoint parallel and perpendicular to axis_unit.
		diff_target = target - midpoint
		proj_par = float(np.dot(diff_target, axis_unit))
		h_par = abs(proj_par)
		h_perp = float(np.linalg.norm(diff_target - proj_par * axis_unit))
		best = np.where(in_third_ball, np.minimum(best, np.hypot(h_par, h_perp - rho)), best)
	return best


def _three_equal_balls_group3(
	centers: PointArray,
	target: Vector,
	radii_sq: Vector,
) -> Vector:
	r"""Evaluate vectorized Group 3 KKT candidate (3 active spheres) for three equal balls.

	When all three balls share radius ``r``, the radical-axis foot ``p0`` in
	:math:`\mathrm{aff}(a_0, a_1, a_2)` is the constant circumcenter of triangle
	``(a_0, a_1, a_2)`` with constant squared circumradius ``r_circ_sq = ||p0 - a_0||^2``.
	Hence the orthogonal decomposition ``target - p0 = v_par + w_perp`` is computed once,
	and the triple-sphere distance ``hypot(||v_par||_2, ||w_perp||_2 - sqrt(r^2 - r_circ_sq))``
	vectorizes across ``radii_sq``.

	Args:
		centers: Array of shape ``(d, 3)`` containing the three equal-radius centers.
		target: Length-``d`` query point.
		radii_sq: 1D array of squared positive candidate radii ``r^2``.

	Returns:
		1D ``float64`` array of length ``len(radii_sq)`` with the Group 3 distance (or
		``np.inf`` where the three centers are collinear or ``r < R_circ``).
	"""
	best = np.full(radii_sq.shape[0], np.inf, dtype=np.float64)
	center_0, center_1, center_2 = centers[:, 0], centers[:, 1], centers[:, 2]
	e1 = center_1 - center_0
	e2 = center_2 - center_0
	g11 = float(np.dot(e1, e1))
	g12 = float(np.dot(e1, e2))
	g22 = float(np.dot(e2, e2))
	gram_det = g11 * g22 - g12 * g12
	lambda_max = 0.5 * (g11 + g22 + math.hypot(g11 - g22, 2.0 * g12))
	if lambda_max <= 0.0 or gram_det <= _DET_TOL * lambda_max * lambda_max:
		return best

	# Equal-radius Gram right-hand side gives the triangle circumcenter p0 directly.
	rhs_1 = 0.5 * g11
	rhs_2 = 0.5 * g22
	circumcenter = (
		center_0
		+ ((g22 * rhs_1 - g12 * rhs_2) / gram_det) * e1
		+ ((-g12 * rhs_1 + g11 * rhs_2) / gram_det) * e2
	)
	r_circ_sq = float(np.dot(circumcenter - center_0, circumcenter - center_0))
	rho3_sq = radii_sq - r_circ_sq
	spheres_hit = rho3_sq >= -_TOL * np.maximum(radii_sq, r_circ_sq)
	if not np.any(spheres_hit):
		return best

	offset = target - circumcenter
	dot_1 = float(np.dot(offset, e1))
	dot_2 = float(np.dot(offset, e2))
	v_par = ((g22 * dot_1 - g12 * dot_2) / gram_det) * e1 + (
		(-g12 * dot_1 + g11 * dot_2) / gram_det
	) * e2
	v_par_norm = float(np.linalg.norm(v_par))
	w_perp_norm = float(np.linalg.norm(offset - v_par))
	rho3 = np.sqrt(np.maximum(0.0, rho3_sq))
	return np.where(spheres_hit, np.hypot(v_par_norm, w_perp_norm - rho3), best)


def _delcech_three_equal_ball_dist_nd(
	centers: PointArray,
	radii_arr: Vector,
	target: Vector,
) -> Vector:
	r"""Compute vectorized distance from ``target`` to the intersection of three equal balls.

	Specializes :func:`_delcech_three_ball_dist_nd` to 2-colour ``(3, 1)`` tetrahedra in
	:math:`\mathbb{R}^d` (:math:`d \ge 3`), where the three same-colour balls share a
	common radius ``r`` swept across ``radii_arr``. Combines Groups 0, 1, 2, and 3 in
	pure NumPy without invoking SLSQP.

	Args:
		centers: Array of shape ``(d, 3)`` whose columns are the three equal-radius ball
			centers.
		radii_arr: 1D array of candidate radii for the three equal balls (non-positive
			entries yield ``np.inf``).
		target: Length-``d`` query point (the singleton-colour vertex).

	Returns:
		1D ``float64`` array of length ``len(radii_arr)`` containing the exact distance
		:math:`\mathrm{dist}(\text{target}, D(a_0, r) \cap D(a_1, r) \cap D(a_2, r))`
		for each ``r`` in ``radii_arr``, or ``np.inf`` where the three balls are disjoint.
	"""
	out = np.full(radii_arr.shape[0], np.inf, dtype=np.float64)
	center_0, center_1, center_2 = centers[:, 0], centers[:, 1], centers[:, 2]
	max_pair_dist = max(
		float(np.linalg.norm(center_1 - center_0)),
		float(np.linalg.norm(center_2 - center_0)),
		float(np.linalg.norm(center_2 - center_1)),
	)
	valid = (radii_arr > 0.0) & (2.0 * radii_arr * (1.0 + _TOL) >= max_pair_dist)
	if not np.any(valid):
		return out

	valid_r = radii_arr[valid]
	dists_to_target = np.linalg.norm(centers - target[:, None], axis=0)
	# Group 0: target already lies inside all three balls when r >= max_i ||target - a_i||.
	best = np.where(valid_r * (1.0 + _TOL) >= float(np.max(dists_to_target)), 0.0, np.inf)
	best = np.minimum(
		best, _three_equal_balls_group1(centers, target, dists_to_target, valid_r, max_pair_dist)
	)
	best = np.minimum(best, _three_equal_balls_group2(centers, target, valid_r, max_pair_dist))
	best = np.minimum(best, _three_equal_balls_group3(centers, target, valid_r * valid_r))
	out[valid] = best
	return out


class ChromaticDelCechMultifiltration(ChromaticMultifiltration):
	r"""Multiparameter chromatic Delaunay--Čech filtration (Section 4.3).

	For a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` colours and parameter vector :math:`\mathbf{r} \in \mathbb{R}_{\ge 0}^s`,
	the chromatic Delaunay--Čech complex is:

	.. math::

		\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
		\check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu).

	A simplex :math:`\sigma \in \mathrm{Del}(X, \mu)` with strictly positive radii on all
	present colours belongs to :math:`\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu)` iff the
	closed balls :math:`\{D(x_v, r_{\mu(v)})\}_{v \in \sigma}` have non-empty common
	intersection. On the boundary (:math:`r_c = 0` for some colour :math:`c`), membership
	follows the Voronoi-restricted convention inherited from
	:class:`ChromaticMultifiltration`.
	"""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		r"""Construct the multiparameter chromatic Delaunay--Čech filtration.

		Computes the chromatic Delaunay complex :math:`\mathrm{Del}(X, \mu)` and
		precomputes exact 1-parameter Čech radii for monochromatic simplices only (via
		in-place :func:`chalc.chromatic.intersect_with_cech`), avoiding unnecessary
		miniball solves on polychromatic simplices.

		Args:
			points: Array of shape ``(d, n)`` whose columns are ``n`` distinct finite
				points in :math:`\mathbb{R}^d` (:math:`d \ge 1`).
			colours: Sequence or 1D NumPy array of length ``n`` assigning an integer
				colour label to each point.

		Raises:
			ValueError: If ``points`` or ``colours`` fails validation (see
				:class:`ChromaticMultifiltration`).
		"""
		super().__init__(points, colours)
		num_points = self._points.shape[1]
		mono_filt = Filtration(num_points, max(0, self.dimension))
		for vert in range(num_points):
			mono_filt.get_simplex(0, vert).set_colour(int(self._colours[vert]))
		for dim in range(1, self.dimension + 1):
			for simplex in self._base_complex.simplices_in_dimension(dim):
				if len(simplex.colours) == 1:
					mono_filt.add_simplex(simplex.vertices, 0.0)
		mono_filt.propagate_colours()
		chromatic.intersect_with_cech(mono_filt, self._points)
		self._mono_radius: dict[SimplexTuple, float] = {
			tuple(simplex.vertices): simplex.filtration_value
			for dim in range(1, mono_filt.dimension + 1)
			for simplex in mono_filt.simplices_in_dimension(dim)
		}

	def _get_mono_radius(self, verts: SimplexTuple) -> float | None:
		"""Return the precomputed Čech radius of a monochromatic simplex, or ``None``."""
		return self._mono_radius.get(verts)

	def _closed_form_ray_birth_interior(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
	) -> float | None:
		"""Return exact interior ray birth for monochromatic simplices and bichromatic edges.

		For a bichromatic edge ``{v0, v1}``, balls ``D(x_v0, t * q_0)`` and
		``D(x_v1, t * q_1)`` first touch at ``t = ||x_v0 - x_v1||_2 / (q_0 + q_1)``.
		"""
		mono_birth = super()._closed_form_ray_birth_interior(verts, ray_dir)
		if mono_birth is not None:
			return mono_birth
		if len(verts) == _EDGE_VERTS:
			v0, v1 = verts
			edge_len = float(np.linalg.norm(self._points[:, v0] - self._points[:, v1]))
			return edge_len / float(ray_dir[self._colours[v0]] + ray_dir[self._colours[v1]])
		return None

	def _find_singleton_colour(
		self,
		verts: SimplexTuple,
		axes: list[Vector] | None = None,
	) -> tuple[int, int, tuple[int, ...]] | None:
		"""Locate a colour appearing with multiplicity 1 in ``verts``, if one exists.

		When ``axes`` is supplied, selects the singleton colour with the largest grid
		axis so axis elimination removes the largest dimension from the grid sweep.

		Args:
			verts: Sorted vertex tuple of a simplex.
			axes: Optional list of grid axes used to break ties in favour of the longest
				axis.

		Returns:
			A tuple ``(singleton_colour, singleton_vertex, other_vertices)`` if some
			colour occurs exactly once in ``verts``, or ``None`` if every colour present
			in ``verts`` has multiplicity ``>= 2``.
		"""
		verts_by_col: dict[int, list[int]] = {}
		for vert in verts:
			verts_by_col.setdefault(int(self._colours[vert]), []).append(vert)
		singletons = [(col, vs[0]) for col, vs in verts_by_col.items() if len(vs) == 1]
		if not singletons:
			return None
		if axes is not None:
			single_colour, single_vert = max(singletons, key=lambda item: axes[item[0]].shape[0])
		else:
			single_colour, single_vert = singletons[0]
		other_verts = tuple(vert for vert in verts if vert != single_vert)
		return single_colour, single_vert, other_verts

	def _pick_drop_colour(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		axes: list[Vector],
	) -> int | None:
		"""Drop the singleton colour with the longest grid axis, if any singleton exists."""
		found = self._find_singleton_colour(verts, axes=axes)
		return None if found is None else found[0]

	def _min_radius_for_colour(
		self,
		verts: SimplexTuple,
		target_col: int,
		other_radii: dict[int, float],
	) -> float:
		"""Compute exact minimum radius for a singleton colour ``target_col`` in Delaunay--Čech.

		When ``target_col`` has a unique vertex ``x_t`` in ``verts``, the minimum radius
		equals the Euclidean distance from ``x_t`` to the intersection of the remaining
		balls, solved in closed form for edges, triangles (``d >= 2``), tetrahedra
		(``d >= 3``), and 1D intervals, or via SLSQP projection for larger simplices.
		"""
		target_verts = [vert for vert in verts if int(self._colours[vert]) == target_col]
		if len(target_verts) != 1:
			return math.inf
		target_pt = self._points[:, target_verts[0]]
		other_verts = [vert for vert in verts if vert != target_verts[0]]
		other_r = np.array(
			[other_radii[int(self._colours[vert])] for vert in other_verts], dtype=np.float64
		)
		ambient_dim = self._points.shape[0]
		if len(other_verts) == 1:
			edge_dist = float(np.linalg.norm(target_pt - self._points[:, other_verts[0]]))
			result = max(0.0, edge_dist - float(other_r[0]))
		elif len(other_verts) == _EDGE_VERTS and ambient_dim >= _DIM_2D:
			result = float(
				_delcech_two_ball_dist_nd(
					self._points[:, other_verts[0]],
					self._points[:, other_verts[1]],
					target_pt,
					np.array([other_r[0]], dtype=np.float64),
					np.array([other_r[1]], dtype=np.float64),
				)[0]
			)
		elif len(other_verts) == _TRI_VERTS and ambient_dim >= _DIM_3D:
			result = _delcech_three_ball_dist_nd(self._points[:, other_verts], other_r, target_pt)
		elif ambient_dim == 1:
			centers_1d = self._points[0, other_verts]
			lo_end = float(np.max(centers_1d - other_r))
			hi_end = float(np.min(centers_1d + other_r))
			target_x = float(target_pt[0])
			scale = max(float(np.max(other_r)), abs(hi_end - lo_end), _MIN_SCALE)
			result = (
				math.inf
				if lo_end > hi_end + _TOL * scale
				else max(0.0, lo_end - target_x, target_x - hi_end)
			)
		else:
			result = _project_onto_ball_poly_nd(target_pt, self._points[:, other_verts], other_r)
		return result

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Test whether the balls ``D(x_v, radii[mu(v)])`` for ``v in verts`` intersect."""
		mono_radius = self._mono_radius.get(verts)
		if mono_radius is not None:
			return float(radii[self._colours[verts[0]]]) * (1.0 + _TOL) >= mono_radius

		if len(verts) == _EDGE_VERTS:
			v0, v1 = verts
			edge_len = float(np.linalg.norm(self._points[:, v0] - self._points[:, v1]))
			return (
				float(radii[self._colours[v0]] + radii[self._colours[v1]]) * (1.0 + _TOL)
				>= edge_len
			)

		ambient_dim = self._points.shape[0]
		if ambient_dim == 1:
			centers = self._points[:, list(verts)]
			simplex_radii = np.array([radii[self._colours[v]] for v in verts], dtype=np.float64)
			lo_end = float(np.max(centers[0, :] - simplex_radii))
			hi_end = float(np.min(centers[0, :] + simplex_radii))
			scale = max(float(np.max(simplex_radii)), abs(hi_end - lo_end), _MIN_SCALE)
			return lo_end <= hi_end + _TOL * scale

		# Closed-form singleton-colour fast paths for triangles (d >= 2) and tetrahedra (d >= 3).
		if (len(verts) == _TRI_VERTS and ambient_dim >= _DIM_2D) or (
			len(verts) == _TET_VERTS and ambient_dim >= _DIM_3D
		):
			found = self._find_singleton_colour(verts)
			if found is not None:
				single_col, _single_vert, other_verts = found
				other_map = {
					int(self._colours[v]): float(radii[self._colours[v]]) for v in other_verts
				}
				r_star = self._min_radius_for_colour(verts, single_col, other_map)
				return float(radii[single_col]) * (1.0 + _TOL) >= r_star

		centers = self._points[:, list(verts)]
		simplex_radii = np.array([radii[self._colours[v]] for v in verts], dtype=np.float64)
		if ambient_dim == _DIM_2D:
			return _disks_intersect_2d(centers, simplex_radii)
		return _solve_ball_feasibility_nd(centers, simplex_radii)

	def _grid_corners_pair(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract 2-colour grid corners via closed-form curves for edges, triangles, and tets.

		Falls back to the generic staircase walk for remaining 2-colour simplices such as
		3D ``(2, 2)`` tetrahedra.
		"""
		if len(verts) == _EDGE_VERTS:
			v0, v1 = verts
			edge_len = float(np.linalg.norm(self._points[:, v0] - self._points[:, v1]))
			r1_star = np.where(axis_0 > 0.0, np.maximum(0.0, edge_len - axis_0), np.inf)
			return _corners_from_curve_2d(
				axis_0,
				axis_1,
				r1_star,
				self._boundary_min_other_radius(verts, col_0)
				if _axis_has_zero(axis_0)
				else math.inf,
				self._boundary_min_other_radius(verts, col_1)
				if _axis_has_zero(axis_1)
				else math.inf,
			)

		ambient_dim = self._points.shape[0]
		found = self._find_singleton_colour(verts)
		if found is not None:
			single_col, single_vert, other_verts = found
			pair_col = col_1 if single_col == col_0 else col_0
			swapped = pair_col == col_1
			axis_pair, axis_single = (axis_1, axis_0) if swapped else (axis_0, axis_1)

			if len(verts) == _TRI_VERTS and ambient_dim >= _DIM_2D:
				r_single_star = _delcech_two_ball_dist_nd(
					self._points[:, other_verts[0]],
					self._points[:, other_verts[1]],
					self._points[:, single_vert],
					axis_pair,
					axis_pair,
				)
				return _corners_from_curve_2d(
					axis_pair,
					axis_single,
					r_single_star,
					self._boundary_min_other_radius(verts, pair_col)
					if _axis_has_zero(axis_pair)
					else math.inf,
					self._boundary_min_other_radius(verts, single_col)
					if _axis_has_zero(axis_single)
					else math.inf,
					swapped=swapped,
				)

			if len(verts) == _TET_VERTS and ambient_dim >= _DIM_3D:
				other_pts = self._points[:, list(other_verts)]
				target_pt = self._points[:, single_vert]
				r_single_star = _delcech_three_equal_ball_dist_nd(other_pts, axis_pair, target_pt)
				return _corners_from_curve_2d(
					axis_pair,
					axis_single,
					r_single_star,
					self._boundary_min_other_radius(verts, pair_col)
					if _axis_has_zero(axis_pair)
					else math.inf,
					self._boundary_min_other_radius(verts, single_col)
					if _axis_has_zero(axis_single)
					else math.inf,
					swapped=swapped,
				)

		# Remaining 2-colour simplices (for example, (2, 2) tetrahedra in 3D) use the generic walk.
		return self._grid_corners_pair_generic(verts, col_0, col_1, axis_0, axis_1)
