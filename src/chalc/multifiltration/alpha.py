r"""Multiparameter chromatic alpha filtration and Voronoi-polyhedron geometry helpers.

Implements :class:`ChromaticAlphaMultifiltration` for Section 4.2 of
*Multiparameter Chromatic Filtrations*:

.. math::

	\mathcal{A}_{\mathbf{r}}(X, \mu) =
	\mathrm{Nerve}\!\left\{
		D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})
	\right\}_{x \in X}.

For any simplex :math:`\sigma \in \mathrm{Del}(X, \mu)`, every witness point
:math:`y \in \bigcap_{v \in \sigma} \mathrm{Vor}(x_v, X_{\mu(v)})` lies in a convex
polyhedron :math:`P(\sigma)` defined by same-colour equidistance hyperplanes (linear
equalities) and Voronoi-neighbour separating halfspaces (linear inequalities). All
helpers in this module construct and query anchor-shifted, affine-reduced
representations of :math:`P(\sigma)`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from chalc import chromatic
from chalc.multifiltration import (
	_BIPARAM,
	_DET_TOL,
	_DIM_2D,
	_DIM_3D,
	_HP_TOL,
	_MIN_SCALE,
	_RANK_TOL,
	_TOL,
	ChromaticMultifiltration,
	PointArray,
	SimplexTuple,
	Vector,
	_axis_has_zero,
	_circle_intersections_2d,
	_corners_from_curve_2d,
	_disk_candidates_2d,
	_pairwise_disks_compatible,
	_problem_scale,
	_project_onto_ball_poly_nd,
	_project_onto_ball_poly_nd_with_point,
	_solve_ball_feasibility_nd,
	_validate_points_and_colours,
)

if TYPE_CHECKING:
	from collections.abc import Iterator, Sequence

	from numpy.typing import ArrayLike

__all__ = ["ChromaticAlphaMultifiltration"]


def _clip_line_nd(
	line_origin: Vector,
	line_dir: Vector,
	ineq_a: np.ndarray,
	ineq_b: Vector,
) -> tuple[float, float]:
	r"""Clip a parameterized line against a system of linear halfspaces in :math:`\mathbb{R}^d`.

	Finds the closed parameter interval ``[s_min, s_max]`` of all real scalars ``s``
	such that the point ``y(s) = line_origin + s * line_dir`` satisfies every linear
	inequality ``ineq_a[k] . y(s) <= ineq_b[k]``. Each halfspace contributes a bound
	``(ineq_a[k] . line_dir) * s <= ineq_b[k] - ineq_a[k] . line_origin``.

	Args:
		line_origin: Length-``d`` base point ``p_0`` on the line.
		line_dir: Length-``d`` non-zero direction vector ``u`` of the line (typically
			unit-length).
		ineq_a: Halfspace normal matrix of shape ``(num_ineq, d)``.
		ineq_b: Halfspace right-hand side vector of length ``num_ineq``.

	Returns:
		A pair ``(s_min, s_max)`` (with ``-math.inf`` / ``math.inf`` for unbounded ends).
		Returns the empty interval ``(1.0, -1.0)`` when a parallel halfspace contradicts
		the line; note that caller must also check ``s_min <= s_max`` in case opposite
		slopes yield an empty interval.
	"""
	s_min, s_max = -math.inf, math.inf
	if ineq_a.shape[0] == 0:
		return s_min, s_max
	origin_norm = float(np.linalg.norm(line_origin))
	for normal_row, rhs_val in zip(ineq_a, ineq_b, strict=True):
		slope = float(np.dot(normal_row, line_dir))
		slack = float(rhs_val - np.dot(normal_row, line_origin))
		row_norm = float(np.linalg.norm(normal_row))
		row_scale = max(abs(float(rhs_val)), row_norm * origin_norm, _MIN_SCALE)
		if abs(slope) <= _DET_TOL * max(row_norm, _MIN_SCALE):
			# Line is parallel to this halfspace boundary: either always feasible or always outside.
			if slack < -_TOL * row_scale:
				return 1.0, -1.0
		elif slope > 0.0:
			s_max = min(s_max, slack / slope)
		else:
			s_min = max(s_min, slack / slope)
	return s_min, s_max


def _line_circle_intersections_2d(
	normal: Vector,
	rhs: float,
	center: Vector,
	radius: float,
) -> list[Vector]:
	r"""Compute all intersection points of a 2D line and a 2D circle.

	Intersects the line :math:`L = \{y \in \mathbb{R}^2 : n \cdot y = b\}` with the
	circle :math:`S = \{y \in \mathbb{R}^2 : \|y - c\|_2 = r\}` by dropping the
	orthogonal foot ``foot`` from ``center`` onto ``L`` and offsetting along the unit
	tangent vector by ``sqrt(r^2 - ||foot - center||_2^2)``.

	Args:
		normal: Length-2 normal vector ``n`` defining the line.
		rhs: Scalar right-hand side ``b`` defining the line ``n . y = b``.
		center: Length-2 center ``c`` of the circle.
		radius: Non-negative radius ``r`` of the circle.

	Returns:
		A list of 0, 1 (tangent line), or 2 (secant line) length-2 ``float64``
		intersection points.
	"""
	normal_norm_sq = float(np.dot(normal, normal))
	if normal_norm_sq <= _DET_TOL * _DET_TOL:
		return []
	signed_offset = (float(np.dot(normal, center)) - rhs) / normal_norm_sq
	foot = center - signed_offset * normal
	foot_dist_sq = float(np.dot(foot - center, foot - center))
	radius_sq = radius * radius
	chord_half_sq = radius_sq - foot_dist_sq
	sq_scale = max(radius_sq, foot_dist_sq)
	if chord_half_sq < -_TOL * sq_scale:
		return []
	if chord_half_sq <= _TOL * sq_scale:
		return [foot]
	unit_tangent = np.array([-normal[1], normal[0]], dtype=np.float64) / math.sqrt(normal_norm_sq)
	tangent_offset = math.sqrt(chord_half_sq) * unit_tangent
	return [foot + tangent_offset, foot - tangent_offset]


def _alpha_segment_dist_nd(
	line_origin: Vector,
	line_dir: Vector,
	ball_center: Vector,
	target: Vector,
	ball_radii: Vector,
	*,
	s_min: float,
	s_max: float,
) -> Vector:
	"""Compute vectorized distance from ``target`` to a 1D line segment intersected with a ball.

	Used when a 2-colour Chromatic Alpha simplex has 1-dimensional Voronoi polyhedron
	(such as 2D ``(2, 1)`` triangles and all 3D bichromatic tetrahedra), so the feasible
	polyhedron is the line segment ``S = {line_origin + s * line_dir : s_min <= s <= s_max}``.
	For each radius ``r_0`` in ``ball_radii``:

	1. Intersecting ``D(ball_center, r_0)`` with the line yields the interval
		``[s_ball - delta, s_ball + delta]``, where
		``s_ball = -(line_origin - ball_center) . line_dir`` and
		``delta = sqrt(r_0^2 - d_ball_perp^2)``.
	2. Intersecting with ``[s_min, s_max]`` gives the feasible segment ``[lo, hi]``.
	3. By Pythagoras, the closest point on ``[lo, hi]`` to ``target`` is
		``s_star = clip(s_target, lo, hi)`` with Euclidean distance
		``sqrt((s_star - s_target)^2 + d_target_perp^2)``.

	Args:
		line_origin: Length-``d`` base point ``p_0`` on the line.
		line_dir: Length-``d`` unit direction vector ``u`` of the line.
		ball_center: Length-``d`` representative center for the swept colour (colour 0).
		target: Length-``d`` representative center for the dependent colour (colour 1).
		ball_radii: 1D array of candidate radii ``r_0`` for ``ball_center`` (non-positive
			entries yield ``np.inf``).
		s_min: Lower line-parameter bound of the Voronoi polyhedron segment (may be ``-inf``).
		s_max: Upper line-parameter bound of the Voronoi polyhedron segment (may be ``+inf``).

	Returns:
		1D ``float64`` array of length ``len(ball_radii)`` containing the exact distance
		from ``target`` to ``S cap D(ball_center, r_0)`` for each ``r_0``, or ``np.inf``
		where the intersection is empty.
	"""
	out = np.full(ball_radii.shape[0], np.inf, dtype=np.float64)
	s_scale = max(
		abs(s_min) if math.isfinite(s_min) else 0.0,
		abs(s_max) if math.isfinite(s_max) else 0.0,
		float(np.linalg.norm(line_origin - ball_center)),
		float(np.linalg.norm(line_origin - target)),
		_MIN_SCALE,
	)
	if s_min > s_max + _TOL * s_scale:
		return out

	# Decompose (line_origin - ball_center) along and perpendicular to unit vector line_dir.
	delta_ball = line_origin - ball_center
	proj_ball = float(np.dot(delta_ball, line_dir))
	d_ball_perp_sq = max(0.0, float(np.dot(delta_ball, delta_ball)) - proj_ball * proj_ball)

	# Parameter s_target of the orthogonal foot of target on the line, and squared height to line.
	delta_target = line_origin - target
	s_target = -float(np.dot(delta_target, line_dir))
	d_target_perp_sq = max(0.0, float(np.dot(delta_target, delta_target)) - s_target * s_target)

	r0_sq = ball_radii * ball_radii
	discriminant = r0_sq - d_ball_perp_sq
	valid_disc = (ball_radii > 0.0) & (discriminant >= -_TOL * np.maximum(r0_sq, d_ball_perp_sq))
	if not np.any(valid_disc):
		return out

	half_chord = np.sqrt(np.maximum(0.0, discriminant[valid_disc]))
	lo_s = np.maximum(s_min, -proj_ball - half_chord)
	hi_s = np.minimum(s_max, -proj_ball + half_chord)
	interval_scale = np.maximum(np.maximum(np.abs(lo_s), np.abs(hi_s)), s_scale)
	nonempty = lo_s <= hi_s + _TOL * interval_scale
	if not np.any(nonempty):
		return out

	lo_ok = lo_s[nonempty]
	hi_ok = np.maximum(lo_ok, hi_s[nonempty])
	s_star = np.clip(s_target, lo_ok, hi_ok)
	dists = np.sqrt((s_star - s_target) ** 2 + d_target_perp_sq)
	valid_indices = np.flatnonzero(valid_disc)[nonempty]
	out[valid_indices] = dists
	return out


def _alpha_segment_dist_multi_nd(
	line_origin: Vector,
	line_dir: Vector,
	other_centers: PointArray,
	other_radii: Vector,
	target: Vector,
	*,
	s_min: float,
	s_max: float,
) -> float:
	"""Compute exact distance from ``target`` to a 1D segment intersected with multiple balls.

	Scalar multi-colour counterpart to :func:`_alpha_segment_dist_nd`, used when a
	3-or-more-colour Chromatic Alpha simplex has 1-dimensional Voronoi polyhedron
	``S = {line_origin + s * line_dir : s_min <= s <= s_max}``. Intersects ``[s_min, s_max]``
	sequentially with the 1D chord interval of each ball ``D(other_centers[:, k], other_radii[k])``
	and projects ``target`` onto the resulting interval.

	Args:
		line_origin: Length-``d`` base point on the line.
		line_dir: Length-``d`` unit direction vector of the line.
		other_centers: Array of shape ``(d, m)`` whose columns are the representative
			centers of all non-target colours.
		other_radii: Length-``m`` array of positive radii for ``other_centers``.
		target: Length-``d`` representative center of the eliminated colour.
		s_min: Lower line-parameter bound of the Voronoi polyhedron segment.
		s_max: Upper line-parameter bound of the Voronoi polyhedron segment.

	Returns:
		Exact minimum Euclidean distance from ``target`` to the intersection of ``S`` and
		all balls, or ``math.inf`` if the intersection is empty.
	"""
	s_scale = max(
		abs(s_min) if math.isfinite(s_min) else 0.0,
		abs(s_max) if math.isfinite(s_max) else 0.0,
		float(np.linalg.norm(line_origin - target)),
		float(np.max(other_radii)) if other_radii.shape[0] > 0 else 0.0,
		_MIN_SCALE,
	)
	if s_min > s_max + _TOL * s_scale:
		return math.inf

	lo_s, hi_s = s_min, s_max
	for ball_idx in range(other_centers.shape[1]):
		delta = line_origin - other_centers[:, ball_idx]
		proj_along = float(np.dot(delta, line_dir))
		d_perp_sq = max(0.0, float(np.dot(delta, delta)) - proj_along * proj_along)
		radius_sq = float(other_radii[ball_idx]) ** 2
		discriminant = radius_sq - d_perp_sq
		if discriminant < -_TOL * max(radius_sq, d_perp_sq):
			return math.inf
		half_chord = math.sqrt(max(0.0, discriminant))
		lo_s = max(lo_s, -proj_along - half_chord)
		hi_s = min(hi_s, -proj_along + half_chord)
		cur_scale = max(
			abs(lo_s) if math.isfinite(lo_s) else 0.0,
			abs(hi_s) if math.isfinite(hi_s) else 0.0,
			s_scale,
		)
		if lo_s > hi_s + _TOL * cur_scale:
			return math.inf

	delta_target = line_origin - target
	s_target = -float(np.dot(delta_target, line_dir))
	d_target_perp_sq = max(0.0, float(np.dot(delta_target, delta_target)) - s_target * s_target)
	s_star = min(max(s_target, lo_s), max(lo_s, hi_s))
	return math.sqrt((s_star - s_target) ** 2 + d_target_perp_sq)


def _normalize_2d_halfplanes(
	normals: np.ndarray,
	rhs: Vector,
	scale: float,
) -> tuple[np.ndarray, Vector] | None:
	"""Re-normalize projected 2D halfplanes ``normals @ u <= rhs`` to unit-length normals.

	When 3D (or higher-dimensional) unit-normal Voronoi inequalities are projected onto a
	2D affine subspace via ``normals = ineq_a @ q_basis``, rows nearly orthogonal to the
	plane shrink in norm (or vanish completely). Rows with near-zero norm are either
	trivially satisfied (``rhs >= -tol``) and dropped, or contradictory (``rhs < -tol``),
	certifying that the projected polygon is empty.

	Args:
		normals: Raw 2D normal matrix of shape ``(num_hp, 2)``.
		rhs: Raw right-hand side vector of length ``num_hp``.
		scale: Positive local length scale for the zero-normal feasibility tolerance.

	Returns:
		A pair ``(unit_normals, scaled_rhs)`` with every row of ``unit_normals`` having
		Euclidean norm ``1.0``, or ``None`` if any zero-normal row is infeasible.
	"""
	if normals.shape[0] == 0:
		return normals, rhs
	row_norms = np.hypot(normals[:, 0], normals[:, 1])
	zero_tol = _TOL * max(scale, float(np.max(np.abs(rhs))), _MIN_SCALE)
	zero_mask = row_norms <= _DET_TOL
	if np.any(zero_mask) and np.any(rhs[zero_mask] < -zero_tol):
		return None
	keep_mask = ~zero_mask
	if not np.any(keep_mask):
		return np.zeros((0, _DIM_2D), dtype=np.float64), np.zeros(0, dtype=np.float64)
	return normals[keep_mask] / row_norms[keep_mask, None], rhs[keep_mask] / row_norms[keep_mask]


def _dedup_parallel_halfplanes_2d(
	normals: np.ndarray,
	rhs: Vector,
	scale: float,
) -> tuple[np.ndarray, Vector] | None:
	r"""Merge parallel 2D halfplanes and reject contradictory antiparallel pairs.

	For unit-normal halfplanes ``n_i . u <= b_i`` in :math:`\mathbb{R}^2`:

	* If two rows are antiparallel (``n_i . n_j < -1 + _DET_TOL``) and
		``b_i + b_j < -_TOL * scale``, the strip ``-b_j <= n_i . u <= b_i`` is strictly
		empty and ``None`` is returned immediately.
	* Among any group of parallel rows (``n_i . n_j > 1 - _DET_TOL``), only the tightest
		halfplane (smallest ``b_i``) can be active; all looser duplicates are discarded.

	Args:
		normals: Unit-normal matrix of shape ``(num_hp, 2)``.
		rhs: Right-hand side vector of length ``num_hp``.
		scale: Positive local length scale for the strip-emptiness tolerance.

	Returns:
		Deduplicated ``(normals, rhs)`` pair, or ``None`` if antiparallel halfplanes
		prove the feasible region is empty.
	"""
	num_hp = normals.shape[0]
	if num_hp == 0:
		return normals, rhs
	dot_matrix = normals @ normals.T
	strip_tol = _TOL * scale
	# Reject contradictory antiparallel strips n . u <= b_i and -n . u <= b_j with b_i + b_j < 0.
	opp_i, opp_j = np.where(np.triu(dot_matrix < -1.0 + _DET_TOL, k=1))
	for idx_i, idx_j in zip(opp_i, opp_j, strict=True):
		if float(rhs[idx_i]) + float(rhs[idx_j]) < -strip_tol:
			return None

	visited = np.zeros(num_hp, dtype=bool)
	kept_indices: list[int] = []
	for idx_i in range(num_hp):
		if visited[idx_i]:
			continue
		parallel_group = np.flatnonzero((~visited) & (dot_matrix[idx_i] > 1.0 - _DET_TOL))
		visited[parallel_group] = True
		tightest_idx = int(parallel_group[int(np.argmin(rhs[parallel_group]))])
		kept_indices.append(tightest_idx)
	return normals[kept_indices], rhs[kept_indices]


def _dedup_vertices_2d(raw_verts: np.ndarray, scale: float) -> np.ndarray:
	"""Deduplicate nearly coincident 2D polygon vertices (such as 3-way Voronoi corners).

	Two candidate intersection points within ``_HP_TOL * max(scale, ||pt||_2)`` are
	collapsed to a single representative vertex so downstream vertex-incidence counts
	accurately distinguish true polygon edges from degenerate multi-line intersections.

	Args:
		raw_verts: Array of shape ``(num_raw, 2)`` containing feasible pairwise line
			intersections.
		scale: Positive characteristic length scale of the polygon.

	Returns:
		Array of shape ``(num_unique, 2)`` containing distinct 2D polygon vertices.
	"""
	if raw_verts.shape[0] <= 1:
		return raw_verts
	kept: list[Vector] = []
	for pt in raw_verts:
		pt_tol = _HP_TOL * max(scale, float(np.hypot(pt[0], pt[1])))
		if all(float(np.hypot(pt[0] - prev[0], pt[1] - prev[1])) > pt_tol for prev in kept):
			kept.append(pt)
	return np.array(kept, dtype=np.float64)


def _select_active_halfplanes_2d(
	normals: np.ndarray,
	rhs: Vector,
	verts: np.ndarray,
	scale: float,
) -> np.ndarray:
	"""Select the non-redundant (facet-defining) halfplanes of a 2D convex polygon.

	Given deduplicated finite vertices ``verts`` of ``P = {u : normals @ u <= rhs}``:

	* On a full-dimensional 2D polygon (bounded or unbounded), halfplane ``k`` defines a
		1D boundary facet iff either (a) halfplane ``k`` is tight at at least 2 distinct
		finite vertices (a bounded edge), or (b) halfplane ``k`` is tight at exactly 1
		finite vertex and one of its unit tangent directions ``+-t_k = +-(-n_ky, n_kx)``
		lies in the recession cone ``{w : normals @ w <= 0}`` (an unbounded boundary ray).
		Corner-tangent halfplanes that touch only 1 vertex without a feasible recession ray
		are pruned.
	* On degenerate 1D pinched segments (2 vertices trapped between an antiparallel pair
		with ``b_i + b_j <= tol``) or 0D single-point polygons (no active 1D facet), every
		halfplane tight at at least 1 vertex is retained so the degenerate geometry stays
		exact.

	Args:
		normals: Deduplicated unit-normal matrix of shape ``(num_hp, 2)``.
		rhs: Matching right-hand side vector of length ``num_hp``.
		verts: Deduplicated finite vertices of shape ``(num_verts, 2)`` (non-empty).
		scale: Positive characteristic length scale of the polygon.

	Returns:
		Boolean mask of length ``num_hp`` marking active halfplanes to retain.
	"""
	vert_scales = np.maximum(np.linalg.norm(verts, axis=1), scale)
	tight_mask = np.abs(normals @ verts.T - rhs[:, None]) <= _HP_TOL * vert_scales[None, :]
	tight_counts = np.sum(tight_mask, axis=1)

	# Degenerate 1D zero-width segment: 2 vertices pinched between opposite parallel normals.
	if verts.shape[0] == _DIM_2D:
		dot_matrix = normals @ normals.T
		opp_i, opp_j = np.where(np.triu(dot_matrix < -1.0 + _DET_TOL, k=1))
		if any(
			float(rhs[idx_i]) + float(rhs[idx_j]) <= _HP_TOL * scale
			for idx_i, idx_j in zip(opp_i, opp_j, strict=True)
		):
			return tight_counts >= 1

	# Full-dimensional case: keep bounded edges (count >= 2) and active unbounded rays.
	keep_mask = tight_counts >= _DIM_2D
	for hp_idx in np.flatnonzero(tight_counts == 1):
		tangent_k = np.array([-normals[hp_idx, 1], normals[hp_idx, 0]], dtype=np.float64)
		recession_proj = normals @ tangent_k
		if bool(np.all(recession_proj <= _HP_TOL)) or bool(np.all(recession_proj >= -_HP_TOL)):
			keep_mask[hp_idx] = True
	if not np.any(keep_mask):
		# Degenerate 0D single-point polygon: retain all tight halfplanes defining {v}.
		keep_mask = tight_counts >= 1
	return keep_mask


def _intersect_halfplanes_2d(
	normals: np.ndarray,
	rhs: Vector,
) -> tuple[np.ndarray, Vector, np.ndarray] | None:
	r"""Compute active halfplanes and finite vertices of a 2D halfplane intersection.

	Solves all non-parallel pairwise line intersections simultaneously via vectorized 2x2
	Cramer's rule, filters feasible intersections in one matrix multiply, deduplicates
	coincident vertices, and prunes redundant halfplanes via
	:func:`_select_active_halfplanes_2d`.

	Args:
		normals: Unit-normal matrix of shape ``(num_hp, 2)`` defining halfplanes
			``normals @ u <= rhs`` in :math:`\mathbb{R}^2`.
		rhs: Right-hand side vector of length ``num_hp``.

	Returns:
		A tuple ``(active_normals, active_rhs, finite_verts)`` where ``active_normals``
		and ``active_rhs`` describe the pruned halfplanes and ``finite_verts`` has shape
		``(num_verts, 2)`` (empty when the feasible set has no finite corners, such as a
		single halfplane or an infinite strip). Returns ``None`` if antiparallel
		halfplanes prove the intersection is empty.
	"""
	if normals.shape[0] == 0:
		return normals, rhs, np.zeros((0, _DIM_2D), dtype=np.float64)

	scale = max(float(np.max(np.abs(rhs))), _MIN_SCALE)
	deduped = _dedup_parallel_halfplanes_2d(normals, rhs, scale)
	if deduped is None:
		return None
	normals, rhs = deduped
	num_hp = normals.shape[0]
	if num_hp < _DIM_2D:
		return normals, rhs, np.zeros((0, _DIM_2D), dtype=np.float64)

	pair_i, pair_j = np.triu_indices(num_hp, k=1)
	norm_i = normals[pair_i]
	norm_j = normals[pair_j]
	det = norm_i[:, 0] * norm_j[:, 1] - norm_i[:, 1] * norm_j[:, 0]
	non_parallel = np.abs(det) > _DET_TOL
	if not np.any(non_parallel):
		return normals, rhs, np.zeros((0, _DIM_2D), dtype=np.float64)

	rhs_i = rhs[pair_i[non_parallel]]
	rhs_j = rhs[pair_j[non_parallel]]
	det_ok = det[non_parallel]
	norm_i_ok = norm_i[non_parallel]
	norm_j_ok = norm_j[non_parallel]
	cand_x = (rhs_i * norm_j_ok[:, 1] - norm_i_ok[:, 1] * rhs_j) / det_ok
	cand_y = (norm_i_ok[:, 0] * rhs_j - rhs_i * norm_j_ok[:, 0]) / det_ok
	candidates = np.column_stack([cand_x, cand_y])

	cand_scales = np.maximum(np.linalg.norm(candidates, axis=1), scale)
	feasible_mask = np.all(
		normals @ candidates.T <= rhs[:, None] + _HP_TOL * cand_scales[None, :], axis=0
	)
	raw_verts = candidates[feasible_mask]
	if raw_verts.shape[0] == 0:
		return normals, rhs, np.zeros((0, _DIM_2D), dtype=np.float64)

	verts = _dedup_vertices_2d(raw_verts, scale)
	keep_mask = _select_active_halfplanes_2d(normals, rhs, verts, scale)
	return normals[keep_mask], rhs[keep_mask], verts


def _iter_poly_candidates_2d(
	centers: PointArray,
	radii: Vector,
	normals: np.ndarray,
	rhs: Vector,
	vertices: np.ndarray,
) -> Iterator[Vector]:
	r"""Yield a finite exact witness set for testing overlap of disks and a 2D polygon.

	If the intersection :math:`K = P \cap \bigcap_{k=0}^{m-1} D(c_k, r_k)` in
	:math:`\mathbb{R}^2` is non-empty, then :math:`K` must contain at least one extreme
	or boundary-critical point from the following finite set:

	1. any disk center ``c_k`` or circle-circle intersection (:func:`_disk_candidates_2d`),
	2. any finite vertex of the polygon ``P``,
	3. the radial projection of each disk center ``c_j`` onto every other circle ``S_i``,
	4. the orthogonal projection of each disk center ``c_k`` onto each polygon boundary
		line ``normals[row] . u = rhs[row]``, and
	5. every intersection point between a polygon boundary line and a circle ``S_k``.

	Args:
		centers: Array of shape ``(2, m)`` whose columns are the 2D disk centers ``c_k``.
		radii: Length-``m`` array of non-negative 2D disk radii ``r_k``.
		normals: Active halfplane normal matrix of shape ``(num_hp, 2)`` defining ``P``.
		rhs: Matching halfplane right-hand side vector of length ``num_hp``.
		vertices: Finite polygon vertices of shape ``(num_verts, 2)``.

	Yields:
		Length-2 ``float64`` candidate witness points in :math:`\mathbb{R}^2`.
	"""
	yield from _disk_candidates_2d(centers, radii)
	yield from vertices

	num_disks = centers.shape[1]
	# Closest point on each circle boundary to every other disk center.
	for idx_i in range(num_disks):
		radius_i = float(radii[idx_i])
		for idx_j in range(num_disks):
			if idx_i == idx_j:
				continue
			diff = centers[:, idx_j] - centers[:, idx_i]
			dist = float(np.linalg.norm(diff))
			if dist > _TOL * max(radius_i, _MIN_SCALE):
				yield centers[:, idx_i] + (radius_i / dist) * diff

	# Orthogonal projections of disk centers onto boundary lines and line-circle intersections.
	for normal_row, rhs_val in zip(normals, rhs, strict=True):
		normal_norm_sq = float(np.dot(normal_row, normal_row))
		if normal_norm_sq <= _DET_TOL * _DET_TOL:
			continue
		for disk_idx in range(num_disks):
			center_k = centers[:, disk_idx]
			yield (
				center_k
				- ((float(np.dot(normal_row, center_k)) - float(rhs_val)) / normal_norm_sq)
				* normal_row
			)
			yield from _line_circle_intersections_2d(
				normal_row, float(rhs_val), center_k, float(radii[disk_idx])
			)


@dataclass(slots=True, frozen=True)
class _AlphaEdgeCurve2D:
	r"""Precomputed 2D polygon geometry for evaluating a 2-colour Chromatic Alpha birth curve.

	Consider a 2-colour simplex in Chromatic Alpha whose Voronoi intersection polyhedron
	lies in a 2D affine plane (covering all 2D bichromatic ``(1, 1)`` edges and all 3D
	bichromatic ``(2, 1)`` / ``(1, 2)`` triangles). In orthonormal 2D plane coordinates,
	let ``P`` be the clipped 2D Voronoi polygon and let ``c_0``, ``c_1`` in
	:math:`\mathbb{R}^2` be the projected representative centers of the two colours.
	For any non-negative effective radius ``r_0`` around ``c_0``, we want the exact
	minimum Euclidean distance from ``c_1`` to ``P cap D(c_0, r_0)``.

	By KKT optimality on the convex set ``P cap D(c_0, r_0)``, the minimizer belongs to
	one of five geometric cases whose ``r_0``-independent data are cached in this record
	so :func:`_alpha_edge_dist_2d` can evaluate the entire grid axis in vectorized NumPy:

	* **Cases 1--3 (static feasible points):** ``c_1`` itself (when ``c_1 in P``), every
		finite vertex of ``P``, and the orthogonal projection of ``c_1`` onto every active
		boundary edge of ``P`` (when that projection lies on the clipped edge). Each point
		``p`` is stored as its pair of distances ``(d_0, d_1) = (||p - c_0||_2, ||p - c_1||_2)``
		and is feasible whenever ``r_0 >= d_0``.
	* **Case 4 (clipped radial ray from ``c_0`` toward ``c_1``):** Intersecting the ray
		``c_0 + s * (c_1 - c_0) / ||c_1 - c_0||_2`` (``s >= 0``) with ``P`` produces the
		interval ``[ray_lo, ray_hi]``. Whenever ``r_0`` falls in ``[ray_lo, ray_hi]``, the
		circle point ``c_0 + r_0 * u_01`` lies in ``P`` and has distance ``|dist01 - r_0|``
		from ``c_1``.
	* **Case 5 (circle-edge intersections):** Each active boundary line ``L_i`` of ``P``
		is parameterized by signed arc length ``t`` from ``foot_i`` (the orthogonal foot of
		``c_0`` on ``L_i``) along unit tangent ``t_hat_i``, clipped to ``[t_min, t_max]``.
		The circle of radius ``r_0`` around ``c_0`` meets ``L_i`` at
		``t = +-sqrt(r_0^2 - d0_perp^2)`` whenever ``r_0 >= d0_perp``.

	Attributes:
		dist01: Euclidean distance ``||c_1 - c_0||_2`` between the two 2D centers.
		ray_lo: Lower ray-parameter bound of ``[c_0, c_1)`` inside ``P`` (``>= 0.0``;
			``ray_lo > ray_hi`` when the ray misses ``P`` or ``c_0 == c_1``).
		ray_hi: Upper ray-parameter bound of the ray from ``c_0`` through ``c_1`` inside ``P``.
		static_d0: 1D array of distances ``||p - c_0||_2`` for all static KKT points (Cases 1--3).
		static_d1: 1D array of distances ``||p - c_1||_2`` matching ``static_d0``.
		line_d0_perp: 1D array of perpendicular distances from ``c_0`` to each active edge line.
		line_t_min: 1D array of lower clipped tangent parameters along each active edge line.
		line_t_max: 1D array of upper clipped tangent parameters along each active edge line.
		line_t_c1: 1D array of tangent coordinates of ``c_1 - foot_i`` along each active line.
		line_c1_perp: 1D array of signed normal distances of ``c_1`` from each active line.
		scale: Positive characteristic length scale of ``(c_0, c_1, P)`` for tolerances.
	"""

	dist01: float
	ray_lo: float
	ray_hi: float
	static_d0: Vector
	static_d1: Vector
	line_d0_perp: Vector
	line_t_min: Vector
	line_t_max: Vector
	line_t_c1: Vector
	line_c1_perp: Vector
	scale: float


def _build_alpha_edge_curve_2d(
	center_0: Vector,
	center_1: Vector,
	normals: np.ndarray,
	rhs: Vector,
	vertices: np.ndarray,
) -> _AlphaEdgeCurve2D:
	"""Precompute the :class:`_AlphaEdgeCurve2D` KKT data structure for a 2D Voronoi polygon.

	Args:
		center_0: Length-2 projected center ``c_0`` of the swept colour in local 2D
			plane coordinates.
		center_1: Length-2 projected center ``c_1`` of the dependent colour in local 2D
			plane coordinates.
		normals: Active halfplane normal matrix of shape ``(num_hp, 2)`` defining the 2D
			Voronoi polygon ``P = {u : normals @ u <= rhs}``.
		rhs: Matching right-hand side vector of length ``num_hp``.
		vertices: Deduplicated finite vertices of ``P`` of shape ``(num_verts, 2)``.

	Returns:
		Populated :class:`_AlphaEdgeCurve2D` ready for vectorized evaluation via
		:func:`_alpha_edge_dist_2d`.
	"""
	diff01 = center_1 - center_0
	dist01 = float(np.hypot(diff01[0], diff01[1]))
	scale = max(
		dist01,
		float(np.hypot(center_0[0], center_0[1])),
		float(np.hypot(center_1[0], center_1[1])),
		float(np.max(np.abs(rhs))) if rhs.shape[0] > 0 else 0.0,
		_MIN_SCALE,
	)
	lin_tol = _TOL * scale

	# Case 4: clip the ray starting at center_0 in direction (center_1 - center_0) against P.
	if dist01 > lin_tol:
		unit_01 = diff01 / dist01
		ray_lo, ray_hi = _clip_line_nd(center_0, unit_01, normals, rhs)
		ray_lo = max(0.0, ray_lo)
	else:
		ray_lo, ray_hi = 1.0, -1.0

	static_d0_list: list[float] = []
	static_d1_list: list[float] = []

	# Case 1: center_1 itself is a zero-distance witness whenever center_1 lies inside P.
	if normals.shape[0] == 0 or bool(np.all(normals @ center_1 <= rhs + lin_tol)):
		static_d0_list.append(dist01)
		static_d1_list.append(0.0)

	# Case 2: every finite vertex of P is a static KKT candidate once covered by D(c_0, r_0).
	for vert in vertices:
		static_d0_list.append(float(np.hypot(vert[0] - center_0[0], vert[1] - center_0[1])))
		static_d1_list.append(float(np.hypot(vert[0] - center_1[0], vert[1] - center_1[1])))

	# Case 3 (edge projections of center_1) & Case 5 (clipped boundary lines for circle-line hits).
	line_d0_perp: list[float] = []
	line_t_min: list[float] = []
	line_t_max: list[float] = []
	line_t_c1: list[float] = []
	line_c1_perp: list[float] = []

	for normal_row, rhs_val in zip(normals, rhs, strict=True):
		row_norm = float(np.hypot(normal_row[0], normal_row[1]))
		if row_norm <= _DET_TOL:
			continue
		unit_normal = normal_row / row_norm
		unit_tangent = np.array([-unit_normal[1], unit_normal[0]], dtype=np.float64)
		signed_c0 = float(np.dot(unit_normal, center_0)) - float(rhs_val) / row_norm
		# foot is the orthogonal projection of center_0 onto the line unit_normal . u = rhs / norm.
		foot = center_0 - signed_c0 * unit_normal
		t_min, t_max = _clip_line_nd(foot, unit_tangent, normals, rhs)
		if t_min > t_max + lin_tol:
			continue
		d0_perp = abs(signed_c0)
		diff_c1 = center_1 - foot
		t_c1 = float(np.dot(diff_c1, unit_tangent))
		c1_perp = float(np.dot(diff_c1, unit_normal))
		if t_min - lin_tol <= t_c1 <= t_max + lin_tol:
			# Orthogonal projection of center_1 onto this line lies on the active polygon edge.
			static_d0_list.append(math.hypot(t_c1, d0_perp))
			static_d1_list.append(abs(c1_perp))
		line_d0_perp.append(d0_perp)
		line_t_min.append(t_min)
		line_t_max.append(t_max)
		line_t_c1.append(t_c1)
		line_c1_perp.append(c1_perp)

	return _AlphaEdgeCurve2D(
		dist01=dist01,
		ray_lo=ray_lo,
		ray_hi=ray_hi,
		static_d0=np.array(static_d0_list, dtype=np.float64),
		static_d1=np.array(static_d1_list, dtype=np.float64),
		line_d0_perp=np.array(line_d0_perp, dtype=np.float64),
		line_t_min=np.array(line_t_min, dtype=np.float64),
		line_t_max=np.array(line_t_max, dtype=np.float64),
		line_t_c1=np.array(line_t_c1, dtype=np.float64),
		line_c1_perp=np.array(line_c1_perp, dtype=np.float64),
		scale=scale,
	)


def _alpha_edge_dist_2d(
	curve: _AlphaEdgeCurve2D,
	r0_arr: Vector,
	*,
	allow_zero: bool = False,
) -> Vector:
	"""Evaluate vectorized distance from ``c_1`` to ``P cap D(c_0, r_0)`` in local 2D coordinates.

	Uses the precomputed KKT decomposition in ``curve`` (Cases 1--5) to evaluate the
	exact minimum Euclidean distance in pure vectorized NumPy across all radii in
	``r0_arr``.

	Args:
		curve: Precomputed :class:`_AlphaEdgeCurve2D` encoding ``(c_0, c_1, P)``.
		r0_arr: 1D array of candidate radii ``r_0`` for ``c_0``.
		allow_zero: If ``True``, permit ``r_0 == 0.0`` (used when a 3D ball sliced onto a
			2D plane is tangent to the plane so its effective 2D radius is ``0.0`` even
			though the ambient 3D radius is strictly positive). If ``False``, entries
			``<= 0.0`` yield ``np.inf`` so boundary parameters are handled separately.

	Returns:
		1D ``float64`` array of length ``len(r0_arr)`` containing the exact 2D distance
		for each valid radius, or ``np.inf`` where ``P cap D(c_0, r_0)`` is empty.
	"""
	out = np.full(r0_arr.shape[0], np.inf, dtype=np.float64)
	valid = r0_arr >= 0.0 if allow_zero else r0_arr > 0.0
	if not np.any(valid):
		return out

	valid_r = r0_arr[valid]
	lin_tol = _TOL * curve.scale
	best = np.full(valid_r.shape[0], np.inf, dtype=np.float64)

	# Cases 1-3: static feasible points (c_1, polygon vertices, edge projections of c_1).
	if curve.static_d0.shape[0] > 0:
		# Broadcast shape: (num_valid_r, num_static_points).
		feasible = curve.static_d0[None, :] <= valid_r[:, None] * (1.0 + _TOL) + lin_tol
		masked = np.where(feasible, curve.static_d1[None, :], np.inf)
		best = np.minimum(best, np.min(masked, axis=1))

	# Case 4: radial projection c_0 + r * u_01 along the segment/ray toward c_1.
	if curve.ray_lo <= curve.ray_hi + lin_tol:
		on_ray = (valid_r >= curve.ray_lo - lin_tol) & (valid_r <= curve.ray_hi + lin_tol)
		best = np.where(on_ray, np.minimum(best, np.abs(curve.dist01 - valid_r)), best)

	# Case 5: circle-line intersections foot_i +- half_chord * unit_tangent_i on active edges.
	if curve.line_d0_perp.shape[0] > 0:
		# Broadcast shape: (num_valid_r, num_active_lines).
		r_sq = valid_r[:, None] ** 2
		d0_perp_sq = curve.line_d0_perp[None, :] ** 2
		discriminant = r_sq - d0_perp_sq
		circle_hits_line = discriminant >= -_TOL * np.maximum(r_sq, d0_perp_sq)
		half_chord = np.sqrt(np.maximum(0.0, discriminant))
		for sign in (1.0, -1.0):
			t_hit = sign * half_chord
			on_edge = (
				circle_hits_line
				& (t_hit >= curve.line_t_min[None, :] - lin_tol)
				& (t_hit <= curve.line_t_max[None, :] + lin_tol)
			)
			cand_dist = np.hypot(t_hit - curve.line_t_c1[None, :], curve.line_c1_perp[None, :])
			best = np.minimum(best, np.min(np.where(on_edge, cand_dist, np.inf), axis=1))

	out[valid] = best
	return out


def _alpha_plane_curve_dist_nd(
	curve: _AlphaEdgeCurve2D,
	d0_perp_sq: float,
	d1_perp_sq: float,
	r0_arr: Vector,
) -> Vector:
	r"""Lift :func:`_alpha_edge_dist_2d` from a 2D affine plane to ambient :math:`\mathbb{R}^d`.

	If a 2-colour Chromatic Alpha Voronoi polyhedron lies in a 2D affine subspace
	:math:`F \subset \mathbb{R}^d`, then by Pythagoras:

	* Intersecting the ambient ball :math:`D(c_0, r_0)` with :math:`F` yields a 2D disk of
		effective radius :math:`\rho_0 = \sqrt{r_0^2 - d_{0,\perp}^2}` (empty when
		:math:`r_0^2 < d_{0,\perp}^2`), where :math:`d_{0,\perp}^2 = \mathrm{dist}(c_0, F)^2`.
	* Any 2D distance :math:`d_2` in :math:`F` from the projected center of :math:`c_1`
		lifts to ambient distance :math:`\sqrt{d_2^2 + d_{1,\perp}^2}`.

	Args:
		curve: Precomputed :class:`_AlphaEdgeCurve2D` in orthonormal coordinates of :math:`F`.
		d0_perp_sq: Squared perpendicular distance from the ambient colour-0 center to :math:`F`.
		d1_perp_sq: Squared perpendicular distance from the ambient colour-1 center to :math:`F`.
		r0_arr: 1D array of ambient radii ``r_0`` for colour 0.

	Returns:
		1D ``float64`` array of length ``len(r0_arr)`` containing the exact ambient
		minimum radius ``r_1^*(r_0)`` for colour 1, or ``np.inf`` where infeasible.
	"""
	out = np.full(r0_arr.shape[0], np.inf, dtype=np.float64)
	r0_sq = r0_arr * r0_arr
	eff_r0_sq = r0_sq - d0_perp_sq
	valid = (r0_arr > 0.0) & (eff_r0_sq >= -_TOL * np.maximum(r0_sq, d0_perp_sq))
	if not np.any(valid):
		return out
	eff_r0 = np.sqrt(np.maximum(0.0, eff_r0_sq[valid]))
	dist_2d = _alpha_edge_dist_2d(curve, eff_r0, allow_zero=True)
	finite_mask = np.isfinite(dist_2d)
	valid_indices = np.flatnonzero(valid)[finite_mask]
	out[valid_indices] = np.sqrt(dist_2d[finite_mask] ** 2 + d1_perp_sq)
	return out


def _iter_alpha_multi_candidates_2d(
	target: Vector,
	other_centers: PointArray,
	other_radii: Vector,
	*,
	normals: np.ndarray,
	rhs: Vector,
	vertices: np.ndarray,
) -> Iterator[Vector]:
	r"""Yield all KKT candidate minimizers for projecting ``target`` onto a 2D polygon-disk set.

	For minimizing ``||u - target||_2`` over
	:math:`K = P \cap \bigcap_{k=0}^{m-1} D(c_k, r_k)` in :math:`\mathbb{R}^2`, the
	unique minimizer (when ``target`` is outside ``K``) must lie among:

	1. finite vertices of the polygon ``P``,
	2. radial projections of ``target`` onto each circle ``S_i``,
	3. pairwise circle-circle intersections ``S_i cap S_j``,
	4. orthogonal projections of ``target`` onto each active polygon boundary line, and
	5. intersections of each active polygon boundary line with each circle ``S_k``.

	Args:
		target: Length-2 query point being projected.
		other_centers: Array of shape ``(2, m)`` whose columns are the 2D disk centers ``c_k``.
		other_radii: Length-``m`` array of non-negative 2D disk radii ``r_k``.
		normals: Active halfplane normal matrix of shape ``(num_hp, 2)`` defining ``P``.
		rhs: Matching right-hand side vector of length ``num_hp``.
		vertices: Finite vertices of ``P`` of shape ``(num_verts, 2)``.

	Yields:
		Length-2 ``float64`` KKT candidate points in :math:`\mathbb{R}^2`.
	"""
	yield from vertices
	num_disks = other_centers.shape[1]
	for idx_i in range(num_disks):
		center_i = other_centers[:, idx_i]
		radius_i = float(other_radii[idx_i])
		diff = target - center_i
		dist = float(np.hypot(diff[0], diff[1]))
		if dist > _TOL * max(radius_i, _MIN_SCALE):
			yield center_i + (radius_i / dist) * diff
		for idx_j in range(idx_i + 1, num_disks):
			yield from _circle_intersections_2d(
				center_i, radius_i, other_centers[:, idx_j], float(other_radii[idx_j])
			)
	for normal_row, rhs_val in zip(normals, rhs, strict=True):
		normal_norm_sq = float(np.dot(normal_row, normal_row))
		if normal_norm_sq <= _DET_TOL * _DET_TOL:
			continue
		yield (
			target
			- ((float(np.dot(normal_row, target)) - float(rhs_val)) / normal_norm_sq) * normal_row
		)
		for disk_idx in range(num_disks):
			yield from _line_circle_intersections_2d(
				normal_row, float(rhs_val), other_centers[:, disk_idx], float(other_radii[disk_idx])
			)


def _alpha_poly_multi_dist_2d(
	target: Vector,
	other_centers: PointArray,
	other_radii: Vector,
	*,
	normals: np.ndarray,
	rhs: Vector,
	vertices: np.ndarray,
) -> float:
	r"""Compute exact distance from ``target`` to a 2D polygon intersected with multiple disks.

	Used for 3-or-more-colour Chromatic Alpha simplices whose Voronoi intersection
	polyhedron is 2-dimensional (such as 2D ``(1, 1, 1)`` triangles and 3D ``(2, 1, 1)``
	tetrahedra), computing the exact minimum radius of the eliminated colour in pure
	NumPy with zero SciPy calls.

	Args:
		target: Length-2 projected center of the eliminated colour in local 2D plane
			coordinates.
		other_centers: Array of shape ``(2, m)`` whose columns are the projected centers
			of the remaining colours.
		other_radii: Length-``m`` array of effective non-negative 2D disk radii for
			``other_centers``.
		normals: Active halfplane normal matrix of shape ``(num_hp, 2)`` defining ``P``.
		rhs: Matching right-hand side vector of length ``num_hp``.
		vertices: Finite vertices of ``P`` of shape ``(num_verts, 2)``.

	Returns:
		Exact minimum Euclidean distance from ``target`` to
		:math:`P \cap \bigcap_k D(c_k, r_k)`, or ``math.inf`` if the intersection is empty.
	"""
	if other_centers.shape[1] > 1 and not _pairwise_disks_compatible(other_centers, other_radii):
		return math.inf

	scale = _problem_scale(other_centers, other_radii, ineq_b=rhs, extra_pt=target)
	lin_tol = _TOL * scale

	def _is_feasible_2d(cand_pt: Vector) -> bool:
		if normals.shape[0] > 0 and np.any(normals @ cand_pt > rhs + lin_tol):
			return False
		return bool(
			other_centers.shape[1] == 0
			or np.all(
				np.linalg.norm(other_centers - cand_pt[:, None], axis=0)
				<= other_radii * (1.0 + _TOL)
			)
		)

	if _is_feasible_2d(target):
		return 0.0

	best_dist = math.inf
	for cand_pt in _iter_alpha_multi_candidates_2d(
		target, other_centers, other_radii, normals=normals, rhs=rhs, vertices=vertices
	):
		if _is_feasible_2d(cand_pt):
			best_dist = min(
				best_dist, float(np.hypot(cand_pt[0] - target[0], cand_pt[1] - target[1]))
			)
	return best_dist


def _solve_affine_subspace_closed_form(
	eq_a: np.ndarray,
	eq_b: Vector,
	ambient_dim: int,
) -> tuple[int, Vector, np.ndarray | None] | None:
	"""Solve small unit-normal equality systems ``eq_a @ y = eq_b`` without invoking SVD.

	Covers the three most frequent Chromatic Alpha equality counts in 2D and 3D:

	* **0 rows:** Returns ``(0, zeros(d), eye(d))``.
	* **1 unit row in 2D/3D (``||a_0||_2 = 1``):** Minimum-norm particular solution is
		``y_0 = b_0 * a_0``; nullspace basis is ``[-a_0y, a_0x]^T`` in 2D, and in 3D is
		``[q_1, q_2]`` where ``q_1 = normalize(e_i x a_0)`` (picking the coordinate axis
		``e_i`` minimizing ``|a_0i|`` to avoid cancellation) and ``q_2 = a_0 x q_1``.
	* **2 unit rows in 3D (``||a_0||_2 = ||a_1||_2 = 1``):** When the Gram determinant
		``det = 1 - (a_0 . a_1)^2 > _DET_TOL``, solves the 2x2 Gram system explicitly to
		get ``y_0 = ((b_0 - g b_1) / det) * a_0 + ((b_1 - g b_0) / det) * a_1`` and unit
		nullspace direction ``(a_0 x a_1) / sqrt(det)``.

	Args:
		eq_a: Unit-row equality matrix of shape ``(num_eq, ambient_dim)``.
		eq_b: Equality right-hand side vector of length ``num_eq``.
		ambient_dim: Ambient Euclidean dimension ``d``.

	Returns:
		A tuple ``(rank, y0, q_basis)`` when a closed-form path applies, or ``None`` to
		defer to the general single-SVD solver :func:`_solve_affine_subspace`.
	"""
	num_rows = eq_a.shape[0]
	if num_rows == 0:
		return 0, np.zeros(ambient_dim, dtype=np.float64), np.eye(ambient_dim, dtype=np.float64)

	if num_rows == 1 and ambient_dim in (_DIM_2D, _DIM_3D):
		unit_a0 = eq_a[0]
		y0 = float(eq_b[0]) * unit_a0
		if ambient_dim == _DIM_2D:
			q_basis = np.array([[-unit_a0[1]], [unit_a0[0]]], dtype=np.float64)
		else:
			# Pick the coordinate axis least aligned with unit_a0 so ||e_i x a_0|| >= sqrt(2/3).
			min_coord_idx = int(np.argmin(np.abs(unit_a0)))
			coord_basis = np.zeros(_DIM_3D, dtype=np.float64)
			coord_basis[min_coord_idx] = 1.0
			q1 = np.cross(coord_basis, unit_a0)
			q1 = q1 / float(np.linalg.norm(q1))
			q2 = np.cross(unit_a0, q1)
			q_basis = np.column_stack([q1, q2])
		return 1, y0, q_basis

	if num_rows == _DIM_2D and ambient_dim == _DIM_3D:
		unit_a0, unit_a1 = eq_a[0], eq_a[1]
		gram_dot = float(np.dot(unit_a0, unit_a1))
		gram_det = 1.0 - gram_dot * gram_dot
		if gram_det > _DET_TOL:
			b0, b1 = float(eq_b[0]), float(eq_b[1])
			y0 = ((b0 - gram_dot * b1) / gram_det) * unit_a0 + (
				(b1 - gram_dot * b0) / gram_det
			) * unit_a1
			line_dir = np.cross(unit_a0, unit_a1) / math.sqrt(gram_det)
			return _DIM_2D, y0, line_dir[:, None]
	return None


def _solve_affine_subspace(
	eq_a: np.ndarray,
	eq_b: Vector,
	ambient_dim: int,
	local_scale: float,
) -> tuple[int, Vector, np.ndarray | None] | None:
	"""Solve the affine equality subspace ``{y in R^d : eq_a @ y = eq_b}`` with consistency check.

	Dispatches 0-row, 1-row (2D/3D), and well-conditioned 2-row (3D) systems to the
	zero-SVD helper :func:`_solve_affine_subspace_closed_form`. For general systems
	(overdetermined, rank-deficient, or ``d >= 4``), computes a single full SVD
	``eq_a = U @ diag(S) @ V^T`` and recovers both the minimum-norm particular solution
	``y0 = V_r^T (S_r^{-1} U_r^T eq_b)`` and the orthonormal nullspace basis
	``q_basis = V_{r:}^T`` from that single factorization. When ``eq_a`` has more rows
	than its numerical rank, explicitly verifies that ``||eq_a @ y0 - eq_b||_inf`` lies
	within relative tolerance ``_HP_TOL`` and returns ``None`` if inconsistent.

	Args:
		eq_a: Unit-row equality constraint matrix of shape ``(num_eq, ambient_dim)``.
		eq_b: Equality right-hand side vector of length ``num_eq``.
		ambient_dim: Ambient Euclidean dimension ``d``.
		local_scale: Positive local length scale of the simplex for consistency tolerances.

	Returns:
		A tuple ``(rank, y0, q_basis)`` where ``rank`` is the numerical rank of ``eq_a``,
		``y0`` is a length-``d`` particular solution, and ``q_basis`` has shape
		``(d, d - rank)`` (or ``None`` when ``rank == d``). Returns ``None`` when the
		linear equality system is inconsistent (empty affine subspace).
	"""
	closed = _solve_affine_subspace_closed_form(eq_a, eq_b, ambient_dim)
	if closed is not None:
		return closed

	u_mat, singular_vals, vt_mat = np.linalg.svd(eq_a, full_matrices=True)
	if singular_vals.shape[0] == 0 or float(singular_vals[0]) <= 0.0:
		return None
	rank = int(np.sum(singular_vals > _RANK_TOL * float(singular_vals[0])))
	if rank == 0:
		if float(np.max(np.abs(eq_b))) > _HP_TOL * max(local_scale, _MIN_SCALE):
			return None
		return 0, np.zeros(ambient_dim, dtype=np.float64), np.eye(ambient_dim, dtype=np.float64)

	y0 = vt_mat[:rank].T @ ((u_mat[:, :rank].T @ eq_b) / singular_vals[:rank])
	if eq_a.shape[0] > rank:
		res_scale = max(
			local_scale,
			float(np.linalg.norm(y0)),
			float(np.max(np.abs(eq_b))),
			_MIN_SCALE,
		)
		if float(np.max(np.abs(eq_a @ y0 - eq_b))) > _HP_TOL * res_scale:
			return None
	q_basis = vt_mat[rank:].T if rank < ambient_dim else None
	return rank, y0, q_basis


@dataclass(slots=True, frozen=True)
class _AlphaPolyhedron:
	r"""Anchor-shifted affine-subspace representation of a simplex's chromatic Voronoi intersection.

	For a polychromatic simplex :math:`\sigma \in \mathrm{Del}(X, \mu)`, a witness
	point :math:`y \in \mathbb{R}^d` certifies membership in the multiparameter
	chromatic alpha complex :math:`\mathcal{A}_{\mathbf{r}}(X, \mu)` iff :math:`y`
	lies both in every ball :math:`D(x_v, r_{\mu(v)})` and in the convex Voronoi
	intersection polyhedron:

	.. math::

		P(\sigma) = \bigcap_{v \in \sigma} \mathrm{Vor}(x_v, X_{\mu(v)}).

	Because any point :math:`y \in P(\sigma)` must be equidistant from all vertices of
	:math:`\sigma` that share a colour :math:`c`, the polyhedron :math:`P(\sigma)` lies
	inside an affine subspace :math:`F = \{y : E(y - x_{\mathrm{ref}}) = b\}` of
	dimension ``aff_dim = d - rank(E)`` and only one representative vertex per present
	colour is needed for distance checks. All geometric quantities in this dataclass are
	stored in **anchor-shifted coordinates** :math:`\tilde{y} = y - \text{anchor}`
	(where ``anchor`` is the ambient position of the first representative vertex) to
	eliminate catastrophic cancellation when the point cloud sits far from the origin.

	Depending on ``aff_dim``, exactly one of four specialized field groups is populated:

	* **``aff_dim == 0`` (singleton point or empty polyhedron):**
		``point`` holds the unique shifted witness :math:`\tilde{y}^* \in P(\sigma)`, or
		``None`` if the linear system is inconsistent or violates a Voronoi inequality.
	* **``aff_dim == 1`` (1D line segment / ray / line in :math:`\mathbb{R}^d`):**
		Covers 2D ``(2, 1)`` triangles and all 3D bichromatic tetrahedra (``(3, 1)``,
		``(1, 3)``, ``(2, 2)``). ``P(sigma)`` is parameterized as
		``line_p0 + s * line_dir`` for ``s in [s_min, s_max]``.
	* **``aff_dim == 2`` (2D polygon in :math:`\mathbb{R}^2` or embedded 2D plane):**
		Covers 2D ``(1, 1)`` edges, 2D ``(1, 1, 1)`` triangles, all 3D ``(2, 1)`` triangles,
		and 3D ``(2, 1, 1)`` tetrahedra. Stores orthonormal plane coordinates of colour
		representatives (``local_centers``), their squared out-of-plane distances
		(``perp_dist_sq``), the pruned 2D polygon halfplanes and finite vertices
		(``normals``, ``rhs``, ``vertices``), and for 2-colour simplices the precomputed
		vectorized KKT curve (``edge_curve``).
	* **``aff_dim >= 3`` (general higher-dimensional polyhedron, e.g. 3D ``(1, 1)`` edges):**
		Stores the anchor-shifted unit-normal linear equality and inequality constraints
		``(eq_a, eq_b, ineq_a, ineq_b)`` directly for SLSQP feasibility and projection.

	Attributes:
		aff_dim: Affine dimension of ``P(sigma)`` (``0``, ``1``, ``2``, or ``>= 3``).
		colour_reps: Sorted tuple of ``(canonical_colour, representative_vertex_idx)``
			pairs, one per distinct colour present in ``sigma``.
		anchor: Ambient coordinates of the per-simplex reference origin subtracted from
			all points before forming linear constraints.
		point: Unique shifted point in ``P(sigma)`` when ``aff_dim == 0`` (or ``None`` if
			``P(sigma)`` is empty).
		line_p0: Shifted base point on the 1D affine line when ``aff_dim == 1``.
		line_dir: Unit direction vector of the 1D affine line when ``aff_dim == 1``.
		s_min: Lower line-parameter bound of ``P(sigma)`` along ``line_dir`` when ``aff_dim == 1``.
		s_max: Upper line-parameter bound of ``P(sigma)`` along ``line_dir`` when ``aff_dim == 1``.
		local_centers: Array of shape ``(2, num_present_colours)`` containing orthogonal
			projections of shifted colour representatives into the 2D plane when ``aff_dim == 2``.
		perp_dist_sq: Length-``num_present_colours`` array of squared perpendicular
			distances from each colour representative to the 2D plane when ``aff_dim == 2``.
		normals: Pruned unit-normal halfplane matrix of shape ``(num_hp, 2)`` in local 2D
			plane coordinates when ``aff_dim == 2``.
		rhs: Matching halfplane right-hand side vector of length ``num_hp`` when ``aff_dim == 2``.
		vertices: Deduplicated finite 2D polygon vertices of shape ``(num_verts, 2)``
			when ``aff_dim == 2``.
		edge_curve: Precomputed :class:`_AlphaEdgeCurve2D` for 2-colour ``aff_dim == 2``
			simplices (``None`` for ``>= 3`` colours).
		eq_a: Unit-normal equality matrix of shape ``(num_eq, d)`` when ``aff_dim >= 3``.
		eq_b: Equality right-hand side vector of length ``num_eq`` when ``aff_dim >= 3``.
		ineq_a: Unit-normal inequality matrix of shape ``(num_ineq, d)`` when ``aff_dim >= 3``.
		ineq_b: Inequality right-hand side vector of length ``num_ineq`` when ``aff_dim >= 3``.
	"""

	aff_dim: int
	colour_reps: tuple[tuple[int, int], ...]
	anchor: Vector
	point: Vector | None = None
	line_p0: Vector | None = None
	line_dir: Vector | None = None
	s_min: float = -math.inf
	s_max: float = math.inf
	local_centers: PointArray | None = None
	perp_dist_sq: Vector | None = None
	normals: np.ndarray | None = None
	rhs: Vector | None = None
	vertices: np.ndarray | None = None
	edge_curve: _AlphaEdgeCurve2D | None = None
	eq_a: np.ndarray | None = None
	eq_b: Vector | None = None
	ineq_a: np.ndarray | None = None
	ineq_b: Vector | None = None


def _line_intersects_disks_nd(
	poly: _AlphaPolyhedron,
	centers: PointArray,
	rep_radii: Vector,
) -> bool:
	r"""Test whether a 1D Voronoi segment intersects a family of balls in :math:`\mathbb{R}^d`.

	Intersects the clipped segment ``[poly.s_min, poly.s_max]`` along
	``poly.line_p0 + s * poly.line_dir`` with the 1D chord interval of each closed ball
	``D(centers[:, k], rep_radii[k])`` and returns ``True`` iff the resulting interval is
	non-empty within relative tolerance ``_TOL``.

	Args:
		poly: An :class:`_AlphaPolyhedron` with ``poly.aff_dim == 1``.
		centers: Anchor-shifted representative ball centers of shape ``(d, m)``.
		rep_radii: Length-``m`` array of positive radii matching ``centers``.

	Returns:
		``True`` if there exists ``s`` in ``[poly.s_min, poly.s_max]`` such that
		``poly.line_p0 + s * poly.line_dir`` lies inside all ``m`` closed balls;
		``False`` otherwise.
	"""
	if poly.line_p0 is None or poly.line_dir is None:
		return False
	s_scale = max(
		abs(poly.s_min) if math.isfinite(poly.s_min) else 0.0,
		abs(poly.s_max) if math.isfinite(poly.s_max) else 0.0,
		float(np.max(rep_radii)) if rep_radii.shape[0] > 0 else 0.0,
		_MIN_SCALE,
	)
	if poly.s_min > poly.s_max + _TOL * s_scale:
		return False
	lo_s, hi_s = poly.s_min, poly.s_max
	for ball_idx in range(centers.shape[1]):
		delta = poly.line_p0 - centers[:, ball_idx]
		proj_along = float(np.dot(delta, poly.line_dir))
		d_perp_sq = max(0.0, float(np.dot(delta, delta)) - proj_along * proj_along)
		radius_sq = float(rep_radii[ball_idx]) ** 2
		discriminant = radius_sq - d_perp_sq
		if discriminant < -_TOL * max(radius_sq, d_perp_sq):
			return False
		half_chord = math.sqrt(max(0.0, discriminant))
		lo_s = max(lo_s, -proj_along - half_chord)
		hi_s = min(hi_s, -proj_along + half_chord)
		cur_scale = max(
			abs(lo_s) if math.isfinite(lo_s) else 0.0,
			abs(hi_s) if math.isfinite(hi_s) else 0.0,
			s_scale,
		)
		if lo_s > hi_s + _TOL * cur_scale:
			return False
	return True


def _is_born_plane_poly(poly: _AlphaPolyhedron, rep_radii: Vector) -> bool:
	"""Evaluate exact Chromatic Alpha membership when ``poly.aff_dim == 2``.

	For 2-colour simplices, evaluates the precomputed vectorized curve
	``poly.edge_curve`` at ``rep_radii[0]`` and checks ``rep_radii[1] >= r1_star``.
	For 3-or-more-colour simplices, slices each ambient ball onto the 2D plane via
	Pythagoras (``eff_r = sqrt(r^2 - perp_dist_sq)``) and tests the exact finite witness
	set :func:`_iter_poly_candidates_2d` against the pruned 2D polygon and disks.

	Args:
		poly: An :class:`_AlphaPolyhedron` with ``poly.aff_dim == 2``.
		rep_radii: Length-``len(poly.colour_reps)`` array of positive ambient radii
			ordered to match ``poly.colour_reps``.

	Returns:
		``True`` if the 2D Voronoi polygon intersects all sliced disks, ``False``
		otherwise.
	"""
	if poly.perp_dist_sq is None or poly.local_centers is None:
		return False
	if poly.edge_curve is not None:
		r1_star = _alpha_plane_curve_dist_nd(
			poly.edge_curve,
			float(poly.perp_dist_sq[0]),
			float(poly.perp_dist_sq[1]),
			np.array([rep_radii[0]], dtype=np.float64),
		)[0]
		return float(rep_radii[1]) * (1.0 + _TOL) >= float(r1_star)

	r_sq = rep_radii * rep_radii
	eff_r_sq = r_sq - poly.perp_dist_sq
	if (
		np.any(eff_r_sq < -_TOL * np.maximum(r_sq, poly.perp_dist_sq))
		or poly.normals is None
		or poly.rhs is None
		or poly.vertices is None
	):
		return False
	eff_radii = np.sqrt(np.maximum(0.0, eff_r_sq))
	if not _pairwise_disks_compatible(poly.local_centers, eff_radii):
		return False
	normals, rhs = poly.normals, poly.rhs
	scale = _problem_scale(poly.local_centers, eff_radii, ineq_b=rhs)
	lin_tol = _TOL * scale
	return any(
		(normals.shape[0] == 0 or not np.any(normals @ cand_pt > rhs + lin_tol))
		and bool(
			np.all(
				np.linalg.norm(poly.local_centers - cand_pt[:, None], axis=0)
				<= eff_radii * (1.0 + _TOL)
			)
		)
		for cand_pt in _iter_poly_candidates_2d(
			poly.local_centers, eff_radii, normals, rhs, poly.vertices
		)
	)


def _min_radius_plane(
	poly: _AlphaPolyhedron,
	target_pos: int,
	other_positions: list[int],
	other_radii: Vector,
) -> float:
	r"""Compute exact minimum ambient radius for colour ``target_pos`` when ``poly.aff_dim == 2``.

	Slices each ball in ``other_positions`` onto the 2D affine plane via Pythagoras,
	computes the exact 2D distance to ``P cap D_other`` via
	:func:`_alpha_poly_multi_dist_2d`, and lifts that 2D distance back to ambient
	:math:`\mathbb{R}^d` via ``sqrt(d_2d^2 + perp_dist_sq[target_pos])``.

	Args:
		poly: An :class:`_AlphaPolyhedron` with ``poly.aff_dim == 2``.
		target_pos: Index into ``poly.colour_reps`` of the eliminated colour.
		other_positions: Remaining indices into ``poly.colour_reps``.
		other_radii: Positive ambient radii corresponding to ``other_positions``.

	Returns:
		Exact minimum ambient radius for ``target_pos``, or ``math.inf`` if the remaining
		balls and Voronoi polygon have empty intersection.
	"""
	if (
		poly.local_centers is None
		or poly.perp_dist_sq is None
		or poly.normals is None
		or poly.rhs is None
		or poly.vertices is None
	):
		return math.inf
	other_r_sq = other_radii * other_radii
	perp_other = poly.perp_dist_sq[other_positions]
	eff_r_sq = other_r_sq - perp_other
	if np.any(eff_r_sq < -_TOL * np.maximum(other_r_sq, perp_other)):
		return math.inf
	dist_2d = _alpha_poly_multi_dist_2d(
		poly.local_centers[:, target_pos],
		poly.local_centers[:, other_positions],
		np.sqrt(np.maximum(0.0, eff_r_sq)),
		normals=poly.normals,
		rhs=poly.rhs,
		vertices=poly.vertices,
	)
	if not math.isfinite(dist_2d):
		return math.inf
	return math.sqrt(dist_2d * dist_2d + float(poly.perp_dist_sq[target_pos]))


def _is_born_1d(
	centers: PointArray,
	rep_radii: Vector,
	*,
	eq_a: np.ndarray,
	eq_b: Vector,
	ineq_a: np.ndarray,
	ineq_b: Vector,
) -> bool:
	"""Test exact 1D interval overlap of Voronoi constraints and balls in anchor-shifted coords.

	In ambient dimension ``d == 1``, every unit-normalized equality row has
	``|eq_a[i, 0]| == 1.0``, pinning the unique candidate point ``y_star = eq_b[0] * eq_a[0, 0]``
	(checked against any further equalities). Halfspaces and 1D balls
	``[c_k - r_k, c_k + r_k]`` tighten ``[lo, hi]``, and the intersection is non-empty iff
	``lo <= hi + _TOL * scale``.

	Args:
		centers: Anchor-shifted 1D colour representative coordinates of shape ``(1, m)``.
		rep_radii: Length-``m`` array of positive radii matching ``centers``.
		eq_a: Unit-normal 1D equality matrix of shape ``(num_eq, 1)``.
		eq_b: Equality right-hand side vector of length ``num_eq``.
		ineq_a: Unit-normal 1D inequality matrix of shape ``(num_ineq, 1)``.
		ineq_b: Inequality right-hand side vector of length ``num_ineq``.

	Returns:
		``True`` if the 1D intersection interval is non-empty, ``False`` otherwise.
	"""
	lo_x, hi_x = -math.inf, math.inf
	scale = max(
		float(np.max(rep_radii)) if rep_radii.shape[0] > 0 else 0.0,
		float(np.max(np.abs(eq_b))) if eq_b.shape[0] > 0 else 0.0,
		float(np.max(np.abs(ineq_b))) if ineq_b.shape[0] > 0 else 0.0,
		_MIN_SCALE,
	)
	lin_tol = _TOL * scale
	if eq_a.shape[0] > 0:
		# Every 1D equality row is unit-normalized (|eq_a[i, 0]| == 1.0), so no division is needed.
		y_star = float(eq_b[0] * eq_a[0, 0])
		if np.any(np.abs(eq_a[:, 0] * y_star - eq_b) > lin_tol):
			return False
		lo_x = hi_x = y_star
	for normal_row, rhs_val in zip(ineq_a, ineq_b, strict=True):
		coeff = float(normal_row[0])
		if coeff > 0.0:
			hi_x = min(hi_x, float(rhs_val) / coeff)
		elif coeff < 0.0:
			lo_x = max(lo_x, float(rhs_val) / coeff)
	for rep_idx in range(centers.shape[1]):
		lo_x = max(lo_x, float(centers[0, rep_idx] - rep_radii[rep_idx]))
		hi_x = min(hi_x, float(centers[0, rep_idx] + rep_radii[rep_idx]))
	return lo_x <= hi_x + lin_tol


class ChromaticAlphaMultifiltration(ChromaticMultifiltration):
	r"""Multiparameter chromatic alpha filtration (Section 4.2).

	For a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` colours and parameter vector :math:`\mathbf{r} \in \mathbb{R}_{\ge 0}^s`,
	the multiparameter chromatic alpha complex is the nerve of the clipped Voronoi balls:

	.. math::

		\mathcal{A}_{\mathbf{r}}(X, \mu) =
		\mathrm{Nerve}\!\left\{
			D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})
		\right\}_{x \in X}.

	Every simplex :math:`\sigma \in \mathrm{Del}(X, \mu)` is represented lazily by an
	anchor-shifted :class:`_AlphaPolyhedron` reduced to its intrinsic affine dimension
	``aff_dim`` so that 2D complexes and 3D triangles/tetrahedra execute in exact closed
	form without invoking SciPy.
	"""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		r"""Construct the multiparameter chromatic alpha filtration.

		Calls :func:`chalc.chromatic.alpha` once to obtain the underlying chromatic
		Delaunay complex :math:`\mathrm{Del}(X, \mu)`, all monochromatic 1-parameter
		alpha radii, and the monochromatic Voronoi adjacency graph (from monochromatic
		1-simplices). Polychromatic :class:`_AlphaPolyhedron` objects are built lazily on
		first query.

		Args:
			points: Array of shape ``(d, n)`` whose columns are ``n`` distinct finite
				points in :math:`\mathbb{R}^d` (:math:`d \ge 1`).
			colours: Sequence or 1D NumPy array of length ``n`` assigning an integer
				colour label to each point.

		Raises:
			ValueError: If ``points`` or ``colours`` fails validation (see
				:class:`ChromaticMultifiltration`).
		"""
		points_f64, _, canonical_colours = _validate_points_and_colours(points, colours)
		alpha_1p = chromatic.alpha(points_f64, canonical_colours)
		super().__init__(points, colours, _base_complex=alpha_1p)

		self._mono_radius: dict[SimplexTuple, float] = {
			tuple(simplex.vertices): simplex.filtration_value
			for dim in range(1, alpha_1p.dimension + 1)
			for simplex in alpha_1p.simplices_in_dimension(dim)
			if len(simplex.colours) == 1
		}
		# Same-colour Delaunay 1-simplices encode all Voronoi facets needed to bound Vor(x, X_c).
		self._voronoi_neighbors: dict[int, list[int]] = {
			vert: [] for vert in range(self._points.shape[1])
		}
		if alpha_1p.dimension >= 1:
			for edge in alpha_1p.simplices_in_dimension(1):
				if len(edge.colours) == 1:
					vert_u, vert_v = edge.vertices
					self._voronoi_neighbors[vert_u].append(vert_v)
					self._voronoi_neighbors[vert_v].append(vert_u)
		# Lazy per-simplex cache of affine-reduced Voronoi intersection polyhedra.
		self._poly: dict[SimplexTuple, _AlphaPolyhedron] = {}

	def _get_mono_radius(self, verts: SimplexTuple) -> float | None:
		"""Return the precomputed 1-parameter alpha radius of a monochromatic simplex."""
		return self._mono_radius.get(verts)

	def _closed_form_ray_birth_interior(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
	) -> float | None:
		"""Return exact interior ray birth for monochromatic and ``aff_dim == 0`` simplices.

		When ``P(sigma)`` reduces to a unique point ``y*`` (``aff_dim == 0``), ``sigma``
		enters along ``t * ray_dir`` at ``t* = max_k ||c_k - y*||_2 / ray_dir[c_k]`` (or
		``math.inf`` if ``P(sigma)`` is empty).
		"""
		mono_birth = super()._closed_form_ray_birth_interior(verts, ray_dir)
		if mono_birth is not None:
			return mono_birth
		if self._points.shape[0] >= _DIM_2D:
			poly = self._get_poly(verts)
			if poly.aff_dim == 0:
				if poly.point is None:
					return math.inf
				return max(
					float(np.linalg.norm((self._points[:, rep_vert] - poly.anchor) - poly.point))
					/ float(ray_dir[col])
					for col, rep_vert in poly.colour_reps
				)
		return None

	def _get_poly(self, verts: SimplexTuple) -> _AlphaPolyhedron:
		"""Return the cached :class:`_AlphaPolyhedron` for ``verts``, building lazily."""
		poly = self._poly.get(verts)
		if poly is None:
			poly = self._build_polyhedron(verts)
			self._poly[verts] = poly
		return poly

	def _simplex_constraints(
		self,
		verts: SimplexTuple,
	) -> tuple[Vector, tuple[tuple[int, int], ...], np.ndarray, Vector, np.ndarray, Vector]:
		"""Build anchor-shifted, unit-normal linear equalities and Voronoi inequalities.

		Every constraint is shifted by ``anchor = points[:, colour_reps[0][1]]`` and
		divided by the distance between the defining pair of points so every normal row
		has Euclidean norm ``1.0`` and every right-hand side is a true signed distance:

		* Same-colour pairs ``(v_0, v_p)`` in ``verts`` yield equidistance equalities
			``n_hat . y_tilde == n_hat . (x_p_tilde + x_0_tilde) / 2``.
		* Every same-colour Voronoi neighbour ``nb`` outside ``verts`` yields a halfspace
			``n_hat . y_tilde <= n_hat . (x_nb_tilde + x_v_tilde) / 2``.

		Args:
			verts: Sorted vertex tuple of a polychromatic simplex.

		Returns:
			A tuple ``(anchor, colour_reps, eq_a, eq_b, ineq_a, ineq_b)``.
		"""
		ambient_dim = self._points.shape[0]
		verts_by_col: dict[int, list[int]] = {}
		for vert in verts:
			verts_by_col.setdefault(int(self._colours[vert]), []).append(vert)

		colour_reps = tuple((col, v_list[0]) for col, v_list in sorted(verts_by_col.items()))
		anchor = self._points[:, colour_reps[0][1]]
		eq_rows: list[Vector] = []
		eq_rhs: list[float] = []
		ineq_rows: list[Vector] = []
		ineq_rhs: list[float] = []

		for _, same_col_verts in sorted(verts_by_col.items()):
			rep_vert = same_col_verts[0]
			rep_shifted = self._points[:, rep_vert] - anchor
			# Equidistance equalities pinning all vertices of this colour to equal distance from y.
			for other_vert in same_col_verts[1:]:
				other_shifted = self._points[:, other_vert] - anchor
				diff = other_shifted - rep_shifted
				diff_norm = float(np.linalg.norm(diff))
				if diff_norm > 0.0:
					unit_normal = diff / diff_norm
					eq_rows.append(unit_normal)
					eq_rhs.append(float(np.dot(unit_normal, 0.5 * (other_shifted + rep_shifted))))
			# Voronoi-cell inequalities against same-colour neighbours outside the simplex.
			seen_neighbours: set[int] = set(same_col_verts)
			for vert in same_col_verts:
				vert_shifted = self._points[:, vert] - anchor
				for neighbour_idx in self._voronoi_neighbors[vert]:
					if neighbour_idx in seen_neighbours:
						continue
					seen_neighbours.add(neighbour_idx)
					nb_shifted = self._points[:, neighbour_idx] - anchor
					diff = nb_shifted - vert_shifted
					diff_norm = float(np.linalg.norm(diff))
					if diff_norm > 0.0:
						unit_normal = diff / diff_norm
						ineq_rows.append(unit_normal)
						ineq_rhs.append(
							float(np.dot(unit_normal, 0.5 * (nb_shifted + vert_shifted)))
						)

		eq_a = np.array(eq_rows, dtype=np.float64) if eq_rows else np.zeros((0, ambient_dim))
		eq_b = np.array(eq_rhs, dtype=np.float64) if eq_rhs else np.zeros(0)
		ineq_a = np.array(ineq_rows, dtype=np.float64) if ineq_rows else np.zeros((0, ambient_dim))
		ineq_b = np.array(ineq_rhs, dtype=np.float64) if ineq_rhs else np.zeros(0)
		return anchor, colour_reps, eq_a, eq_b, ineq_a, ineq_b

	def _build_plane_polyhedron(
		self,
		anchor: Vector,
		colour_reps: tuple[tuple[int, int], ...],
		*,
		y0: Vector | None,
		q_basis: np.ndarray | None,
		ineq_a: np.ndarray,
		ineq_b: Vector,
	) -> _AlphaPolyhedron:
		"""Construct an ``aff_dim == 2`` :class:`_AlphaPolyhedron` in 2D or an embedded plane.

		When ``y0`` and ``q_basis`` are ``None`` (ambient dimension ``d == 2`` with no
		equalities), uses anchor-shifted ambient coordinates directly with zero
		out-of-plane distances. Otherwise projects all halfspaces and colour
		representatives into the orthonormal 2D frame ``y(u) = y0 + q_basis @ u``,
		re-normalizes and prunes the 2D halfplanes via :func:`_intersect_halfplanes_2d`,
		and precomputes :class:`_AlphaEdgeCurve2D` for 2-colour simplices.
		"""
		shifted_reps = self._points[:, [vert for _, vert in colour_reps]] - anchor[:, None]
		local_scale = max(float(np.max(np.linalg.norm(shifted_reps, axis=0))), _MIN_SCALE)

		if y0 is None or q_basis is None:
			local_centers = shifted_reps
			perp_dist_sq = np.zeros(len(colour_reps), dtype=np.float64)
			normals_2d = ineq_a
			rhs_2d = ineq_b
		else:
			raw_normals = ineq_a @ q_basis if ineq_a.shape[0] > 0 else np.zeros((0, _DIM_2D))
			raw_rhs = ineq_b - ineq_a @ y0 if ineq_a.shape[0] > 0 else np.zeros(0)
			normed = _normalize_2d_halfplanes(raw_normals, raw_rhs, local_scale)
			if normed is None:
				return _AlphaPolyhedron(aff_dim=0, colour_reps=colour_reps, anchor=anchor)
			normals_2d, rhs_2d = normed
			local_cols: list[Vector] = []
			perp_sq_list: list[float] = []
			for rep_idx in range(shifted_reps.shape[1]):
				delta = shifted_reps[:, rep_idx] - y0
				proj_2d = q_basis.T @ delta
				local_cols.append(proj_2d)
				perp_sq_list.append(
					max(0.0, float(np.dot(delta, delta) - np.dot(proj_2d, proj_2d)))
				)
			local_centers = np.column_stack(local_cols)
			perp_dist_sq = np.array(perp_sq_list, dtype=np.float64)

		hp_result = _intersect_halfplanes_2d(normals_2d, rhs_2d)
		if hp_result is None:
			return _AlphaPolyhedron(aff_dim=0, colour_reps=colour_reps, anchor=anchor)
		active_normals, active_rhs, finite_verts = hp_result

		edge_curve = (
			_build_alpha_edge_curve_2d(
				local_centers[:, 0],
				local_centers[:, 1],
				active_normals,
				active_rhs,
				finite_verts,
			)
			if len(colour_reps) == _BIPARAM
			else None
		)
		return _AlphaPolyhedron(
			aff_dim=_DIM_2D,
			colour_reps=colour_reps,
			anchor=anchor,
			local_centers=local_centers,
			perp_dist_sq=perp_dist_sq,
			normals=active_normals,
			rhs=active_rhs,
			vertices=finite_verts,
			edge_curve=edge_curve,
		)

	def _build_polyhedron(self, verts: SimplexTuple) -> _AlphaPolyhedron:
		"""Build the anchor-shifted affine-subspace :class:`_AlphaPolyhedron` for ``verts``."""
		ambient_dim = self._points.shape[0]
		anchor, colour_reps, eq_a, eq_b, ineq_a, ineq_b = self._simplex_constraints(verts)
		shifted_reps = self._points[:, [vert for _, vert in colour_reps]] - anchor[:, None]
		local_scale = max(float(np.max(np.linalg.norm(shifted_reps, axis=0))), _MIN_SCALE)

		solved = _solve_affine_subspace(eq_a, eq_b, ambient_dim, local_scale)
		if solved is None:
			return _AlphaPolyhedron(aff_dim=0, colour_reps=colour_reps, anchor=anchor)
		rank, y0, q_basis = solved

		aff_dim = max(0, ambient_dim - rank)
		if aff_dim == 0:
			ineq_scale = max(
				local_scale,
				float(np.linalg.norm(y0)),
				float(np.max(np.abs(ineq_b))) if ineq_b.shape[0] > 0 else 0.0,
			)
			point_feasible = ineq_a.shape[0] == 0 or bool(
				np.all(ineq_a @ y0 <= ineq_b + _TOL * ineq_scale)
			)
			return _AlphaPolyhedron(
				aff_dim=0,
				colour_reps=colour_reps,
				anchor=anchor,
				point=y0 if point_feasible else None,
			)

		if aff_dim == 1 and q_basis is not None:
			line_dir = q_basis[:, 0]
			s_min, s_max = _clip_line_nd(y0, line_dir, ineq_a, ineq_b)
			return _AlphaPolyhedron(
				aff_dim=1,
				colour_reps=colour_reps,
				anchor=anchor,
				line_p0=y0,
				line_dir=line_dir,
				s_min=s_min,
				s_max=s_max,
			)

		if aff_dim == _DIM_2D:
			if rank == 0:
				return self._build_plane_polyhedron(
					anchor, colour_reps, y0=None, q_basis=None, ineq_a=ineq_a, ineq_b=ineq_b
				)
			if q_basis is not None:
				return self._build_plane_polyhedron(
					anchor, colour_reps, y0=y0, q_basis=q_basis, ineq_a=ineq_a, ineq_b=ineq_b
				)

		return _AlphaPolyhedron(
			aff_dim=aff_dim,
			colour_reps=colour_reps,
			anchor=anchor,
			eq_a=eq_a,
			eq_b=eq_b,
			ineq_a=ineq_a,
			ineq_b=ineq_b,
		)

	def _is_born_poly(self, poly: _AlphaPolyhedron, radii: Vector) -> bool:
		"""Evaluate interior membership using the affine-reduced :class:`_AlphaPolyhedron`."""
		centers = self._points[:, [vert for _, vert in poly.colour_reps]] - poly.anchor[:, None]
		rep_radii = np.array([radii[col] for col, _ in poly.colour_reps], dtype=np.float64)

		if poly.aff_dim == 0:
			return poly.point is not None and bool(
				np.all(
					np.linalg.norm(centers - poly.point[:, None], axis=0)
					<= rep_radii * (1.0 + _TOL)
				)
			)

		if poly.aff_dim == 1:
			return _line_intersects_disks_nd(poly, centers, rep_radii)

		if poly.aff_dim == _DIM_2D:
			return _is_born_plane_poly(poly, rep_radii)

		return _solve_ball_feasibility_nd(
			centers,
			rep_radii,
			eq_a=poly.eq_a,
			eq_b=poly.eq_b,
			ineq_a=poly.ineq_a,
			ineq_b=poly.ineq_b,
		)

	def _pick_drop_colour(
		self,
		verts: SimplexTuple,  # noqa: ARG002
		present: list[int],
		axes: list[Vector],
	) -> int | None:
		"""Return the present colour with the largest grid axis in Chromatic Alpha.

		Because same-colour Voronoi equalities force every vertex of a given colour to be
		equidistant from any witness point, every colour acts as a single representative
		ball regardless of vertex multiplicity.
		"""
		return max(present, key=lambda col: axes[col].shape[0])

	def _min_radius_1d(
		self,
		verts: SimplexTuple,
		target_col: int,
		other_radii: dict[int, float],
	) -> float:
		"""Compute exact minimum radius for ``target_col`` in ambient dimension ``d == 1``."""
		anchor, colour_reps, eq_a, eq_b, ineq_a, ineq_b = self._simplex_constraints(verts)
		lo_x, hi_x = -math.inf, math.inf
		scale = max(
			max(other_radii.values(), default=0.0),
			float(np.max(np.abs(eq_b))) if eq_b.shape[0] > 0 else 0.0,
			float(np.max(np.abs(ineq_b))) if ineq_b.shape[0] > 0 else 0.0,
			_MIN_SCALE,
		)
		lin_tol = _TOL * scale
		if eq_a.shape[0] > 0:
			# Every 1D equality row is unit-normalized (|eq_a[i, 0]| == 1.0).
			y_star = float(eq_b[0] * eq_a[0, 0])
			if np.any(np.abs(eq_a[:, 0] * y_star - eq_b) > lin_tol):
				return math.inf
			lo_x = hi_x = y_star
		for normal_row, rhs_val in zip(ineq_a, ineq_b, strict=True):
			coeff = float(normal_row[0])
			if coeff > 0.0:
				hi_x = min(hi_x, float(rhs_val) / coeff)
			elif coeff < 0.0:
				lo_x = max(lo_x, float(rhs_val) / coeff)
		target_x = 0.0
		for col, rep_vert in colour_reps:
			rep_x = float(self._points[0, rep_vert] - anchor[0])
			if col == target_col:
				target_x = rep_x
			else:
				radius_val = other_radii[col]
				lo_x = max(lo_x, rep_x - radius_val)
				hi_x = min(hi_x, rep_x + radius_val)
		if lo_x > hi_x + lin_tol:
			return math.inf
		return max(0.0, lo_x - target_x, target_x - hi_x)

	def _min_radius_for_colour(
		self,
		verts: SimplexTuple,
		target_col: int,
		other_radii: dict[int, float],
	) -> float:
		"""Compute exact minimum ambient radius for ``target_col`` given ``other_radii``."""
		if self._points.shape[0] == 1:
			return self._min_radius_1d(verts, target_col, other_radii)

		poly = self._get_poly(verts)
		col_to_pos = {col: pos for pos, (col, _) in enumerate(poly.colour_reps)}
		target_pos = col_to_pos[target_col]
		other_positions = [pos for pos in range(len(poly.colour_reps)) if pos != target_pos]
		other_r = np.array(
			[other_radii[poly.colour_reps[pos][0]] for pos in other_positions], dtype=np.float64
		)

		if poly.aff_dim == 0:
			all_other_cover = poly.point is not None and all(
				float(
					np.linalg.norm(
						(self._points[:, poly.colour_reps[pos][1]] - poly.anchor) - poly.point
					)
				)
				<= radius_val * (1.0 + _TOL)
				for pos, radius_val in zip(other_positions, other_r, strict=True)
			)
			return (
				float(
					np.linalg.norm(
						(self._points[:, poly.colour_reps[target_pos][1]] - poly.anchor)
						- poly.point
					)
				)
				if all_other_cover and poly.point is not None
				else math.inf
			)

		if poly.aff_dim == 1 and poly.line_p0 is not None and poly.line_dir is not None:
			other_pts = (
				self._points[:, [poly.colour_reps[pos][1] for pos in other_positions]]
				- poly.anchor[:, None]
			)
			target_pt = self._points[:, poly.colour_reps[target_pos][1]] - poly.anchor
			return _alpha_segment_dist_multi_nd(
				poly.line_p0,
				poly.line_dir,
				other_pts,
				other_r,
				target_pt,
				s_min=poly.s_min,
				s_max=poly.s_max,
			)

		if poly.aff_dim == _DIM_2D:
			return _min_radius_plane(poly, target_pos, other_positions, other_r)

		other_pts = (
			self._points[:, [poly.colour_reps[pos][1] for pos in other_positions]]
			- poly.anchor[:, None]
		)
		target_pt = self._points[:, poly.colour_reps[target_pos][1]] - poly.anchor
		return _project_onto_ball_poly_nd(
			target_pt,
			other_pts,
			other_r,
			eq_a=poly.eq_a,
			eq_b=poly.eq_b,
			ineq_a=poly.ineq_a,
			ineq_b=poly.ineq_b,
		)

	def _grid_corners_alpha_edge_3d(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
		*,
		poly: _AlphaPolyhedron,
	) -> list[tuple[int, ...]]:
		"""Accelerated 2-colour grid extraction for ``aff_dim >= 3`` (3D Alpha ``(1, 1)`` edges).

		Sweeps the shorter grid axis ``axis_src`` and evaluates
		``r_dst^*(r) = dist(c_dst, P(sigma) cap D(c_src, r))`` using four geometric
		accelerations:

		1. **Empty-range cutoff ``r_min``:** ``dist(c_src, P(sigma))`` (1 SLSQP call). Any
			``r < r_min`` gives empty intersection ``P(sigma) cap D(c_src, r)``.
		2. **Saturation cutoff ``(y_dst_star, d_dst, r_sat)``:** Projecting ``c_dst`` onto
			``P(sigma)`` gives global lower bound ``d_dst = ||y_dst_star - c_dst||_2`` and
			radius ``r_sat = ||y_dst_star - c_src||_2`` above which ``r_dst^*(r) == d_dst``
			identically (even when ``d_dst > 0``).
		3. **Clipped straight-segment fast path:** Clipping ``[c_src, c_dst]`` against
			``P(sigma)`` via :func:`_clip_line_nd` certifies ``r_dst^*(r) = max(0, dist01 - r)``
			in :math:`O(1)` without SLSQP whenever ``min(r, dist01)`` falls inside the
			clipped segment.
		4. **Warm-started SLSQP:** Remaining curved-boundary radii warm-start SLSQP from
			the previous optimal witness ``prev_y``.
		"""
		vert_0 = poly.colour_reps[0][1]
		vert_1 = poly.colour_reps[1][1]
		swapped = axis_1.shape[0] < axis_0.shape[0]
		axis_src, axis_dst = (axis_1, axis_0) if swapped else (axis_0, axis_1)
		vert_src, vert_dst = (vert_1, vert_0) if swapped else (vert_0, vert_1)
		col_src, col_dst = (col_1, col_0) if swapped else (col_0, col_1)

		c_src = self._points[:, vert_src] - poly.anchor
		c_dst = self._points[:, vert_dst] - poly.anchor
		diff_01 = c_dst - c_src
		dist_01 = float(np.linalg.norm(diff_01))
		ambient_dim = self._points.shape[0]
		empty_centers = np.zeros((ambient_dim, 0), dtype=np.float64)
		empty_radii = np.zeros(0, dtype=np.float64)

		# 1. Precompute empty-range cutoff r_min and saturation cutoff (y_dst_star, d_dst, r_sat).
		r_min, _ = _project_onto_ball_poly_nd_with_point(
			c_src,
			empty_centers,
			empty_radii,
			eq_a=poly.eq_a,
			eq_b=poly.eq_b,
			ineq_a=poly.ineq_a,
			ineq_b=poly.ineq_b,
		)
		if not math.isfinite(r_min):
			return []
		d_dst, y_dst_star = _project_onto_ball_poly_nd_with_point(
			c_dst,
			empty_centers,
			empty_radii,
			eq_a=poly.eq_a,
			eq_b=poly.eq_b,
			ineq_a=poly.ineq_a,
			ineq_b=poly.ineq_b,
		)
		r_sat = float(np.linalg.norm(y_dst_star - c_src)) if y_dst_star is not None else math.inf

		# 2. Clip straight segment [c_src, c_dst] against P(sigma) for zero-SLSQP segment hits.
		if dist_01 > 0.0 and poly.ineq_a is not None and poly.ineq_b is not None:
			unit_01 = diff_01 / dist_01
			seg_lo, seg_hi = _clip_line_nd(c_src, unit_01, poly.ineq_a, poly.ineq_b)
		else:
			unit_01 = np.zeros(ambient_dim, dtype=np.float64)
			seg_lo, seg_hi = 1.0, -1.0

		r_dst_star = np.full(axis_src.shape[0], np.inf, dtype=np.float64)
		max_dst = float(axis_dst[-1])
		src_center_col = c_src[:, None]
		prev_y: Vector | None = None
		for idx, r_val_raw in enumerate(axis_src):
			r_val = float(r_val_raw)
			if r_val <= 0.0 or r_val * (1.0 + _TOL) < r_min:
				continue
			if (r_val + max_dst) * (1.0 + _TOL) < dist_01:
				continue
			if r_val * (1.0 + _TOL) >= r_sat:
				r_dst_star[idx:] = d_dst
				break
			t_seg = min(r_val, dist_01)
			if seg_lo - _TOL * dist_01 <= t_seg <= seg_hi + _TOL * dist_01:
				r_dst_star[idx] = max(0.0, dist_01 - r_val)
				prev_y = c_src + t_seg * unit_01
				continue
			r_proj, y_opt = _project_onto_ball_poly_nd_with_point(
				c_dst,
				src_center_col,
				np.array([r_val], dtype=np.float64),
				eq_a=poly.eq_a,
				eq_b=poly.eq_b,
				ineq_a=poly.ineq_a,
				ineq_b=poly.ineq_b,
				x0_hint=prev_y,
			)
			r_dst_star[idx] = r_proj
			if y_opt is not None:
				prev_y = y_opt

		return _corners_from_curve_2d(
			axis_src,
			axis_dst,
			r_dst_star,
			self._boundary_min_other_radius(verts, col_src)
			if _axis_has_zero(axis_src)
			else math.inf,
			self._boundary_min_other_radius(verts, col_dst)
			if _axis_has_zero(axis_dst)
			else math.inf,
			swapped=swapped,
		)

	def _grid_corners_pair(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract 2-colour grid corners via vectorized closed-form curves or 3D edge projection."""
		if self._points.shape[0] == 1:
			return self._grid_corners_pair_generic(verts, col_0, col_1, axis_0, axis_1)

		poly = self._get_poly(verts)
		vert_0 = poly.colour_reps[0][1]
		vert_1 = poly.colour_reps[1][1]

		if poly.aff_dim == 0:
			if poly.point is None:
				return []
			dist_0 = float(np.linalg.norm((self._points[:, vert_0] - poly.anchor) - poly.point))
			dist_1 = float(np.linalg.norm((self._points[:, vert_1] - poly.anchor) - poly.point))
			r1_star = np.where((axis_0 > 0.0) & (axis_0 * (1.0 + _TOL) >= dist_0), dist_1, np.inf)
		elif poly.aff_dim == 1 and poly.line_p0 is not None and poly.line_dir is not None:
			r1_star = _alpha_segment_dist_nd(
				poly.line_p0,
				poly.line_dir,
				self._points[:, vert_0] - poly.anchor,
				self._points[:, vert_1] - poly.anchor,
				axis_0,
				s_min=poly.s_min,
				s_max=poly.s_max,
			)
		elif poly.edge_curve is not None and poly.perp_dist_sq is not None:
			r1_star = _alpha_plane_curve_dist_nd(
				poly.edge_curve,
				float(poly.perp_dist_sq[0]),
				float(poly.perp_dist_sq[1]),
				axis_0,
			)
		else:
			return self._grid_corners_alpha_edge_3d(verts, col_0, col_1, axis_0, axis_1, poly=poly)

		return _corners_from_curve_2d(
			axis_0,
			axis_1,
			r1_star,
			self._boundary_min_other_radius(verts, col_0) if _axis_has_zero(axis_0) else math.inf,
			self._boundary_min_other_radius(verts, col_1) if _axis_has_zero(axis_1) else math.inf,
		)

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Test whether the clipped Voronoi balls of ``verts`` have non-empty common overlap."""
		mono_radius = self._mono_radius.get(verts)
		if mono_radius is not None:
			return float(radii[self._colours[verts[0]]]) * (1.0 + _TOL) >= mono_radius

		if self._points.shape[0] == 1:
			anchor, colour_reps, eq_a, eq_b, ineq_a, ineq_b = self._simplex_constraints(verts)
			centers = self._points[:, [vert for _, vert in colour_reps]] - anchor[:, None]
			rep_radii = np.array([radii[col] for col, _ in colour_reps], dtype=np.float64)
			return _is_born_1d(
				centers, rep_radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
			)

		return self._is_born_poly(self._get_poly(verts), radii)
