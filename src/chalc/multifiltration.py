r"""Multiparameter chromatic Delaunay--Čech and chromatic alpha filtrations.

This module implements the continuous multiparameter filtrations defined in
Sections 2 and 4 of *Multiparameter Chromatic Filtrations*:

* :class:`ChromaticDelCechMultifiltration`:
  :math:`\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
  \check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu)`
* :class:`ChromaticAlphaMultifiltration`:
  :math:`\mathcal{A}_{\mathbf{r}}(X, \mu) =
  \mathrm{Nerve}\{D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})\}_{x \in X}`

Because polychromatic simplices have continuously multi-critical birth regions in
:math:`\mathbb{R}_{\ge 0}^s`, each filtration exposes two complementary layers:

1. **Exact continuous oracle:** :meth:`is_born` and :meth:`filtration_at` evaluate
   membership at arbitrary :math:`\mathbf{r} \in \mathbb{R}^s` (useful for
   visualizing complexes at chosen parameters or along rays).
2. **Grid discretization for multiparameter persistence:**
   :meth:`to_multicritical_grid` extracts the exact Pareto-minimal critical birth
   corners on a finite grid (via an :math:`O(m + n)` monotone staircase walk for
   2-parameter filtrations), and :meth:`to_multipers` / :meth:`to_rivet_bifiltration`
   export directly to ``multipers`` (``kcritical=True`` ``SimplexTreeMulti``) or RIVET.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from . import chromatic
from .filtration import Filtration

if TYPE_CHECKING:
	from collections.abc import Iterator, Sequence

	from numpy.typing import ArrayLike

__all__ = [
	"ChromaticAlphaMultifiltration",
	"ChromaticDelCechMultifiltration",
	"ChromaticMultifiltration",
]

_TOL = 1e-11
_DET_TOL = 1e-12
_SOLVER_TOL = 1e-7
_MAX_RAY_BOUND = 1e12
_DIM_2D = 2
_BIPARAM = 2
_EDGE_VERTS = 2


type PointArray = np.ndarray[tuple[int, int], np.dtype[np.float64]]
type Vector = np.ndarray[tuple[int], np.dtype[np.float64]]
type SimplexTuple = tuple[int, ...]


def _circle_intersections_2d(
	c0: Vector,
	r0: float,
	c1: Vector,
	r1: float,
) -> list[Vector]:
	"""Return all intersection points of two circles in R^2."""
	diff = c1 - c0
	dist = float(np.hypot(diff[0], diff[1]))
	if dist <= _TOL or dist > r0 + r1 + _TOL or dist < abs(r0 - r1) - _TOL:
		return []
	a = (r0 * r0 - r1 * r1 + dist * dist) / (2.0 * dist)
	h_sq = max(0.0, r0 * r0 - a * a)
	mid = c0 + (a / dist) * diff
	if h_sq <= _TOL * _TOL:
		return [mid]
	h = math.sqrt(h_sq)
	perp = np.array([-diff[1], diff[0]], dtype=np.float64) * (h / dist)
	return [mid + perp, mid - perp]


def _line_circle_intersections_2d(
	normal: Vector,
	rhs: float,
	center: Vector,
	radius: float,
) -> list[Vector]:
	"""Return intersections of line {y : normal . y = rhs} with circle (center, radius)."""
	n_norm_sq = float(np.dot(normal, normal))
	if n_norm_sq <= _TOL * _TOL:
		return []
	signed_dist = (float(np.dot(normal, center)) - rhs) / n_norm_sq
	foot = center - signed_dist * normal
	dist_sq = float(np.dot(foot - center, foot - center))
	r_sq = radius * radius
	if dist_sq > r_sq + _TOL * max(1.0, r_sq):
		return []
	rem_sq = max(0.0, r_sq - dist_sq)
	if rem_sq <= _TOL * _TOL:
		return [foot]
	tangent = np.array([-normal[1], normal[0]], dtype=np.float64) / math.sqrt(n_norm_sq)
	offset = math.sqrt(rem_sq) * tangent
	return [foot + offset, foot - offset]


def _pairwise_disks_compatible(centers: PointArray, radii: Vector) -> bool:
	"""Return True iff every pair of closed balls intersects."""
	m = centers.shape[1]
	for i in range(m):
		for j in range(i + 1, m):
			dist = float(np.linalg.norm(centers[:, i] - centers[:, j]))
			if dist > radii[i] + radii[j] + _TOL:
				return False
	return True


def _disk_candidates_2d(centers: PointArray, radii: Vector) -> Iterator[Vector]:
	"""Yield all disk centers and pairwise circle-circle intersection points in R^2."""
	m = centers.shape[1]
	for i in range(m):
		yield centers[:, i]
	for i in range(m):
		for j in range(i + 1, m):
			yield from _circle_intersections_2d(
				centers[:, i], float(radii[i]), centers[:, j], float(radii[j])
			)


def _disks_intersect_2d(centers: PointArray, radii: Vector) -> bool:
	"""Exact test for whether closed disks D(centers[:, k], radii[k]) intersect in R^2."""
	if not _pairwise_disks_compatible(centers, radii):
		return False
	for pt in _disk_candidates_2d(centers, radii):
		if bool(np.all(np.linalg.norm(centers - pt[:, None], axis=0) <= radii + _TOL)):
			return True
	return False


def _iter_poly_candidates_2d(
	centers: PointArray,
	radii: Vector,
	normals: np.ndarray,
	rhs: Vector,
	vertices: np.ndarray,
) -> Iterator[Vector]:
	"""Yield all exact 2D candidate extreme points of P(sigma) cap_{k} D(c_k, r_k)."""
	yield from _disk_candidates_2d(centers, radii)
	yield from vertices

	m = centers.shape[1]
	# Closest point on each circle boundary to every other disk center.
	for i in range(m):
		for j in range(m):
			if i == j:
				continue
			diff = centers[:, j] - centers[:, i]
			dist = float(np.linalg.norm(diff))
			if dist > _TOL:
				yield centers[:, i] + (float(radii[i]) / dist) * diff

	# Projections of centers onto halfplane boundary lines and line-circle intersections.
	for row, rhs_val in zip(normals, rhs, strict=True):
		n_norm_sq = float(np.dot(row, row))
		if n_norm_sq <= _TOL * _TOL:
			continue
		for k in range(m):
			ck = centers[:, k]
			yield ck - ((float(np.dot(row, ck)) - float(rhs_val)) / n_norm_sq) * row
			yield from _line_circle_intersections_2d(row, float(rhs_val), ck, float(radii[k]))


def _build_slsqp_constraints(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None,
	eq_b: np.ndarray | None,
	ineq_a: np.ndarray | None,
	ineq_b: np.ndarray | None,
) -> list[dict[str, Any]]:
	"""Build smooth quadratic ball and linear equality/inequality constraints for SLSQP."""
	dim = centers.shape[0]
	constraints: list[dict[str, Any]] = []
	for k in range(centers.shape[1]):
		ck = centers[:, k]
		rk = float(radii[k])

		def _ball_con(x: Vector, ck: Vector = ck, rk: float = rk) -> float:
			diff = x[:-1] - ck
			return float((rk + x[-1]) ** 2 - np.dot(diff, diff))

		def _ball_jac(x: Vector, ck: Vector = ck, rk: float = rk) -> Vector:
			g = np.empty(dim + 1, dtype=np.float64)
			g[:-1] = -2.0 * (x[:-1] - ck)
			g[-1] = 2.0 * (rk + x[-1])
			return g

		constraints.append({"type": "ineq", "fun": _ball_con, "jac": _ball_jac})

	if eq_a is not None and eq_b is not None and eq_a.shape[0] > 0:
		eq_a_pad = np.hstack([eq_a, np.zeros((eq_a.shape[0], 1), dtype=np.float64)])
		constraints.append(
			{
				"type": "eq",
				"fun": lambda x, a=eq_a, b=eq_b: a @ x[:-1] - b,
				"jac": lambda _x, a_pad=eq_a_pad: a_pad,
			}
		)

	if ineq_a is not None and ineq_b is not None and ineq_a.shape[0] > 0:
		ineq_a_pad = np.hstack([-ineq_a, np.zeros((ineq_a.shape[0], 1), dtype=np.float64)])
		constraints.append(
			{
				"type": "ineq",
				"fun": lambda x, a=ineq_a, b=ineq_b: b - a @ x[:-1],
				"jac": lambda _x, a_pad=ineq_a_pad: a_pad,
			}
		)
	return constraints


def _solve_ball_feasibility_nd(
	centers: PointArray,
	radii: Vector,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> bool:
	"""Solve convex feasibility: find y with ||y - c_k|| <= r_k and linear constraints."""
	try:
		from scipy.optimize import minimize  # noqa: PLC0415  # pyrefly: ignore [missing-import]
	except ImportError as err:
		msg = "scipy is required for multiparameter geometric predicates in dimension >= 3."
		raise ImportError(msg) from err

	dim = centers.shape[0]
	y0 = np.mean(centers, axis=1)
	t0 = float(np.max(np.linalg.norm(centers - y0[:, None], axis=0) - radii)) + 1e-3
	x0 = np.concatenate([y0, [max(t0, 0.0)]])

	def objective_jac(_x: Vector) -> Vector:
		g = np.zeros(dim + 1, dtype=np.float64)
		g[-1] = 1.0
		return g

	constraints = _build_slsqp_constraints(
		centers, radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
	)
	res = minimize(
		lambda x: float(x[-1]),
		x0,
		method="SLSQP",
		jac=objective_jac,
		constraints=constraints,
		options={"ftol": 1e-12, "maxiter": 500},
	)
	y_opt = res.x[:-1]
	if np.any(np.linalg.norm(centers - y_opt[:, None], axis=0) > radii + _SOLVER_TOL):
		return False
	if (
		eq_a is not None
		and eq_b is not None
		and eq_a.shape[0] > 0
		and np.any(np.abs(eq_a @ y_opt - eq_b) > _SOLVER_TOL)
	):
		return False
	return not (
		ineq_a is not None
		and ineq_b is not None
		and ineq_a.shape[0] > 0
		and np.any(ineq_a @ y_opt - ineq_b > _SOLVER_TOL)
	)


@dataclass(slots=True, frozen=True)
class _AlphaPolyhedron2D:
	"""Exact representation of P(sigma) = cap_{x in sigma} Vor(x, X_{mu(x)}) in R^2."""

	aff_dim: int
	colour_reps: tuple[tuple[int, int], ...]
	point: Vector | None = None
	line_p0: Vector | None = None
	line_dir: Vector | None = None
	s_min: float = -math.inf
	s_max: float = math.inf
	normals: np.ndarray | None = None
	rhs: Vector | None = None
	vertices: np.ndarray | None = None


class ChromaticMultifiltration(ABC):
	"""Base class for multiparameter chromatic filtrations on Del(X, mu)."""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		r"""Construct the underlying chromatic Delaunay complex for (points, colours).

		Args:
			points: Array of shape ``(d, n)`` whose columns are points in :math:`\mathbb{R}^d`.
			colours: Sequence of length ``n`` assigning a colour label to each point.

		Raises:
			ValueError: If ``points`` is not 2D or ``len(colours) != points.shape[1]``.
		"""
		pts = np.asarray(points, dtype=np.float64)
		if pts.ndim != _DIM_2D:
			msg = f"Expected 2D points array of shape (d, n), got shape {pts.shape}."
			raise ValueError(msg)
		cols_raw = np.asarray(colours, dtype=np.int64)
		if cols_raw.ndim != 1 or cols_raw.shape[0] != pts.shape[1]:
			msg = "Length of `colours` must equal number of columns in `points`."
			raise ValueError(msg)

		unique_colours = tuple(int(c) for c in np.unique(cols_raw))
		if not unique_colours:
			msg = "Point cloud must be non-empty."
			raise ValueError(msg)
		colour_to_param = {c: idx for idx, c in enumerate(unique_colours)}
		canonical_colours = np.array(
			[colour_to_param[int(c)] for c in cols_raw],
			dtype=np.uint16,
		)

		self._points: PointArray = pts
		self._colour_values: tuple[int, ...] = unique_colours
		self._colours: np.ndarray[tuple[int], np.dtype[np.uint16]] = canonical_colours
		self._num_parameters: int = len(unique_colours)
		self._points_by_colour: list[PointArray] = [
			pts[:, canonical_colours == c] for c in range(self._num_parameters)
		]
		self._indices_by_colour: list[np.ndarray[tuple[int], np.dtype[np.int64]]] = [
			np.flatnonzero(canonical_colours == c) for c in range(self._num_parameters)
		]

		# Underlying simplicial complex Alpha_infty(X, mu) = Del(X, mu).
		self._base_complex: Filtration = chromatic.delaunay(pts, canonical_colours)
		self._simplices_by_dim: list[list[SimplexTuple]] = [
			[] for _ in range(self._base_complex.dimension + 1)
		]
		for simplex in self._base_complex:
			self._simplices_by_dim[simplex.dimension].append(tuple(simplex.vertices))
		for dim_list in self._simplices_by_dim:
			dim_list.sort()

	@property
	def points(self) -> PointArray:
		"""Point cloud of shape ``(d, n)``."""
		return self._points

	@property
	def colours(self) -> np.ndarray[tuple[int], np.dtype[np.uint16]]:
		"""Canonicalised vertex colour indices in ``{0, ..., num_parameters - 1}``."""
		return self._colours

	@property
	def colour_values(self) -> tuple[int, ...]:
		"""Sorted original colour labels corresponding to each parameter axis."""
		return self._colour_values

	@property
	def num_parameters(self) -> int:
		"""Number of distinct colours (filtration parameters)."""
		return self._num_parameters

	@property
	def dimension(self) -> int:
		"""Maximum simplex dimension of the underlying complex."""
		return self._base_complex.dimension

	@property
	def base_complex(self) -> Filtration:
		r"""Underlying chromatic Delaunay triangulation :math:`\mathcal{A}_{\infty}(X, \mu)`."""
		return self._base_complex

	@property
	def simplices_by_dim(self) -> list[list[SimplexTuple]]:
		"""Sorted list of vertex tuples for each dimension."""
		return self._simplices_by_dim

	def _validate_radii(self, radii: Sequence[float] | np.ndarray) -> Vector:
		r = np.asarray(radii, dtype=np.float64)
		if r.ndim != 1 or r.shape[0] != self._num_parameters:
			msg = f"Expected radii of length {self._num_parameters}, got shape {r.shape}."
			raise ValueError(msg)
		return r

	def _is_born_boundary(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Exact membership test when at least one colour in ``verts`` has radius 0.

		By Proposition 5.x (Section 5.2), if r_{mu(x_0)} = 0 for some x_0 in sigma,
		the only possible intersection point is y = x_0. Both Alpha_r and DelCech_r
		require that x_0 is the unique zero-radius vertex of sigma and that x_0 lies in
		D(x, r_{mu(x)}) cap Vor(x, X_{mu(x)}) for every x in sigma.
		"""
		zero_verts = [v for v in verts if radii[self._colours[v]] == 0.0]
		if len(zero_verts) > 1:
			p0 = self._points[:, zero_verts[0]]
			for v in zero_verts[1:]:
				if float(np.linalg.norm(self._points[:, v] - p0)) > _TOL:
					return False
		x0 = self._points[:, zero_verts[0]]
		for v in verts:
			c = int(self._colours[v])
			dist_v = float(np.linalg.norm(self._points[:, v] - x0))
			if dist_v > radii[c] + _TOL:
				return False
			dists_c = np.linalg.norm(self._points_by_colour[c] - x0[:, None], axis=0)
			if dist_v > float(np.min(dists_c)) + _TOL:
				return False
		return True

	@abstractmethod
	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Test membership for a simplex with len(verts) >= 2 and all radii[mu(v)] > 0."""

	def is_born(self, simplex: Sequence[int], radii: Sequence[float] | np.ndarray) -> bool:
		r"""Check whether ``simplex`` is present in the filtration at parameter ``radii``.

		Args:
			simplex: Vertex indices of a simplex in :attr:`base_complex`.
			radii: Parameter vector :math:`\mathbf{r} \in \mathbb{R}^s`.

		Returns:
			``True`` if ``simplex`` belongs to the complex at ``radii``, ``False`` otherwise.
		"""
		r = self._validate_radii(radii)
		verts = tuple(sorted(int(v) for v in simplex))
		if not verts or list(verts) not in self._base_complex:
			return False
		simplex_radii = np.array([r[self._colours[v]] for v in verts], dtype=np.float64)
		if np.any(simplex_radii < 0.0):
			return False
		if len(verts) == 1:
			return True
		if np.any(simplex_radii == 0.0):
			return self._is_born_boundary(verts, r)
		return self._is_born_interior(verts, r)

	def filtration_at(self, radii: Sequence[float] | np.ndarray) -> Filtration:
		"""Return the simplicial complex at parameter ``radii`` as a ``Filtration``.

		Vertex colours match the input point cloud; filtration values of all present
		simplices are set to ``0.0`` so the result can be passed directly to
		:func:`chalc.plotting.draw_filtration`.
		"""
		r = self._validate_radii(radii)
		n = self._points.shape[1]
		sub = Filtration(n, max(0, self.dimension))
		for v in range(n):
			sub.get_simplex(0, v).set_colour(int(self._colours[v]))
		for d in range(1, self.dimension + 1):
			for verts in self._simplices_by_dim[d]:
				if self.is_born(verts, r):
					sub.add_simplex(list(verts), 0.0)
		sub.propagate_colours()
		return sub

	def _ray_birth_boundary(
		self,
		verts: SimplexTuple,
		q: Vector,
		zero_q_verts: list[int],
	) -> float | None:
		"""Exact birth time along a boundary ray q (where some q_c == 0), or None if absent."""
		if len(zero_q_verts) > 1:
			return None
		x0 = self._points[:, zero_q_verts[0]]
		birth = 0.0
		for v in verts:
			c = int(self._colours[v])
			dist_v = float(np.linalg.norm(self._points[:, v] - x0))
			dists_c = np.linalg.norm(self._points_by_colour[c] - x0[:, None], axis=0)
			if dist_v > float(np.min(dists_c)) + _TOL:
				return None
			if q[c] > 0.0:
				birth = max(birth, dist_v / float(q[c]))
		return birth

	def _ray_birth_interior(
		self,
		verts: SimplexTuple,
		q: Vector,
		t_bound: float,
		*,
		expand: bool,
		tol: float,
	) -> float | None:
		"""Binary-search birth time along an interior ray q (where all q_{mu(v)} > 0)."""
		hi = t_bound
		if expand:
			# For alpha complexes, circumradii of skinny simplices can exceed point-cloud diameter.
			while not self.is_born(verts, hi * q) and hi < _MAX_RAY_BOUND:
				hi *= 2.0
		if not self.is_born(verts, hi * q):
			return None
		if self.is_born(verts, np.zeros_like(q)):
			return 0.0
		lo = 0.0
		while hi - lo > tol:
			mid = 0.5 * (lo + hi)
			if self.is_born(verts, mid * q):
				hi = mid
			else:
				lo = mid
		return hi

	def slice_along_ray(
		self,
		direction: Sequence[float] | np.ndarray,
		*,
		t_max: float | None = None,
		tol: float = 1e-10,
	) -> Filtration:
		r"""Compute the 1-parameter slice :math:`t \mapsto K_{t \mathbf{q}}` along ``direction``.

		Args:
			direction: Non-negative, non-zero ray direction in :math:`\mathbb{R}_{\ge 0}^s`.
			t_max: Upper bound for binary search. If ``None``, inferred automatically.
			tol: Binary-search tolerance for simplex birth times.
		"""
		q = self._validate_radii(direction)
		if np.any(q < 0.0) or float(np.max(q)) <= 0.0:
			msg = "Ray direction must be non-negative and non-zero."
			raise ValueError(msg)
		n = self._points.shape[1]
		if t_max is None:
			if n <= 1:
				t_bound = 1.0
			else:
				diffs = self._points[:, :, None] - self._points[:, None, :]
				diam = float(np.max(np.linalg.norm(diffs, axis=0)))
				min_pos_q = float(np.min(q[q > 0.0]))
				t_bound = max(1.0, (diam / min_pos_q) * 1.1)
		else:
			t_bound = float(t_max)

		sliced = Filtration(n, max(0, self.dimension))
		for v in range(n):
			sliced.get_simplex(0, v).set_colour(int(self._colours[v]))

		for d in range(1, self.dimension + 1):
			for verts in self._simplices_by_dim[d]:
				zero_q = [v for v in verts if q[self._colours[v]] == 0.0]
				if zero_q:
					birth = self._ray_birth_boundary(verts, q, zero_q)
					if birth is None or (t_max is not None and birth > t_bound):
						continue
				else:
					birth = self._ray_birth_interior(
						verts, q, t_bound, expand=(t_max is None), tol=tol
					)
					if birth is None:
						continue
				sliced.add_simplex(list(verts), birth)
		sliced.propagate_colours()
		return sliced

	def _staircase_2d(
		self,
		verts: SimplexTuple,
		g0: Vector,
		g1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract exact Pareto-minimal birth grid indices on ``g0 x g1`` in O(m + n)."""
		m = g0.shape[0]
		n = g1.shape[0]
		if m == 0 or n == 0:
			return []

		def born(i: int, j: int) -> bool:
			return self.is_born(verts, np.array([g0[i], g1[j]], dtype=np.float64))

		if not born(m - 1, n - 1):
			return []

		i = 0
		while i < m and not born(i, n - 1):
			i += 1
		if i == m:
			return []

		j = n - 1
		corners: list[tuple[int, ...]] = []
		while i < m and j >= 0:
			while j > 0 and born(i, j - 1):
				j -= 1
			corners.append((i, j))
			if j == 0:
				break
			j -= 1
			i += 1
			while i < m and not born(i, j):
				i += 1
		return corners

	def _validate_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
	) -> list[Vector]:
		if len(grid) != self._num_parameters:
			msg = f"Expected {self._num_parameters} grid axes, got {len(grid)}."
			raise ValueError(msg)
		axes = [np.asarray(ax, dtype=np.float64) for ax in grid]
		for ax in axes:
			if ax.ndim != 1 or ax.shape[0] == 0:
				msg = "Each grid axis must be a non-empty 1D array."
				raise ValueError(msg)
			if np.any(np.diff(ax) <= 0.0):
				msg = "Each grid axis must be strictly increasing."
				raise ValueError(msg)
		return axes

	def _minimal_grid_indices_nd(
		self,
		verts: SimplexTuple,
		axes: list[Vector],
		all_idx: list[tuple[int, ...]],
	) -> list[tuple[int, ...]]:
		"""Brute-force Pareto-minimal grid birth indices for s != 2 (small MWEs)."""
		s = self._num_parameters
		born_idx = [
			idx
			for idx in all_idx
			if self.is_born(verts, np.array([axes[k][idx[k]] for k in range(s)]))
		]
		return [
			cand
			for cand in born_idx
			if not any(
				all(other[k] <= cand[k] for k in range(s)) and other != cand for other in born_idx
			)
		]

	def to_multicritical_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		as_indices: bool = False,
	) -> dict[SimplexTuple, list[tuple[float, ...]] | list[tuple[int, ...]]]:
		"""Discretize the multifiltration onto a finite grid as minimal critical grades.

		Args:
			grid: Sequence of ``num_parameters`` sorted 1D coordinate arrays.
			as_indices: If ``True``, return integer grid indices instead of float coordinates.

		Returns:
			Dictionary mapping each simplex (sorted vertex tuple) born somewhere on the
			grid to its list of incomparable Pareto-minimal critical birth points.
		"""
		axes = self._validate_grid(grid)
		result: dict[SimplexTuple, Any] = {}
		all_idx = (
			[]
			if self._num_parameters == _BIPARAM
			else list(np.ndindex(*(ax.shape[0] for ax in axes)))
		)

		for d in range(self.dimension + 1):
			for verts in self._simplices_by_dim[d]:
				corners: list[tuple[int, ...]] = (
					self._staircase_2d(verts, axes[0], axes[1])
					if self._num_parameters == _BIPARAM
					else self._minimal_grid_indices_nd(verts, axes, all_idx)
				)
				if not corners:
					continue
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

		Requires the optional ``multipers`` package (prebuilt wheels available on Python <= 3.13).

		Args:
			grid: Sequence of ``num_parameters`` strictly increasing 1D coordinate arrays.
			squeeze: If ``True``, squeeze filtration values to integer grid coordinates.

		Returns:
			A ``kcritical=True`` ``multipers.SimplexTreeMulti`` instance ready for
			``mp.Slicer``, ``mp.signed_measure``, and ``mp.module_approximation``.
		"""
		try:
			import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]
		except ImportError as err:
			msg = (
				"The `multipers` package is required for `to_multipers()`. "
				"Install it in a Python <= 3.13 environment with `pip install multipers`."
			)
			raise ImportError(msg) from err

		axes = [np.asarray(ax, dtype=np.float64) for ax in grid]
		critical = self.to_multicritical_grid(axes, as_indices=False)
		st = mp.SimplexTreeMulti(num_parameters=self._num_parameters, kcritical=True)
		for d in range(self.dimension + 1):
			for verts in self._simplices_by_dim[d]:
				births = critical.get(verts)
				if births:
					st.insert(list(verts), [list(pt) for pt in births])
		st.make_filtration_non_decreasing()
		if squeeze:
			st = st.grid_squeeze(axes)
		return st

	def to_rivet_bifiltration(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		axis_labels: tuple[str, str] = ("r_0", "r_1"),
	) -> str:
		"""Format the 2-parameter grid discretization as a RIVET ``bifiltration`` text file."""
		if self._num_parameters != _BIPARAM:
			msg = "RIVET bifiltration export requires exactly 2 parameters (colours)."
			raise ValueError(msg)
		critical = self.to_multicritical_grid(grid, as_indices=False)
		lines = ["bifiltration", axis_labels[0], axis_labels[1]]
		for d in range(self.dimension + 1):
			for verts in self._simplices_by_dim[d]:
				births = critical.get(verts)
				if not births:
					continue
				verts_str = " ".join(str(v) for v in verts)
				grades_str = " ".join(f"{pt[0]:.12g} {pt[1]:.12g}" for pt in births)
				lines.append(f"{verts_str} ; {grades_str}")
		return "\n".join(lines) + "\n"


class ChromaticDelCechMultifiltration(ChromaticMultifiltration):
	"""Multiparameter chromatic Delaunay--Čech filtration (Section 4.3)."""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		"""Construct the multiparameter chromatic Delaunay--Čech filtration."""
		super().__init__(points, colours)
		delcech_1p = chromatic.delaunay_cech(self._points, self._colours)
		self._mono_radius: dict[SimplexTuple, float] = {
			tuple(s.vertices): s.filtration_value
			for s in delcech_1p
			if s.dimension >= 1 and len(s.colours) == 1
		}

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		mono_r = self._mono_radius.get(verts)
		if mono_r is not None:
			return float(radii[self._colours[verts[0]]]) + _TOL >= mono_r

		if len(verts) == _EDGE_VERTS:
			v0, v1 = verts
			dist = float(np.linalg.norm(self._points[:, v0] - self._points[:, v1]))
			return float(radii[self._colours[v0]] + radii[self._colours[v1]]) + _TOL >= dist

		centers = self._points[:, list(verts)]
		simplex_radii = np.array([radii[self._colours[v]] for v in verts], dtype=np.float64)
		dim = self._points.shape[0]
		if dim == 1:
			left = float(np.max(centers[0, :] - simplex_radii))
			right = float(np.min(centers[0, :] + simplex_radii))
			return left <= right + _TOL
		if dim == _DIM_2D:
			return _disks_intersect_2d(centers, simplex_radii)
		return _solve_ball_feasibility_nd(centers, simplex_radii)


class ChromaticAlphaMultifiltration(ChromaticMultifiltration):
	"""Multiparameter chromatic alpha filtration (Section 4.2)."""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		"""Construct the multiparameter chromatic alpha filtration."""
		super().__init__(points, colours)
		alpha_1p = chromatic.alpha(self._points, self._colours)
		self._mono_radius: dict[SimplexTuple, float] = {
			tuple(s.vertices): s.filtration_value
			for s in alpha_1p
			if s.dimension >= 1 and len(s.colours) == 1
		}
		self._voronoi_neighbors = self._compute_voronoi_neighbors()
		self._poly_2d: dict[SimplexTuple, _AlphaPolyhedron2D] = {}
		if self._points.shape[0] == _DIM_2D:
			for d in range(1, self.dimension + 1):
				for verts in self._simplices_by_dim[d]:
					if verts not in self._mono_radius:
						self._poly_2d[verts] = self._build_polyhedron_2d(verts)

	def _compute_voronoi_neighbors(self) -> dict[int, list[int]]:
		"""Extract per-colour Voronoi neighbors from each monochromatic Delaunay complex."""
		neighbors: dict[int, list[int]] = {v: [] for v in range(self._points.shape[1])}
		for c in range(self._num_parameters):
			idx_c = self._indices_by_colour[c]
			if idx_c.shape[0] <= 1:
				continue
			pts_c = self._points[:, idx_c]
			del_c = chromatic.delaunay(pts_c, np.zeros(idx_c.shape[0], dtype=np.uint16))
			if del_c.dimension < 1:
				continue
			for edge in del_c.simplices[1].values():
				u_local, v_local = edge.vertices
				u_glob, v_glob = int(idx_c[u_local]), int(idx_c[v_local])
				neighbors[u_glob].append(v_glob)
				neighbors[v_glob].append(u_glob)
		return neighbors

	def _simplex_constraints(
		self,
		verts: SimplexTuple,
	) -> tuple[tuple[tuple[int, int], ...], np.ndarray, Vector, np.ndarray, Vector]:
		"""Build exact linear equality (E y = b) and Voronoi inequality (A y <= rhs) system."""
		dim = self._points.shape[0]
		by_colour: dict[int, list[int]] = {}
		for v in verts:
			by_colour.setdefault(int(self._colours[v]), []).append(v)

		colour_reps = tuple((c, v_list[0]) for c, v_list in sorted(by_colour.items()))
		eq_rows: list[Vector] = []
		eq_rhs: list[float] = []
		ineq_rows: list[Vector] = []
		ineq_rhs: list[float] = []

		for _, v_list in sorted(by_colour.items()):
			v0 = v_list[0]
			x0 = self._points[:, v0]
			x0_sq = float(np.dot(x0, x0))
			for vp in v_list[1:]:
				xp = self._points[:, vp]
				eq_rows.append(2.0 * (xp - x0))
				eq_rhs.append(float(np.dot(xp, xp)) - x0_sq)
			seen_nb: set[int] = set(v_list)
			for v in v_list:
				xv = self._points[:, v]
				xv_sq = float(np.dot(xv, xv))
				for nb in self._voronoi_neighbors[v]:
					if nb in seen_nb:
						continue
					seen_nb.add(nb)
					z = self._points[:, nb]
					ineq_rows.append(2.0 * (z - xv))
					ineq_rhs.append(float(np.dot(z, z)) - xv_sq)

		eq_a = np.array(eq_rows, dtype=np.float64) if eq_rows else np.zeros((0, dim))
		eq_b = np.array(eq_rhs, dtype=np.float64) if eq_rhs else np.zeros(0)
		ineq_a = np.array(ineq_rows, dtype=np.float64) if ineq_rows else np.zeros((0, dim))
		ineq_b = np.array(ineq_rhs, dtype=np.float64) if ineq_rhs else np.zeros(0)
		return colour_reps, eq_a, eq_b, ineq_a, ineq_b

	@staticmethod
	def _clip_line_2d(
		p0: Vector,
		direction: Vector,
		ineq_a: np.ndarray,
		ineq_b: Vector,
	) -> tuple[float, float]:
		"""Clip line p0 + s * direction against halfplanes ineq_a @ y <= ineq_b."""
		s_min, s_max = -math.inf, math.inf
		for row, rhs_val in zip(ineq_a, ineq_b, strict=True):
			coeff = float(np.dot(row, direction))
			bound = float(rhs_val - np.dot(row, p0))
			if abs(coeff) <= _TOL:
				if bound < -_TOL:
					return 1.0, -1.0
			elif coeff > 0.0:
				s_max = min(s_max, bound / coeff)
			else:
				s_min = max(s_min, bound / coeff)
		return s_min, s_max

	@staticmethod
	def _halfplane_vertices_2d(ineq_a: np.ndarray, ineq_b: Vector) -> np.ndarray:
		"""Return all finite pairwise intersection vertices of ineq_a @ y <= ineq_b in R^2."""
		num_hp = ineq_a.shape[0]
		finite_verts: list[Vector] = []
		for i in range(num_hp):
			for j in range(i + 1, num_hp):
				mat = np.array([ineq_a[i], ineq_a[j]], dtype=np.float64)
				det = float(mat[0, 0] * mat[1, 1] - mat[0, 1] * mat[1, 0])
				if abs(det) <= _DET_TOL:
					continue
				pt = np.linalg.solve(mat, np.array([ineq_b[i], ineq_b[j]], dtype=np.float64))
				if np.all(ineq_a @ pt <= ineq_b + 1e-9):
					finite_verts.append(pt)
		if not finite_verts:
			return np.zeros((0, _DIM_2D), dtype=np.float64)
		return np.array(finite_verts, dtype=np.float64)

	def _build_polyhedron_2d(self, verts: SimplexTuple) -> _AlphaPolyhedron2D:
		"""Build exact 0D/1D/2D representation of P(sigma) in R^2."""
		colour_reps, eq_a, eq_b, ineq_a, ineq_b = self._simplex_constraints(verts)

		if eq_a.shape[0] > 0:
			_, singular_vals, vt = np.linalg.svd(eq_a, full_matrices=True)
			rank = int(np.sum(singular_vals > 1e-10 * max(1.0, float(singular_vals[0]))))
			if rank >= _DIM_2D:
				y_star, *_ = np.linalg.lstsq(eq_a, eq_b, rcond=None)
				return _AlphaPolyhedron2D(aff_dim=0, colour_reps=colour_reps, point=y_star)
			if rank == 1:
				p0, *_ = np.linalg.lstsq(eq_a, eq_b, rcond=None)
				direction = vt[-1]
				s_min, s_max = self._clip_line_2d(p0, direction, ineq_a, ineq_b)
				return _AlphaPolyhedron2D(
					aff_dim=1,
					colour_reps=colour_reps,
					line_p0=p0,
					line_dir=direction,
					s_min=s_min,
					s_max=s_max,
				)

		return _AlphaPolyhedron2D(
			aff_dim=2,
			colour_reps=colour_reps,
			normals=ineq_a,
			rhs=ineq_b,
			vertices=self._halfplane_vertices_2d(ineq_a, ineq_b),
		)

	@staticmethod
	def _line_intersects_disks_2d(
		poly: _AlphaPolyhedron2D,
		centers: PointArray,
		rep_radii: Vector,
	) -> bool:
		if poly.s_min > poly.s_max + _TOL or poly.line_p0 is None or poly.line_dir is None:
			return False
		lo, hi = poly.s_min, poly.s_max
		for k in range(centers.shape[1]):
			delta = poly.line_p0 - centers[:, k]
			b_coef = float(np.dot(delta, poly.line_dir))
			c_coef = float(np.dot(delta, delta)) - float(rep_radii[k]) ** 2
			disc = b_coef * b_coef - c_coef
			if disc < -_TOL:
				return False
			sqrt_disc = math.sqrt(max(0.0, disc))
			lo = max(lo, -b_coef - sqrt_disc)
			hi = min(hi, -b_coef + sqrt_disc)
			if lo > hi + _TOL:
				return False
		return True

	def _is_born_2d_poly(self, poly: _AlphaPolyhedron2D, radii: Vector) -> bool:
		centers = self._points[:, [v for _, v in poly.colour_reps]]
		rep_radii = np.array([radii[c] for c, _ in poly.colour_reps], dtype=np.float64)

		if poly.aff_dim == 0:
			if poly.point is None:
				return False
			dists = np.linalg.norm(centers - poly.point[:, None], axis=0)
			return bool(np.all(dists <= rep_radii + _TOL))

		if poly.aff_dim == 1:
			return self._line_intersects_disks_2d(poly, centers, rep_radii)

		if (
			poly.normals is None
			or poly.rhs is None
			or poly.vertices is None
			or not _pairwise_disks_compatible(centers, rep_radii)
		):
			return False

		normals, rhs = poly.normals, poly.rhs
		for pt in _iter_poly_candidates_2d(centers, rep_radii, normals, rhs, poly.vertices):
			if normals.shape[0] > 0 and np.any(normals @ pt > rhs + _TOL):
				continue
			if bool(np.all(np.linalg.norm(centers - pt[:, None], axis=0) <= rep_radii + _TOL)):
				return True
		return False

	@staticmethod
	def _is_born_1d(
		centers: PointArray,
		rep_radii: Vector,
		*,
		eq_a: np.ndarray,
		eq_b: Vector,
		ineq_a: np.ndarray,
		ineq_b: Vector,
	) -> bool:
		"""Exact 1D interval intersection of Voronoi cells and balls."""
		lo, hi = -math.inf, math.inf
		if eq_a.shape[0] > 0:
			y_star = float(eq_b[0] / eq_a[0, 0])
			if np.any(np.abs(eq_a[:, 0] * y_star - eq_b) > _TOL):
				return False
			lo = hi = y_star
		for row, rhs_val in zip(ineq_a, ineq_b, strict=True):
			a = float(row[0])
			if a > _TOL:
				hi = min(hi, float(rhs_val) / a)
			elif a < -_TOL:
				lo = max(lo, float(rhs_val) / a)
			elif float(rhs_val) < -_TOL:
				return False
		for k in range(centers.shape[1]):
			lo = max(lo, float(centers[0, k] - rep_radii[k]))
			hi = min(hi, float(centers[0, k] + rep_radii[k]))
		return lo <= hi + _TOL

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		mono_r = self._mono_radius.get(verts)
		if mono_r is not None:
			return float(radii[self._colours[verts[0]]]) + _TOL >= mono_r

		dim = self._points.shape[0]
		if dim == _DIM_2D:
			return self._is_born_2d_poly(self._poly_2d[verts], radii)

		colour_reps, eq_a, eq_b, ineq_a, ineq_b = self._simplex_constraints(verts)
		centers = self._points[:, [v for _, v in colour_reps]]
		rep_radii = np.array([radii[c] for c, _ in colour_reps], dtype=np.float64)
		if dim == 1:
			return self._is_born_1d(
				centers, rep_radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
			)
		return _solve_ball_feasibility_nd(
			centers, rep_radii, eq_a=eq_a, eq_b=eq_b, ineq_a=ineq_a, ineq_b=ineq_b
		)
