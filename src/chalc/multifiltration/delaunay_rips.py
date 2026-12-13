r"""Multiparameter chromatic Delaunay--Rips filtration.

Implements :class:`ChromaticDelRipsMultifiltration` for Section 4.3 of
*Multiparameter Chromatic Filtrations* using the radius convention matching
:func:`chalc.chromatic.delaunay_rips`. Because both the pairwise Vietoris--Rips edge
condition and the boundary Voronoi condition decompose over edges, every simplex of
dimension :math:`\ge 2` is determined purely by its codimension-1 facets, requiring zero
SciPy calls in any ambient dimension.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np

from chalc.multifiltration import (
	_EDGE_VERTS,
	_TOL,
	ChromaticMultifiltration,
	SimplexTuple,
	Vector,
	_axis_has_zero,
	_corners_from_curve_2d,
)

if TYPE_CHECKING:
	from collections.abc import Sequence

	from numpy.typing import ArrayLike

__all__ = ["ChromaticDelRipsMultifiltration"]


class ChromaticDelRipsMultifiltration(ChromaticMultifiltration):
	r"""Multiparameter chromatic Delaunay--Rips filtration (Section 4.3).

	Uses the radius convention matching :func:`chalc.chromatic.delaunay_rips`: an edge
	:math:`\{x, y\} \in \mathrm{Del}(X, \mu)` enters on the interior when
	:math:`\|x - y\|_2 \le r_{\mu(x)} + r_{\mu(y)}` (corresponding to
	:math:`\mathrm{DelVR}_{2\mathbf{r}}(X, \mu)` in Section 2 of the manuscript). Along
	the diagonal :math:`\mathbf{r} = t\mathbf{1}` this matches
	``chalc.chromatic.delaunay_rips`` to machine precision and satisfies the
	interleaving:

	.. math::

		\mathcal{A}_{\mathbf{r}} \subseteq \mathrm{Del\check{C}}_{\mathbf{r}}
		\subseteq \mathrm{DelVR}_{\mathbf{r}}
		\subseteq \mathrm{Del\check{C}}_{\delta \mathbf{r}},
		\qquad \delta = \sqrt{\frac{2d}{d + 1}}.
	"""

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		r"""Construct the multiparameter chromatic Delaunay--Rips filtration.

		Computes :math:`\mathrm{Del}(X, \mu)` and caches Euclidean edge lengths for all
		1-simplices in the base complex.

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
		self._edge_len: dict[SimplexTuple, float] = {}
		if self.dimension >= 1:
			for vert_u, vert_v in self._simplices_by_dim[1]:
				self._edge_len[(vert_u, vert_v)] = float(
					np.linalg.norm(self._points[:, vert_u] - self._points[:, vert_v])
				)

	@property
	def _facet_determined_above_dim(self) -> int:
		r"""Return ``1`` because Delaunay--Rips is a flag complex on :math:`\mathrm{Del}(X, \mu)`.

		Every simplex of dimension ``>= 2`` is born iff all of its codimension-1 facets
		(and therefore all of its edges) are born, on both the interior and the boundary.
		"""
		return 1

	def _get_mono_radius(self, verts: SimplexTuple) -> float | None:
		"""Return half the maximum edge length of a monochromatic simplex, or ``None``."""
		if len(verts) == _EDGE_VERTS and self._colours[verts[0]] == self._colours[verts[1]]:
			return 0.5 * self._edge_len[verts]
		if len(verts) > _EDGE_VERTS and len({int(self._colours[v]) for v in verts}) == 1:
			return 0.5 * max(
				self._edge_len[(verts[idx_i], verts[idx_j])]
				for idx_i in range(len(verts))
				for idx_j in range(idx_i + 1, len(verts))
			)
		return None

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Test whether every edge ``{u, v}`` in ``verts`` has ``||x_u - x_v|| <= r_u + r_v``."""
		num_verts = len(verts)
		for idx_i in range(num_verts):
			vert_u = verts[idx_i]
			radius_u = float(radii[self._colours[vert_u]])
			for idx_j in range(idx_i + 1, num_verts):
				vert_v = verts[idx_j]
				if self._edge_len[(vert_u, vert_v)] > (
					radius_u + float(radii[self._colours[vert_v]])
				) * (1.0 + _TOL):
					return False
		return True

	def _ray_birth_interior(
		self,
		verts: SimplexTuple,
		ray_dir: Vector,
		t_bound: float,
		*,
		lo_bound: float = 0.0,
		expand: bool,
		tol: float,  # noqa: ARG002
	) -> float | None:
		"""Compute exact closed-form interior ray birth time (zero binary search).

		For each edge ``{u, v}`` in ``verts``, the balls of radii ``t * q_u`` and
		``t * q_v`` meet at ``t = ||x_u - x_v||_2 / (q_u + q_v)``; taking the maximum
		over all edges in ``verts`` yields the exact birth time.
		"""
		num_verts = len(verts)
		birth_time = max(0.0, lo_bound)
		for idx_i in range(num_verts):
			vert_u = verts[idx_i]
			speed_u = float(ray_dir[self._colours[vert_u]])
			for idx_j in range(idx_i + 1, num_verts):
				vert_v = verts[idx_j]
				edge_birth = self._edge_len[(vert_u, vert_v)] / (
					speed_u + float(ray_dir[self._colours[vert_v]])
				)
				birth_time = max(birth_time, edge_birth)
		if not expand and birth_time > t_bound * (1.0 + _TOL):
			return None
		return birth_time

	def _grid_corners_pair(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		"""Extract 2-colour grid corners via vectorized curves for 1-simplices (edges)."""
		if len(verts) == _EDGE_VERTS:
			edge_len = self._edge_len[verts]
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
		return self._grid_corners_pair_generic(verts, col_0, col_1, axis_0, axis_1)
