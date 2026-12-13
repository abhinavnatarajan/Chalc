r"""Multiparameter chromatic Delaunay--Čech filtration and closed-form ball helpers.

Implements :class:`ChromaticDelCechMultifiltration`, the multiparameter chromatic
Delaunay--Čech filtration:

.. math::

	\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
	\check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu).

On the strict interior (:math:`r_c > 0` for every colour :math:`c` present in a simplex
:math:`\sigma \in \mathrm{Del}(X, \mu)`), :math:`\sigma` is born iff the closed
Euclidean balls :math:`\{D(x_v, r_{\mu(v)})\}_{v \in \sigma}` have non-empty common
intersection. All computational kernels and grid/ray engines run in C++ via
:mod:`chalc.multifiltration._core`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from chalc.multifiltration import (
	ChromaticMultifiltration,
	SimplexTuple,
	Vector,
	_core,
	_validate_points_and_colours,
)

if TYPE_CHECKING:
	from collections.abc import Sequence

	import numpy as np
	from numpy.typing import ArrayLike

__all__ = ["ChromaticDelCechMultifiltration"]

_disks_intersect_2d = _core.disks_intersect_2d
_delcech_two_ball_dist_nd = _core.delcech_two_ball_dist_nd
_delcech_three_ball_dist_nd = _core.delcech_three_ball_dist_nd
_delcech_three_equal_ball_dist_nd = _core.delcech_three_equal_ball_dist_nd


class ChromaticDelCechMultifiltration(ChromaticMultifiltration):
	r"""Multiparameter chromatic Delaunay--Čech filtration.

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
		precomputes exact 1-parameter Čech radii for monochromatic simplices inside the
		C++ ``DelCechEngine``, avoiding unnecessary miniball solves on polychromatic
		simplices.

		Args:
			points: Array of shape ``(d, n)`` whose columns are ``n`` distinct finite
				points in :math:`\mathbb{R}^d` (:math:`d \ge 1`).
			colours: Sequence or 1D NumPy array of length ``n`` assigning an integer
				colour label to each point.

		Raises:
			ValueError: If ``points`` or ``colours`` fails validation (see
				:class:`ChromaticMultifiltration`).
		"""
		validated = _validate_points_and_colours(points, colours)
		points_f64, _unique_colours, canonical_colours = validated
		self._cpp_engine = _core.DelCechEngine(points_f64, canonical_colours)
		super().__init__(points, colours, _engine=self._cpp_engine, _validated=validated)

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Delegate interior membership to the C++ ``DelCechEngine``."""
		return self._cpp_engine.is_born(verts, radii)

	def _pick_drop_colour(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		axes: list[Vector],
	) -> int | None:
		"""Delegate drop-axis selection to the C++ ``DelCechEngine``."""
		return self._cpp_engine.pick_drop_colour(verts, axes)

	def _grid_corners_drop_axis(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		drop_col: int,
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Delegate axis-elimination discretization to the C++ ``DelCechEngine``."""
		return self._cpp_engine.grid_corners_drop_axis(verts, drop_col, axes)

	def _minimal_grid_indices_nd(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		"""Delegate brute-force grid discretization to the C++ ``DelCechEngine``."""
		return self._cpp_engine.minimal_grid_indices_nd(verts, axes)
