r"""Multiparameter chromatic Delaunay--Čech filtration and closed-form ball helpers.

Implements :class:`MultiparameterChromaticDelCech`, the multiparameter chromatic
Delaunay--Čech filtration:

.. math::

	\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
	\check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{r}}(X, \mu).

On the strict interior (:math:`r_c > 0` for every colour :math:`c` present in a simplex
:math:`\sigma \in \mathrm{Del}(X, \mu)`), :math:`\sigma` is born if and only if the closed
Euclidean balls :math:`\{D(x_v, r_{\mu(v)})\}_{v \in \sigma}` have non-empty common
intersection. All computational kernels and grid/ray engines run in C++ via
:mod:`chalc.multiparameter._core`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import _core
from .base import MultiparameterChromaticFiltration, _validate_points_and_colours

if TYPE_CHECKING:
	from collections.abc import Sequence

	import numpy as np
	from numpy.typing import ArrayLike

__all__ = ["MultiparameterChromaticDelCech"]

_disks_intersect_2d = _core.disks_intersect_2d
_delcech_two_ball_dist_nd = _core.delcech_two_ball_dist_nd
_delcech_three_ball_dist_nd = _core.delcech_three_ball_dist_nd
_delcech_three_equal_ball_dist_nd = _core.delcech_three_equal_ball_dist_nd


class MultiparameterChromaticDelCech(MultiparameterChromaticFiltration):
	r"""Multiparameter chromatic Delaunay--Čech filtration.

	For a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` colours and parameter vector :math:`\mathbf{r} \in \mathbb{R}_{\ge 0}^s`,
	the chromatic Delaunay--Čech complex is:

	.. math::

		\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
		\check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu).

	A simplex :math:`\sigma \in \mathrm{Del}(X, \mu)` with strictly positive radii on all
	present colours belongs to :math:`\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu)` if and
	only if the closed balls :math:`\{D(x_v, r_{\mu(v)})\}_{v \in \sigma}` have non-empty common
	intersection. On the boundary (:math:`r_c = 0` for some colour :math:`c`), membership
	follows the Voronoi-restricted convention inherited from
	:class:`MultiparameterChromaticFiltration`.
	"""

	def __init__(
		self,
		points: ArrayLike,
		colours: Sequence[int] | np.ndarray,
		*,
		max_num_threads: int | None = None,
	) -> None:
		r"""Construct the multiparameter chromatic Delaunay--Čech filtration.

		Computes the full 1-parameter chromatic Delaunay--Čech filtration inside the
		C++ ``DelCechEngine`` to obtain :math:`\mathrm{Del}(X, \mu)`, exact
		monochromatic Čech radii, and exact 1-parameter diagonal birth times used to
		prune and tighten multiparameter grid sweeps.

		Args:
			points: Array of shape ``(d, n)`` whose columns are ``n`` distinct finite
				points in :math:`\mathbb{R}^d` (:math:`d \ge 1`).
			colours: Sequence or 1D NumPy array of length ``n`` assigning an integer
				colour label to each point.
			max_num_threads: Maximum number of worker threads to use during base-complex
				construction and as the default for subsequent queries
				(:meth:`filtration_at`, :meth:`slice_along_ray`,
				:meth:`to_multicritical_grid`). If ``None``, uses automatic hardware
				concurrency; pass ``1`` for sequential execution.

		Raises:
			ValueError: If ``points`` or ``colours`` fails validation (see
				:class:`MultiparameterChromaticFiltration`), or ``max_num_threads <= 0``.
		"""
		points_f64, unique_colours, canonical_colours = _validate_points_and_colours(
			points, colours
		)
		engine = _core.DelCechEngine(
			points_f64,
			canonical_colours,
			max_num_threads=max_num_threads,
		)
		super().__init__(points_f64, unique_colours, canonical_colours, engine)
