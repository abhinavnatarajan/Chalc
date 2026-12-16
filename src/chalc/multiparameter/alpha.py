r"""Multiparameter chromatic alpha filtration and Voronoi-polyhedron geometry helpers.

Implements :class:`MultiparameterChromaticAlpha`, the multiparameter chromatic alpha
filtration:

.. math::

	\mathcal{A}_{\mathbf{r}}(X, \mu) =
	\mathrm{Nerve}\!\left\{
		D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})
	\right\}_{x \in X}.

For any simplex :math:`\sigma \in \mathrm{Del}(X, \mu)`, every witness point
:math:`y \in \bigcap_{v \in \sigma} \mathrm{Vor}(x_v, X_{\mu(v)})` lies in a convex
polyhedron :math:`P(\sigma)` defined by same-colour equidistance hyperplanes (linear
equalities) and Voronoi-neighbour separating halfspaces (linear inequalities). All
Voronoi-polyhedron construction, affine reduction, closed-form curves, and grid/ray
engines run in C++ via :mod:`chalc.multiparameter._core`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import _core
from .base import MultiparameterChromaticFiltration, SimplexTuple, _validate_points_and_colours

if TYPE_CHECKING:
	from collections.abc import Sequence

	import numpy as np
	from numpy.typing import ArrayLike

__all__ = ["MultiparameterChromaticAlpha"]

_solve_affine_subspace = _core.solve_affine_subspace
_intersect_halfplanes_2d = _core.intersect_halfplanes_2d


class MultiparameterChromaticAlpha(MultiparameterChromaticFiltration):
	r"""Multiparameter chromatic alpha filtration.

	For a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` colours and parameter vector :math:`\mathbf{r} \in \mathbb{R}_{\ge 0}^s`,
	the multiparameter chromatic alpha complex is the nerve of the clipped Voronoi balls:

	.. math::

		\mathcal{A}_{\mathbf{r}}(X, \mu) =
		\mathrm{Nerve}\!\left\{
			D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})
		\right\}_{x \in X}.

	Each polychromatic simplex :math:`\sigma \in \mathrm{Del}(X, \mu)` is represented
	lazily inside the C++ ``AlphaEngine`` by an anchor-shifted Voronoi intersection
	polyhedron reduced to its intrinsic affine dimension ``aff_dim``.
	"""

	def __init__(
		self,
		points: ArrayLike,
		colours: Sequence[int] | np.ndarray,
		*,
		max_num_threads: int | None = None,
	) -> None:
		r"""Construct the multiparameter chromatic alpha filtration.

		Calls the C++ ``AlphaEngine``, which runs 1-parameter chromatic alpha once to
		obtain :math:`\mathrm{Del}(X, \mu)`, monochromatic alpha radii, and the
		monochromatic Voronoi adjacency graph; polychromatic Voronoi polyhedra are built
		and cached lazily on first query.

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
		self._alpha_engine = _core.AlphaEngine(
			points_f64,
			canonical_colours,
			max_num_threads=max_num_threads,
		)
		super().__init__(points_f64, unique_colours, canonical_colours, self._alpha_engine)

	def _poly_aff_dim(self, verts: SimplexTuple) -> int:
		"""Return the intrinsic affine dimension of ``P(verts)`` from the C++ ``AlphaEngine``."""
		return self._alpha_engine.poly_aff_dim(verts)
