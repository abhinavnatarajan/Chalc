r"""Multiparameter chromatic Delaunay--Rips filtration.

Implements :class:`MultiparameterChromaticDelRips`, the multiparameter chromatic
Delaunay--Rips filtration, using the radius convention matching
:func:`chalc.chromatic.delaunay_rips`. Because both the pairwise Vietoris--Rips edge
condition and the boundary Voronoi condition decompose over edges, every simplex of
dimension :math:`\ge 2` is determined purely by its codimension-1 facets, requiring zero
numerical optimization calls in any ambient dimension.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from . import _core
from .base import MultiparameterChromaticFiltration, _validate_points_and_colours

if TYPE_CHECKING:
	from collections.abc import Sequence

	import numpy as np
	from numpy.typing import ArrayLike

__all__ = ["MultiparameterChromaticDelRips"]


class MultiparameterChromaticDelRips(MultiparameterChromaticFiltration):
	r"""Multiparameter chromatic Delaunay--Rips filtration.

	Uses the radius convention matching :func:`chalc.chromatic.delaunay_rips`: an edge
	:math:`\{x, y\} \in \mathrm{Del}(X, \mu)` enters on the interior when
	:math:`\|x - y\|_2 \le r_{\mu(x)} + r_{\mu(y)}` (half the diameter threshold). Along
	the diagonal :math:`\mathbf{r} = t\mathbf{1}` this matches
	``chalc.chromatic.delaunay_rips`` to machine precision and satisfies the
	interleaving:

	.. math::

		\mathcal{A}_{\mathbf{r}} \subseteq \mathrm{Del\check{C}}_{\mathbf{r}}
		\subseteq \mathrm{DelVR}_{\mathbf{r}}
		\subseteq \mathrm{Del\check{C}}_{\delta \mathbf{r}},
		\qquad \delta = \sqrt{\frac{2d}{d + 1}}.
	"""

	def __init__(
		self,
		points: ArrayLike,
		colours: Sequence[int] | np.ndarray,
		*,
		max_num_threads: int | None = None,
	) -> None:
		r"""Construct the multiparameter chromatic Delaunay--Rips filtration.

		Computes :math:`\mathrm{Del}(X, \mu)` and caches Euclidean edge lengths for all
		1-simplices in the C++ ``DelRipsEngine``.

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
		engine = _core.DelRipsEngine(
			points_f64,
			canonical_colours,
			max_num_threads=max_num_threads,
		)
		super().__init__(points_f64, unique_colours, canonical_colours, engine)
