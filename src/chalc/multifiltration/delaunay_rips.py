r"""Multiparameter chromatic Delaunay--Rips filtration.

Implements :class:`ChromaticDelRipsMultifiltration`, the multiparameter chromatic
Delaunay--Rips filtration, using the radius convention matching
:func:`chalc.chromatic.delaunay_rips`. Because both the pairwise Vietoris--Rips edge
condition and the boundary Voronoi condition decompose over edges, every simplex of
dimension :math:`\ge 2` is determined purely by its codimension-1 facets, requiring zero
numerical optimization calls in any ambient dimension.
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

__all__ = ["ChromaticDelRipsMultifiltration"]


class ChromaticDelRipsMultifiltration(ChromaticMultifiltration):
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

	def __init__(self, points: ArrayLike, colours: Sequence[int] | np.ndarray) -> None:
		r"""Construct the multiparameter chromatic Delaunay--Rips filtration.

		Computes :math:`\mathrm{Del}(X, \mu)` and caches Euclidean edge lengths for all
		1-simplices in the C++ ``DelRipsEngine``.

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
		self._cpp_engine = _core.DelRipsEngine(points_f64, canonical_colours)
		super().__init__(points, colours, _engine=self._cpp_engine, _validated=validated)

	def _is_born_interior(self, verts: SimplexTuple, radii: Vector) -> bool:
		"""Delegate interior membership to the C++ ``DelRipsEngine``."""
		return self._cpp_engine.is_born(verts, radii)
