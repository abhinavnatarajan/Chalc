r"""Multiparameter chromatic alpha, Delaunay--Čech, and Delaunay--Rips filtrations.

This package implements continuous multiparameter chromatic filtrations for a finite
point cloud :math:`X \subset \mathbb{R}^d` equipped with a colour assignment
:math:`\mu : X \to \{0, \dots, s - 1\}`:

* :class:`MultiparameterChromaticAlpha`:

  .. math::

    \mathcal{A}_{\mathbf{r}}(X, \mu) = \mathrm{Nerve}\{D(x, r_{\mu(x)})
    \cap \mathrm{Vor}(x, X_{\mu(x)})\}_{x \in X}

  where :math:`D(x, r)` is the closed Euclidean ball of radius :math:`r` centered at
  :math:`x`, :math:`X_c = \mu^{-1}(c)` is the subset of points of colour :math:`c`, and
  :math:`\mathrm{Vor}(x, X_c)` is the Voronoi cell of :math:`x` within :math:`X_c`.
* :class:`MultiparameterChromaticDelCech`:

  .. math::

    \mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
    \check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{r}}(X, \mu)

  where :math:`\check{C}_{\mathbf{r}}(X, \mu) = \mathrm{Nerve}\{D(x, r_{\mu(x)})\}_{x \in X}` and
  :math:`\mathcal{A}_{\infty \mathbf{r}}(X,\mu)=\lim_{t\to\infty}\mathcal{A}_{t\mathbf{r}}(X, \mu)`.
* :class:`MultiparameterChromaticDelRips`:

  .. math::

    \mathrm{DelVR}_{\mathbf{r}}(X, \mu) =
    \mathrm{VR}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{r}}(X, \mu)

  using the radius convention (matching :func:`chalc.chromatic.delaunay_rips`) in which an
  edge :math:`\{x, y\}` enters when :math:`\|x - y\|_2 \le r_{\mu(x)} + r_{\mu(y)}`.

Because polychromatic simplices have continuously multi-critical birth locii in
:math:`\mathbb{R}_{\ge 0}^s`, each filtration exposes a pair complementary interfaces:

1. **Exact predicates:**
   :meth:`~MultiparameterChromaticFiltration.is_born` checks whether a given simplex is
   supported over a given parameter vector :math:`\mathbf{r} \in \mathbb{R}^s`,
   :meth:`~MultiparameterChromaticFiltration.filtration_at` returns the exact complex at a
   given parameter vector :math:`\mathbf{r} \in \mathbb{R}^s`, and
   :meth:`~MultiparameterChromaticFiltration.slice_along_ray` evaluates the 1-parameter slice
   of the filtration along a given ray :math:`t \mapsto t\mathbf{q}`.
2. **Grid discretization for multiparameter persistence:**
   :meth:`~MultiparameterChromaticFiltration.to_multicritical_grid` extracts the exact
   Pareto-minimal critical birth corners of each simplex on a finite coordinate grid as a
   compact CSR :class:`MulticriticalGrid`, while
   :meth:`MultiparameterChromaticFiltration.to_multipers` and
   :meth:`MultiparameterChromaticFiltration.to_rivet_bifiltration` export the filtration
   into a format suitable for use in the `multipers <https://davidlapous.github.io/multipers/>`_
   (``kcritical=True`` ``Slicer``)
   and `RIVET <https://rivet.readthedocs.io/en/latest/about.html>`_ packages respectively.
"""

from . import _core
from .alpha import MultiparameterChromaticAlpha
from .base import (
	MulticriticalGrid,
	MultiparameterChromaticFiltration,
	PointArray,
	SimplexTuple,
	Vector,
	_solve_ball_feasibility_nd,
)
from .delaunay_cech import MultiparameterChromaticDelCech
from .delaunay_rips import MultiparameterChromaticDelRips

__all__ = [
	"MulticriticalGrid",
	"MultiparameterChromaticAlpha",
	"MultiparameterChromaticDelCech",
	"MultiparameterChromaticDelRips",
	"MultiparameterChromaticFiltration",
]
