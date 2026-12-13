r"""Multiparameter chromatic alpha, Delaunay--Čech, and Delaunay--Rips filtrations.

This package implements continuous multiparameter chromatic filtrations for a finite
point cloud :math:`X \subset \mathbb{R}^d` equipped with a colour assignment
:math:`\mu : X \to \{0, \dots, s - 1\}`:

* :class:`ChromaticAlphaMultifiltration`:
  :math:`\mathcal{A}_{\mathbf{r}}(X, \mu) =
  \mathrm{Nerve}\{D(x, r_{\mu(x)}) \cap \mathrm{Vor}(x, X_{\mu(x)})\}_{x \in X}`,
  where :math:`D(x, r)` is the closed Euclidean ball of radius :math:`r` centered at
  :math:`x`, :math:`X_c = \mu^{-1}(c)` is the subset of points of colour :math:`c`, and
  :math:`\mathrm{Vor}(x, X_c)` is the Voronoi cell of :math:`x` within :math:`X_c`.
* :class:`ChromaticDelCechMultifiltration`:
  :math:`\mathrm{Del\check{C}}_{\mathbf{r}}(X, \mu) =
  \check{C}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu)`,
  where :math:`\check{C}_{\mathbf{r}}(X, \mu) = \mathrm{Nerve}\{D(x, r_{\mu(x)})\}_{x \in X}`
  and :math:`\mathcal{A}_{\infty \mathbf{q}}(X, \mu)` restricts the boundary
  (:math:`r_c = 0` for some colour :math:`c`) to match the chromatic alpha complex.
* :class:`ChromaticDelRipsMultifiltration`:
  :math:`\mathrm{DelVR}_{\mathbf{r}}(X, \mu) =
  \mathrm{VR}^{\mathrm{rad}}_{\mathbf{r}}(X, \mu) \cap \mathcal{A}_{\infty \mathbf{q}}(X, \mu)`,
  using the radius convention (matching :func:`chalc.chromatic.delaunay_rips`) in which an
  edge :math:`\{x, y\}` enters when :math:`\|x - y\|_2 \le r_{\mu(x)} + r_{\mu(y)}`.

Because polychromatic simplices have continuously multi-critical birth regions in
:math:`\mathbb{R}_{\ge 0}^s`, each filtration exposes two complementary interfaces:

1. **Exact continuous oracle:** :meth:`ChromaticMultifiltration.is_born`,
   :meth:`ChromaticMultifiltration.filtration_at`, and
   :meth:`ChromaticMultifiltration.slice_along_ray` evaluate membership at arbitrary
   parameter vectors :math:`\mathbf{r} \in \mathbb{R}^s` or along rays
   :math:`t \mapsto t\mathbf{q}`.
2. **Grid discretization for multiparameter persistence:**
   :meth:`ChromaticMultifiltration.to_multicritical_grid` extracts the exact
   Pareto-minimal critical birth corners on a finite coordinate grid, and
   :meth:`ChromaticMultifiltration.to_multipers` /
   :meth:`ChromaticMultifiltration.to_rivet_bifiltration` export directly to
   ``multipers`` (``kcritical=True`` ``SimplexTreeMulti``) or RIVET.

All geometric predicates, ray slicing, and grid discretization run in C++ via
:mod:`chalc.multifiltration._core`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

from . import _core

if TYPE_CHECKING:
	from collections.abc import Sequence

	from numpy.typing import ArrayLike

	from chalc.filtration import Filtration

__all__ = [
	"ChromaticAlphaMultifiltration",
	"ChromaticDelCechMultifiltration",
	"ChromaticDelRipsMultifiltration",
	"ChromaticMultifiltration",
]

_DIM_2D = 2
_BIPARAM = 2

# A (d, n) float64 array whose columns are n points in R^d.
type PointArray = np.ndarray[tuple[int, int], np.dtype[np.float64]]
# A 1D float64 vector (e.g., a point in R^d, a parameter vector in R^s, or a 1D grid axis).
type Vector = np.ndarray[tuple[int], np.dtype[np.float64]]
# Sorted tuple of integer vertex indices uniquely identifying a simplex in Del(X, mu).
type SimplexTuple = tuple[int, ...]

_solve_ball_feasibility_nd = _core.solve_ball_feasibility_nd


def _validate_points_and_colours(
	points: ArrayLike,
	colours: Sequence[int] | np.ndarray,
) -> tuple[PointArray, tuple[int, ...], np.ndarray[tuple[int], np.dtype[np.uint8]]]:
	"""Validate a coloured point cloud and remap colour labels to contiguous indices.

	The input colour labels may be arbitrary integers (for example ``[10, 20, 10]``).
	This helper sorts the distinct labels to obtain ``unique_colours`` and remaps every
	point's label into ``0, 1, ..., s - 1``, where ``s = len(unique_colours)`` is the
	number of filtration parameters.

	Args:
		points: Array-like of shape ``(d, n)`` whose columns are ``n`` points in
			Euclidean space of positive ambient dimension ``d``.
		colours: One-dimensional sequence or NumPy array of length ``n`` assigning an
			integer colour label to each point.

	Returns:
		A tuple ``(points_f64, unique_colours, canonical_colours)`` where:
		* ``points_f64`` is a ``float64`` array of shape ``(d, n)``.
		* ``unique_colours`` is the sorted tuple of distinct original colour labels.
		* ``canonical_colours`` is a ``uint8`` array of length ``n`` with entries in
			``0, ..., len(unique_colours) - 1``.

	Raises:
		ValueError: If ``points`` is not 2D, has zero ambient dimension, has zero points,
			or ``colours`` is not 1D of length ``points.shape[1]``.
	"""
	points_f64 = np.asarray(points, dtype=np.float64)
	if points_f64.ndim != _DIM_2D:
		msg = f"Expected 2D points array of shape (d, n), got shape {points_f64.shape}."
		raise ValueError(msg)
	if points_f64.shape[0] == 0:
		msg = "Ambient dimension of `points` must be positive."
		raise ValueError(msg)
	raw_colours = np.asarray(colours, dtype=np.int64)
	if raw_colours.ndim != 1 or raw_colours.shape[0] != points_f64.shape[1]:
		msg = "Length of `colours` must equal number of columns in `points`."
		raise ValueError(msg)

	unique_colours = tuple(int(label) for label in np.unique(raw_colours))
	if not unique_colours:
		msg = "Point cloud must be non-empty."
		raise ValueError(msg)
	label_to_param = {label: param_idx for param_idx, label in enumerate(unique_colours)}
	canonical_colours = np.array(
		[label_to_param[int(label)] for label in raw_colours],
		dtype=np.uint8,
	)
	return points_f64, unique_colours, canonical_colours


class ChromaticMultifiltration:
	r"""Base class for multiparameter chromatic filtrations on ``Del(X, mu)``.

	Given a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` distinct colours, the underlying simplicial complex at infinite radii is
	the chromatic Delaunay triangulation :math:`\mathrm{Del}(X, \mu)`. Concrete
	subclasses (:class:`ChromaticAlphaMultifiltration`,
	:class:`ChromaticDelCechMultifiltration`, and
	:class:`ChromaticDelRipsMultifiltration`) wrap their corresponding C++ engines in
	:mod:`chalc.multifiltration._core`, while sharing input validation, properties, and
	``multipers`` / RIVET export from this base class.
	"""

	def __init__(
		self,
		points_f64: PointArray,
		unique_colours: tuple[int, ...],
		canonical_colours: np.ndarray[tuple[int], np.dtype[np.uint8]],
		engine: _core.ChromaticMultifiltrationBase,
	) -> None:
		"""Initialize the Python wrapper around a constructed C++ multifiltration engine."""
		self._points: PointArray = points_f64
		self._colour_values: tuple[int, ...] = unique_colours
		self._colours: np.ndarray[tuple[int], np.dtype[np.uint8]] = canonical_colours
		self._num_parameters: int = len(unique_colours)
		self._engine: _core.ChromaticMultifiltrationBase = engine
		self._base_complex: Filtration = engine.base_complex
		self._simplices_by_dim_cache: list[list[SimplexTuple]] | None = None

	@property
	def points(self) -> PointArray:
		r"""Point cloud array of shape ``(d, n)`` with columns in :math:`\mathbb{R}^d`."""
		return self._points

	@property
	def colours(self) -> np.ndarray[tuple[int], np.dtype[np.uint8]]:
		"""Canonicalised vertex colour indices in ``{0, ..., num_parameters - 1}``."""
		return self._colours

	@property
	def colour_values(self) -> tuple[int, ...]:
		"""Sorted original colour labels corresponding to parameter axes ``0, ..., s - 1``."""
		return self._colour_values

	@property
	def num_parameters(self) -> int:
		"""Number of distinct colours (filtration parameters)."""
		return self._num_parameters

	@property
	def dimension(self) -> int:
		"""Maximum simplex dimension of the underlying chromatic Delaunay complex."""
		return self._base_complex.dimension

	@property
	def base_complex(self) -> Filtration:
		r"""Underlying chromatic Delaunay triangulation :math:`\mathcal{A}_{\infty}(X, \mu)`."""
		return self._base_complex

	@property
	def simplices_by_dim(self) -> list[list[SimplexTuple]]:
		"""Sorted lists of canonical vertex tuples grouped by simplex dimension."""
		if self._simplices_by_dim_cache is None:
			self._simplices_by_dim_cache = self._engine.simplices_by_dim()
		return self._simplices_by_dim_cache

	def _validate_radii(self, radii: Sequence[float] | np.ndarray) -> Vector:
		"""Convert ``radii`` to a 1D ``float64`` vector of length ``num_parameters``."""
		radii_vec = np.asarray(radii, dtype=np.float64)
		if radii_vec.ndim != 1 or radii_vec.shape[0] != self._num_parameters:
			msg = f"Expected radii of length {self._num_parameters}, got shape {radii_vec.shape}."
			raise ValueError(msg)
		return radii_vec

	def _validate_grid(self, grid: Sequence[Sequence[float] | np.ndarray]) -> list[Vector]:
		"""Validate that ``grid`` consists of ``num_parameters`` strictly increasing 1D arrays."""
		if len(grid) != self._num_parameters:
			msg = f"Expected {self._num_parameters} grid axes, got {len(grid)}."
			raise ValueError(msg)
		axes = [np.asarray(axis, dtype=np.float64) for axis in grid]
		for axis in axes:
			if axis.ndim != 1 or axis.shape[0] == 0:
				msg = "Each grid axis must be a non-empty 1D array."
				raise ValueError(msg)
			if np.any(np.diff(axis) <= 0.0):
				msg = "Each grid axis must be strictly increasing."
				raise ValueError(msg)
		return axes

	def is_born(self, simplex: Sequence[int], radii: Sequence[float] | np.ndarray) -> bool:
		r"""Check whether ``simplex`` is present in the filtration at parameter ``radii``.

		Args:
			simplex: Vertex indices of a candidate simplex.
			radii: Parameter vector :math:`\mathbf{r} \in \mathbb{R}^s` ordered by
				canonical colour index (matching :attr:`colour_values`).

		Returns:
			``True`` if ``simplex`` belongs to :attr:`base_complex` and is born by
			parameter ``radii``, ``False`` otherwise.

		Raises:
			ValueError: If ``radii`` does not have length :attr:`num_parameters`, or if
				``simplex`` contains negative or duplicate vertex indices.
		"""
		return self._engine.is_born(simplex, self._validate_radii(radii))

	def filtration_at(self, radii: Sequence[float] | np.ndarray) -> Filtration:
		"""Return the simplicial complex at non-negative parameter ``radii`` as a ``Filtration``.

		Vertex colours on the returned ``Filtration`` are set to canonicalised parameter
		indices ``0, ..., num_parameters - 1`` (matching :attr:`colours`, where index
		``k`` corresponds to the original input colour ``colour_values[k]``). Filtration
		values of all present simplices are set to ``0.0`` so the result can be passed
		directly to :func:`chalc.plotting.draw_filtration`.

		Args:
			radii: Non-negative parameter vector of length :attr:`num_parameters`.

		Returns:
			A :class:`chalc.filtration.Filtration` containing all simplices born at
			``radii``.

		Raises:
			ValueError: If ``radii`` has wrong length or contains any negative entry.
		"""
		return self._engine.filtration_at(self._validate_radii(radii))

	def slice_along_ray(
		self,
		direction: Sequence[float] | np.ndarray,
		*,
		t_max: float | None = None,
		tol: float = 1e-10,
	) -> Filtration:
		r"""Compute the 1-parameter slice :math:`t \mapsto K_{t \mathbf{q}}` along ``direction``.

		Vertex colours on the returned ``Filtration`` use canonicalised parameter indices
		``0, ..., num_parameters - 1`` (matching :attr:`colours`, where index ``k``
		corresponds to the original input colour ``colour_values[k]``).

		Args:
			direction: Non-negative, non-zero ray direction
				:math:`\mathbf{q} \in \mathbb{R}_{\ge 0}^s`.
			t_max: Optional non-negative cutoff for birth times. If ``None``, all
				simplices that eventually enter along ``direction`` are included.
			tol: Binary-search tolerance for non-closed-form simplex birth times.

		Returns:
			A 1-parameter :class:`chalc.filtration.Filtration` recording the birth time
			of every simplex that enters along ``direction`` (up to ``t_max`` if given).

		Raises:
			ValueError: If ``direction`` has wrong length, has any negative entry, is the
				zero vector, or ``t_max < 0``.
		"""
		return self._engine.slice_along_ray(self._validate_radii(direction), t_max=t_max, tol=tol)

	def to_multicritical_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		as_indices: bool = False,
	) -> dict[SimplexTuple, list[tuple[float, ...]] | list[tuple[int, ...]]]:
		"""Discretize the multifiltration onto a finite grid as Pareto-minimal critical grades.

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays, ordered by canonical colour index (matching :attr:`colour_values`).
			as_indices: If ``True``, return integer grid index tuples instead of floating-point
				coordinate tuples.

		Returns:
			Dictionary mapping each simplex (sorted vertex tuple) born somewhere on
			``grid`` to its list of incomparable Pareto-minimal critical birth points.

		Raises:
			ValueError: If ``grid`` has wrong length or any axis is empty or not strictly
				increasing.
		"""
		return self._engine.to_multicritical_grid(self._validate_grid(grid), as_indices=as_indices)

	def to_multipers(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		squeeze: bool = False,
	) -> Any:
		"""Export the grid-discretized multifiltration to a ``multipers.SimplexTreeMulti``.

		Requires the optional ``multipers`` package (prebuilt wheels are available on
		Python <= 3.13).

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays.
			squeeze: If ``True``, squeeze filtration values to integer grid coordinates
				via ``SimplexTreeMulti.grid_squeeze``.

		Returns:
			A ``kcritical=True`` ``multipers.SimplexTreeMulti`` instance ready for
			``mp.Slicer``, ``mp.signed_measure``, and ``mp.module_approximation``.

		Raises:
			ImportError: If ``multipers`` is not installed.
			ValueError: If ``grid`` is invalid.
		"""
		try:
			import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]
		except ImportError as err:
			msg = (
				"The `multipers` package is required for `to_multipers()`. "
				"Install it in a Python <= 3.13 environment with `pip install multipers`."
			)
			raise ImportError(msg) from err

		axes = [np.asarray(axis, dtype=np.float64) for axis in grid]
		critical = self.to_multicritical_grid(axes, as_indices=False)
		simplex_tree = mp.SimplexTreeMulti(num_parameters=self._num_parameters, kcritical=True)
		for verts, births in critical.items():
			if births:
				simplex_tree.insert(list(verts), [list(pt) for pt in births])
		simplex_tree.make_filtration_non_decreasing()
		if squeeze:
			simplex_tree = simplex_tree.grid_squeeze(axes)
		return simplex_tree

	def to_rivet_bifiltration(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		axis_labels: tuple[str, str] = ("r_0", "r_1"),
	) -> str:
		"""Format a 2-parameter grid discretization as a RIVET ``bifiltration`` text file.

		Args:
			grid: Pair of strictly increasing 1D coordinate arrays.
			axis_labels: Two axis names written into the RIVET header lines.

		Returns:
			UTF-8 text string formatted in the RIVET ``bifiltration`` file format.

		Raises:
			ValueError: If :attr:`num_parameters` is not equal to 2 or ``grid`` is invalid.
		"""
		if self._num_parameters != _BIPARAM:
			msg = "RIVET bifiltration export requires exactly 2 parameters (colours)."
			raise ValueError(msg)
		critical = self.to_multicritical_grid(grid, as_indices=False)
		lines = ["bifiltration", axis_labels[0], axis_labels[1]]
		for verts, births in critical.items():
			if not births:
				continue
			verts_str = " ".join(str(v) for v in verts)
			grades_str = " ".join(f"{pt[0]:.12g} {pt[1]:.12g}" for pt in births)
			lines.append(f"{verts_str} ; {grades_str}")
		return "\n".join(lines) + "\n"

	# Internal C++ engine delegates used by unit tests to cross-check fast paths against generic
	# strategies.
	def _pick_drop_colour(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		axes: list[Vector],
	) -> int | None:
		return self._engine.pick_drop_colour(verts, axes)

	def _grid_corners_drop_axis(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		drop_col: int,
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		return self._engine.grid_corners_drop_axis(verts, drop_col, axes)

	def _minimal_grid_indices_nd(
		self,
		verts: SimplexTuple,
		present: list[int],  # noqa: ARG002
		axes: list[Vector],
	) -> list[tuple[int, ...]]:
		return self._engine.minimal_grid_indices_nd(verts, axes)

	def _grid_corners_pair(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		return self._engine.grid_corners_pair(verts, col_0, col_1, axis_0, axis_1)

	def _grid_corners_pair_generic(
		self,
		verts: SimplexTuple,
		col_0: int,
		col_1: int,
		axis_0: Vector,
		axis_1: Vector,
	) -> list[tuple[int, ...]]:
		return self._engine.grid_corners_pair_generic(verts, col_0, col_1, axis_0, axis_1)


from .alpha import ChromaticAlphaMultifiltration  # noqa: E402
from .delaunay_cech import ChromaticDelCechMultifiltration  # noqa: E402
from .delaunay_rips import ChromaticDelRipsMultifiltration  # noqa: E402
