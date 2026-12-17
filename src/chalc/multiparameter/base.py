r"""Base class and shared validation helpers for multiparameter chromatic filtrations.

Defines :class:`MultiparameterChromaticFiltration`, the common Python wrapper shared by
:class:`~chalc.multiparameter.alpha.MultiparameterChromaticAlpha`,
:class:`~chalc.multiparameter.delaunay_cech.MultiparameterChromaticDelCech`, and
:class:`~chalc.multiparameter.delaunay_rips.MultiparameterChromaticDelRips`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from . import _core

if TYPE_CHECKING:
	from collections.abc import Sequence

	from numpy.typing import ArrayLike

	from chalc.filtration import Filtration

__all__ = [
	"MulticriticalGrid",
	"MultiparameterChromaticFiltration",
	"PointArray",
	"SimplexTuple",
	"Vector",
]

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
	if points_f64.ndim != 2:  # ruff: ignore[PLR2004]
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


@dataclass(frozen=True, slots=True, eq=False)
class MulticriticalGrid:
	"""Compressed Sparse Row (CSR) representation of a grid-discretized multifiltration.

	Born simplices are ordered canonically by ascending dimension and lexicographically by
	sorted vertex tuple within each dimension. All vertex sequences and Pareto-minimal
	critical birth corners are stored in flat contiguous NumPy arrays to avoid per-simplex
	and per-corner Python object overhead.

	Attributes:
		vertices: 1D ``uint32`` array of length ``V`` concatenating the sorted vertex
			indices of all ``M`` born simplices.
		simplex_offsets: 1D ``int64`` CSR offset array of length ``M + 1`` such that
			simplex ``i`` has vertices ``vertices[simplex_offsets[i]:simplex_offsets[i + 1]]``.
		corners: 2D array of shape ``(K, s)`` (``float64`` coordinates, or ``int32`` grid
			indices when ``as_indices=True``) concatenating all Pareto-minimal critical
			birth grades across the ``M`` born simplices.
		corner_offsets: 1D ``int64`` CSR offset array of length ``M + 1`` such that
			simplex ``i`` has critical corners
			``corners[corner_offsets[i]:corner_offsets[i + 1]]``.
		dim_offsets: 1D ``int64`` array of length ``max_dim + 2`` such that born
			``d``-simplices occupy simplex indices ``[dim_offsets[d], dim_offsets[d + 1])``.
	"""

	vertices: np.ndarray[tuple[int], np.dtype[np.uint32]]
	simplex_offsets: np.ndarray[tuple[int], np.dtype[np.int64]]
	corners: np.ndarray[tuple[int, int], np.dtype[np.float64] | np.dtype[np.int32]]
	corner_offsets: np.ndarray[tuple[int], np.dtype[np.int64]]
	dim_offsets: np.ndarray[tuple[int], np.dtype[np.int64]]

	__hash__ = None  # type: ignore[assignment]

	def __len__(self) -> int:
		"""Return the total number of born simplices ``M``."""
		return self.num_simplices

	def __eq__(self, other: object) -> bool:
		"""Compare two ``MulticriticalGrid`` instances for exact array equality."""
		if not isinstance(other, MulticriticalGrid):
			return NotImplemented
		return (
			self.corners.dtype == other.corners.dtype
			and np.array_equal(self.vertices, other.vertices)
			and np.array_equal(self.simplex_offsets, other.simplex_offsets)
			and np.array_equal(self.corners, other.corners)
			and np.array_equal(self.corner_offsets, other.corner_offsets)
			and np.array_equal(self.dim_offsets, other.dim_offsets)
		)

	@property
	def num_simplices(self) -> int:
		"""Total number of born simplices ``M``."""
		return max(0, int(self.corner_offsets.shape[0]) - 1)

	@property
	def num_corners(self) -> int:
		"""Total number of Pareto-minimal critical birth corners ``K``."""
		return int(self.corners.shape[0])

	@property
	def num_parameters(self) -> int:
		"""Number of filtration parameters ``s``."""
		return int(self.corners.shape[1])

	@property
	def max_dimension(self) -> int:
		"""Maximum simplex dimension represented in :attr:`dim_offsets`."""
		return int(self.dim_offsets.shape[0]) - 2

	def simplex(self, index: int) -> np.ndarray[tuple[int], np.dtype[np.uint32]]:
		"""Return a zero-copy 1D view of the sorted vertex indices for simplex ``index``."""
		num = self.num_simplices
		if index < 0:
			index += num
		if index < 0 or index >= num:
			msg = f"Simplex index {index} out of range for {num} simplices."
			raise IndexError(msg)
		lo = int(self.simplex_offsets[index])
		hi = int(self.simplex_offsets[index + 1])
		return self.vertices[lo:hi]

	def corners_of(
		self, index: int
	) -> np.ndarray[tuple[int, int], np.dtype[np.float64] | np.dtype[np.int32]]:
		"""Return a zero-copy 2D ``(k_i, s)`` view of critical corners for simplex ``index``."""
		num = self.num_simplices
		if index < 0:
			index += num
		if index < 0 or index >= num:
			msg = f"Simplex index {index} out of range for {num} simplices."
			raise IndexError(msg)
		lo = int(self.corner_offsets[index])
		hi = int(self.corner_offsets[index + 1])
		return self.corners[lo:hi]

	def simplices_in_dimension(self, dim: int) -> np.ndarray[tuple[int, int], np.dtype[np.uint32]]:
		"""Return a zero-copy 2D ``(M_d, dim + 1)`` view of all born ``dim``-simplices."""
		if dim < 0 or dim > self.max_dimension:
			msg = f"Dimension {dim} out of range [0, {self.max_dimension}]."
			raise IndexError(msg)
		s_lo = int(self.dim_offsets[dim])
		s_hi = int(self.dim_offsets[dim + 1])
		v_lo = int(self.simplex_offsets[s_lo])
		v_hi = int(self.simplex_offsets[s_hi])
		return self.vertices[v_lo:v_hi].reshape(s_hi - s_lo, dim + 1)

	def to_dict(self) -> dict[SimplexTuple, list[tuple[float, ...]] | list[tuple[int, ...]]]:
		"""Materialize the CSR grid as a Python ``dict`` mapping vertex tuples to corner lists."""
		is_int = np.issubdtype(self.corners.dtype, np.integer)
		result: dict[SimplexTuple, Any] = {}
		verts_list = self.vertices.tolist()
		s_offs = self.simplex_offsets.tolist()
		c_offs = self.corner_offsets.tolist()
		corners_list = self.corners.tolist()
		for i in range(self.num_simplices):
			key = tuple(verts_list[s_offs[i] : s_offs[i + 1]])
			c_lo = c_offs[i]
			c_hi = c_offs[i + 1]
			if is_int:
				result[key] = [tuple(int(x) for x in corners_list[k]) for k in range(c_lo, c_hi)]
			else:
				result[key] = [tuple(float(x) for x in corners_list[k]) for k in range(c_lo, c_hi)]
		return result


class MultiparameterChromaticFiltration:
	r"""Base class for multiparameter chromatic filtrations on ``Del(X, mu)``.

	Given a finite coloured point cloud :math:`(X, \mu)` in :math:`\mathbb{R}^d` with
	:math:`s` distinct colours, the underlying simplicial complex at infinite radii is
	the chromatic Delaunay triangulation :math:`\mathrm{Del}(X, \mu)`. Concrete
	subclasses (:class:`~chalc.multiparameter.alpha.MultiparameterChromaticAlpha`,
	:class:`~chalc.multiparameter.delaunay_cech.MultiparameterChromaticDelCech`, and
	:class:`~chalc.multiparameter.delaunay_rips.MultiparameterChromaticDelRips`) wrap
	their corresponding C++ engines in :mod:`chalc.multiparameter._core`, while sharing
	input validation, properties, and ``multipers`` / RIVET export from this base class.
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
	def max_num_threads(self) -> int | None:
		"""Default thread limit configured at construction, or ``None`` for automatic."""
		return self._engine.max_num_threads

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

	def filtration_at(
		self,
		radii: Sequence[float] | np.ndarray,
		*,
		max_num_threads: int | None = None,
	) -> Filtration:
		"""Return the simplicial complex at non-negative parameter ``radii`` as a ``Filtration``.

		Vertex colours on the returned ``Filtration`` are set to canonicalised parameter
		indices ``0, ..., num_parameters - 1`` (matching :attr:`colours`, where index
		``k`` corresponds to the original input colour ``colour_values[k]``). Filtration
		values of all present simplices are set to ``0.0`` so the result can be passed
		directly to :func:`chalc.plotting.draw_filtration`.

		Args:
			radii: Non-negative parameter vector of length :attr:`num_parameters`.
			max_num_threads: Maximum number of worker threads to use for this query.
				If ``None``, inherits :attr:`max_num_threads` from construction
				(which defaults to automatic hardware concurrency). Pass ``1`` for
				sequential execution.

		Returns:
			A :class:`chalc.filtration.Filtration` containing all simplices born at
			``radii``.

		Raises:
			ValueError: If ``radii`` has wrong length, contains any negative entry, or
				``max_num_threads <= 0``.
		"""
		return self._engine.filtration_at(
			self._validate_radii(radii),
			max_num_threads=max_num_threads,
		)

	def slice_along_ray(
		self,
		direction: Sequence[float] | np.ndarray,
		*,
		t_max: float | None = None,
		tol: float = 1e-10,
		max_num_threads: int | None = None,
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
			max_num_threads: Maximum number of worker threads to use for this query.
				If ``None``, inherits :attr:`max_num_threads` from construction. Pass
				``1`` for sequential execution.

		Returns:
			A 1-parameter :class:`chalc.filtration.Filtration` recording the birth time
			of every simplex that enters along ``direction`` (up to ``t_max`` if given).

		Raises:
			ValueError: If ``direction`` has wrong length, has any negative entry, is the
				zero vector, ``t_max < 0``, or ``max_num_threads <= 0``.
		"""
		return self._engine.slice_along_ray(
			self._validate_radii(direction),
			t_max=t_max,
			tol=tol,
			max_num_threads=max_num_threads,
		)

	def to_multicritical_grid(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		as_indices: bool = False,
		max_num_threads: int | None = None,
	) -> MulticriticalGrid:
		"""Discretize the multifiltration onto a finite grid in CSR format.

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays, ordered by canonical colour index (matching :attr:`colour_values`).
			as_indices: If ``True``, store ``int32`` grid indices in
				:attr:`MulticriticalGrid.corners` instead of ``float64`` coordinates.
			max_num_threads: Maximum number of worker threads to use for this query.
				If ``None``, inherits :attr:`max_num_threads` from construction. Pass
				``1`` for sequential execution.

		Returns:
			A :class:`MulticriticalGrid` holding flat Compressed Sparse Row (CSR) NumPy
			arrays for all born simplices and their incomparable Pareto-minimal critical
			birth grades. Call :meth:`MulticriticalGrid.to_dict` if a Python dictionary
			mapping vertex tuples to corner lists is needed.

		Raises:
			ValueError: If ``grid`` has wrong length, any axis is empty or not strictly
				increasing, or ``max_num_threads <= 0``.
		"""
		vertices, simplex_offsets, corners, corner_offsets, dim_offsets = (
			self._engine.to_multicritical_grid(
				self._validate_grid(grid),
				as_indices=as_indices,
				max_num_threads=max_num_threads,
			)
		)
		return MulticriticalGrid(
			vertices=vertices,
			simplex_offsets=simplex_offsets,
			corners=corners,
			corner_offsets=corner_offsets,
			dim_offsets=dim_offsets,
		)

	def to_multipers(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		squeeze: bool = False,
		max_num_threads: int | None = None,
	) -> Any:
		"""Stream the grid-discretized multifiltration directly into a ``multipers.Slicer``.

		Bypasses ``SimplexTreeMulti`` and Python dict materialization completely by
		packing boundary columns and Pareto-minimal critical grades in CSR format in C++
		and constructing a ``kcritical=True`` ``multipers.Slicer`` directly.

		Requires the optional ``multipers`` package (prebuilt wheels are available on
		Python <= 3.13).

		Args:
			grid: Sequence of :attr:`num_parameters` strictly increasing 1D coordinate
				arrays.
			squeeze: If ``True``, squeeze filtration values to integer grid coordinates
				via ``slicer.grid_squeeze(axes)``.
			max_num_threads: Maximum number of worker threads to use during grid
				discretization. If ``None``, inherits :attr:`max_num_threads` from
				construction.

		Returns:
			A ``kcritical=True`` ``multipers.Slicer`` instance ready for
			``mp.signed_measure``, ``mp.module_approximation``, and
			``slicer.persistence_on_line``.

		Raises:
			ImportError: If ``multipers`` is not installed.
			ValueError: If ``grid`` is invalid or ``max_num_threads <= 0``.
		"""
		try:
			import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]
			import multipers.slicer as mp_slicer  # noqa: PLC0415  # pyrefly: ignore [missing-import]
		except ImportError as err:
			msg = (
				"The `multipers` package is required for `to_multipers()`. "
				"Install it in a Python <= 3.13 environment with `pip install multipers`."
			)
			raise ImportError(msg) from err

		axes = self._validate_grid(grid)
		b_indptr, b_flat, gen_dims, g_indptr, g_flat = self._engine.to_multipers_packed(
			axes,
			max_num_threads=max_num_threads,
		)

		from_packed = getattr(mp_slicer, "_from_packed", None)
		if from_packed is not None:
			slicer = from_packed(b_indptr, b_flat, gen_dims, g_indptr, g_flat)
		else:
			slicer_cls = mp.Slicer(return_type_only=True, kcritical=True, dtype=np.float64)
			num_gen = int(gen_dims.shape[0])
			gen_maps = [
				b_flat[int(b_indptr[i]) : int(b_indptr[i + 1])].tolist() for i in range(num_gen)
			]
			filts = [g_flat[int(g_indptr[i]) : int(g_indptr[i + 1])] for i in range(num_gen)]
			slicer = slicer_cls(gen_maps, gen_dims, filts)

		if squeeze and gen_dims.shape[0] > 0:
			slicer = slicer.grid_squeeze(axes)
		return slicer

	def to_rivet_bifiltration(
		self,
		grid: Sequence[Sequence[float] | np.ndarray],
		*,
		axis_labels: tuple[str, str] = ("r_0", "r_1"),
		max_num_threads: int | None = None,
	) -> str:
		"""Format a 2-parameter grid discretization as a RIVET ``bifiltration`` text file.

		Args:
			grid: Pair of strictly increasing 1D coordinate arrays.
			axis_labels: Two axis names written into the RIVET header lines.
			max_num_threads: Maximum number of worker threads to use during grid
				discretization. If ``None``, inherits :attr:`max_num_threads` from
				construction.

		Returns:
			UTF-8 text string formatted in the RIVET ``bifiltration`` file format.

		Raises:
			ValueError: If :attr:`num_parameters` is not equal to 2, ``grid`` is invalid,
				or ``max_num_threads <= 0``.
		"""
		if self._num_parameters != 2:  # ruff: ignore[PLR2004]
			msg = "RIVET bifiltration export requires exactly 2 parameters (colours)."
			raise ValueError(msg)
		csr = self.to_multicritical_grid(
			grid,
			as_indices=False,
			max_num_threads=max_num_threads,
		)
		lines = ["bifiltration", axis_labels[0], axis_labels[1]]
		verts_list = csr.vertices.tolist()
		s_offs = csr.simplex_offsets.tolist()
		c_offs = csr.corner_offsets.tolist()
		corners_list = csr.corners.tolist()
		for i in range(csr.num_simplices):
			c_lo = c_offs[i]
			c_hi = c_offs[i + 1]
			if c_lo == c_hi:
				continue
			verts_str = " ".join(str(v) for v in verts_list[s_offs[i] : s_offs[i + 1]])
			grades_str = " ".join(
				f"{corners_list[k][0]:.12g} {corners_list[k][1]:.12g}" for k in range(c_lo, c_hi)
			)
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
