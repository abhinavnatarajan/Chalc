"""
Module containing utilities to store and manipulate abstract filtered simplicial complexes.
"""

from __future__ import annotations
import collections.abc
import typing

__all__: list[str] = ["Filtration", "Simplex", "complete_complex", "standard_simplex"]

class Filtration:
	"""
	Class representing a filtered simplicial complex.

	Simplices are grouped by dimension and assigned dense per-dimension IDs
	``0, ..., size_in_dimension(d) - 1``. For vertices (``d == 0``), the ID of vertex
	``v`` is always ``v``. For higher dimensions (``d >= 1``), IDs are arbitrary
	insertion-order indices local to this filtration instance and carry no semantic
	meaning or cross-filtration stability guarantees.
	This class supports filtrations with at most :math:`2^{32}-1` vertices and
	:math:`2^{32}-1` simplices in each dimension.

	``Filtration`` implements ``collections.abc.Sized``, ``collections.abc.Iterable``,
	and ``collections.abc.Container`` (membership tests accept vertex sequences).
	"""
	def __contains__(
		self, vertices: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
	) -> bool:
		"""
		Check for membership of a simplex in the complex by its vertex labels.

		Empty sequences, sequences longer than ``max_dimension + 1``, and vertex labels
		``>= num_vertices`` return ``False``.

		Args:
			vertices : Vertex labels of the simplex to check for (in any order).

		Raises:
			ValueError: If any vertex label is negative or if ``vertices`` contains duplicates.
		"""
	def __init__(
		self,
		n: typing.SupportsInt | typing.SupportsIndex,
		k: typing.SupportsInt | typing.SupportsIndex,
	) -> None:
		"""
		Construct a discrete filtered simplicial complex with default filtration time of 0.

		All vertices ``0, ..., n - 1`` are initialised with filtration value ``0.0`` and colour ``0``.

		Args:
			n : Number of vertices. Cannot be changed after initialisation.
			k : Maximum dimension of a simplex that the complex can have.
				Cannot be changed after initialisation.

		Raises:
			ValueError: If ``n <= 0``, ``k < 0``, or ``k >= n``.
			RuntimeError: If ``n`` exceeds internal ``uint32_t`` capacity.
		"""
	def __iter__(self) -> collections.abc.Iterator[Simplex]:
		"""
		Iterate over handles to all simplices in the complex, ordered by dimension.

		Within each dimension, iteration follows the arbitrary internal insertion order
		and carries no guarantees. Adding simplices during iteration results in undefined
		behaviour.
		"""
	def __len__(self) -> int:
		"""
		The total number of simplices in the complex.
		"""
	def __repr__(self) -> str: ...
	def add_simplex(
		self,
		vertices: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex],
		filt_value: typing.SupportsFloat | typing.SupportsIndex,
	) -> bool:
		"""
		Add a simplex to a filtered simplicial complex.

		Args:
			vertices : Sequence of vertex labels corresponding to existing vertices in the complex.
			filt_value : Filtration value to associate to the new simplex.

		Returns:
			``True`` if the simplex was added, or ``False`` if it was already present
			(in which case its filtration value is left unchanged).

		Raises:
			ValueError: If ``vertices`` is empty, has length greater than ``max_dimension + 1``,
				contains negative or out-of-range vertex labels, or contains duplicates.
			RuntimeError: If adding the simplex would exceed internal ``uint32_t`` capacity.

		Note:
			Proper faces of a newly added simplex that are already present in the
			simplicial complex have their filtration values lowered to ``max(filt_value, 0.0)``
			if necessary.
		"""
	def boundary_matrix(
		self, max_dimension: typing.SupportsInt | typing.SupportsIndex | None = None
	) -> list[tuple[list[int], int, float, list[int]]]:
		"""
		Compute the boundary matrix of the filtration.

		Args:
			max_dimension: The maximum dimension of simplices to be considered.
				Pass ``None`` to include all dimensions.

		Raises:
			ValueError: If ``max_dimension`` is negative.

		Returns:
			A list `x` of simplices in the simplicial complex ordered deterministically by
			filtration time, dimension, and ascending lexicographic order of their sorted
			vertex sequences (independent of simplex insertion order).
			Each simplex :math:`\\sigma` has dimension at most ``max_dimension`` and is
			represented by a tuple containing the following items.

			1.  A list containing the indices in `x` of the facets of :math:`\\sigma`, sorted in ascending order.
			2.  The arbitrary dense per-dimension ID of :math:`\\sigma` in ``simplices[dim]``.
				This ID carries no semantic meaning and has no stability guarantees across
				filtrations or insertion orders.
			3.  The filtration time of :math:`\\sigma`.
			4.  The set of colours of the vertices of :math:`\\sigma`.
		"""
	@typing.overload
	def get_simplex(
		self,
		dim: typing.SupportsInt | typing.SupportsIndex,
		label: typing.SupportsInt | typing.SupportsIndex,
	) -> Simplex:
		"""
		Get a handle to a simplex by its dimension and dense ID.

		Note:
			For dimensions ``>= 1``, simplex IDs are arbitrary dense indices local to this
			filtration instance and carry no semantic meaning or stability guarantees.

		Args:
			dim : Dimension of the simplex.
			label : Dense per-dimension ID of the simplex.

		Raises:
			IndexError: If ``dim`` or ``label`` does not refer to an existing simplex.
		"""
	@typing.overload
	def get_simplex(
		self, vertices: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
	) -> Simplex:
		"""
		Get a handle to a simplex by its vertex labels.

		Args:
			vertices : Vertex labels of the simplex (in any order).

		Raises:
			ValueError: If ``vertices`` is empty, longer than ``max_dimension + 1``,
				contains negative or out-of-range vertices, or contains duplicates.
			IndexError: If no simplex with those vertices exists in the filtration.
		"""
	@typing.overload
	def has_simplex(
		self,
		dim: typing.SupportsInt | typing.SupportsIndex,
		label: typing.SupportsInt | typing.SupportsIndex,
	) -> bool:
		"""
		Check for membership of a simplex by its dimension and dense ID.

		Dimensions ``> max_dimension`` and IDs not present in dimension ``dim`` return ``False``.

		Note:
			For dimensions ``>= 1``, simplex IDs are arbitrary dense indices local to this
			filtration instance and carry no semantic meaning or stability guarantees.

		Args:
			dim : Dimension of the simplex.
			label : Dense per-dimension ID of the simplex.

		Raises:
			ValueError: If ``dim < 0``.
		"""
	@typing.overload
	def has_simplex(
		self, vertices: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]
	) -> bool:
		"""
		Check for membership of a simplex by its vertex labels.

		Empty sequences, sequences longer than ``max_dimension + 1``, and vertex labels
		``>= num_vertices`` return ``False``.

		Args:
			vertices : Vertex labels of the simplex to check for (in any order).

		Raises:
			ValueError: If any vertex label is negative or if ``vertices`` contains duplicates.
		"""
	def is_filtration(self) -> bool:
		"""
		Check if the filtration property is satisfied.

		Returns true if each simplex has a filtration value at least as large as each of its faces.
		"""
	def propagate_colours(self) -> None:
		"""
		Ensure that simplex colours are consistent
		with the colours of their vertices.

		You should call this whenever you change the colour of any vertices.
		"""
	def propagate_filt_values(
		self, start_dim: typing.SupportsInt | typing.SupportsIndex, upwards: bool = True
	) -> None:
		"""
		Propagate filtration values upwards or downwards.

		If propagating upwards, the filtration value of each simplex
		will be set to the maximum filtration value of any of its faces.
		If propagating downwards, the filtration value of each simplex
		will be set to the minimum filtration value of any of its cofaces.
		For example, setting the filtration values in dimension 1
		to edge lengths and propagating upwards gives Rips-type filtration.

		Args:
			start_dim : Dimension from which to start propagating (exclusive).
			upwards : If true then values are propagated upwards, downwards otherwise. Defaults to true.
		"""
	def simplices_in_dimension(
		self, dim: typing.SupportsInt | typing.SupportsIndex
	) -> collections.abc.Iterator[Simplex]:
		"""
		Iterate over handles to all simplices of dimension ``dim``.

		Iteration follows the arbitrary internal insertion order within dimension ``dim``
		and carries no guarantees. Dimensions with no simplices yield an empty iterator.
		Adding simplices during iteration results in undefined behaviour.

		Args:
			dim : Dimension of the simplices to iterate over.

		Raises:
			ValueError: If ``dim < 0``.
		"""
	def size_in_dimension(self, dim: typing.SupportsInt | typing.SupportsIndex) -> int:
		"""
		Return the number of simplices of dimension ``dim``.

		Dimensions ``> max_dimension`` return ``0``.

		Args:
			dim : Dimension of the simplices to count.

		Raises:
			ValueError: If ``dim < 0``.
		"""
	def skeleton(self, k: typing.SupportsInt | typing.SupportsIndex) -> Filtration:
		"""
		Get a copy of the :math:`k`-skeleton of the filtration.

		Retains all simplices of dimension at most ``k`` along with their filtration
		values and colours.

		Args:
			k : Maximum dimension of the skeleton to return.

		Raises:
			ValueError: If ``k < 0`` or ``k >= num_vertices``.
		"""
	@property
	def dimension(self) -> int:
		"""
		Current maximum dimension of a maximal simplex in the complex.
		"""
	@property
	def max_dimension(self) -> int:
		"""
		Maximum dimension of simplex that this complex can store.

		Set during initialisation.
		"""
	@property
	def num_vertices(self) -> int:
		"""
		Number of vertices in the simplicial complex.

		Set during initialisation.
		"""
	@property
	def simplices(self) -> list[dict[int, Simplex]]:
		"""
		A list such that ``simplices[k]`` is a dictionary of handles
		to the :math:`k`-simplices in the complex.

		For ``k == 0``, the key of vertex ``v`` is ``v``. For ``k >= 1``, keys are
		arbitrary dense indices ``0, ..., size_in_dimension(k) - 1`` local to this
		filtration instance; they carry no semantic meaning and have no stability
		guarantees across filtrations or insertion orders. To compare simplices
		across filtrations, match by ``simplex.vertices``.

		Note:
			Accessing this property materialises a fresh Python ``list[dict]`` of all
			simplices across all dimensions. In tight loops or when inspecting a single
			dimension, prefer :meth:`simplices_in_dimension`, :meth:`size_in_dimension`,
			:meth:`get_simplex`, :meth:`has_simplex`, or ``vertices in filtration``.
		"""

class Simplex:
	"""
	Lightweight handle referencing a simplex in a filtered simplicial complex.

	Handles hold an owning reference to the parent ``Filtration``, so they remain
	valid if new simplices are added to the parent filtration or if other Python
	references to the parent filtration are dropped. Equality (``==``) and hashing
	compare handle identity within the same parent filtration instance.
	"""
	def __eq__(self, arg0: typing.Any) -> typing.Any: ...
	def __hash__(self) -> int: ...
	def __repr__(self) -> str: ...
	def set_colour(self, colour: typing.SupportsInt | typing.SupportsIndex) -> None:
		"""
		Change the colour of a vertex.

		Raises:
			ValueError: If the simplex is not a vertex, if ``colour < 0``, or if
				``colour >=`` :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>`.

		Tip:
			It is recommended to call the member function
			:meth:`propagate_colours() <chalc.filtration.Filtration.propagate_colours>`
			from the parent simplicial complex after changing the colour of a vertex.
		"""
	@property
	def colours(self) -> list[int]:
		"""
		Set of colours of the vertices of the simplex.
		"""
	@property
	def dimension(self) -> int:
		"""
		Dimension of the simplex.
		"""
	@property
	def facets(self) -> list[Simplex]:
		"""
		Read-only list of handles to the facets of the simplex.
		"""
	@property
	def filtration_value(self) -> float:
		"""
		Filtration value of the simplex.

		If you modify this value, you should call
		:meth:`propagate_filt_values() <chalc.filtration.Filtration.propagate_filt_values>`
		from the parent complex to ensure that filtration times remain monotonic.
		"""
	@filtration_value.setter
	def filtration_value(self, arg1: typing.SupportsFloat | typing.SupportsIndex) -> None: ...
	@property
	def label(self) -> int:
		"""
		Dense per-dimension ID of the simplex in its parent filtered complex.

		For vertices (dimension 0), this equals the vertex index ``0, ..., N-1``.
		For higher dimensions, this is an arbitrary dense index local to the parent
		filtration instance with no semantic meaning or stability guarantees.
		"""
	@property
	def vertices(self) -> list[int]:
		"""
		List of (sorted, ascending) vertex labels of the simplex.
		"""

def complete_complex(
	n: typing.SupportsInt | typing.SupportsIndex, k: typing.SupportsInt | typing.SupportsIndex
) -> Filtration:
	"""
	Compute the :math:`k`-skeleton of the complete simplicial complex on :math:`n` vertices.

	Filtration values are initialised to zero and all vertices coloured with the colour 0.

	Raises:
		ValueError:
			If ``n <= 0`` or ``k >= n`` or ``k < 0``.
		RuntimeError:
			If the number of simplices exceeds internal ``uint32_t`` capacity.
	"""

def standard_simplex(n: typing.SupportsInt | typing.SupportsIndex) -> Filtration:
	"""
	Compute the filtered simplicial complex corresponding to the standard abstract :math:`n`-simplex.

	Filtration values are initialised to zero and all vertices coloured with the colour 0.
	"""
