#include <algorithm>
#include <array>
#include <chalc/filtration/filtration.h>
#include <cstdint>
#include <limits>
#include <optional>
#include <pybind11/attr.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/typing.h>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using chalc::Filtration;
using chalc::Index;
using chalc::INVALID_IDX;
using std::cmp_greater;
using std::cmp_greater_equal;
using std::cmp_less;
using std::domain_error;
using std::invalid_argument;
using std::out_of_range;
using std::ranges::adjacent_find;
using std::ranges::sort;
using std::runtime_error;
using std::span;
using std::to_string;
using std::vector;
namespace py = pybind11;

constexpr size_t PY_VERTS_STACK_CAP = 64;

// Owning Python handle to a Filtration instance together with its pinned C++ pointer.
struct FiltrationSelf {
	py::object  owner;
	Filtration* ptr{nullptr};
};

// Borrowed Python sequence of vertex labels (rejects str/bytes/bytearray in its type_caster
// while preserving collections.abc.Sequence[SupportsInt | SupportsIndex] stub signatures).
struct PyVertexSequence {
	py::sequence seq;
};

// Owning Python handle wrapper around non-owning Filtration::Simplex.
struct PySimplex {
	py::object  owner;
	Filtration* filt{nullptr};
	Index       dim{0};
	Index       idx{0};

	[[nodiscard]]
	auto cpp_handle() const noexcept -> Filtration::Simplex {
		return filt->simplex_unchecked(dim, idx);
	}
};

// Owning Python iterator wrapper around Filtration::SimplicesIterator.
struct PySimplicesIterator {
	py::object                    owner;
	Filtration*                   filt{nullptr};
	Filtration::SimplicesIterator it;
	Filtration::SimplicesIterator end;
};

// Convert a signed Python integer to a non-negative Index at the pybind11 boundary,
// raising ValueError for negative values and RuntimeError for values exceeding Index capacity.
auto checked_index(const int64_t value, const char* name) -> Index {
	if (value < 0) {
		throw invalid_argument(std::string(name) + " must be non-negative.");
	}
	if (cmp_greater_equal(value, INVALID_IDX)) {
		throw runtime_error(std::string(name) + " exceeds uint32_t capacity.");
	}
	return static_cast<Index>(value);
}

// Convert a single Python vertex label via __index__ to int64_t, raising TypeError for
// non-integer objects and OverflowError if the integer overflows int64_t.
auto extract_vertex_int64(const py::handle item) -> int64_t {
	PyObject* idx_obj = PyNumber_Index(item.ptr());
	if (idx_obj == nullptr) {
		throw py::error_already_set();
	}
	int             overflow = 0;
	const long long raw      = PyLong_AsLongLongAndOverflow(idx_obj, &overflow);
	Py_DECREF(idx_obj);
	if (overflow != 0) {
		throw std::overflow_error("Vertex label overflows 64-bit signed integer.");
	}
	if (raw == -1 && PyErr_Occurred() != nullptr) {
		throw py::error_already_set();
	}
	if (raw < std::numeric_limits<int64_t>::min() || raw > std::numeric_limits<int64_t>::max()) {
		throw std::overflow_error("Vertex label overflows 64-bit signed integer.");
	}
	return static_cast<int64_t>(raw);
}

// Validate, sort once, and pack `verts` into a stack buffer (or `heap_buf` if > 64 vertices)
// for `add_simplex` and `get_simplex(verts)`.
auto validate_and_sort_verts(
	const Filtration&                      self,
	const py::sequence&                    verts,
	std::array<Index, PY_VERTS_STACK_CAP>& stack_buf,
	vector<Index>&                         heap_buf
) -> span<const Index> {
	const size_t n = verts.size();
	if (n == 0) {
		throw invalid_argument("Vertex sequence cannot be empty.");
	}
	if (n - 1 > static_cast<size_t>(self.max_dimension())) {
		throw invalid_argument("Vertex sequence is too long.");
	}
	Index* out_ptr = stack_buf.data();
	if (n > PY_VERTS_STACK_CAP) {
		heap_buf.resize(n);
		out_ptr = heap_buf.data();
	}
	const span<Index> out(out_ptr, n);
	const Index       num_verts = self.num_vertices();
	size_t            i         = 0;
	for (const py::handle item: verts) {
		if (i >= n) {
			throw runtime_error("Vertex sequence changed size during iteration.");
		}
		const int64_t v = extract_vertex_int64(item);
		if (v < 0) {
			throw invalid_argument("Vertex indices must be non-negative.");
		}
		if (cmp_greater_equal(v, num_verts)) {
			throw invalid_argument(
				"Vertex sequence must be a subset of {0, ..., num_verts-1} without repetitions."
			);
		}
		out[i++] = static_cast<Index>(v);
	}
	if (i != n) {
		throw runtime_error("Vertex sequence changed size during iteration.");
	}
	sort(out);
	if (adjacent_find(out) != out.end()) {
		throw invalid_argument(
			"Vertex sequence must be a subset of {0, ..., num_verts-1} without repetitions."
		);
	}
	return out;
}

auto has_simplex_py_verts(const Filtration& self, const PyVertexSequence& verts_arg) -> bool {
	// This function does not reuse `validate_and_sort_verts` because it must return
	// false on some cases where `validate_and_sort_verts` throws an exception.
	const py::sequence& verts = verts_arg.seq;
	const size_t        n     = verts.size();
	if (n == 0) {
		return false;
	}
	std::array<int64_t, PY_VERTS_STACK_CAP> sorted_stack{};
	vector<int64_t>                         sorted_heap;
	int64_t*                                sorted_ptr = sorted_stack.data();
	if (n > PY_VERTS_STACK_CAP) {
		sorted_heap.resize(n);
		sorted_ptr = sorted_heap.data();
	}
	const span<int64_t> sorted_verts(sorted_ptr, n);
	size_t              i = 0;
	for (const py::handle item: verts) {
		if (i >= n) {
			throw runtime_error("Vertex sequence changed size during iteration.");
		}
		sorted_verts[i++] = extract_vertex_int64(item);
	}
	if (i != n) {
		throw runtime_error("Vertex sequence changed size during iteration.");
	}
	sort(sorted_verts);
	if (sorted_verts.front() < 0) {
		throw invalid_argument("Vertex indices must be non-negative.");
	}
	if (adjacent_find(sorted_verts) != sorted_verts.end()) {
		throw invalid_argument("Vertex sequence must not contain repetitions.");
	}
	if (n - 1 > static_cast<size_t>(self.max_dimension()) ||
	    cmp_greater_equal(sorted_verts.back(), self.num_vertices())) {
		return false;
	}

	std::array<Index, PY_VERTS_STACK_CAP> idx_stack{};
	vector<Index>                         idx_heap;
	Index*                                idx_ptr = idx_stack.data();
	if (n > PY_VERTS_STACK_CAP) {
		idx_heap.resize(n);
		idx_ptr = idx_heap.data();
	}
	const span<Index> idx_verts(idx_ptr, n);
	for (size_t j = 0; j < n; ++j) {
		// Safe: 0 <= sorted_verts[j] < self.num_vertices() < INVALID_IDX.
		idx_verts[j] = static_cast<Index>(sorted_verts[j]);
	}
	return self.find_simplex_sorted_unchecked(idx_verts) != INVALID_IDX;
}
}  // namespace

PYBIND11_NAMESPACE_BEGIN(PYBIND11_NAMESPACE)
PYBIND11_NAMESPACE_BEGIN(detail)

template <> struct type_caster<FiltrationSelf> {
	PYBIND11_TYPE_CASTER(FiltrationSelf, make_caster<chalc::Filtration>::name);

	auto load(handle src, bool convert) -> bool {
		make_caster<chalc::Filtration> base;
		if (!base.load(src, convert)) {
			return false;
		}
		value.owner = reinterpret_borrow<object>(src);
		value.ptr   = static_cast<chalc::Filtration*>(base);
		return true;
	}

	static auto cast(const FiltrationSelf&, return_value_policy, handle) -> handle {
		return none().release();
	}
};

template <> struct type_caster<PyVertexSequence> {
	PYBIND11_TYPE_CASTER(PyVertexSequence, make_caster<std::vector<int64_t>>::name);

	auto load(handle src, bool /*convert*/) -> bool {
		if (!isinstance<sequence>(src) || isinstance<str>(src) || isinstance<bytes>(src) ||
		    isinstance<bytearray>(src)) {
			return false;
		}
		value.seq = reinterpret_borrow<sequence>(src);
		return true;
	}

	static auto cast(const PyVertexSequence&, return_value_policy, handle) -> handle {
		return none().release();
	}
};

PYBIND11_NAMESPACE_END(detail)
PYBIND11_NAMESPACE_END(PYBIND11_NAMESPACE)

PYBIND11_MODULE(filtration, m, pybind11::mod_gil_not_used()) {  // NOLINT
	using chalc::Colour;
	using chalc::MAX_NUM_COLOURS;
	using chalc::standard_simplex;
	using chalc::Value;

	m.doc() =
		"Module containing utilities to store and manipulate abstract filtered simplicial complexes.";

	// Forward declare our classes.
	py::class_<Filtration> filtered_complex(m, "Filtration");
	py::class_<PySimplex>  simplex(m, "Simplex");
	py::class_<PySimplicesIterator>(py::handle(), "_SimplicesIterator", py::module_local())
		.def(
			"__iter__",
			[](const py::object& self) -> py::object {
				return self;
			},
			py::pos_only()
		)
		.def(
			"__next__",
			[](PySimplicesIterator& self) -> PySimplex {
				if (self.it == self.end) {
					throw py::stop_iteration();
				}
				const auto s = *self.it;
				++self.it;
				return PySimplex{
					.owner = self.owner,
					.filt  = self.filt,
					.dim   = s.dimension(),
					.idx   = s.label(),
				};
			},
			py::pos_only()
		);

	// Subclass Filtration from Sized, Iterable, and Container.
	const auto Sized     = py::module_::import("collections.abc").attr("Sized");
	const auto Iterable  = py::module_::import("collections.abc").attr("Iterable");
	const auto Container = py::module_::import("collections.abc").attr("Container");
	Sized.attr("register")(filtered_complex);
	Iterable.attr("register")(filtered_complex);
	Container.attr("register")(filtered_complex);

	/* Filtration Interface */
	filtered_complex.doc() = R"docstring(Class representing a filtered simplicial complex.

Simplices are grouped by dimension and assigned dense per-dimension IDs
``0, ..., size_in_dimension(d) - 1``. For vertices (``d == 0``), the ID of vertex
``v`` is always ``v``. For higher dimensions (``d >= 1``), IDs are arbitrary
insertion-order indices local to this filtration instance and carry no semantic
meaning or cross-filtration stability guarantees.
This class supports filtrations with at most :math:`2^{32}-1` vertices and
:math:`2^{32}-1` simplices in each dimension.

``Filtration`` implements ``collections.abc.Sized``, ``collections.abc.Iterable``,
and ``collections.abc.Container`` (membership tests accept vertex sequences).
)docstring";
	filtered_complex
		.def(
			py::init([](const int64_t n, const int64_t k) -> Filtration {
				return {checked_index(n, "n"), checked_index(k, "k")};
			}),
			R"docstring(Construct a discrete filtered simplicial complex with default filtration time of 0.

All vertices ``0, ..., n - 1`` are initialised with filtration value ``0.0`` and colour ``0``.

Args:
	n : Number of vertices. Cannot be changed after initialisation.
	k : Maximum dimension of a simplex that the complex can have.
		Cannot be changed after initialisation.

Raises:
	ValueError: If ``n <= 0``, ``k < 0``, or ``k >= n``.
	RuntimeError: If ``n`` exceeds internal ``uint32_t`` capacity.

)docstring",
			py::arg("n"),
			py::arg("k")
		)
		.def(
			"skeleton",
			[](const Filtration& self, const int64_t k) -> Filtration {
				return self.skeleton(checked_index(k, "k"));
			},
			py::return_value_policy::move,
			R"docstring(Get a copy of the :math:`k`-skeleton of the filtration.

Retains all simplices of dimension at most ``k`` along with their filtration
values and colours.

Args:
	k : Maximum dimension of the skeleton to return.

Raises:
	ValueError: If ``k < 0`` or ``k >= num_vertices``.

)docstring",
			py::arg("k")
		)
		.def(
			"add_simplex",
			[](Filtration& self, const PyVertexSequence& vertices, const Value filt_value) -> bool {
				std::array<Index, PY_VERTS_STACK_CAP> stack_buf{};
				vector<Index>                         heap_buf;
				const auto verts = validate_and_sort_verts(self, vertices.seq, stack_buf, heap_buf);
				return self.add_simplex_sorted_unchecked(verts, filt_value, false).second;
			},
			R"docstring(Add a simplex to a filtered simplicial complex.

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

)docstring",
			py::arg("vertices"),
			py::arg("filt_value")
		)
		// Requirements from Sized
		.def("__len__", &Filtration::size, "The total number of simplices in the complex.")
		// Requirements from Container
		.def(
			"__contains__",
			&has_simplex_py_verts,
			R"docstring(Check for membership of a simplex in the complex by its vertex labels.

Empty sequences, sequences longer than ``max_dimension + 1``, and vertex labels
``>= num_vertices`` return ``False``.

Args:
	vertices : Vertex labels of the simplex to check for (in any order).

Raises:
	ValueError: If any vertex label is negative or if ``vertices`` contains duplicates.

)docstring",
			py::arg("vertices")
		)
		.def(
			"size_in_dimension",
			[](const Filtration& self, const int64_t dim) -> Index {
				if (dim < 0) {
					throw invalid_argument("Dimension must be non-negative.");
				}
				if (cmp_greater(dim, self.max_dimension())) {
					return 0;
				}
				return self.size_in_dimension(static_cast<Index>(dim));
			},
			R"docstring(Return the number of simplices of dimension ``dim``.

Dimensions ``> max_dimension`` return ``0``.

Args:
	dim : Dimension of the simplices to count.

Raises:
	ValueError: If ``dim < 0``.

)docstring",
			py::arg("dim")
		)
		.def(
			"has_simplex",
			[](const Filtration& self, const int64_t dim, const int64_t label) -> bool {
				if (dim < 0) {
					throw invalid_argument("Dimension must be non-negative.");
				}
				if (label < 0 || cmp_greater(dim, self.max_dimension()) ||
				    cmp_greater_equal(label, INVALID_IDX)) {
					return false;
				}
				return self.has_simplex(static_cast<Index>(dim), static_cast<Index>(label));
			},
			R"docstring(Check for membership of a simplex by its dimension and dense ID.

Dimensions ``> max_dimension`` and IDs not present in dimension ``dim`` return ``False``.

Note:
	For dimensions ``>= 1``, simplex IDs are arbitrary dense indices local to this
	filtration instance and carry no semantic meaning or stability guarantees.

Args:
	dim : Dimension of the simplex.
	label : Dense per-dimension ID of the simplex.

Raises:
	ValueError: If ``dim < 0``.

)docstring",
			py::arg("dim"),
			py::arg("label")
		)
		.def(
			"has_simplex",
			&has_simplex_py_verts,
			R"docstring(Check for membership of a simplex by its vertex labels.

Empty sequences, sequences longer than ``max_dimension + 1``, and vertex labels
``>= num_vertices`` return ``False``.

Args:
	vertices : Vertex labels of the simplex to check for (in any order).

Raises:
	ValueError: If any vertex label is negative or if ``vertices`` contains duplicates.

)docstring",
			py::arg("vertices")
		)
		.def(
			"get_simplex",
			[](const FiltrationSelf& self, const int64_t dim, const int64_t label) -> PySimplex {
				if (dim < 0 || label < 0 || cmp_greater(dim, self.ptr->max_dimension()) ||
				    cmp_greater_equal(label, INVALID_IDX)) {
					throw out_of_range("Simplex (dim, idx) out of range.");
				}
				const auto s =
					self.ptr->get_simplex(static_cast<Index>(dim), static_cast<Index>(label));
				return PySimplex{
					.owner = self.owner,
					.filt  = self.ptr,
					.dim   = s.dimension(),
					.idx   = s.label(),
				};
			},
			R"docstring(Get a handle to a simplex by its dimension and dense ID.

Note:
	For dimensions ``>= 1``, simplex IDs are arbitrary dense indices local to this
	filtration instance and carry no semantic meaning or stability guarantees.

Args:
	dim : Dimension of the simplex.
	label : Dense per-dimension ID of the simplex.

Raises:
	IndexError: If ``dim`` or ``label`` does not refer to an existing simplex.

)docstring",
			py::arg("dim"),
			py::arg("label")
		)
		.def(
			"get_simplex",
			[](const FiltrationSelf& self, const PyVertexSequence& vertices) -> PySimplex {
				std::array<Index, PY_VERTS_STACK_CAP> stack_buf{};
				vector<Index>                         heap_buf;
				const auto                            verts =
					validate_and_sort_verts(*self.ptr, vertices.seq, stack_buf, heap_buf);
				const Index id = self.ptr->find_simplex_sorted_unchecked(verts);
				if (id == INVALID_IDX) {
					throw out_of_range("Simplex not found in filtration.");
				}
				return PySimplex{
					.owner = self.owner,
					.filt  = self.ptr,
					.dim   = static_cast<Index>(verts.size() - 1),
					.idx   = id,
				};
			},
			R"docstring(Get a handle to a simplex by its vertex labels.

Args:
	vertices : Vertex labels of the simplex (in any order).

Raises:
	ValueError: If ``vertices`` is empty, longer than ``max_dimension + 1``,
		contains negative or out-of-range vertices, or contains duplicates.
	IndexError: If no simplex with those vertices exists in the filtration.

)docstring",
			py::arg("vertices")
		)
		// Requirements from Iterable
		.def(
			"__iter__",
			[](const FiltrationSelf& self) -> py::typing::Iterator<PySimplex> {
				return py::cast(
					PySimplicesIterator{
						.owner = self.owner,
						.filt  = self.ptr,
						.it    = self.ptr->simplices_begin(),
						.end   = self.ptr->simplices_end(),
					}
				);
			},
			R"docstring(Iterate over handles to all simplices in the complex, ordered by dimension.

Within each dimension, iteration follows the arbitrary internal insertion order
and carries no guarantees. Adding simplices during iteration results in undefined
behaviour.
)docstring"
		)
		.def(
			"simplices_in_dimension",
			[](const FiltrationSelf& self, const int64_t dim) -> py::typing::Iterator<PySimplex> {
				if (dim < 0) {
					throw invalid_argument("Dimension must be non-negative.");
				}
				if (cmp_greater(dim, self.ptr->dimension())) {
					const auto end = self.ptr->simplices_end();
					return py::cast(
						PySimplicesIterator{
							.owner = self.owner,
							.filt  = self.ptr,
							.it    = end,
							.end   = end,
						}
					);
				}
				const auto d = static_cast<Index>(dim);
				return py::cast(
					PySimplicesIterator{
						.owner = self.owner,
						.filt  = self.ptr,
						.it    = self.ptr->simplices_begin(d, d),
						.end   = self.ptr->simplices_end(d),
					}
				);
			},
			R"docstring(Iterate over handles to all simplices of dimension ``dim``.

Iteration follows the arbitrary internal insertion order within dimension ``dim``
and carries no guarantees. Dimensions with no simplices yield an empty iterator.
Adding simplices during iteration results in undefined behaviour.

Args:
	dim : Dimension of the simplices to iterate over.

Raises:
	ValueError: If ``dim < 0``.

)docstring",
			py::arg("dim")
		)
		.def_property_readonly(
			"dimension",
			&Filtration::dimension,
			"Current maximum dimension of a maximal simplex in the complex."
		)
		.def_property_readonly(
			"max_dimension",
			&Filtration::max_dimension,
			R"docstring(Maximum dimension of simplex that this complex can store.

Set during initialisation.

)docstring"
		)
		.def_property_readonly(
			"num_vertices",
			&Filtration::num_vertices,
			R"docstring(Number of vertices in the simplicial complex.

Set during initialisation.

)docstring"
		)
		.def(
			"propagate_filt_values",
			[](Filtration& self, const int64_t start_dim, const bool upwards) -> void {
				if (start_dim < 0) {
					throw invalid_argument("start_dim must be non-negative.");
				}
				const Index dim = cmp_greater_equal(start_dim, INVALID_IDX)
				                      ? self.dimension()
				                      : static_cast<Index>(start_dim);
				self.propagate_filt_values(dim, upwards);
			},
			R"docstring(Propagate filtration values upwards or downwards.

If propagating upwards, the filtration value of each simplex
will be set to the maximum filtration value of any of its faces.
If propagating downwards, the filtration value of each simplex
will be set to the minimum filtration value of any of its cofaces.
For example, setting the filtration values in dimension 1
to edge lengths and propagating upwards gives Rips-type filtration.

Args:
	start_dim : Dimension from which to start propagating (exclusive).
	upwards : If true then values are propagated upwards, downwards otherwise. Defaults to true.

)docstring",
			py::arg("start_dim"),
			py::arg("upwards") = true
		)
		.def_property_readonly(
			"simplices",
			[](const FiltrationSelf& self) -> py::typing::List<py::typing::Dict<Index, PySimplex>> {
				py::list result;
				for (const size_t d: std::views::iota(
						 size_t{0},
						 static_cast<size_t>(self.ptr->max_dimension()) + 1
					 )) {
					py::dict   dim_dict;
					const auto dim = static_cast<Index>(d);
					for (const Index label:
					     std::views::iota(Index{0}, self.ptr->size_in_dimension(dim))) {
						dim_dict[py::int_(label)] = py::cast(
							PySimplex{
								.owner = self.owner,
								.filt  = self.ptr,
								.dim   = dim,
								.idx   = label,
							}
						);
					}
					result.append(std::move(dim_dict));
				}
				return result;
			},
			R"docstring(A list such that ``simplices[k]`` is a dictionary of handles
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

)docstring"
		)
		.def(
			"propagate_colours",
			&Filtration::propagate_colours,
			R"docstring(Ensure that simplex colours are consistent
with the colours of their vertices.

You should call this whenever you change the colour of any vertices.

)docstring"
		)
		.def(
			"boundary_matrix",
			[](const Filtration& self, const std::optional<int64_t> max_dimension)
				-> vector<std::tuple<vector<size_t>, Index, Value, vector<Colour>>> {
				if (!max_dimension.has_value()) {
					return self.boundary_matrix(std::nullopt);
				}
				if (*max_dimension < 0) {
					throw domain_error(
						"max_dimension must be non-negative, received " + to_string(*max_dimension)
					);
				}
				if (cmp_greater_equal(*max_dimension, INVALID_IDX)) {
					return self.boundary_matrix(std::nullopt);
				}
				return self.boundary_matrix(static_cast<Index>(*max_dimension));
			},
			R"docstring(Compute the boundary matrix of the filtration.

Args:
	max_dimension: The maximum dimension of simplices to be considered.
		Pass ``None`` to include all dimensions.

Raises:
	ValueError: If ``max_dimension`` is negative.

Returns:
	A list `x` of simplices in the simplicial complex ordered deterministically by
	filtration time, dimension, and ascending lexicographic order of their sorted
	vertex sequences (independent of simplex insertion order).
	Each simplex :math:`\sigma` has dimension at most ``max_dimension`` and is
	represented by a tuple containing the following items.

	1.  A list containing the indices in `x` of the facets of :math:`\sigma`, sorted in ascending order.
	2.  The arbitrary dense per-dimension ID of :math:`\sigma` in ``simplices[dim]``.
		This ID carries no semantic meaning and has no stability guarantees across
		filtrations or insertion orders.
	3.  The filtration time of :math:`\sigma`.
	4.  The set of colours of the vertices of :math:`\sigma`.

)docstring",
			py::arg("max_dimension") = py::none()
		)
		.def(
			"is_filtration",
			&Filtration::is_filtration,
			R"docstring(Check if the filtration property is satisfied.

Returns true if each simplex has a filtration value at least as large as each of its faces.

)docstring"
		)
		.def(
			"__repr__",
			[](const Filtration& self)
				-> std::basic_string<char, std::char_traits<char>, std::allocator<char>> {
				return "<" + to_string(self.dimension()) + "-dimensional simplicial complex with " +
				       to_string(self.num_vertices()) + " vertices>";
			}
		);

	/* Simplex Interface */
	simplex.doc() =
		R"docstring(Lightweight handle referencing a simplex in a filtered simplicial complex.

Handles hold an owning reference to the parent ``Filtration``, so they remain
valid if new simplices are added to the parent filtration or if other Python
references to the parent filtration are dropped. Equality (``==``) and hashing
compare handle identity within the same parent filtration instance.
)docstring";
	simplex
		.def_property_readonly(
			"dimension",
			[](const PySimplex& self) -> Index {
				return self.dim;
			},
			R"docstring(
			Dimension of the simplex.
		)docstring"
		)
		.def_property_readonly(
			"label",
			[](const PySimplex& self) -> Index {
				return self.idx;
			},
			R"docstring(Dense per-dimension ID of the simplex in its parent filtered complex.

For vertices (dimension 0), this equals the vertex index ``0, ..., N-1``.
For higher dimensions, this is an arbitrary dense index local to the parent
filtration instance with no semantic meaning or stability guarantees.

)docstring"
		)
		.def_property_readonly(
			"vertices",
			[](const PySimplex& self) -> vector<Index> {
				return self.cpp_handle().vertex_labels();
			},
			"List of (sorted, ascending) vertex labels of the simplex."
		)
		.def_property(
			"filtration_value",
			[](const PySimplex& self) -> Value {
				return self.cpp_handle().value();
			},
			[](const PySimplex& self, const Value v) -> void {
				self.cpp_handle().set_value(v);
			},
			R"docstring(Filtration value of the simplex.

If you modify this value, you should call
:meth:`propagate_filt_values() <chalc.filtration.Filtration.propagate_filt_values>`
from the parent complex to ensure that filtration times remain monotonic.

)docstring"
		)
		.def_property_readonly(
			"colours",
			[](const PySimplex& self) -> vector<Colour> {
				return self.cpp_handle().colours();
			},
			"Set of colours of the vertices of the simplex."
		)
		.def(
			"set_colour",
			[](const PySimplex& self, const int64_t c) -> void {
				if (self.dim == 0) {
					if (c >= 0 && cmp_less(c, MAX_NUM_COLOURS)) {
						self.cpp_handle().set_colour(static_cast<Colour>(c));
					} else {
						throw domain_error("Colour index out of range.");
					}
				} else {
					throw domain_error("Can't change colour unless simplex is a vertex.");
				}
			},
			R"docstring(Change the colour of a vertex.

Raises:
	ValueError: If the simplex is not a vertex, if ``colour < 0``, or if
		``colour >=`` :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>`.

Tip:
	It is recommended to call the member function
	:meth:`propagate_colours() <chalc.filtration.Filtration.propagate_colours>`
	from the parent simplicial complex after changing the colour of a vertex.

)docstring",
			py::arg("colour")
		)
		.def_property_readonly(
			"facets",
			[](const PySimplex& self) -> vector<PySimplex> {
				const auto        cpp_facets = self.cpp_handle().facets();
				vector<PySimplex> result;
				result.reserve(cpp_facets.size());
				for (const auto& f: cpp_facets) {
					result.push_back(
						PySimplex{
							.owner = self.owner,
							.filt  = self.filt,
							.dim   = f.dimension(),
							.idx   = f.label(),
						}
					);
				}
				return result;
			},
			"Read-only list of handles to the facets of the simplex."
		)
		.def(
			"__eq__",
			[](const PySimplex& self, const py::object& other) -> py::object {
				if (!py::isinstance<PySimplex>(other)) {
					return py::reinterpret_borrow<py::object>(Py_NotImplemented);
				}
				const auto& other_s = other.cast<const PySimplex&>();
				return py::bool_(
					self.filt == other_s.filt && self.dim == other_s.dim && self.idx == other_s.idx
				);
			}
		)
		.def(
			"__hash__",
			[](const PySimplex& self) -> size_t {
				return self.cpp_handle().handle_hash();
			}
		)
		.def(
			"__repr__",
			[](const PySimplex& self)
				-> std::basic_string<char, std::char_traits<char>, std::allocator<char>> {
				return "<" + to_string(self.dim) + "-simplex>";
			}
		);

	m.def(
		"complete_complex",
		[](const int64_t n, const int64_t k) -> Filtration {
			return Filtration::complete_complex(checked_index(n, "n"), checked_index(k, "k"));
		},
		R"docstring(Compute the :math:`k`-skeleton of the complete simplicial complex on :math:`n` vertices.

Filtration values are initialised to zero and all vertices coloured with the colour 0.

Raises:
	ValueError:
		If ``n <= 0`` or ``k >= n`` or ``k < 0``.
	RuntimeError:
		If the number of simplices exceeds internal ``uint32_t`` capacity.

)docstring",
		py::arg("n"),
		py::arg("k")
	);
	m.def(
		"standard_simplex",
		[](const int64_t n) -> Filtration {
			return standard_simplex(checked_index(n, "n"));
		},
		R"docstring(Compute the filtered simplicial complex corresponding to the standard abstract :math:`n`-simplex.

Filtration values are initialised to zero and all vertices coloured with the colour 0.

)docstring",
		py::arg("n")
	);
}
