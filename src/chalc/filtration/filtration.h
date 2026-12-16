#pragma once
#ifndef FILTRATION_H
	#define FILTRATION_H

	#include <algorithm>
	#include <boost/container_hash/hash.hpp>
	#include <boost/unordered/unordered_flat_map.hpp>
	#include <cassert>
	#include <cstddef>
	#include <cstdint>
	#include <iterator>
	#include <limits>
	#include <optional>
	#include <span>
	#include <tuple>
	#include <utility>
	#include <vector>

namespace chalc {
// The type for filtration values.
using Value = double;
// Dense arbitrary per-dimension simplex index (0 .. size_in_dimension(d) - 1).
// The indices carry no semantic meaning and are assigned in storage order.
using Index = uint32_t;
static_assert(
	sizeof(size_t) >= 2 * sizeof(Index),
	"size_t must be at least twice as wide as Index so packed (parent_idx, max_vertex) "
	"trie keys and per-dimension offset arithmetic cannot overflow."
);
// Sentinel value for an absent simplex index.
constexpr Index INVALID_IDX = std::numeric_limits<Index>::max();
// Sentinel value for empty cofacet list or end of cofacet list.
constexpr size_t INVALID_NODE = std::numeric_limits<size_t>::max();
// The maximum number of colours that can be represented.
// 16 colours fit in a uint16_t bitmask.
constexpr uint8_t MAX_NUM_COLOURS = 16;
// The type for colour bitmasks.
using Colours = uint16_t;
// The type for colour labels (values in [0, MAX_NUM_COLOURS - 1]).
using Colour = uint8_t;

// Filtered simplicial complex stored as per-dimension append-only Structure-of-Arrays (SoA)
// arenas backed by a 64-bit packed hash-trie:
//   - For each dimension d in [0, max_dimension], simplices are addressed by dense indices
//     (0 .. count - 1) indexing parallel arrays: filt_values, colours, trie_links, and
//     first_cofacet.
//   - Facets of a d-simplex (d >= 1) live in the flat (d + 1)-strided vector
//     SingleDimStorage::facet_idxs at slice [idx * (d + 1), (idx + 1) * (d + 1)).
//   - Cofacets of a d-simplex are stored in an intrusive singly-linked list inside
//     SingleDimStorage::cofacet_pool headed by first_cofacet[idx], together with the
//     unique external cofacet vertex (stored in what would otherwise be alignment padding).
//   - Vertex-sequence lookup walks SingleDimStorage::trie_map keyed by the packed pair
//     (parent_idx, max_vertex), where parent_idx is the index of the (d - 1)-face
//     omitting the largest vertex.
//   - Storage lives inline in Filtration with zero shared_ptr atomic overhead. In C++,
//     Filtration::Simplex and SimplicesIterator are lightweight non-owning views valid while
//     the parent Filtration remains alive and unmoved.
struct Filtration {
	struct Simplex;
	class SimplicesIterator;

  private:
	struct TrieLink {
		Index parent_idx{INVALID_IDX};  // index of (d-1)-face (v_0, ..., v_{d-1}) in dim d-1
		Index max_vertex{0};            // Largest vertex index v_d
	};

	struct CofacetNode {
		Index  storage_idx;  // Simplex index in dimension d + 1
		Index  ext_vertex;   // Unique vertex of (d + 1)-cofacet absent from this d-simplex
		size_t next;  // Next node index in storage_by_dim_[d].cofacet_pool (INVALID_NODE at end)
	};

	static_assert(sizeof(CofacetNode) == 2 * sizeof(size_t));

	struct SingleDimStorage {
		std::vector<Value>       filt_values;
		std::vector<Colours>     colours;
		std::vector<TrieLink>    trie_links;
		std::vector<size_t>      first_cofacet;
		std::vector<Index>       facet_idxs;  // Flat (d+1)-strided facet indices in this dimension
		std::vector<CofacetNode> cofacet_pool;  // Intrusive cofacet list pool for this dimension
		boost::unordered_flat_map<size_t, Index> trie_map;  // (parent_idx, max_vertex) -> id
	};

	std::vector<SingleDimStorage> storage_by_dim_;
	size_t                        total_simplices_{0};
	Index                         cur_dim_{0};
	Index                         num_vertices_{0};
	Index                         max_dimension_{0};

	// Private default constructor used by skeleton().
	Filtration() = default;

	// Flat view of the (dim + 1) facet indices of simplex (dim, idx) for dim >= 1.
	[[nodiscard]]
	auto facets_of(const size_t dim, const Index idx) const noexcept -> std::span<const Index> {
		const size_t stride = dim + 1;
		const size_t offset = static_cast<size_t>(idx) * stride;
		return std::span<const Index>{storage_by_dim_[dim].facet_idxs}.subspan(offset, stride);
	}

	// Pack the (parent_idx, max_vertex) pair into a single 64-bit hash-trie key.
	// `parent_idx` occupies the upper 32 bits and `max_vertex` the lower 32 bits.
	[[nodiscard]]
	static constexpr auto pack_trie_key(const Index parent_id, const Index max_vertex) noexcept
		-> size_t {
		constexpr int shift = std::numeric_limits<Index>::digits;
		return (static_cast<size_t>(parent_id) << shift) | static_cast<size_t>(max_vertex);
	}

  public:
	// Constructor - create a vertex set.
	Filtration(Index num_vertices, Index max_dimension);

	Filtration(const Filtration& other)                        = delete;
	auto operator=(const Filtration& other) -> Filtration&     = delete;
	Filtration(Filtration&& other) noexcept                    = default;
	auto operator=(Filtration&& other) noexcept -> Filtration& = default;
	~Filtration()                                              = default;

	// Factory method - get k-skeleton.
	[[nodiscard]]
	auto skeleton(Index k) const -> Filtration;  // exported

	// Pre-reserve per-dimension storage before inserting `count` simplices in `dim`.
	void reserve_dim(Index dim, size_t count);

	// Check if the filtration has a specific simplex by dimension and simplex index.
	[[nodiscard]]
	auto has_simplex(Index dim, Index idx) const -> bool;  // exported

	// Check if the filtration has a specific simplex by its vertex labels.
	[[nodiscard]]
	auto has_simplex(const std::vector<Index>& verts) const -> bool;  // exported

	// Get a handle to a simplex by dimension and index.
	[[nodiscard]]
	auto get_simplex(Index dim, Index idx) -> Simplex;  // exported

	// Get a handle to a simplex by its vertex labels.
	[[nodiscard]]
	auto get_simplex(const std::vector<Index>& verts) -> Simplex;  // exported

	// Unsafe unchecked handle construction (caller guarantees dim/idx are in bounds).
	[[nodiscard]]
	auto simplex_unchecked(Index dim, Index idx) noexcept -> Simplex;

	// UNSAFE fast lookup on a pre-validated sorted vertex sequence.
	// Preconditions (NOT checked):
	//   - `verts` is non-empty with size <= max_dimension() + 1;
	//   - `verts` is strictly ascending with no duplicate vertices;
	//   - every vertex in `verts` satisfies v < num_vertices().
	// Returns INVALID_IDX if the simplex is not present.
	[[nodiscard]]
	auto find_simplex_sorted_unchecked(std::span<const Index> verts) const noexcept -> Index;

	// UNSAFE fast insertion on a pre-validated sorted vertex sequence (avoids vector copy,
	// sorting, and bounds checks).
	// Preconditions (NOT checked):
	//   - `verts` is non-empty with size <= max_dimension() + 1;
	//   - `verts` is strictly ascending with no duplicate vertices;
	//   - every vertex in `verts` satisfies v < num_vertices().
	// Returns {id, inserted}. If `update_existing` is false and the simplex is already present,
	// its filtration value is left unchanged.
	auto add_simplex_sorted_unchecked(
		std::span<const Index> verts,
		Value                  filt_value      = 0.0,
		bool                   update_existing = false
	) -> std::pair<Index, bool>;

	// Add a new simplex to the filtration by its vertices.
	// Returns true if the simplex was added, false if it already exists.
	auto add_simplex(const std::vector<Index>& verts, Value filt_value) -> bool;  // exported

	// Propagate filtration values from start_dim.
	void propagate_filt_values(Index start_dim, bool upwards);  // exported

	// Returns an iterator over all simplices in the filtration.
	[[nodiscard]]
	auto simplices_begin() -> SimplicesIterator;

	// Returns a past-the-end iterator over all simplices in the filtration.
	[[nodiscard]]
	auto simplices_end() -> SimplicesIterator;

	// Returns an iterator over simplices in dimensions [start_dim, end_dim].
	[[nodiscard]]
	auto simplices_begin(Index start_dim, Index end_dim) -> SimplicesIterator;

	// Returns a past-the-end iterator matching simplices_begin(..., end_dim).
	[[nodiscard]]
	auto simplices_end(Index end_dim) -> SimplicesIterator;

	// Returns the number of simplices in the filtration.
	[[nodiscard]]
	auto size() const noexcept -> size_t {  // exported
		return total_simplices_;
	}

	// Returns the number of simplices in a given dimension (0 if dim > max_dimension).
	[[nodiscard]]
	auto size_in_dimension(const Index dim) const noexcept -> Index {  // exported
		if (dim > max_dimension_) {
			return 0;
		}
		// Safe: add_simplex_unchecked enforces filt_values.size() < INVALID_IDX.
		return static_cast<Index>(storage_by_dim_[static_cast<size_t>(dim)].filt_values.size());
	}

	// Returns the current dimension.
	[[nodiscard]]
	auto dimension() const noexcept -> Index {  // exported
		return cur_dim_;
	}

	// Returns the maximum dimension of simplex that can be stored in this filtration.
	[[nodiscard]]
	auto max_dimension() const noexcept -> Index {  // exported
		return max_dimension_;
	}

	// Returns the number of vertices of the filtration.
	[[nodiscard]]
	auto num_vertices() const noexcept -> Index {  // exported
		return num_vertices_;
	}

	// -------------------------------------------------------------------------
	// Low-level unchecked C++ accessors (not exported to Python)
	// -------------------------------------------------------------------------
	// Used by geometric builders (chromatic.cxx) and multifiltration engines
	// (src/chalc/multiparameter/) to read and mutate per-dimension SoA storage
	// directly without constructing Filtration::Simplex handles. Every method
	// below assumes the caller supplies in-bounds `(dim, idx)` with
	// `dim <= max_dimension()` and `idx < size_in_dimension(dim)`.

	// Mutable reference to the filtration value of simplex `(dim, idx)`.
	[[nodiscard]]
	auto value_at(const Index dim, const Index idx) noexcept -> Value& {
		return storage_by_dim_[static_cast<size_t>(dim)].filt_values[static_cast<size_t>(idx)];
	}

	// Read-only filtration value of simplex `(dim, idx)`.
	[[nodiscard]]
	auto value_at(const Index dim, const Index idx) const noexcept -> Value {
		return storage_by_dim_[static_cast<size_t>(dim)].filt_values[static_cast<size_t>(idx)];
	}

	// Colour bitmask of simplex `(dim, idx)`, where bit `c` is set iff the
	// simplex contains at least one vertex of colour `c`.
	[[nodiscard]]
	auto colours_at(const Index dim, const Index idx) const noexcept -> Colours {
		return storage_by_dim_[static_cast<size_t>(dim)].colours[static_cast<size_t>(idx)];
	}

	// Assign the monochromatic colour `colour` to vertex `vertex_id` (a 0-simplex).
	// Preconditions: `vertex_id < num_vertices()` and `colour < MAX_NUM_COLOURS`.
	void set_vertex_colour(const Index vertex_id, const Colour colour) noexcept {
		storage_by_dim_[0].colours[static_cast<size_t>(vertex_id)] =
			static_cast<Colours>(1U << colour);
	}

	// Write the `(dim + 1)` strictly ascending vertex labels of simplex `(dim, idx)`
	// into `out`. Precondition: `out.size() >= dim + 1`.
	void vertex_idxs_into(Index dim, Index idx, std::span<Index> out) const noexcept;

	// Return a newly allocated vector of the `(dim + 1)` strictly ascending
	// vertex labels of simplex `(dim, idx)`.
	[[nodiscard]]
	auto vertex_idxs_at(Index dim, Index idx) const -> std::vector<Index>;

	// Return true iff simplex `(dim, idx)` has at least one `(dim + 1)`-cofacet
	// in this filtration.
	[[nodiscard]]
	auto has_cofacets(const Index dim, const Index idx) const noexcept -> bool {
		return storage_by_dim_[static_cast<size_t>(dim)].first_cofacet[static_cast<size_t>(idx)] !=
		       INVALID_NODE;
	}

	// Invoke `fn(cofacet_id)` for each `(dim + 1)`-cofacet of simplex `(dim, idx)`.
	template <typename Fn>
	void for_each_cofacet(const Index dim, const Index idx, const Fn& fn) const {
		const auto& storage = storage_by_dim_[static_cast<size_t>(dim)];
		size_t      node    = storage.first_cofacet[static_cast<size_t>(idx)];
		while (node != INVALID_NODE) {
			const auto& entry = storage.cofacet_pool[node];
			fn(entry.storage_idx);
			node = entry.next;
		}
	}

	// Invoke `fn(ext_vertex)` for the unique vertex added to `(dim, idx)` by
	// each of its `(dim + 1)`-cofacets.
	template <typename Fn>
	void for_each_cofacet_vertex(const Index dim, const Index idx, const Fn& fn) const {
		const auto& storage = storage_by_dim_[static_cast<size_t>(dim)];
		size_t      node    = storage.first_cofacet[static_cast<size_t>(idx)];
		while (node != INVALID_NODE) {
			const auto& entry = storage.cofacet_pool[node];
			fn(entry.ext_vertex);
			node = entry.next;
		}
	}

	// Invoke `fn(facet_id)` for each `(dim - 1)`-facet of simplex `(dim, idx)`.
	// Precondition: `dim >= 1`.
	template <typename Fn>
	void for_each_facet(const Index dim, const Index idx, const Fn& fn) const {
		for (const Index facet_id: facets_of(static_cast<size_t>(dim), idx)) {
			fn(facet_id);
		}
	}

	// Min-fold filtration values downwards from start_dim across all simplices in dims [1,
	// start_dim - 1]. If start_dim <= 1 or cur_dim <= 1, does nothing.
	void propagate_filt_values_down(Index start_dim) noexcept;

	// Propagate the filtration value of a single simplex (dim, idx) downwards
	// breadth-first (one dimension at a time from dim - 1 down to 1), clamping any proper
	// face whose filtration value currently exceeds value_at(dim, idx).
	void propagate_filt_values_down(Index dim, Index idx);

	// Returns the boundary matrix of the filtration.
	// Output order is strictly deterministic: sorted by filtration value, dimension,
	// and ascending lexicographic order of vertex sequences.
	[[nodiscard]]
	auto boundary_matrix(std::optional<Index> max_dimension = std::nullopt) const -> std::vector<
		std::tuple<std::vector<size_t>, Index, Value, std::vector<Colour>>>;  // exported

	// Returns the k-skeleton of the complete simplicial complex on n vertices.
	[[nodiscard]]
	static auto complete_complex(Index n, Index k) -> Filtration;  // exported

	// Bitwise OR accumulates colours upwards from vertices.
	void propagate_colours() noexcept;  // exported

	// Check if filtration values are monotonic.
	[[nodiscard]]
	auto is_filtration() const noexcept -> bool;  // exported

  private:
	// Checks that verts is a non-empty subset of {0, ..., n_vertices-1} and
	// verts.size() <= max_dim + 1. Returns a sorted copy of verts.
	[[nodiscard]]
	auto validated_vertex_sequence(const std::vector<Index>& verts) const -> std::vector<Index>;

	// Add a simplex to the filtration with the specified validated sorted vertices.
	// Returns {id, inserted}. If update_existing is false and the simplex is already
	// present, its filtration value is left unchanged.
	auto add_simplex_unchecked(
		std::span<const Index> verts,
		Value                  filt_value,
		bool                   update_existing = true
	) -> std::pair<Index, bool>;

	// Max-fold filtration values upwards from start_dim (for dims > start_dim).
	// If start_dim >= cur_dim, does nothing.
	void propagate_filt_values_up(Index start_dim) noexcept;

	// Unpack a colour bitmask into an ascending vector of colour labels.
	[[nodiscard]]
	static auto colours_to_vector(Colours mask) -> std::vector<Colour>;
};

// Lightweight non-owning value handle referencing a single simplex inside a Filtration.
// Valid while the parent Filtration remains alive and unmoved.
struct Filtration::Simplex {
	friend struct Filtration;
	static constexpr Value DEFAULT_FILT_VALUE = 0.0;

	Simplex() = delete;

	// Return the sorted vertex labels of the simplex.
	[[nodiscard]]
	auto vertex_labels() const -> std::vector<Index>;  // exported

	// Return the per-dimension IDs of the facets of the simplex.
	[[nodiscard]]
	auto facet_idxs() const -> std::vector<Index>;

	// Return handles to the facets of the simplex.
	[[nodiscard]]
	auto facets() const -> std::vector<Simplex>;  // exported

	// Set a monochromatic colour for the simplex.
	void set_colour(const Colour c) noexcept {  // exported
		filt_->storage_by_dim_[static_cast<size_t>(dim_)].colours[idx_] =
			static_cast<Colours>(1U << c);
	}

	// Colours of the simplex as a vector of colour labels.
	[[nodiscard]]
	auto colours() const -> std::vector<Colour>;  // exported

	// Dimension of this simplex.
	[[nodiscard]]
	auto dimension() const noexcept -> Index {  // exported
		return dim_;
	}

	// Get arbitrary dense per-dimension index of the simplex.
	[[nodiscard]]
	auto label() const noexcept -> Index {  // exported
		return idx_;
	}

	// Filtration value of the simplex.
	[[nodiscard]]
	auto value() const noexcept -> Value {
		return filt_->storage_by_dim_[static_cast<size_t>(dim_)].filt_values[idx_];
	}

	// Set the filtration value of the simplex.
	void set_value(const Value v) noexcept {  // exported
		filt_->storage_by_dim_[static_cast<size_t>(dim_)].filt_values[idx_] = v;
	}

	// Remove all colours from the simplex.
	void make_colourless() noexcept {
		filt_->storage_by_dim_[static_cast<size_t>(dim_)].colours[idx_] = 0;
	}

	// Value equality compares handle identity within the same parent Filtration instance.
	auto operator==(const Simplex& other) const noexcept -> bool {
		return filt_ == other.filt_ && dim_ == other.dim_ && idx_ == other.idx_;
	}

	// Hash consistent with operator==, combining (filt_, dim_, idx_).
	[[nodiscard]]
	auto handle_hash() const noexcept -> size_t {
		size_t seed = 0;
		boost::hash_combine(seed, filt_);
		boost::hash_combine(seed, dim_);
		boost::hash_combine(seed, idx_);
		return seed;
	}

	Simplex(const Simplex& other)                        = default;
	auto operator=(const Simplex& other) -> Simplex&     = default;
	Simplex(Simplex&& other) noexcept                    = default;
	auto operator=(Simplex&& other) noexcept -> Simplex& = default;
	~Simplex()                                           = default;

  private:
	Filtration* filt_;
	Index       dim_;
	Index       idx_;

	Simplex(Filtration* filt, const Index dim, const Index idx) noexcept :
		filt_(filt),
		dim_(dim),
		idx_(idx) {}
};

// Non-owning flattening iterator over simplices in the filtration in a dimension range,
// ordered by dimension.
class Filtration::SimplicesIterator {
  private:
	Filtration* filt_;
	Index       dim_{0};
	Index       end_dim_{0};
	Index       id_{0};

	void advance_to_valid() noexcept {
		while (dim_ <= end_dim_ && id_ >= filt_->size_in_dimension(dim_)) {
			++dim_;
			id_ = 0;
		}
	}

  public:
	using iterator_category = std::input_iterator_tag;
	using value_type        = Filtration::Simplex;
	using difference_type   = std::ptrdiff_t;
	using pointer           = void;
	using reference         = Filtration::Simplex;

	explicit SimplicesIterator(
		Filtration*                filt,
		const Index                start_dim,
		const Index                id,
		const std::optional<Index> end_dim = std::nullopt
	) noexcept :
		filt_(filt),
		dim_(start_dim),
		end_dim_(std::min(end_dim.value_or(filt->cur_dim_), filt->cur_dim_)),
		id_(id) {
		if (dim_ > end_dim_) {
			dim_ = end_dim_ + 1;
			id_  = 0;
		} else {
			advance_to_valid();
		}
	}

	auto operator++() noexcept -> SimplicesIterator& {
		++id_;
		advance_to_valid();
		return *this;
	}

	auto operator*() const -> reference {
		return filt_->simplex_unchecked(dim_, id_);
	}

	auto operator==(const SimplicesIterator& other) const noexcept -> bool {
		return filt_ == other.filt_ && dim_ == other.dim_ && id_ == other.id_;
	}

	auto operator!=(const SimplicesIterator& other) const noexcept -> bool {
		return !(*this == other);
	}
};

inline auto Filtration::simplex_unchecked(const Index dim, const Index idx) noexcept
	-> Filtration::Simplex {
	return {this, dim, idx};
}

// The simplicial complex associated to the standard n-simplex.
auto standard_simplex(Index n) -> Filtration;  // exported

}  // namespace chalc

#endif
