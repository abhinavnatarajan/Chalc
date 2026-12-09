#pragma once
#ifndef FILTRATION_H
	#define FILTRATION_H

	#include <boost/container_hash/hash.hpp>
	#include <boost/unordered/unordered_flat_map.hpp>
	#include <cassert>
	#include <cstdint>
	#include <iterator>
	#include <limits>
	#include <memory>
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
// The type for colour labels.
using Colour = uint16_t;

// Filtered simplicial complex stored as per-dimension append-only arenas
// backed by a 64-bit packed hash-trie:
//   - For each dimension d in [0, max_dimension], simplices live contiguously
//     in SingleDimStorage::simplices and are addressed by dense Index IDs (0 .. count - 1).
//   - Facets of a d-simplex (d >= 1) live in the flat (d + 1)-strided vector
//     SingleDimStorage::facet_idxs at slice [idx * (d + 1), (idx + 1) * (d + 1)).
//   - Cofacets of a d-simplex are stored in an intrusive singly-linked list
//     inside SingleDimStorage::cofacet_pool headed by SimplexData::first_cofacet.
//   - Vertex-sequence lookup walks SingleDimStorage::trie_map keyed by the packed pair
//     (parent_idx, max_vertex), where parent_idx is the ID of the (d - 1)-face
//     omitting the largest vertex.
//   - Internal state is held in a shared_ptr<State> so lightweight Filtration::Simplex
//     value handles remain valid across arena reallocations and after the parent
//     Filtration is moved or destroyed.
struct Filtration {
	struct Simplex;
	class SimplicesIterator;

  private:
	struct SimplexData {
		Value   filt_value{0.0};
		Index   parent_idx{INVALID_IDX};      // ID of (d-1)-face (v_0, ..., v_{d-1}) in dim d-1
		Index   max_vertex{0};                // Largest vertex index v_d
		size_t  first_cofacet{INVALID_NODE};  // Head index into storage_by_dim[d].cofacet_pool
		Colours colours{0};                   // Bitmask representing the colours of its vertices
	};

	struct CofacetNode {
		Index  storage_idx;  // Simplex ID in dimension d + 1
		size_t next;  // Next node index in storage_by_dim[d].cofacet_pool (INVALID_NODE at end)
	};

	struct SingleDimStorage {
		std::vector<SimplexData> simplices;  // Append-only arena
		std::vector<Index>
			facet_idxs;    // Flat (d+1)-strided facet IDs of simplices in this dimension
		std::vector<CofacetNode>
			cofacet_pool;  // Intrusive cofacet list pool of simplices in this dimension
		boost::unordered_flat_map<size_t, Index> trie_map;  // (parent_idx, max_vertex) -> id
	};

	struct State {
		std::vector<SingleDimStorage> storage_by_dim;
		size_t                        total_simplices{0};
		Index                         cur_dim{0};
		Index                         num_vertices{0};
		Index                         max_dimension{0};
	};

	std::shared_ptr<State> state_;

	// Flat view of the (dim + 1) facet IDs of simplex (dim, id) for dim >= 1.
	[[nodiscard]]
	static auto facets_of(const State& state, const size_t dim, const Index id) noexcept
		-> std::span<const Index> {
		const size_t stride = dim + 1;
		const size_t offset = static_cast<size_t>(id) * stride;
		return std::span<const Index>{state.storage_by_dim[dim].facet_idxs}.subspan(offset, stride);
	}

	[[nodiscard]]
	static constexpr auto pack_trie_key(const Index parent_id, const Index max_vertex) noexcept
		-> size_t {
		constexpr int shift = std::numeric_limits<Index>::digits;
		return (static_cast<size_t>(parent_id) << shift) | static_cast<size_t>(max_vertex);
	}

	// Private constructor used by skeleton().
	explicit Filtration(std::shared_ptr<State> state) noexcept :
		state_(std::move(state)) {}

  public:
	// Constructor - create a vertex set.
	Filtration(const Index num_vertices, const Index max_dimension);

	Filtration(const Filtration& other)                        = delete;
	auto operator=(const Filtration& other) -> Filtration      = delete;
	Filtration(Filtration&& other) noexcept                    = default;
	auto operator=(Filtration&& other) noexcept -> Filtration& = default;
	~Filtration()                                              = default;

	// Factory method - get k-skeleton.
	[[nodiscard]]
	auto skeleton(const Index k) const -> Filtration;  // exported

	// Check if the filtration has a specific simplex by dimension and arbitrary per-dim ID.
	[[nodiscard]]
	auto has_simplex(const Index dim, const Index label) const -> bool;  // exported

	// Check if the filtration has a specific simplex by its vertex labels.
	[[nodiscard]]
	auto has_simplex(const std::vector<Index>& verts) const -> bool;  // exported

	// Get a handle to a simplex by dimension and per-dimension ID.
	[[nodiscard]]
	auto get_simplex(const Index dim, const Index label) const -> Simplex;  // exported

	// Get a handle to a simplex by its vertex labels.
	[[nodiscard]]
	auto get_simplex(const std::vector<Index>& verts) const -> Simplex;  // exported

	// Add a new simplex to the filtration by its vertices.
	// Returns true if the simplex was added, false if it already exists.
	auto add_simplex(const std::vector<Index>& verts, const Value filt_value) -> bool;  // exported

	// Propagate filtration values from start_dim.
	void propagate_filt_values(const Index start_dim, const bool upwards);  // exported

	// Returns an iterator over the simplices in the filtration.
	[[nodiscard]]
	auto simplices_begin() const -> SimplicesIterator;

	// Returns a past-the-end iterator over the simplices in the filtration.
	[[nodiscard]]
	auto simplices_end() const -> SimplicesIterator;

	// Returns the number of simplices in the filtration.
	[[nodiscard]]
	auto size() const noexcept -> size_t {  // exported
		return state_->total_simplices;
	}

	// Returns the number of simplices in a given dimension (0 if dim > max_dimension).
	[[nodiscard]]
	auto size_in_dimension(const Index dim) const noexcept -> Index {
		if (dim > state_->max_dimension) {
			return 0;
		}
		// Safe: add_simplex_unchecked enforces simplices.size() < INVALID_IDX.
		return static_cast<Index>(
			state_->storage_by_dim[static_cast<size_t>(dim)].simplices.size()
		);
	}

	// Returns the current dimension.
	[[nodiscard]]
	auto dimension() const noexcept -> Index {  // exported
		return state_->cur_dim;
	}

	// Returns the maximum dimension of simplex that can be stored in this filtration.
	[[nodiscard]]
	auto max_dimension() const noexcept -> Index {  // exported
		return state_->max_dimension;
	}

	// Returns the number of vertices of the filtration.
	[[nodiscard]]
	auto num_vertices() const noexcept -> Index {  // exported
		return state_->num_vertices;
	}

	// Fast C++ accessors for geometric builders (chromatic.cxx), avoiding handle overhead.
	[[nodiscard]]
	auto value_at(const Index dim, const Index id) noexcept -> Value& {
		return state_->storage_by_dim[static_cast<size_t>(dim)]
		    .simplices[static_cast<size_t>(id)]
		    .filt_value;
	}

	[[nodiscard]]
	auto value_at(const Index dim, const Index id) const noexcept -> Value {
		return state_->storage_by_dim[static_cast<size_t>(dim)]
		    .simplices[static_cast<size_t>(id)]
		    .filt_value;
	}

	void set_vertex_colour(const Index vertex_id, const Colour c) noexcept {
		state_->storage_by_dim[0].simplices[static_cast<size_t>(vertex_id)].colours =
			static_cast<Colours>(1U << c);
	}

	// Writes the (dim + 1) sorted vertex labels of (dim, id) into `out`.
	void vertex_idxs_into(const Index dim, Index id, std::span<Index> out) const noexcept;

	// Returns the (dim + 1) sorted vertex labels of (dim, id).
	[[nodiscard]]
	auto vertex_idxs_at(const Index dim, const Index id) const -> std::vector<Index>;

	[[nodiscard]]
	auto has_cofacets(const Index dim, const Index id) const noexcept -> bool {
		return state_->storage_by_dim[static_cast<size_t>(dim)]
		           .simplices[static_cast<size_t>(id)]
		           .first_cofacet != INVALID_NODE;
	}

	// Invoke `fn(cofacet_id)` for each cofacet of `(dim, id)` in dimension `dim + 1`.
	template <typename Fn>
	void for_each_cofacet(const Index dim, const Index id, const Fn& fn) const {
		const auto& storage = state_->storage_by_dim[static_cast<size_t>(dim)];
		size_t      node    = storage.simplices[static_cast<size_t>(id)].first_cofacet;
		while (node != INVALID_NODE) {
			const auto& entry = storage.cofacet_pool[node];
			fn(entry.storage_idx);
			node = entry.next;
		}
	}

	// Invoke `fn(facet_id)` for each facet of `(dim, id)` in dimension `dim - 1` (requires dim >=
	// 1).
	template <typename Fn>
	void for_each_facet(const Index dim, const Index id, const Fn& fn) const {
		for (const Index facet_id: facets_of(*state_, static_cast<size_t>(dim), id)) {
			fn(facet_id);
		}
	}

	// Min-fold filtration values downwards from start_dim across all simplices in dims [1,
	// start_dim - 1]. If start_dim <= 1 or cur_dim <= 1, does nothing.
	void propagate_filt_values_down(const Index start_dim) noexcept;

	// Propagate the filtration value of a single simplex (dim, simplex_idx) downwards
	// breadth-first (one dimension at a time from dim - 1 down to 1), clamping any proper
	// face whose filtration value currently exceeds value_at(dim, simplex_idx).
	void propagate_filt_values_down(const Index dim, const Index simplex_idx);

	// Returns the boundary matrix of the filtration.
	// Output order is strictly deterministic: sorted by filtration value, dimension,
	// and ascending lexicographic order of vertex sequences.
	[[nodiscard]]
	auto boundary_matrix(std::optional<Index> max_dimension = std::nullopt) const -> std::vector<
		std::tuple<std::vector<size_t>, Index, Value, std::vector<Colour>>>;  // exported

	// Returns the k-skeleton of the complete simplicial complex on n vertices.
	[[nodiscard]]
	static auto complete_complex(const Index n, const Index k) -> Filtration;  // exported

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

	// Look up a validated sorted vertex sequence in the hash-trie.
	// Returns INVALID_IDX if not present.
	[[nodiscard]]
	auto find_simplex_unchecked(std::span<const Index> verts) const noexcept -> Index;

	// Add a simplex to the filtration with the specified validated sorted vertices.
	// Returns {id, inserted}. If update_existing is false and the simplex is already
	// present, its filtration value is left unchanged.
	auto add_simplex_unchecked(
		std::span<const Index> verts,
		const Value            filt_value,
		bool                   update_existing = true
	) -> std::pair<Index, bool>;

	// Max-fold filtration values upwards from start_dim (for dims > start_dim).
	// If start_dim >= cur_dim, does nothing.
	void propagate_filt_values_up(const Index start_dim) noexcept;

	[[nodiscard]]
	static auto colours_to_vector(Colours mask) -> std::vector<Colour>;
};

// Lightweight value handle referencing a single simplex inside a Filtration::State.
// Handles store (state_, dim_, idx_) rather than raw pointers, so they stay valid
// when new simplices are added and keep the underlying State alive independently.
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
	void set_colour(Colour c) {  // exported
		data().colours = static_cast<Colours>(1U << c);
	}

	// Colours of the simplex as a vector of colour labels.
	[[nodiscard]]
	auto colours() const -> std::vector<Colour>;  // exported

	// Dimension of this simplex.
	[[nodiscard]]
	auto dimension() const noexcept -> Index {  // exported
		return dim_;
	}

	// Get arbitrary dense per-dimension ID of the simplex.
	[[nodiscard]]
	auto label() const noexcept -> Index {  // exported
		return idx_;
	}

	// Filtration value of the simplex.
	[[nodiscard]]
	auto value() const noexcept -> Value {
		return data().filt_value;
	}

	// Set the filtration value of the simplex.
	void set_value(Value v) noexcept {  // exported
		data().filt_value = v;
	}

	// Remove all colours from the simplex.
	void make_colourless() noexcept {
		data().colours = 0;
	}

	// Value equality compares handle identity within the same parent Filtration state.
	auto operator==(const Simplex& other) const noexcept -> bool {
		return state_ == other.state_ && dim_ == other.dim_ && idx_ == other.idx_;
	}

	// Hash consistent with operator==, combining (state_.get(), dim_, idx_).
	[[nodiscard]]
	auto handle_hash() const noexcept -> size_t {
		size_t seed = 0;
		boost::hash_combine(seed, state_.get());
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
	std::shared_ptr<State> state_;
	Index                  dim_;
	Index                  idx_;

	Simplex(std::shared_ptr<State> state, const Index dim, const Index id) noexcept :
		state_(std::move(state)),
		dim_(dim),
		idx_(id) {}

	[[nodiscard]]
	auto data() noexcept -> SimplexData& {
		return state_->storage_by_dim[static_cast<size_t>(dim_)].simplices[idx_];
	}

	[[nodiscard]]
	auto data() const noexcept -> const SimplexData& {
		return state_->storage_by_dim[static_cast<size_t>(dim_)].simplices[idx_];
	}
};

// Flattening iterator over all simplices in the filtration, ordered by dimension.
class Filtration::SimplicesIterator {
  private:
	std::shared_ptr<State> state_;
	Index                  dim_{0};
	Index                  id_{0};

	void advance_to_valid() noexcept {
		while (dim_ <= state_->cur_dim &&
		       id_ >= static_cast<Index>(
						  state_->storage_by_dim[static_cast<size_t>(dim_)].simplices.size()
					  )) {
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
		std::shared_ptr<State> state,
		const Index            dim,
		const Index            id
	) noexcept :
		state_(std::move(state)),
		dim_(dim),
		id_(id) {
		advance_to_valid();
	}

	auto operator++() noexcept -> SimplicesIterator& {
		++id_;
		advance_to_valid();
		return *this;
	}

	auto operator*() const -> reference {
		return {state_, dim_, id_};
	}

	auto operator==(const SimplicesIterator& other) const noexcept -> bool {
		return state_ == other.state_ && dim_ == other.dim_ && id_ == other.id_;
	}

	auto operator!=(const SimplicesIterator& other) const noexcept -> bool {
		return !(*this == other);
	}
};

// The simplicial complex associated to the standard n-simplex.
auto standard_simplex(const Index n) -> Filtration;  // exported

}  // namespace chalc

#endif
