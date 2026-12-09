#include <algorithm>
#include <array>
#include <cassert>
#include <chalc/filtration/filtration.h>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <utility>

namespace {
using std::copy;
using std::invalid_argument;
using std::max;
using std::min;
using std::out_of_range;
using std::pair;
using std::ranges::adjacent_find;
using std::ranges::fill;
using std::ranges::prev_permutation;
using std::ranges::sort;
using std::runtime_error;
using std::span;
using std::tuple;
using std::vector;
using std::views::iota;
}  // namespace

namespace chalc {

auto Filtration::colours_to_vector(const Colours mask) -> vector<Colour> {
	vector<Colour> result;
	for (const Colour i: iota(Colour{0}, Colour{MAX_NUM_COLOURS})) {
		if ((mask & static_cast<Colours>(1U << i)) != 0U) {
			result.push_back(i);
		}
	}
	return result;
}

void Filtration::vertex_idxs_into(
	const Index      dim,
	Index            simplex_idx,
	std::span<Index> out
) const noexcept {
	// Walk parent_idx links backward from dim down to 0, filling `out` right-to-left
	// in ascending vertex order without recursion or heap allocation.
	for (Index d = dim; d > 0; --d) {
		const auto& s               = state_->storage_by_dim[static_cast<size_t>(d)]
		                                  .simplices[static_cast<size_t>(simplex_idx)];
		out[static_cast<size_t>(d)] = s.max_vertex;
		simplex_idx                 = s.parent_idx;
	}
	out[0] = state_->storage_by_dim[0].simplices[static_cast<size_t>(simplex_idx)].max_vertex;
}

auto Filtration::vertex_idxs_at(const Index dim, const Index simplex_idx) const -> vector<Index> {
	vector<Index> result(static_cast<size_t>(dim) + 1);
	vertex_idxs_into(dim, simplex_idx, result);
	return result;
}

auto Filtration::Simplex::vertex_labels() const -> vector<Index> {
	vector<Index> result(static_cast<size_t>(dim_) + 1);
	Index         cur = idx_;
	for (Index d = dim_; d > 0; --d) {
		const auto& s =
			state_->storage_by_dim[static_cast<size_t>(d)].simplices[static_cast<size_t>(cur)];
		result[static_cast<size_t>(d)] = s.max_vertex;
		cur                            = s.parent_idx;
	}
	result[0] = state_->storage_by_dim[0].simplices[static_cast<size_t>(cur)].max_vertex;
	return result;
}

auto Filtration::Simplex::facet_idxs() const -> vector<Index> {
	if (dim_ == 0) {
		return {};
	}
	const auto facets = Filtration::facets_of(*state_, static_cast<size_t>(dim_), idx_);
	return {facets.begin(), facets.end()};
}

auto Filtration::Simplex::facets() const -> vector<Simplex> {
	if (dim_ == 0) {
		return {};
	}
	const auto      facet_ids = Filtration::facets_of(*state_, static_cast<size_t>(dim_), idx_);
	vector<Simplex> result;
	result.reserve(facet_ids.size());
	for (const Index fid: facet_ids) {
		result.push_back(Simplex(state_, dim_ - 1, fid));
	}
	return result;
}

auto Filtration::Simplex::colours() const -> vector<Colour> {
	return Filtration::colours_to_vector(data().colours);
}

Filtration::Filtration(const Index num_vertices, const Index max_dimension) :
	state_(std::make_shared<State>()) {
	if (num_vertices == 0 || max_dimension >= num_vertices) {
		throw invalid_argument("Dimension must be less than number of points.");
	}
	if (num_vertices == INVALID_IDX) {
		throw runtime_error("Number of vertices exceeds uint32_t capacity.");
	}
	state_->num_vertices  = num_vertices;
	state_->max_dimension = max_dimension;
	state_->cur_dim       = 0;
	state_->storage_by_dim.resize(static_cast<size_t>(max_dimension) + 1);

	auto& dim0 = state_->storage_by_dim[0];
	dim0.simplices.resize(static_cast<size_t>(num_vertices));
	Index vertex_id = 0;
	for (auto& v: dim0.simplices) {
		v.filt_value = 0.0;
		v.parent_idx = INVALID_IDX;
		// Safe: num_vertices < INVALID_IDX was checked above.
		v.max_vertex    = vertex_id++;
		v.first_cofacet = INVALID_NODE;
		v.colours       = static_cast<Colours>(1U << 0U);
	}
	state_->total_simplices = static_cast<size_t>(num_vertices);
}

auto Filtration::skeleton(const Index k) const -> Filtration {
	if (k >= state_->num_vertices) {
		throw invalid_argument("Dimension must be less than number of points.");
	}
	// Direct-copy retained per-dimension arenas (0 .. min(cur_dim, k)) rather than
	// re-inserting simplex by simplex. Facet IDs only reference dimension d - 1, so
	// they remain valid verbatim; only the top retained dimension loses its cofacets.
	auto ret_state           = std::make_shared<State>();
	ret_state->num_vertices  = state_->num_vertices;
	ret_state->max_dimension = k;
	const Index copy_dim     = min(state_->cur_dim, k);
	ret_state->cur_dim       = copy_dim;
	ret_state->storage_by_dim.resize(static_cast<size_t>(k) + 1);

	size_t total = 0;
	for (const size_t d: iota(size_t{0}, static_cast<size_t>(copy_dim) + 1)) {
		const auto& src = state_->storage_by_dim[d];
		auto&       dst = ret_state->storage_by_dim[d];
		dst.simplices   = src.simplices;
		dst.facet_idxs  = src.facet_idxs;
		dst.trie_map    = src.trie_map;
		if (d < static_cast<size_t>(copy_dim)) {
			dst.cofacet_pool = src.cofacet_pool;
		} else {
			// Highest retained dimension has no cofacets in the k-skeleton.
			for (auto& s: dst.simplices) {
				s.first_cofacet = INVALID_NODE;
			}
		}
		total += dst.simplices.size();
	}
	ret_state->total_simplices = total;
	return Filtration(std::move(ret_state));
}

auto Filtration::validated_vertex_sequence(const vector<Index>& verts) const -> vector<Index> {
	if (verts.empty()) {
		throw invalid_argument("Vertex sequence cannot be empty.");
	}
	if (verts.size() - 1 > static_cast<size_t>(state_->max_dimension)) {
		throw invalid_argument("Vertex sequence is too long.");
	}
	vector<Index> verts_sorted(verts);
	sort(verts_sorted);
	if (verts_sorted.back() >= state_->num_vertices ||
	    adjacent_find(verts_sorted) != verts_sorted.cend()) {
		throw invalid_argument(
			"Vertex sequence must be a subset of {0, ..., num_verts-1} without repetitions."
		);
	}
	return verts_sorted;
}

auto Filtration::find_simplex_unchecked(const span<const Index> verts) const noexcept -> Index {
	assert(!verts.empty());
	// Safe: verts are validated to be in [0, num_vertices - 1] and num_vertices < INVALID_IDX.
	Index id = verts[0];
	for (const size_t d: iota(size_t{1}, verts.size())) {
		const auto& map = state_->storage_by_dim[d].trie_map;
		const auto  it  = map.find(pack_trie_key(id, verts[d]));
		if (it == map.end()) {
			return INVALID_IDX;
		}
		id = it->second;
	}
	return id;
}

auto Filtration::has_simplex(const Index dim, const Index idx) const -> bool {
	if (dim > state_->max_dimension) {
		return false;
	}
	return static_cast<size_t>(idx) <
	       state_->storage_by_dim[static_cast<size_t>(dim)].simplices.size();
}

auto Filtration::has_simplex(const vector<Index>& verts) const -> bool {
	// Membership semantics: throw on duplicate vertices, and return false for
	// empty, too-long, or out-of-range vertex sequences.
	if (verts.empty()) {
		return false;
	}
	vector<Index> verts_sorted(verts);
	sort(verts_sorted);
	if (adjacent_find(verts_sorted) != verts_sorted.cend()) {
		throw invalid_argument("Vertex sequence must not contain repetitions.");
	}
	if (verts_sorted.size() - 1 > static_cast<size_t>(state_->max_dimension) ||
	    verts_sorted.back() >= state_->num_vertices) {
		return false;
	}
	return find_simplex_unchecked(verts_sorted) != INVALID_IDX;
}

auto Filtration::get_simplex(const Index dim, const Index idx) const -> Filtration::Simplex {
	if (dim > state_->max_dimension ||
	    static_cast<size_t>(idx) >=
	        state_->storage_by_dim[static_cast<size_t>(dim)].simplices.size()) {
		throw out_of_range("Simplex (dim, idx) out of range.");
	}
	return {state_, dim, idx};
}

auto Filtration::get_simplex(const vector<Index>& verts) const -> Filtration::Simplex {
	auto        verts_sorted = validated_vertex_sequence(verts);
	const Index id           = find_simplex_unchecked(verts_sorted);
	if (id == INVALID_IDX) {
		throw out_of_range("Simplex not found in filtration.");
	}
	return {state_, static_cast<Index>(verts_sorted.size() - 1), id};
}

auto Filtration::add_simplex_unchecked(
	const span<const Index> verts,
	const Value             filt_value,
	const bool              update_existing
) -> pair<Index, bool> {
	assert(!verts.empty());
	assert(verts.size() <= static_cast<size_t>(INVALID_IDX));
	const auto dim = static_cast<Index>(verts.size() - 1);
	if (dim == 0) {
		// Safe: vertex indices are in [0, num_vertices - 1] < INVALID_IDX.
		const Index id = verts[0];
		if (update_existing) {
			auto& s      = state_->storage_by_dim[0].simplices[static_cast<size_t>(id)];
			s.filt_value = min(max(filt_value, 0.0), s.filt_value);
		}
		return {id, false};
	}

	// Walk the hash-trie along sorted prefixes (v_0), (v_0, v_1), ..., (v_0, ..., v_d).
	const Index existing = find_simplex_unchecked(verts);
	if (existing != INVALID_IDX) {
		if (update_existing) {
			auto& s      = state_->storage_by_dim[static_cast<size_t>(dim)]
			                   .simplices[static_cast<size_t>(existing)];
			s.filt_value = min(max(filt_value, 0.0), s.filt_value);
		}
		return {existing, false};
	}

	// Recursively ensure all (dim + 1) facets exist.
	// Stack buffers avoid heap allocations for all realistic dimensions (dim <= 63).
	constexpr size_t             STACK_CAP = 64;
	std::array<Index, STACK_CAP> facet_verts_stack{};
	std::array<Index, STACK_CAP> facet_idxs_stack{};
	vector<Index>                facet_verts_heap;
	vector<Index>                facet_idxs_heap;

	Index* facet_verts_ptr = facet_verts_stack.data();
	Index* facet_idxs_ptr  = facet_idxs_stack.data();
	if (static_cast<size_t>(dim) > STACK_CAP) {
		facet_verts_heap.resize(static_cast<size_t>(dim));
		facet_verts_ptr = facet_verts_heap.data();
	}
	if (verts.size() > STACK_CAP) {
		facet_idxs_heap.resize(verts.size());
		facet_idxs_ptr = facet_idxs_heap.data();
	}

	const span<Index> facet_verts(facet_verts_ptr, static_cast<size_t>(dim));
	const span<Index> facet_ids(facet_idxs_ptr, verts.size());
	for (const size_t i: iota(size_t{0}, verts.size())) {
		const auto out_it =
			copy(verts.begin(), verts.begin() + static_cast<ptrdiff_t>(i), facet_verts.begin());
		copy(verts.begin() + static_cast<ptrdiff_t>(i + 1), verts.end(), out_it);
		facet_ids[i] = add_simplex_unchecked(facet_verts, filt_value, true).first;
	}

	auto& cur_storage  = state_->storage_by_dim[static_cast<size_t>(dim)];
	auto& prev_storage = state_->storage_by_dim[static_cast<size_t>(dim - 1)];
	if (cur_storage.simplices.size() >= static_cast<size_t>(INVALID_IDX)) {
		throw runtime_error("Number of simplices in dimension exceeds uint32_t capacity.");
	}
	const auto  new_id     = static_cast<Index>(cur_storage.simplices.size());
	const Index parent_id  = facet_ids.back();  // Face omitting verts.back()
	const Index max_vertex = verts.back();

	Colours colours = 0;
	for (const Index fid: facet_ids) {
		auto& facet_data  = prev_storage.simplices[static_cast<size_t>(fid)];
		colours          |= facet_data.colours;
		// Link cofacet into facet's intrusive singly-linked list.
		if (prev_storage.cofacet_pool.size() == INVALID_NODE) {
			throw runtime_error("Cofacet pool exceeds size_t capacity.");
		}
		const size_t node_idx = prev_storage.cofacet_pool.size();
		prev_storage.cofacet_pool.push_back(
			CofacetNode{.storage_idx = new_id, .next = facet_data.first_cofacet}
		);
		facet_data.first_cofacet = node_idx;
	}

	cur_storage.simplices.push_back(
		SimplexData{
			.filt_value    = filt_value,
			.parent_idx    = parent_id,
			.max_vertex    = max_vertex,
			.first_cofacet = INVALID_NODE,
			.colours       = colours
		}
	);
	cur_storage.facet_idxs.insert(cur_storage.facet_idxs.end(), facet_ids.begin(), facet_ids.end());
	cur_storage.trie_map.emplace(pack_trie_key(parent_id, max_vertex), new_id);
	state_->total_simplices++;
	state_->cur_dim = max(state_->cur_dim, dim);
	return {new_id, true};
}

auto Filtration::add_simplex(
	const vector<Index>& verts,
	Value                filt_value = Filtration::Simplex::DEFAULT_FILT_VALUE
) -> bool {
	auto verts_validated = validated_vertex_sequence(verts);
	return add_simplex_unchecked(verts_validated, filt_value, false).second;
}

void Filtration::propagate_filt_values_up(const Index start_dim) noexcept {
	// Use size_t for p so start_dim + 1 cannot wrap around uint32_t max.
	for (const size_t p:
	     iota(static_cast<size_t>(start_dim) + 1, static_cast<size_t>(state_->cur_dim) + 1)) {
		auto&       cur_dim_storage = state_->storage_by_dim[p];
		const auto& prev_dim_data   = state_->storage_by_dim[p - 1].simplices;
		Index       simplex_idx     = 0;
		for (auto& simplex: cur_dim_storage.simplices) {
			const auto facets  = facets_of(*state_, p, simplex_idx++);
			Value      max_val = prev_dim_data[static_cast<size_t>(facets[0])].filt_value;
			for (const Index fid: facets.subspan(1)) {
				max_val = max(max_val, prev_dim_data[static_cast<size_t>(fid)].filt_value);
			}
			simplex.filt_value = max_val;
		}
	}
}

void Filtration::propagate_filt_values_down(const Index start_dim) noexcept {
	// Guard against unsigned underflow when min(start_dim, cur_dim) <= 1 (no dims in [1, min - 1]).
	const Index top_dim = min(start_dim, state_->cur_dim);
	if (top_dim <= 1) {
		return;
	}
	for (size_t p = static_cast<size_t>(top_dim) - 1; p >= 1; --p) {
		auto&       cur_dim_storage  = state_->storage_by_dim[p];
		const auto& next_dim_storage = state_->storage_by_dim[p + 1].simplices;
		for (auto& simplex: cur_dim_storage.simplices) {
			size_t cofacet_node = simplex.first_cofacet;
			if (cofacet_node == INVALID_NODE) {
				continue;
			}
			const auto& first_entry = cur_dim_storage.cofacet_pool[cofacet_node];
			Value       min_val =
				next_dim_storage[static_cast<size_t>(first_entry.storage_idx)].filt_value;
			cofacet_node = first_entry.next;
			while (cofacet_node != INVALID_NODE) {
				const auto& entry = cur_dim_storage.cofacet_pool[cofacet_node];
				min_val =
					min(min_val,
					    next_dim_storage[static_cast<size_t>(entry.storage_idx)].filt_value);
				cofacet_node = entry.next;
			}
			simplex.filt_value = min_val;
		}
	}
}

void Filtration::propagate_filt_values_down(const Index dim, const Index simplex_idx) {
	if (dim <= 1 || dim > state_->cur_dim) {
		return;
	}
	const Value target_val = state_->storage_by_dim[static_cast<size_t>(dim)]
	                             .simplices[static_cast<size_t>(simplex_idx)]
	                             .filt_value;

	// Propagate target_val downward breadth-first, processing one dimension at a time for
	// cache locality over storage_by_dim[p - 1].simplices. Because every lowered face is
	// clamped to the same target_val, testing (facet_val > target_val) guarantees that a
	// shared face is lowered and enqueued into next_level at most once without an extra
	// visited set.
	vector<Index> current_level{simplex_idx};
	vector<Index> next_level;
	for (auto p = static_cast<size_t>(dim); p >= 2 && !current_level.empty(); --p) {
		auto& lower_simplices = state_->storage_by_dim[p - 1].simplices;
		next_level.clear();
		for (const Index parent_idx: current_level) {
			for (const Index facet_idx: facets_of(*state_, p, parent_idx)) {
				Value& facet_val = lower_simplices[static_cast<size_t>(facet_idx)].filt_value;
				if (facet_val > target_val) {
					facet_val = target_val;
					next_level.push_back(facet_idx);
				}
			}
		}
		current_level.swap(next_level);
	}
}

void Filtration::propagate_colours() noexcept {
	for (const size_t d: iota(size_t{1}, static_cast<size_t>(state_->cur_dim) + 1)) {
		auto&       cur_dim_storage  = state_->storage_by_dim[d];
		const auto& prev_dim_storage = state_->storage_by_dim[d - 1].simplices;
		Index       simplex_idx      = 0;
		for (auto& simplex: cur_dim_storage.simplices) {
			Colours mask = 0;
			for (const Index fid: facets_of(*state_, d, simplex_idx++)) {
				mask |= prev_dim_storage[static_cast<size_t>(fid)].colours;
			}
			simplex.colours = mask;
		}
	}
}

void Filtration::propagate_filt_values(const Index start_dim, const bool up) {
	if (up) {
		propagate_filt_values_up(start_dim);
	} else {
		propagate_filt_values_down(start_dim);
	}
}

auto Filtration::simplices_begin() const -> Filtration::SimplicesIterator {
	return SimplicesIterator(state_, 0, 0);
}

auto Filtration::simplices_end() const -> Filtration::SimplicesIterator {
	return SimplicesIterator(state_, state_->cur_dim + 1, 0);
}

auto Filtration::boundary_matrix(std::optional<Index> max_dimension) const
	-> vector<tuple<vector<size_t>, Index, Value, vector<Colour>>> {
	const Index maxdim        = min(max_dimension.value_or(state_->cur_dim), state_->cur_dim);
	size_t      length_return = 0;
	if (maxdim == state_->cur_dim) {
		length_return = state_->total_simplices;
	} else if (maxdim == 0) {
		length_return = static_cast<size_t>(state_->num_vertices);
	} else {
		for (const auto& storage:
		     span(state_->storage_by_dim).first(static_cast<size_t>(maxdim) + 1)) {
			length_return += storage.simplices.size();
		}
	}

	// Compute exact bottom-up lexicographic vertex rank within each dimension so that
	// boundary_matrix output order is strictly deterministic and identical regardless
	// of simplex insertion order.
	// Proof: for a d-simplex (v_0, ..., v_{d-1}, v_d), its lexicographic order is
	// strictly determined by (lex_rank[d - 1][parent_idx], max_vertex).
	vector<vector<Index>> lex_rank(static_cast<size_t>(maxdim) + 1);
	lex_rank[0].resize(static_cast<size_t>(state_->num_vertices));
	std::ranges::iota(lex_rank[0].begin(), lex_rank[0].end(), Index{0});

	vector<pair<size_t, Index>> dim_keys;
	for (const size_t p: std::views::iota(size_t{1}, static_cast<size_t>(maxdim) + 1)) {
		const auto& cur_simplices  = state_->storage_by_dim[p].simplices;
		const auto& prev_dim_ranks = lex_rank[p - 1];
		dim_keys.clear();
		dim_keys.reserve(cur_simplices.size());
		Index id = 0;
		for (const auto& s: cur_simplices) {
			dim_keys.emplace_back(
				pack_trie_key(prev_dim_ranks[static_cast<size_t>(s.parent_idx)], s.max_vertex),
				id++
			);
		}
		sort(dim_keys, [](const auto& a, const auto& b) noexcept -> bool {
			return a.first < b.first;
		});
		auto& cur_dim_ranks = lex_rank[p];
		cur_dim_ranks.resize(cur_simplices.size());
		Index rank = 0;
		for (const auto& [key, simplex_id]: dim_keys) {
			cur_dim_ranks[static_cast<size_t>(simplex_id)] = rank++;
		}
	}

	struct SortEntry {
		Value filt_value;
		Index dim;
		Index lex_rank;
		Index id;
	};

	vector<SortEntry> sorted;
	sorted.reserve(length_return);
	for (const size_t p: std::views::iota(size_t{0}, static_cast<size_t>(maxdim) + 1)) {
		const auto& simplices = state_->storage_by_dim[p].simplices;
		const auto& ranks     = lex_rank[p];
		Index       id        = 0;
		for (const auto& s: simplices) {
			sorted.push_back(
				SortEntry{
					.filt_value = s.filt_value,
					.dim        = static_cast<Index>(p),
					.lex_rank   = ranks[static_cast<size_t>(id)],
					.id         = id,
				}
			);
			++id;
		}
	}
	// Primary key: filtration time, then dimension, then ascending lexicographic vertex order.
	sort(sorted, [](const SortEntry& a, const SortEntry& b) noexcept -> bool {
		if (a.filt_value != b.filt_value) {
			return a.filt_value < b.filt_value;
		}
		if (a.dim != b.dim) {
			return a.dim < b.dim;
		}
		return a.lex_rank < b.lex_rank;
	});

	// Map (dim, id) -> sorted index using flat per-dimension vectors (no hashing).
	vector<vector<size_t>> sorted_pos(static_cast<size_t>(maxdim) + 1);
	for (const size_t p: std::views::iota(size_t{0}, static_cast<size_t>(maxdim) + 1)) {
		sorted_pos[p].resize(state_->storage_by_dim[p].simplices.size());
	}

	vector<tuple<vector<size_t>, Index, Value, vector<Colour>>> result;
	result.reserve(length_return);
	size_t sorted_idx = 0;
	for (const auto& entry: sorted) {
		const auto dim      = static_cast<size_t>(entry.dim);
		const auto id       = static_cast<size_t>(entry.id);
		sorted_pos[dim][id] = sorted_idx++;

		vector<size_t> facet_idxs;
		if (dim > 0) {
			const auto& prev_pos = sorted_pos[dim - 1];
			facet_idxs.reserve(dim + 1);
			for (const Index fid: facets_of(*state_, dim, entry.id)) {
				facet_idxs.push_back(prev_pos[static_cast<size_t>(fid)]);
			}
			sort(facet_idxs);
		}

		const auto& s = state_->storage_by_dim[dim].simplices[id];
		result.emplace_back(
			std::move(facet_idxs),
			entry.id,
			s.filt_value,
			colours_to_vector(s.colours)
		);
	}
	return result;
}

auto Filtration::complete_complex(const Index n, const Index k) -> Filtration {
	if (n == 0 || k >= n) {
		throw invalid_argument("k must satisfy 0 <= k < n");
	}
	Filtration   result(n, k);
	vector<bool> verts_mask(static_cast<size_t>(n), false);
	fill(verts_mask.begin(), verts_mask.begin() + static_cast<ptrdiff_t>(k) + 1, true);
	vector<Index> verts(static_cast<size_t>(k) + 1);
	bool          perm_found = true;
	while (perm_found) {
		size_t out = 0;
		for (const Index i: std::views::iota(Index{0}, n)) {
			if (verts_mask[static_cast<size_t>(i)]) {
				verts[out++] = i;
			}
		}
		result.add_simplex_unchecked(verts, 0.0, true);
		perm_found = prev_permutation(verts_mask).found;
	}
	return result;
}

auto Filtration::is_filtration() const noexcept -> bool {
	for (const size_t d: std::views::iota(size_t{1}, static_cast<size_t>(state_->cur_dim) + 1)) {
		const auto& cur  = state_->storage_by_dim[d];
		const auto& prev = state_->storage_by_dim[d - 1].simplices;
		Index       id   = 0;
		for (const auto& s: cur.simplices) {
			for (const Index fid: facets_of(*state_, d, id++)) {
				if (prev[static_cast<size_t>(fid)].filt_value > s.filt_value) {
					return false;
				}
			}
		}
	}
	return true;
}

auto standard_simplex(const Index n) -> Filtration {
	if (n >= INVALID_IDX - 1) {
		throw invalid_argument("Too many vertices!");
	}
	return chalc::Filtration::complete_complex(n + 1, n);
}

}  // namespace chalc
