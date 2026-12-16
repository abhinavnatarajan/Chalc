#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chalc/filtration/filtration.h>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <utility>

namespace {
using std::copy;
using std::countr_zero;
using std::invalid_argument;
using std::max;
using std::min;
using std::out_of_range;
using std::pair;
using std::popcount;
using std::ranges::adjacent_find;
using std::ranges::sort;
using std::runtime_error;
using std::span;
using std::tuple;
using std::vector;
using std::views::iota;

// Compute binomial coefficient C(n, r) checking that the result fits strictly below INVALID_IDX.
// Safe against intermediate uint64_t overflow: since c < 2^32 - 1 and n < 2^32 - 1 before each
// multiplication step (enforced by Filtration's num_vertices < INVALID_IDX and the loop guard),
// c * (n - r + i) < (2^32 - 1)^2 < 2^64 fits in size_t when sizeof(size_t) >= 8.
auto checked_binomial_count(const chalc::Index n, size_t r) -> size_t {
	const auto n_sz = static_cast<size_t>(n);
	if (r > n_sz) {
		return 0;
	}
	r        = min(r, n_sz - r);
	size_t c = 1;
	for (const size_t i: iota(size_t{1}, r + 1)) {
		c = (c * (n_sz - r + i)) / i;
		if (c >= static_cast<size_t>(chalc::INVALID_IDX)) {
			throw runtime_error("Number of simplices in dimension exceeds uint32_t capacity.");
		}
	}
	return c;
}
}  // namespace

namespace chalc {

auto Filtration::colours_to_vector(Colours mask) -> vector<Colour> {
	vector<Colour> result;
	result.reserve(static_cast<size_t>(popcount(mask)));
	while (mask != 0U) {
		result.push_back(static_cast<Colour>(countr_zero(mask)));
		mask = static_cast<Colours>(mask & static_cast<Colours>(mask - 1U));
	}
	return result;
}

void Filtration::vertex_idxs_into(const Index dim, Index idx, std::span<Index> out) const noexcept {
	// Walk parent_idx links backward from dim down to 0, filling `out` right-to-left
	// in ascending vertex order without recursion or heap allocation.
	for (Index d = dim; d > 0; --d) {
		const auto& link =
			storage_by_dim_[static_cast<size_t>(d)].trie_links[static_cast<size_t>(idx)];
		out[static_cast<size_t>(d)] = link.max_vertex;
		idx                         = link.parent_idx;
	}
	out[0] = storage_by_dim_[0].trie_links[static_cast<size_t>(idx)].max_vertex;
}

auto Filtration::vertex_idxs_at(const Index dim, const Index idx) const -> vector<Index> {
	vector<Index> result(static_cast<size_t>(dim) + 1);
	vertex_idxs_into(dim, idx, result);
	return result;
}

auto Filtration::Simplex::vertex_labels() const -> vector<Index> {
	return filt_->vertex_idxs_at(dim_, idx_);
}

auto Filtration::Simplex::facet_idxs() const -> vector<Index> {
	if (dim_ == 0) {
		return {};
	}
	const auto facets = filt_->facets_of(static_cast<size_t>(dim_), idx_);
	return {facets.begin(), facets.end()};
}

auto Filtration::Simplex::facets() const -> vector<Simplex> {
	if (dim_ == 0) {
		return {};
	}
	const auto      facet_ids = filt_->facets_of(static_cast<size_t>(dim_), idx_);
	vector<Simplex> result;
	result.reserve(facet_ids.size());
	for (const Index fid: facet_ids) {
		result.push_back(filt_->simplex_unchecked(dim_ - 1, fid));
	}
	return result;
}

auto Filtration::Simplex::colours() const -> vector<Colour> {
	return Filtration::colours_to_vector(
		filt_->storage_by_dim_[static_cast<size_t>(dim_)].colours[idx_]
	);
}

Filtration::Filtration(const Index num_vertices, const Index max_dimension) {
	if (num_vertices == 0 || max_dimension >= num_vertices) {
		throw invalid_argument("Dimension must be less than number of points.");
	}
	if (num_vertices == INVALID_IDX) {
		throw runtime_error("Number of vertices exceeds uint32_t capacity.");
	}
	num_vertices_  = num_vertices;
	max_dimension_ = max_dimension;
	cur_dim_       = 0;
	storage_by_dim_.resize(static_cast<size_t>(max_dimension) + 1);

	auto& dim0 = storage_by_dim_[0];
	dim0.filt_values.assign(static_cast<size_t>(num_vertices), 0.0);
	dim0.colours.assign(static_cast<size_t>(num_vertices), static_cast<Colours>(1U << 0U));
	dim0.first_cofacet.assign(static_cast<size_t>(num_vertices), INVALID_NODE);
	dim0.trie_links.reserve(static_cast<size_t>(num_vertices));
	for (const Index vertex_id: iota(Index{0}, num_vertices)) {
		// Safe: num_vertices < INVALID_IDX was checked above.
		dim0.trie_links.push_back(TrieLink{.parent_idx = INVALID_IDX, .max_vertex = vertex_id});
	}
	total_simplices_ = static_cast<size_t>(num_vertices);
}

void Filtration::reserve_dim(const Index dim, const size_t count) {
	if (dim > max_dimension_) {
		return;
	}
	auto& storage = storage_by_dim_[static_cast<size_t>(dim)];
	storage.filt_values.reserve(count);
	storage.colours.reserve(count);
	storage.trie_links.reserve(count);
	storage.first_cofacet.reserve(count);
	if (dim >= 1) {
		storage.facet_idxs.reserve(count * (static_cast<size_t>(dim) + 1));
		storage.trie_map.reserve(count);
	}
}

auto Filtration::skeleton(const Index k) const -> Filtration {
	if (k >= num_vertices_) {
		throw invalid_argument("Dimension must be less than number of points.");
	}
	// Direct-copy retained per-dimension arenas (0 .. min(cur_dim_, k)) rather than
	// re-inserting simplex by simplex. Facet IDs only reference dimension d - 1, so
	// they remain valid verbatim; only the top retained dimension loses its cofacets.
	Filtration ret;
	ret.num_vertices_    = num_vertices_;
	ret.max_dimension_   = k;
	const Index copy_dim = min(cur_dim_, k);
	ret.cur_dim_         = copy_dim;
	ret.storage_by_dim_.resize(static_cast<size_t>(k) + 1);

	size_t total = 0;
	for (const size_t d: iota(size_t{0}, static_cast<size_t>(copy_dim) + 1)) {
		const auto& src = storage_by_dim_[d];
		auto&       dst = ret.storage_by_dim_[d];
		dst.filt_values = src.filt_values;
		dst.colours     = src.colours;
		dst.trie_links  = src.trie_links;
		dst.facet_idxs  = src.facet_idxs;
		dst.trie_map    = src.trie_map;
		if (d < static_cast<size_t>(copy_dim)) {
			dst.first_cofacet = src.first_cofacet;
			dst.cofacet_pool  = src.cofacet_pool;
		} else {
			// Highest retained dimension has no cofacets in the k-skeleton.
			dst.first_cofacet.assign(src.first_cofacet.size(), INVALID_NODE);
		}
		total += dst.filt_values.size();
	}
	ret.total_simplices_ = total;
	return ret;
}

auto Filtration::validated_vertex_sequence(const vector<Index>& verts) const -> vector<Index> {
	if (verts.empty()) {
		throw invalid_argument("Vertex sequence cannot be empty.");
	}
	if (verts.size() - 1 > static_cast<size_t>(max_dimension_)) {
		throw invalid_argument("Vertex sequence is too long.");
	}
	vector<Index> verts_sorted(verts);
	sort(verts_sorted);
	if (verts_sorted.back() >= num_vertices_ ||
	    adjacent_find(verts_sorted) != verts_sorted.cend()) {
		throw invalid_argument(
			"Vertex sequence must be a subset of {0, ..., num_verts-1} without repetitions."
		);
	}
	return verts_sorted;
}

auto Filtration::find_simplex_sorted_unchecked(const span<const Index> verts) const noexcept
	-> Index {
	assert(!verts.empty());
	assert(verts.size() - 1 <= static_cast<size_t>(max_dimension_));
	assert(is_sorted(verts));
	assert(adjacent_find(verts) == verts.end());
	assert(verts.back() < num_vertices_);
	// Safe: verts are validated to be in [0, num_vertices_ - 1] and num_vertices_ < INVALID_IDX.
	Index idx = verts[0];
	for (const size_t d: iota(size_t{1}, verts.size())) {
		const auto& map = storage_by_dim_[d].trie_map;
		const auto  it  = map.find(pack_trie_key(idx, verts[d]));
		if (it == map.end()) {
			return INVALID_IDX;
		}
		idx = it->second;
	}
	return idx;
}

auto Filtration::has_simplex(const Index dim, const Index simplex_idx) const -> bool {
	if (dim > max_dimension_) {
		return false;
	}
	return static_cast<size_t>(simplex_idx) <
	       storage_by_dim_[static_cast<size_t>(dim)].filt_values.size();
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
	if (verts_sorted.size() - 1 > static_cast<size_t>(max_dimension_) ||
	    verts_sorted.back() >= num_vertices_) {
		return false;
	}
	return find_simplex_sorted_unchecked(verts_sorted) != INVALID_IDX;
}

auto Filtration::get_simplex(const Index dim, const Index idx) -> Filtration::Simplex {
	if (dim > max_dimension_ ||
	    static_cast<size_t>(idx) >= storage_by_dim_[static_cast<size_t>(dim)].filt_values.size()) {
		throw out_of_range("Simplex (dim, idx) out of range.");
	}
	return simplex_unchecked(dim, idx);
}

auto Filtration::get_simplex(const vector<Index>& verts) -> Filtration::Simplex {
	auto        verts_sorted = validated_vertex_sequence(verts);
	const Index idx          = find_simplex_sorted_unchecked(verts_sorted);
	if (idx == INVALID_IDX) {
		throw out_of_range("Simplex not found in filtration.");
	}
	return simplex_unchecked(static_cast<Index>(verts_sorted.size() - 1), idx);
}

auto Filtration::add_simplex_unchecked(
	const span<const Index> verts,
	const Value             filt_value,
	const bool              update_existing
) -> pair<Index, bool> {
	assert(!verts.empty());
	assert(verts.size() - 1 <= static_cast<size_t>(max_dimension_));
	assert(is_sorted(verts));
	assert(adjacent_find(verts) == verts.end());
	assert(verts.back() < num_vertices_);
	const auto dim = static_cast<Index>(verts.size() - 1);
	if (dim == 0) {
		// Safe: vertex indices are in [0, num_vertices_ - 1] < INVALID_IDX.
		const Index idx = verts[0];
		if (update_existing) {
			Value& val = storage_by_dim_[0].filt_values[static_cast<size_t>(idx)];
			val        = min(max(filt_value, 0.0), val);
		}
		return {idx, false};
	}

	// Walk the hash-trie along sorted prefixes (v_0), (v_0, v_1), ..., (v_0, ..., v_d).
	const Index existing = find_simplex_sorted_unchecked(verts);
	if (existing != INVALID_IDX) {
		if (update_existing) {
			Value& val = storage_by_dim_[static_cast<size_t>(dim)]
			                 .filt_values[static_cast<size_t>(existing)];
			val        = min(max(filt_value, 0.0), val);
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

	if (static_cast<size_t>(dim) > STACK_CAP) {
		facet_verts_heap.resize(static_cast<size_t>(dim));
	}
	if (verts.size() > STACK_CAP) {
		facet_idxs_heap.resize(verts.size());
	}

	const span<Index> facet_verts =
		facet_verts_heap.empty() ? span<Index>{facet_verts_stack}.first(static_cast<size_t>(dim))
		                         : span<Index>{facet_verts_heap};
	const span<Index> facet_ids = facet_idxs_heap.empty()
	                                  ? span<Index>{facet_idxs_stack}.first(verts.size())
	                                  : span<Index>{facet_idxs_heap};
	for (const size_t i: iota(size_t{0}, verts.size())) {
		const auto out_it =
			copy(verts.begin(), verts.begin() + static_cast<ptrdiff_t>(i), facet_verts.begin());
		copy(verts.begin() + static_cast<ptrdiff_t>(i + 1), verts.end(), out_it);
		facet_ids[i] = add_simplex_unchecked(facet_verts, filt_value, true).first;
	}

	auto& cur_storage  = storage_by_dim_[static_cast<size_t>(dim)];
	auto& prev_storage = storage_by_dim_[static_cast<size_t>(dim - 1)];
	if (cur_storage.filt_values.size() >= static_cast<size_t>(INVALID_IDX)) {
		throw runtime_error("Number of simplices in dimension exceeds uint32_t capacity.");
	}
	const auto  new_id     = static_cast<Index>(cur_storage.filt_values.size());
	const Index parent_id  = facet_ids.back();  // Face omitting verts.back()
	const Index max_vertex = verts.back();

	Colours colours = 0;
	for (const size_t i: iota(size_t{0}, verts.size())) {
		const auto fid_sz  = static_cast<size_t>(facet_ids[i]);
		colours           |= prev_storage.colours[fid_sz];
		// Link cofacet into facet's intrusive singly-linked list, storing verts[i] as ext_vertex.
		if (prev_storage.cofacet_pool.size() == INVALID_NODE) {
			throw runtime_error("Cofacet pool exceeds size_t capacity.");
		}
		const size_t node_idx = prev_storage.cofacet_pool.size();
		prev_storage.cofacet_pool.push_back(
			CofacetNode{
				.storage_idx = new_id,
				.ext_vertex  = verts[i],
				.next        = prev_storage.first_cofacet[fid_sz],
			}
		);
		prev_storage.first_cofacet[fid_sz] = node_idx;
	}

	cur_storage.filt_values.push_back(filt_value);
	cur_storage.colours.push_back(colours);
	cur_storage.trie_links.push_back(TrieLink{.parent_idx = parent_id, .max_vertex = max_vertex});
	cur_storage.first_cofacet.push_back(INVALID_NODE);
	cur_storage.facet_idxs.insert(cur_storage.facet_idxs.end(), facet_ids.begin(), facet_ids.end());
	cur_storage.trie_map.emplace(pack_trie_key(parent_id, max_vertex), new_id);
	total_simplices_++;
	cur_dim_ = max(cur_dim_, dim);
	return {new_id, true};
}

auto Filtration::add_simplex_sorted_unchecked(
	const span<const Index> verts,
	const Value             filt_value,
	const bool              update_existing
) -> pair<Index, bool> {
	return add_simplex_unchecked(verts, filt_value, update_existing);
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
	     iota(static_cast<size_t>(start_dim) + 1, static_cast<size_t>(cur_dim_) + 1)) {
		auto&       cur_values  = storage_by_dim_[p].filt_values;
		const auto& prev_values = storage_by_dim_[p - 1].filt_values;
		const auto  count       = static_cast<Index>(cur_values.size());
		for (const Index simplex_idx: iota(Index{0}, count)) {
			const auto facets  = facets_of(p, simplex_idx);
			Value      max_val = prev_values[static_cast<size_t>(facets[0])];
			for (const Index fid: facets.subspan(1)) {
				max_val = max(max_val, prev_values[static_cast<size_t>(fid)]);
			}
			cur_values[static_cast<size_t>(simplex_idx)] = max_val;
		}
	}
}

void Filtration::propagate_filt_values_down(const Index start_dim) noexcept {
	// Guard against unsigned underflow when min(start_dim, cur_dim_) <= 1 (no dims in [1, min -
	// 1]).
	const Index top_dim = min(start_dim, cur_dim_);
	if (top_dim <= 1) {
		return;
	}
	for (size_t p = static_cast<size_t>(top_dim) - 1; p >= 1; --p) {
		auto&       cur_dim_storage = storage_by_dim_[p];
		const auto& next_dim_values = storage_by_dim_[p + 1].filt_values;
		const auto& cofacet_pool    = cur_dim_storage.cofacet_pool;
		const auto& first_cofacet   = cur_dim_storage.first_cofacet;
		auto&       cur_values      = cur_dim_storage.filt_values;
		for (const size_t simplex_idx: iota(size_t{0}, cur_values.size())) {
			size_t cofacet_node = first_cofacet[simplex_idx];
			if (cofacet_node == INVALID_NODE) {
				continue;
			}
			const auto& first_entry = cofacet_pool[cofacet_node];
			Value       min_val     = next_dim_values[static_cast<size_t>(first_entry.storage_idx)];
			cofacet_node            = first_entry.next;
			while (cofacet_node != INVALID_NODE) {
				const auto& entry = cofacet_pool[cofacet_node];
				min_val = min(min_val, next_dim_values[static_cast<size_t>(entry.storage_idx)]);
				cofacet_node = entry.next;
			}
			cur_values[simplex_idx] = min_val;
		}
	}
}

void Filtration::propagate_filt_values_down(const Index dim, const Index idx) {
	if (dim <= 1 || dim > cur_dim_) {
		return;
	}
	const Value target_val =
		storage_by_dim_[static_cast<size_t>(dim)].filt_values[static_cast<size_t>(idx)];

	// Propagate target_val downward breadth-first, processing one dimension at a time for
	// cache locality over storage_by_dim_[p - 1].filt_values. Because every lowered face is
	// clamped to the same target_val, testing (facet_val > target_val) guarantees that a
	// shared face is lowered and enqueued into next_level at most once without an extra
	// visited set.
	vector<Index> current_level{idx};
	vector<Index> next_level;
	for (auto p = static_cast<size_t>(dim); p >= 2 && !current_level.empty(); --p) {
		auto& lower_values = storage_by_dim_[p - 1].filt_values;
		next_level.clear();
		for (const Index parent_idx: current_level) {
			for (const Index facet_idx: facets_of(p, parent_idx)) {
				Value& facet_val = lower_values[static_cast<size_t>(facet_idx)];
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
	for (const size_t d: iota(size_t{1}, static_cast<size_t>(cur_dim_) + 1)) {
		auto&       cur_colours  = storage_by_dim_[d].colours;
		const auto& prev_colours = storage_by_dim_[d - 1].colours;
		const auto  count        = static_cast<Index>(cur_colours.size());
		for (const Index simplex_idx: iota(Index{0}, count)) {
			Colours mask = 0;
			for (const Index fid: facets_of(d, simplex_idx)) {
				mask |= prev_colours[static_cast<size_t>(fid)];
			}
			cur_colours[static_cast<size_t>(simplex_idx)] = mask;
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

auto Filtration::simplices_begin() -> Filtration::SimplicesIterator {
	return SimplicesIterator(this, 0, 0);
}

auto Filtration::simplices_end() -> Filtration::SimplicesIterator {
	return SimplicesIterator(this, cur_dim_ + 1, 0);
}

auto Filtration::simplices_begin(const Index start_dim, const Index end_dim)
	-> Filtration::SimplicesIterator {
	return SimplicesIterator(this, start_dim, 0, end_dim);
}

auto Filtration::simplices_end(const Index end_dim) -> Filtration::SimplicesIterator {
	const Index clamped_end = min(end_dim, cur_dim_);
	return SimplicesIterator(this, clamped_end + 1, 0, clamped_end);
}

auto Filtration::boundary_matrix(std::optional<Index> max_dimension) const
	-> vector<tuple<vector<size_t>, Index, Value, vector<Colour>>> {
	const Index maxdim        = min(max_dimension.value_or(cur_dim_), cur_dim_);
	size_t      length_return = 0;
	if (maxdim == cur_dim_) {
		length_return = total_simplices_;
	} else if (maxdim == 0) {
		length_return = static_cast<size_t>(num_vertices_);
	} else {
		for (const auto& storage: span(storage_by_dim_).first(static_cast<size_t>(maxdim) + 1)) {
			length_return += storage.filt_values.size();
		}
	}

	// Compute exact bottom-up lexicographic vertex rank within each dimension so that
	// boundary_matrix output order is strictly deterministic and identical regardless
	// of simplex insertion order.
	// Proof: for a d-simplex (v_0, ..., v_{d-1}, v_d), its lexicographic order is
	// strictly determined by (lex_rank[d - 1][parent_idx], max_vertex).
	vector<vector<Index>> lex_rank(static_cast<size_t>(maxdim) + 1);
	lex_rank[0].resize(static_cast<size_t>(num_vertices_));
	std::ranges::iota(lex_rank[0].begin(), lex_rank[0].end(), Index{0});

	vector<pair<size_t, Index>> dim_keys;
	for (const size_t p: std::views::iota(size_t{1}, static_cast<size_t>(maxdim) + 1)) {
		const auto& cur_links      = storage_by_dim_[p].trie_links;
		const auto& prev_dim_ranks = lex_rank[p - 1];
		dim_keys.clear();
		dim_keys.reserve(cur_links.size());
		Index idx = 0;
		for (const auto& link: cur_links) {
			dim_keys.emplace_back(
				pack_trie_key(
					prev_dim_ranks[static_cast<size_t>(link.parent_idx)],
					link.max_vertex
				),
				idx++
			);
		}
		sort(dim_keys, [](const auto& a, const auto& b) noexcept -> bool {
			return a.first < b.first;
		});
		auto& cur_dim_ranks = lex_rank[p];
		cur_dim_ranks.resize(cur_links.size());
		Index rank = 0;
		for (const auto& [key, simplex_id]: dim_keys) {
			cur_dim_ranks[static_cast<size_t>(simplex_id)] = rank++;
		}
	}

	struct SortEntry {
		Value filt_value;
		Index dim;
		Index lex_rank;
		Index idx;
	};

	vector<SortEntry> sorted;
	sorted.reserve(length_return);
	for (const size_t p: std::views::iota(size_t{0}, static_cast<size_t>(maxdim) + 1)) {
		const auto& values = storage_by_dim_[p].filt_values;
		const auto& ranks  = lex_rank[p];
		Index       idx    = 0;
		for (const Value val: values) {
			sorted.push_back(
				SortEntry{
					.filt_value = val,
					.dim        = static_cast<Index>(p),
					.lex_rank   = ranks[static_cast<size_t>(idx)],
					.idx        = idx,
				}
			);
			++idx;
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
		sorted_pos[p].resize(storage_by_dim_[p].filt_values.size());
	}

	vector<tuple<vector<size_t>, Index, Value, vector<Colour>>> result;
	result.reserve(length_return);
	size_t sorted_idx = 0;
	for (const auto& entry: sorted) {
		const auto dim       = static_cast<size_t>(entry.dim);
		const auto idx       = static_cast<size_t>(entry.idx);
		sorted_pos[dim][idx] = sorted_idx++;

		vector<size_t> facet_idxs;
		if (dim > 0) {
			const auto& prev_pos = sorted_pos[dim - 1];
			facet_idxs.reserve(dim + 1);
			for (const Index fid: facets_of(dim, entry.idx)) {
				facet_idxs.push_back(prev_pos[static_cast<size_t>(fid)]);
			}
			sort(facet_idxs);
		}

		const auto& dim_storage = storage_by_dim_[dim];
		result.emplace_back(
			std::move(facet_idxs),
			entry.idx,
			dim_storage.filt_values[idx],
			colours_to_vector(dim_storage.colours[idx])
		);
	}
	return result;
}

auto Filtration::complete_complex(const Index n, const Index k) -> Filtration {
	if (n == 0 || k >= n) {
		throw invalid_argument("k must satisfy 0 <= k < n");
	}
	Filtration result(n, k);
	if (k == 0) {
		return result;
	}

	constexpr auto default_colour = static_cast<Colours>(1U << 0U);
	vector<Index>  verts;
	vector<Index>  facet_verts;
	vector<Index>  facet_ids;

	// Build bottom-up dimension by dimension so every facet already exists in dim - 1,
	// avoiding recursive lookups and pre-reserving all arenas and hash-maps exactly once.
	for (const size_t d: iota(size_t{1}, static_cast<size_t>(k) + 1)) {
		const size_t count        = checked_binomial_count(n, d + 1);
		auto&        cur_storage  = result.storage_by_dim_[d];
		auto&        prev_storage = result.storage_by_dim_[d - 1];
		if (count > (INVALID_NODE - prev_storage.cofacet_pool.size()) / (d + 1)) {
			throw runtime_error("Cofacet pool exceeds size_t capacity.");
		}
		result.reserve_dim(static_cast<Index>(d), count);
		prev_storage.cofacet_pool.reserve(prev_storage.cofacet_pool.size() + (count * (d + 1)));

		verts.resize(d + 1);
		std::ranges::iota(verts.begin(), verts.end(), Index{0});
		facet_verts.resize(d);
		facet_ids.resize(d + 1);

		while (true) {
			if (d == 1) {
				facet_ids[0] = verts[1];
				facet_ids[1] = verts[0];
			} else {
				for (const size_t i: iota(size_t{0}, d + 1)) {
					const auto out_it = copy(
						verts.begin(),
						verts.begin() + static_cast<ptrdiff_t>(i),
						facet_verts.begin()
					);
					copy(verts.begin() + static_cast<ptrdiff_t>(i + 1), verts.end(), out_it);
					facet_ids[i] = result.find_simplex_sorted_unchecked(facet_verts);
				}
			}

			const auto  new_idx    = static_cast<Index>(cur_storage.filt_values.size());
			const Index parent_idx = facet_ids.back();
			const Index max_vertex = verts.back();

			for (const size_t i: iota(size_t{0}, d + 1)) {
				const auto   fid_sz   = static_cast<size_t>(facet_ids[i]);
				const size_t node_idx = prev_storage.cofacet_pool.size();
				prev_storage.cofacet_pool.push_back(
					CofacetNode{
						.storage_idx = new_idx,
						.ext_vertex  = verts[i],
						.next        = prev_storage.first_cofacet[fid_sz],
					}
				);
				prev_storage.first_cofacet[fid_sz] = node_idx;
			}

			cur_storage.filt_values.push_back(0.0);
			cur_storage.colours.push_back(default_colour);
			cur_storage.trie_links.push_back(
				TrieLink{.parent_idx = parent_idx, .max_vertex = max_vertex}
			);
			cur_storage.first_cofacet.push_back(INVALID_NODE);
			cur_storage.facet_idxs
				.insert(cur_storage.facet_idxs.end(), facet_ids.begin(), facet_ids.end());
			cur_storage.trie_map.emplace(pack_trie_key(parent_idx, max_vertex), new_idx);

			// Advance `verts` to next (d + 1)-subset in lexicographic order.
			size_t idx = d + 1;
			while (idx > 0 &&
			       static_cast<size_t>(verts[idx - 1]) == static_cast<size_t>(n) - (d + 2 - idx)) {
				--idx;
			}
			if (idx == 0) {
				break;
			}
			++verts[idx - 1];
			for (const size_t j: iota(idx, d + 1)) {
				verts[j] = verts[j - 1] + 1;
			}
		}

		result.total_simplices_ += count;
		result.cur_dim_          = static_cast<Index>(d);
	}
	return result;
}

auto Filtration::is_filtration() const noexcept -> bool {
	for (const size_t d: std::views::iota(size_t{1}, static_cast<size_t>(cur_dim_) + 1)) {
		const auto& cur_values  = storage_by_dim_[d].filt_values;
		const auto& prev_values = storage_by_dim_[d - 1].filt_values;
		const auto  count       = static_cast<Index>(cur_values.size());
		for (const Index id: iota(Index{0}, count)) {
			const Value cur_val = cur_values[static_cast<size_t>(id)];
			for (const Index fid: facets_of(d, id)) {
				if (prev_values[static_cast<size_t>(fid)] > cur_val) {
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
