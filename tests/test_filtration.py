from itertools import combinations, pairwise

import numpy as np
import pytest

import chalc as ch

# pyrefly: ignore [missing-import]
from .utils import assert_clique_complex

random_seed = 44


def _canonical_boundary_matrix(
	filtration: ch.filtration.Filtration,
	max_dimension: int | None = None,
) -> list[tuple[list[int], tuple[int, ...], float, list[int]]]:
	"""Replace arbitrary per-filtration simplex IDs with canonical vertex tuples."""
	result = []
	for facets, label, filt_value, colours in filtration.boundary_matrix(max_dimension):
		dim = len(facets) - 1 if facets else 0
		verts = tuple(filtration.get_simplex(dim, label).vertices)
		result.append((facets, verts, filt_value, colours))
	return result


def test_standard_simplex() -> None:
	"""Test the construction of the standard simplex."""
	n = 3
	filtration = ch.filtration.standard_simplex(n)
	assert_clique_complex(filtration, n, n, is_filtered=False, is_chromatic=False)


def test_complete_complex() -> None:
	"""Test construction of a clique complex."""
	n = 5
	k = 3
	filtration = ch.filtration.complete_complex(n, k)
	assert_clique_complex(filtration, n - 1, k, is_filtered=False, is_chromatic=False)


def test_has_simplex_vertex_and_label_semantics() -> None:
	"""Verify has_simplex / __contains__ error vs False semantics."""
	filtration = ch.filtration.Filtration(5, 2)
	assert filtration.add_simplex([0, 2, 4], 1.5) is True
	assert filtration.add_simplex([0, 2, 4], 0.5) is False
	# Duplicate add_simplex must not overwrite existing filtration value.
	tri = filtration.get_simplex([0, 2, 4])
	assert tri.filtration_value == 1.5
	assert filtration.simplices[2][tri.label].filtration_value == 1.5

	# Membership checks (present and absent).
	assert [0, 2, 4] in filtration
	assert [4, 0, 2] in filtration
	assert [0, 2] in filtration
	assert [1, 3] not in filtration
	assert filtration.has_simplex(2, tri.label)
	assert not filtration.has_simplex(2, tri.label + 1)

	# Out-of-range / empty / too-long queries return False rather than raising.
	assert [] not in filtration
	assert [0, 1, 2, 3] not in filtration
	assert [0, 5] not in filtration
	assert [100] not in filtration
	assert not filtration.has_simplex(3, 0)
	assert not filtration.has_simplex(2, 999999)
	assert not filtration.has_simplex(0, 5)
	assert filtration.has_simplex(0, 4)

	# Negative vertices/dimensions and duplicate vertices still raise ValueError.
	with pytest.raises(ValueError, match="non-negative"):
		_ = [-1] in filtration
	with pytest.raises(ValueError, match="non-negative"):
		_ = [0, -2, 1] in filtration
	with pytest.raises(ValueError, match="repetitions"):
		_ = [0, 0] in filtration
	with pytest.raises(ValueError, match="repetitions"):
		_ = [10, 10] in filtration
	with pytest.raises(ValueError, match="non-negative"):
		filtration.has_simplex(-1, 0)


def test_minimal_filtration() -> None:
	"""Edge cases n=1, k=0 and n=2, k=1."""
	f1 = ch.filtration.Filtration(1, 0)
	assert [0] in f1
	assert f1.has_simplex(0, 0)
	assert not f1.has_simplex(0, 1)

	f2 = ch.filtration.Filtration(2, 1)
	assert f2.add_simplex([0, 1], 1.0)
	assert f2.has_simplex(1, 0)
	assert not f2.has_simplex(1, 1)


def test_boundary_matrix_insertion_order_independence() -> None:
	"""boundary_matrix ordering must be strictly independent of simplex insertion order."""
	rng = np.random.default_rng(random_seed)
	n, k = 8, 3
	simplices = list(combinations(range(n), k + 1))
	# Assign filtration values with deliberate ties so tie-breaking is heavily exercised.
	weights = {s: float(rng.integers(0, 4)) for s in simplices}

	f_asc = ch.filtration.Filtration(n, k)
	for s in simplices:
		f_asc.add_simplex(list(s), weights[s])
	f_asc.propagate_filt_values(k, upwards=False)

	f_rev = ch.filtration.Filtration(n, k)
	for s in reversed(simplices):
		f_rev.add_simplex(list(s), weights[s])
	f_rev.propagate_filt_values(k, upwards=False)

	shuffled = simplices.copy()
	rng.shuffle(shuffled)
	f_shuf = ch.filtration.Filtration(n, k)
	for s in shuffled:
		f_shuf.add_simplex(list(s), weights[s])
	f_shuf.propagate_filt_values(k, upwards=False)

	expected = _canonical_boundary_matrix(f_asc)
	assert _canonical_boundary_matrix(f_rev) == expected
	assert _canonical_boundary_matrix(f_shuf) == expected

	# Verify ties within (filt_value, dim) are strictly in lexicographic vertex order.
	for prev_col, cur_col in pairwise(expected):
		prev_key = (prev_col[2], len(prev_col[1]) - 1, prev_col[1])
		cur_key = (cur_col[2], len(cur_col[1]) - 1, cur_col[1])
		assert prev_key < cur_key


def test_high_dimension_beyond_128_bit_combinatorial_limit() -> None:
	"""Hash-trie supports (n, d) far beyond 64-bit and 128-bit combinatorial rank limits."""
	# C(20000, 11) ~ 5e39 > 2^128.
	n = 20_000
	d = 10
	filtration = ch.filtration.Filtration(n, d)
	verts = [0, 100, 500, 1234, 4321, 7777, 10000, 12345, 15000, 18000, 19999]
	assert filtration.add_simplex(verts, 2.5) is True
	assert verts in filtration
	assert list(reversed(verts)) in filtration
	assert filtration.dimension == d
	assert filtration.get_simplex(verts).vertices == verts
	assert filtration.get_simplex(verts).filtration_value == 2.5
	assert len(filtration.simplices[d]) == 1
	assert filtration.is_filtration()


def test_skeleton_retains_k_simplices_with_cofacets() -> None:
	"""k-skeleton should retain all simplices of dimension <= k, colours, and values."""
	filtration = ch.filtration.complete_complex(5, 3)
	for v in range(5):
		filtration.simplices[0][v].set_colour(v % 2)
		filtration.simplices[0][v].filtration_value = float(v)
	filtration.propagate_colours()
	filtration.propagate_filt_values(0, upwards=True)

	skel1 = filtration.skeleton(1)
	assert skel1.dimension == 1
	assert len(skel1.simplices[0]) == 5
	assert len(skel1.simplices[1]) == 10
	assert _canonical_boundary_matrix(skel1) == _canonical_boundary_matrix(filtration, 1)


def test_simplex_handle_survives_reallocation_and_parent_drop() -> None:
	"""Simplex handles remain valid across vector growth and parent Filtration drop."""
	filtration = ch.filtration.Filtration(50, 2)
	edge_handle = filtration.get_simplex([0])
	for i in range(1, 50):
		filtration.add_simplex([0, i], float(i))
	edge_handle.filtration_value = 0.25
	assert filtration.get_simplex([0]).filtration_value == 0.25

	# Drop parent filtration while keeping a Simplex handle alive.
	kept = filtration.get_simplex([0, 49])
	del filtration
	assert kept.vertices == [0, 49]
	assert kept.filtration_value == 49.0
	assert len(kept.facets) == 2


def test_propagate_down_from_zero_and_boundary_matrix_time_order() -> None:
	"""Verify downward propagation from 0 does not underflow and boundary_matrix sorts by time."""
	f = ch.filtration.Filtration(4, 2)
	f.add_simplex([0, 1, 2], 1.0)
	f.add_simplex([2, 3], 2.0)
	# Must be a safe no-op (previously underflowed uint32_t).
	f.propagate_filt_values(0, upwards=False)
	f.propagate_filt_values(1, upwards=False)

	# Edge [2, 3] has filt_value=2.0 while triangle [0, 1, 2] has filt_value=1.0,
	# so triangle [0, 1, 2] MUST appear before edge [2, 3] in boundary_matrix().
	bm_default = f.boundary_matrix()
	assert bm_default == f.boundary_matrix(None)
	with pytest.raises(ValueError, match="non-negative"):
		f.boundary_matrix(-1)
	verts_order = [
		tuple(f.get_simplex(len(facets) - 1 if facets else 0, label).vertices)
		for facets, label, _, _ in bm_default
	]
	assert verts_order.index((0, 1, 2)) < verts_order.index((2, 3))


def test_size_and_simplices_in_dimension() -> None:
	"""Verify size_in_dimension and simplices_in_dimension counts, order, errors, and lifetime."""
	filtration = ch.filtration.complete_complex(5, 2)
	filtration.simplices[0][0].set_colour(1)
	filtration.propagate_colours()

	for d in range(filtration.max_dimension + 2):
		assert filtration.size_in_dimension(d) == (
			len(filtration.simplices[d]) if d <= filtration.max_dimension else 0
		)
		iter_handles = list(filtration.simplices_in_dimension(d))
		dict_handles = (
			list(filtration.simplices[d].values()) if d <= filtration.max_dimension else []
		)
		assert len(iter_handles) == filtration.size_in_dimension(d)
		assert [(s.dimension, s.label, s.vertices, s.colours) for s in iter_handles] == [
			(s.dimension, s.label, s.vertices, s.colours) for s in dict_handles
		]

	# Dimensions above current dimension (even within max_dimension) yield empty iterators.
	sparse = ch.filtration.Filtration(4, 3)
	sparse.add_simplex([0, 1], 1.0)
	assert sparse.dimension == 1
	assert sparse.size_in_dimension(2) == 0
	assert sparse.size_in_dimension(4) == 0
	assert list(sparse.simplices_in_dimension(2)) == []
	assert list(sparse.simplices_in_dimension(5)) == []

	with pytest.raises(ValueError, match="non-negative"):
		filtration.size_in_dimension(-1)
	with pytest.raises(ValueError, match="non-negative"):
		filtration.simplices_in_dimension(-1)

	# Iterator and yielded handles keep the parent Filtration alive after del filtration.
	it = sparse.simplices_in_dimension(1)
	del sparse
	edges = list(it)
	assert len(edges) == 1
	assert edges[0].vertices == [0, 1]
	assert edges[0].filtration_value == 1.0
	assert len(edges[0].facets) == 2


def test_vertex_sequence_types_and_overflow() -> None:
	"""Verify py::sequence vertex inputs, overflow errors, and type rejection."""
	filtration = ch.filtration.Filtration(5, 2)
	assert filtration.add_simplex((0, 2, 4), 1.5) is True
	assert filtration.add_simplex(range(2), 0.5) is True
	assert filtration.add_simplex(np.array([1, 3], dtype=np.uint8), 0.75) is True  # pyrefly: ignore [bad-argument-type]

	assert (4, 0, 2) in filtration
	assert range(2) in filtration
	assert [np.int64(3), np.uint8(1)] in filtration
	assert np.array([3, 1], dtype=np.int64) in filtration  # pyrefly: ignore [unsupported-operation]
	assert filtration.has_simplex((0, 2))
	assert filtration.get_simplex((2, 0, 4)).filtration_value == 1.5
	assert filtration.get_simplex(np.array([1, 3], dtype=np.uint8)).filtration_value == 0.75  # pyrefly: ignore [bad-argument-type]

	# Integer overflow beyond int64_t raises OverflowError.
	for huge in [2**63, 2**100, -(2**63) - 1, -(2**100)]:
		with pytest.raises(OverflowError):
			filtration.add_simplex([huge], 0.0)
		with pytest.raises(OverflowError):
			filtration.get_simplex([huge])
		with pytest.raises(OverflowError):
			filtration.has_simplex([huge])
		with pytest.raises(OverflowError):
			_ = [huge] in filtration

	# Strings, bytes, and non-integer elements raise TypeError.
	for bad in ["01", b"01", bytearray(b"01"), [1.5], ["0"], [None]]:
		with pytest.raises(TypeError):
			filtration.add_simplex(bad, 0.0)  # pyrefly: ignore [bad-argument-type]
		with pytest.raises(TypeError):
			filtration.get_simplex(bad)  # pyrefly: ignore [bad-argument-type]
		with pytest.raises(TypeError):
			filtration.has_simplex(bad)  # pyrefly: ignore [bad-argument-type]
		with pytest.raises(TypeError):
			_ = bad in filtration  # pyrefly: ignore [unsupported-operation]
