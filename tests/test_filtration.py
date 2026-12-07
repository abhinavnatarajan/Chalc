from itertools import combinations

import pytest

import chalc as ch

# pyrefly: ignore [missing-import]
from .utils import assert_clique_complex

random_seed = 44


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


def test_lex_label_matches_combinations() -> None:
	"""Verify O(d) hockey-stick lex_label matches lexicographic combination ranks."""
	n = 12
	k = 4
	filtration = ch.filtration.Filtration(n, k)
	for dim in range(k + 1):
		for expected_label, verts in enumerate(combinations(range(n), dim + 1)):
			assert filtration.get_label_from_vertex_labels(list(verts)) == expected_label
			assert filtration.get_label_from_vertex_labels(list(reversed(verts))) == expected_label


def test_has_simplex_vertex_and_label_semantics() -> None:
	"""Verify has_simplex / __contains__ error vs False semantics."""
	filtration = ch.filtration.Filtration(5, 2)
	assert filtration.add_simplex([0, 2, 4], 1.5) is True
	assert filtration.add_simplex([0, 2, 4], 0.5) is False
	# Duplicate add_simplex must not overwrite existing filtration value.
	tri_label = filtration.get_label_from_vertex_labels([0, 2, 4])
	assert filtration.simplices[2][tri_label].filtration_value == 1.5

	# Membership checks (present and absent).
	assert [0, 2, 4] in filtration
	assert [4, 0, 2] in filtration
	assert [0, 2] in filtration
	assert [1, 3] not in filtration
	assert filtration.has_simplex(2, tri_label)
	assert not filtration.has_simplex(1, filtration.get_label_from_vertex_labels([1, 3]))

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


def test_minimal_filtration_binomial_table() -> None:
	"""Edge case n=1, k=0 and n=2, k=1 exercise BinomialCoeffTable i=1 (j_max=0)."""
	f1 = ch.filtration.Filtration(1, 0)
	assert [0] in f1
	assert f1.has_simplex(0, 0)
	assert not f1.has_simplex(0, 1)

	f2 = ch.filtration.Filtration(2, 1)
	assert f2.add_simplex([0, 1], 1.0)
	assert f2.has_simplex(1, 0)
	assert not f2.has_simplex(1, 1)
