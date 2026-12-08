"""Tests for the geometric computations in chalc."""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np
import pytest

import chalc as ch

if TYPE_CHECKING:
	from collections.abc import Callable

# pyrefly: ignore [missing-import]
from .utils import assert_clique_complex

# equilateral triangle centred at origin
# plus a point at the origin
points = np.array(
	[
		[0, 0],
		[1, 0],
		[np.cos(2 / 3 * np.pi), np.sin(2 / 3 * np.pi)],
		[np.cos(4 / 3 * np.pi), np.sin(4 / 3 * np.pi)],
	],
).T
colours = (1, 0, 0, 0)
random_seed = 44


def _canonical_boundary_matrix(
	filtration: ch.filtration.Filtration,
) -> list[tuple[list[int], tuple[int, ...], float, list[int]]]:
	"""Replace arbitrary per-filtration simplex IDs with canonical vertex tuples."""
	return [
		(
			facets,
			tuple(filtration.get_simplex(len(facets) - 1 if facets else 0, label).vertices),
			filt_value,
			colours,
		)
		for facets, label, filt_value, colours in filtration.boundary_matrix()
	]


def test_delaunay_triangulation_deterministic() -> None:
	"""Test chromatic delaunay on a simple example."""
	filtration = ch.chromatic.delaunay(points, list(colours))
	assert_clique_complex(filtration, n=3, k=3, is_filtered=False, is_chromatic=True)
	assert filtration.get_simplex([0]).colours == [1]
	assert all(filtration.get_simplex([i]).colours == [0] for i in range(1, 4))
	assert all(sorted(filtration.get_simplex([0, i]).colours) == [0, 1] for i in range(1, 4))
	assert all(
		sorted(filtration.get_simplex([i, j]).colours) == [0]
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert all(
		sorted(filtration.get_simplex([0, i, j]).colours) == [0, 1]
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert sorted(filtration.get_simplex([1, 2, 3]).colours) == [0]
	assert sorted(filtration.get_simplex([0, 1, 2, 3]).colours) == [0, 1]


def test_delaunay_triangulation_degenerate() -> None:
	"""Test the Delaunay construction on degenerate examples."""
	points = np.array([[0, 0], [1, 0], [2, 0]]).T
	colours = [0, 0, 0]
	delaunay = ch.chromatic.delaunay(points, colours)
	assert delaunay.dimension == 1
	assert len(delaunay.simplices[1]) == 2

	points = np.array([[0, 0], [0, 1], [1, 0], [1, 2]]).T
	colours = [0, 0, 1, 1]
	delaunay = ch.chromatic.delaunay(points, colours)
	assert delaunay.dimension == 2
	assert len(delaunay.simplices[1]) == 5
	assert len(delaunay.simplices[2]) == 2


def test_chromatic_alpha_deterministic() -> None:
	"""Test chromatic alpha on a simple example."""
	filtration = ch.chromatic.alpha(points, list(colours))
	assert filtration.is_filtration()
	assert all(filtration.get_simplex([i]).filtration_value == 0 for i in range(4))
	assert all(
		math.isclose(filtration.get_simplex([0, i]).filtration_value, 0.5) for i in range(1, 4)
	)
	assert all(
		math.isclose(filtration.get_simplex([i, j]).filtration_value, np.sqrt(3) / 2)
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert all(
		math.isclose(filtration.get_simplex([0, i, j]).filtration_value, np.sqrt(3) / 2)
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert math.isclose(filtration.get_simplex([1, 2, 3]).filtration_value, 1)
	assert math.isclose(filtration.get_simplex([0, 1, 2, 3]).filtration_value, 1)


def test_chromatic_delcech_deterministic() -> None:
	"""Test chromatic Delaunay--Čech on a simple example."""
	filtration = ch.chromatic.delaunay_cech(points, list(colours))
	assert filtration.is_filtration()
	assert all(filtration.get_simplex([i]).filtration_value == 0 for i in range(4))
	assert all(
		math.isclose(filtration.get_simplex([0, i]).filtration_value, 0.5) for i in range(1, 4)
	)
	assert all(
		math.isclose(filtration.get_simplex([i, j]).filtration_value, np.sqrt(3) / 2)
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert all(
		math.isclose(filtration.get_simplex([0, i, j]).filtration_value, np.sqrt(3) / 2)
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert math.isclose(filtration.get_simplex([1, 2, 3]).filtration_value, 1)
	assert math.isclose(filtration.get_simplex([0, 1, 2, 3]).filtration_value, 1)


def test_chromatic_delaunay_rips_deterministic() -> None:
	"""Test chromatic delaunay_rips on a simple example."""
	filtration = ch.chromatic.delaunay_rips(points, list(colours))
	assert filtration.is_filtration()
	assert all(filtration.get_simplex([i]).filtration_value == 0 for i in range(4))
	assert all(
		math.isclose(filtration.get_simplex([0, i]).filtration_value, 0.5) for i in range(1, 4)
	)
	assert all(
		math.isclose(filtration.get_simplex([i, j]).filtration_value, np.sqrt(3) / 2)
		for i in range(1, 4)
		for j in range(i + 1, 4)
	)
	assert all(
		math.isclose(s.filtration_value, np.sqrt(3) / 2) for s in filtration.simplices[2].values()
	)
	assert math.isclose(filtration.get_simplex([0, 1, 2, 3]).filtration_value, np.sqrt(3) / 2)


def test_chromatic_delcech_random() -> None:
	"""Test the chromatic Delaunay--Čech filtration on random data.

	This tests for monotonicity in the filtration values,
	and for numerical instabilities.
	Both single-threaded and multi-threaded implementations are tested,
	and compared for equality.
	"""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2, 3]
	num_colours = [1, 2, 3]
	num_points = 200
	for d in dims:
		for s in num_colours:
			points = rng.uniform(size=(d, num_points))
			colours = rng.integers(0, s, size=num_points).tolist()
			filtration = ch.chromatic.delaunay_cech(
				points,
				colours,
				max_num_threads=1,
			)
			assert filtration.is_filtration()
			filtration_mt = ch.chromatic.delaunay_cech(
				points,
				colours,
				max_num_threads=None,
			)
			assert filtration_mt.is_filtration()
			assert _canonical_boundary_matrix(filtration) == _canonical_boundary_matrix(
				filtration_mt
			)


def test_chromatic_alpha_random() -> None:
	"""Test the chromatic alpha filtration on random data.

	This tests for monotonicity in the filtration values,
	and for numerical instabilities.
	Both single-threaded and multi-threaded implementations are tested,
	and compared for equality.
	"""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2, 3]
	num_colours = [1, 2, 3]
	num_points = 200
	for d in dims:
		for s in num_colours:
			points = rng.uniform(size=(d, num_points))
			colours = rng.integers(0, s, size=num_points).tolist()
			filtration_mt = ch.chromatic.alpha(
				points,
				colours,
				max_num_threads=None,
			)
			assert filtration_mt.is_filtration()
			filtration = ch.chromatic.alpha(
				points,
				colours,
				max_num_threads=1,
			)
			assert filtration.is_filtration()
			assert _canonical_boundary_matrix(filtration) == _canonical_boundary_matrix(
				filtration_mt
			)


def test_delrips_random() -> None:
	"""Test the chromatic Delaunay--Rips filtration on random data.

	This tests for monotonicity in the filtration values,
	and for numerical instabilities.
	Both single-threaded and multi-threaded implementations are tested,
	and compared for equality.
	"""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2, 3]
	num_colours = [1, 2, 3]
	for d in dims:
		for s in num_colours:
			points = rng.uniform(size=(d, 200))
			colours = rng.integers(0, s, size=200).tolist()
			filtration = ch.chromatic.delaunay_rips(
				points,
				colours,
				max_num_threads=1,
			)
			assert filtration.is_filtration()
			filtration_mt = ch.chromatic.delaunay_rips(
				points,
				colours,
				max_num_threads=None,
			)
			assert filtration_mt.is_filtration()
			assert _canonical_boundary_matrix(filtration) == _canonical_boundary_matrix(
				filtration_mt
			)


def test_delrips_vs_delcech_random() -> None:
	"""Test the equality of 1-skeletons of chromatic Delaunay--Rips
	and chromatic Delaunay-Čech filtrations."""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2]
	num_colours = [1, 2, 3]
	for d in dims:
		for s in num_colours:
			points = rng.uniform(size=(d, 200))
			colours = rng.integers(0, s, size=200).tolist()
			filtration_delrips = ch.chromatic.delaunay_rips(
				points,
				colours,
			)
			filtration_delcech = ch.chromatic.delaunay_cech(
				points,
				colours,
			)
			edge_verts = [edge.vertices for edge in filtration_delrips.simplices[1].values()]
			filtration_values_delrips = [
				filtration_delrips.get_simplex(verts).filtration_value for verts in edge_verts
			]
			filtration_values_delcech = [
				filtration_delcech.get_simplex(verts).filtration_value for verts in edge_verts
			]
			assert len(filtration_delrips.simplices[1]) == len(filtration_delcech.simplices[1])
			assert all(
				x == y
				for x, y in zip(filtration_values_delrips, filtration_values_delcech, strict=True)
			)


@pytest.mark.parametrize("method", ["alpha", "delaunay_cech", "delaunay_rips"])
@pytest.mark.parametrize("bad_threads", [0, -1])
def test_non_positive_max_num_threads_raises(method: str, bad_threads: int) -> None:
	"""max_num_threads must be None or a positive integer."""
	with pytest.raises(ValueError, match="positive"):
		getattr(ch.chromatic, method)(points, list(colours), max_num_threads=bad_threads)


@pytest.mark.gudhi
def test_alpha_delcech_homotopy_equivalent(
	bottleneck_distance: Callable[[np.ndarray, np.ndarray], float],
) -> None:
	"""Test that 6-packs from chromatic delcech and chromatic alpha filtrations are identical."""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2]
	num_colours = [2, 3]
	num_points = 500
	for dim in dims:
		for s in num_colours:
			points = rng.uniform(size=(dim, num_points))
			colours = rng.integers(0, s + 1, size=num_points).tolist()
			chromatic_delcech = ch.chromatic.delaunay_cech(points, colours)
			chromatic_alpha = ch.chromatic.alpha(points, colours)
			dgms_delcech = ch.morphisms.SubChromaticInclusion(chromatic_delcech, {0}).sixpack()
			dgms_alpha = ch.morphisms.SubChromaticInclusion(chromatic_alpha, {0}).sixpack()
			assert dgms_delcech.max_nonempty_degree() == dgms_alpha.max_nonempty_degree()
			dists = [
				bottleneck_distance(
					dgms_delcech.codomain.intervals(d),
					dgms_alpha.codomain.intervals(d),
				)
				for d in range(dgms_delcech.max_nonempty_degree() + 1)
			]
			assert math.isclose(max(dists), 0, abs_tol=1e-6)
