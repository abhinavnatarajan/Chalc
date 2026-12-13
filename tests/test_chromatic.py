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
				exact_precision=True,
			)
			assert filtration.is_filtration()
			filtration_mt = ch.chromatic.delaunay_cech(
				points,
				colours,
				max_num_threads=None,
				exact_precision=True,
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
				exact_precision=True,
			)
			assert filtration_mt.is_filtration()
			filtration = ch.chromatic.alpha(
				points,
				colours,
				max_num_threads=1,
				exact_precision=True,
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
				exact_precision=True,
			)
			assert filtration.is_filtration()
			filtration_mt = ch.chromatic.delaunay_rips(
				points,
				colours,
				max_num_threads=None,
				exact_precision=True,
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


@pytest.mark.parametrize("method", ["alpha", "delaunay_cech", "delaunay_rips"])
def test_keyword_only_parameters(method: str) -> None:
	"""max_num_threads and exact_precision must be passed as keyword arguments."""
	fn = getattr(ch.chromatic, method)
	colours_arr = np.array(colours, dtype=np.uint8)
	with pytest.raises(TypeError):
		fn(points, list(colours), 1)
	with pytest.raises(TypeError):
		fn(points, colours_arr, 1)
	with pytest.raises(TypeError):
		fn(points, list(colours), None, False)  # noqa: FBT003
	with pytest.raises(TypeError):
		fn(points, colours_arr, None, False)  # noqa: FBT003


def _assert_filtrations_close(
	actual: ch.filtration.Filtration,
	expected: ch.filtration.Filtration,
	*,
	rel_tol: float = 1e-9,
	abs_tol: float = 1e-12,
) -> None:
	"""Assert that two filtrations have identical simplices and close filtration values."""
	assert actual.dimension == expected.dimension
	assert len(actual) == len(expected)
	for dim in range(expected.dimension + 1):
		assert len(actual.simplices[dim]) == len(expected.simplices[dim])
		for expected_simplex in expected.simplices[dim].values():
			actual_simplex = actual.get_simplex(expected_simplex.vertices)
			assert actual_simplex.colours == expected_simplex.colours
			assert math.isclose(
				actual_simplex.filtration_value,
				expected_simplex.filtration_value,
				rel_tol=rel_tol,
				abs_tol=abs_tol,
			), (
				f"Mismatch on simplex {expected_simplex.vertices}: "
				f"double={actual_simplex.filtration_value}, "
				f"exact={expected_simplex.filtration_value}"
			)


@pytest.mark.parametrize("method", ["alpha", "delaunay_cech", "delaunay_rips"])
def test_chromatic_double_deterministic(method: str) -> None:
	"""Test exact_precision=False on the deterministic equilateral-triangle example."""
	fn = getattr(ch.chromatic, method)
	exact = fn(points, list(colours), max_num_threads=1, exact_precision=True)
	default_filt = fn(points, list(colours))
	double_st = fn(points, list(colours), max_num_threads=1, exact_precision=False)
	double_mt = fn(points, list(colours), max_num_threads=None, exact_precision=False)
	assert double_st.is_filtration()
	assert double_mt.is_filtration()
	assert _canonical_boundary_matrix(default_filt) == _canonical_boundary_matrix(double_mt)
	assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
	_assert_filtrations_close(double_st, exact)


@pytest.mark.parametrize("method", ["delaunay_cech", "alpha", "delaunay_rips"])
def test_chromatic_double_random(method: str) -> None:
	"""Test exact_precision=False on random 1D/2D/3D multi-colour clouds.

	Verifies monotonicity, bitwise single- vs. multi-threaded determinism,
	and close agreement with exact_precision=True.
	"""
	fn = getattr(ch.chromatic, method)
	rng = np.random.default_rng(random_seed)
	for d in [1, 2, 3]:
		for s in [1, 2, 3]:
			pts = rng.uniform(size=(d, 150))
			cols = rng.integers(0, s, size=150).tolist()
			exact = fn(pts, cols, max_num_threads=None, exact_precision=True)
			double_st = fn(pts, cols, max_num_threads=1, exact_precision=False)
			double_mt = fn(pts, cols, max_num_threads=None, exact_precision=False)
			assert double_st.is_filtration()
			assert double_mt.is_filtration()
			assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
			_assert_filtrations_close(double_st, exact)


@pytest.mark.parametrize("method", ["delaunay_cech", "alpha", "delaunay_rips"])
def test_chromatic_double_far_from_origin(method: str) -> None:
	"""Test resistance to squared-norm cancellation when coordinates are shifted far from 0."""
	fn = getattr(ch.chromatic, method)
	rng = np.random.default_rng(random_seed + 1)
	for d in [2, 3]:
		shift = np.full((d, 1), 1e5)
		pts = rng.uniform(size=(d, 80)) + shift
		cols = rng.integers(0, 3, size=80).tolist()
		exact = fn(pts, cols, max_num_threads=1, exact_precision=True)
		double_st = fn(pts, cols, max_num_threads=1, exact_precision=False)
		double_mt = fn(pts, cols, max_num_threads=None, exact_precision=False)
		assert double_st.is_filtration()
		assert double_mt.is_filtration()
		assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
		_assert_filtrations_close(double_st, exact, rel_tol=1e-7, abs_tol=1e-9)

	# Near-right-angled triangle at large offset from ConstrainedMiniball/tests/degenerate_case2.cpp
	pts_deg = np.array(
		[
			[33635.41277951287, 33633.44454288007, 33618.487612377154],
			[8450.704467005053, 8429.796907602124, 8452.297801422084],
		]
	)
	cols_deg = [0, 0, 1]
	exact_deg = fn(pts_deg, cols_deg, max_num_threads=1, exact_precision=True)
	double_deg = fn(pts_deg, cols_deg, max_num_threads=1, exact_precision=False)
	assert double_deg.is_filtration()
	_assert_filtrations_close(double_deg, exact_deg, rel_tol=1e-9, abs_tol=1e-11)


@pytest.mark.parametrize("method", ["delaunay_cech", "alpha", "delaunay_rips"])
def test_chromatic_double_degenerate_grids_and_cospherical(method: str) -> None:
	"""Test exact fallback on co-spherical, regular-grid, and collinear point clouds."""
	fn = getattr(ch.chromatic, method)

	# 2D regular 4x4 grid (co-circular squares and right-angled triangles throughout).
	xs, ys = np.meshgrid(np.arange(4, dtype=float), np.arange(4, dtype=float))
	grid_2d = np.vstack([xs.ravel(), ys.ravel()])
	cols_2d = [(i + j) % 2 for i in range(4) for j in range(4)]

	# 3D regular 3x3x3 grid (co-spherical cubes with multi-face shared cofacets).
	x3, y3, z3 = np.meshgrid(
		np.arange(3, dtype=float), np.arange(3, dtype=float), np.arange(3, dtype=float)
	)
	grid_3d = np.vstack([x3.ravel(), y3.ravel(), z3.ravel()])
	cols_3d = [idx % 2 for idx in range(grid_3d.shape[1])]

	# Points on the unit circle in 2D.
	angles = np.linspace(0.0, 2.0 * np.pi, 10, endpoint=False)
	circle_2d = np.vstack([np.cos(angles), np.sin(angles)])
	cols_circle = [idx % 2 for idx in range(10)]

	for pts, cols in [(grid_2d, cols_2d), (grid_3d, cols_3d), (circle_2d, cols_circle)]:
		exact = fn(pts, cols, max_num_threads=1, exact_precision=True)
		double_st = fn(pts, cols, max_num_threads=1, exact_precision=False)
		double_mt = fn(pts, cols, max_num_threads=None, exact_precision=False)
		assert double_st.is_filtration()
		assert double_mt.is_filtration()
		assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
		_assert_filtrations_close(double_st, exact)


def test_delaunay_rips_double_extreme_scales() -> None:
	"""Test overflow/underflow fallback for extreme coordinate scales in delaunay_rips."""
	base = np.array([[0.0, 1.0, 0.3, 0.7], [0.0, 0.2, 1.1, 0.8]])
	cols = [0, 1, 0, 1]
	for scale in [1e-100, 1e100]:
		pts = base * scale
		exact = ch.chromatic.delaunay_rips(pts, cols, max_num_threads=1, exact_precision=True)
		double_st = ch.chromatic.delaunay_rips(pts, cols, max_num_threads=1, exact_precision=False)
		double_mt = ch.chromatic.delaunay_rips(
			pts, cols, max_num_threads=None, exact_precision=False
		)
		assert double_st.is_filtration()
		assert double_mt.is_filtration()
		assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
		_assert_filtrations_close(double_st, exact, rel_tol=1e-12, abs_tol=0.0)

	# Scale 1e200 overflows squaredNorm in double (1e400 > DBL_MAX); stableNorm fallback must
	# still produce finite, monotonic, accurate edge half-lengths.
	pts_huge = base * 1e200
	double_huge = ch.chromatic.delaunay_rips(
		pts_huge, cols, max_num_threads=1, exact_precision=False
	)
	assert double_huge.is_filtration()
	for edge in double_huge.simplices[1].values():
		v0, v1 = edge.vertices
		expected_len = 0.5 * float(np.linalg.norm(base[:, v0] - base[:, v1])) * 1e200
		assert math.isfinite(edge.filtration_value)
		assert math.isclose(edge.filtration_value, expected_len, rel_tol=1e-12)


@pytest.mark.gudhi
@pytest.mark.parametrize("exact_precision", [True, False])
def test_alpha_delcech_homotopy_equivalent(
	bottleneck_distance: Callable[[np.ndarray, np.ndarray], float],
	*,
	exact_precision: bool,
) -> None:
	"""Test that 6-packs from chromatic delcech and chromatic alpha filtrations are identical."""
	rng = np.random.default_rng(random_seed)
	dims = [1, 2]
	num_colours = [2, 3]
	num_points = 500
	for dim in dims:
		for s in num_colours:
			pts = rng.uniform(size=(dim, num_points))
			cols = rng.integers(0, s + 1, size=num_points).tolist()
			chromatic_delcech = ch.chromatic.delaunay_cech(
				pts, cols, exact_precision=exact_precision
			)
			chromatic_alpha = ch.chromatic.alpha(pts, cols, exact_precision=exact_precision)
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


@pytest.mark.parametrize("method", ["delaunay", "alpha", "delaunay_cech", "delaunay_rips"])
@pytest.mark.parametrize(
	"bad_colours",
	[
		[0, 16, 0, 1],
		[0, 20, 1, 0],
		np.array([0, 16, 0, 1], dtype=np.uint8),
		np.array([0, 20, 1, 0], dtype=np.int64),
	],
)
def test_invalid_colour_label_raises(method: str, bad_colours: list[int] | np.ndarray) -> None:
	"""Raw colour labels >= MaxColoursChromatic must raise ValueError across all builders."""
	fn = getattr(ch.chromatic, method)
	kwargs = {"parallel": False} if method == "delaunay" else {}
	with pytest.raises(ValueError, match="16"):
		fn(points, bad_colours, **kwargs)


@pytest.mark.parametrize("method", ["delaunay", "alpha", "delaunay_cech", "delaunay_rips"])
def test_uint8_colour_array_accepted(method: str) -> None:
	"""All chromatic builders accept contiguous and strided uint8 NumPy colour arrays."""
	fn = getattr(ch.chromatic, method)
	cols_u8 = np.array(colours, dtype=np.uint8)
	expected = _canonical_boundary_matrix(fn(points, list(colours)))
	assert _canonical_boundary_matrix(fn(points, cols_u8)) == expected
	strided_u8 = np.array(
		[colours[0], 99, colours[1], 99, colours[2], 99, colours[3], 99], dtype=np.uint8
	)[::2]
	assert _canonical_boundary_matrix(fn(points, strided_u8)) == expected


@pytest.mark.parametrize("method", ["delaunay", "alpha", "delaunay_cech", "delaunay_rips"])
@pytest.mark.parametrize("dup_colours", [[0, 0, 1], [0, 1, 1]])
def test_duplicate_spatial_coordinates_raise(method: str, dup_colours: list[int]) -> None:
	"""Duplicate spatial points must be rejected regardless of colour."""
	dup_pts = np.array([[0.0, 0.0, 1.0], [0.5, 0.5, 0.0]], dtype=np.float64)
	fn = getattr(ch.chromatic, method)
	with pytest.raises(ValueError, match="duplicate"):
		fn(dup_pts, dup_colours)


@pytest.mark.parametrize("method", ["delaunay", "alpha", "delaunay_cech", "delaunay_rips"])
@pytest.mark.parametrize("bad_val", [math.nan, math.inf, -math.inf])
def test_non_finite_coordinates_raise(method: str, bad_val: float) -> None:
	"""Non-finite spatial coordinates must be rejected across all builders."""
	bad_pts = np.array([[0.0, bad_val, 1.0], [0.0, 1.0, 0.0]], dtype=np.float64)
	fn = getattr(ch.chromatic, method)
	with pytest.raises(ValueError, match="finite"):
		fn(bad_pts, [0, 0, 1])


@pytest.mark.parametrize("exact_precision", [False, True])
@pytest.mark.parametrize("max_num_threads", [1, None])
def test_intersect_with_cech_matches_delaunay_cech_and_custom_filtration(
	*,
	exact_precision: bool,
	max_num_threads: int | None,
) -> None:
	"""intersect_with_cech mutates a Filtration in place with exact Čech filtration values."""
	rng = np.random.default_rng(123)
	pts = rng.uniform(-1.0, 1.0, size=(2, 35))
	cols = rng.integers(0, 3, size=35).tolist()

	filt = ch.chromatic.delaunay(pts, cols)
	res = ch.chromatic.intersect_with_cech(
		filt, pts, max_num_threads=max_num_threads, exact_precision=exact_precision
	)
	assert res is None
	expected = ch.chromatic.delaunay_cech(
		pts, cols, max_num_threads=max_num_threads, exact_precision=exact_precision
	)
	assert filt.is_filtration()
	assert _canonical_boundary_matrix(filt) == _canonical_boundary_matrix(expected)

	# Verify on a custom subset Filtration (triangle with known circumradius 1.0).
	tri_pts = np.array(
		[
			[1.0, math.cos(2.0 * math.pi / 3.0), math.cos(4.0 * math.pi / 3.0)],
			[0.0, math.sin(2.0 * math.pi / 3.0), math.sin(4.0 * math.pi / 3.0)],
		],
		dtype=np.float64,
	)
	custom = ch.filtration.Filtration(3, 2)
	for edge in ([0, 1], [0, 2], [1, 2]):
		custom.add_simplex(edge, 99.0)
	custom.add_simplex([0, 1, 2], 99.0)
	ch.chromatic.intersect_with_cech(
		custom, tri_pts, max_num_threads=max_num_threads, exact_precision=exact_precision
	)
	assert custom.is_filtration()
	assert all(custom.get_simplex([i]).filtration_value == 0.0 for i in range(3))
	for edge in ([0, 1], [0, 2], [1, 2]):
		assert math.isclose(custom.get_simplex(edge).filtration_value, math.sqrt(3.0) / 2.0)
	assert math.isclose(custom.get_simplex([0, 1, 2]).filtration_value, 1.0)

	# Validation errors.
	with pytest.raises(ValueError, match="num_vertices"):
		ch.chromatic.intersect_with_cech(custom, tri_pts[:, :2])
	with pytest.raises(ValueError, match="positive"):
		ch.chromatic.intersect_with_cech(custom, tri_pts, max_num_threads=0)
	bad_tri = tri_pts.copy()
	bad_tri[0, 1] = math.nan
	with pytest.raises(ValueError, match="finite"):
		ch.chromatic.intersect_with_cech(custom, bad_tri)


@pytest.mark.parametrize("method", ["alpha", "delaunay_cech"])
def test_chromatic_double_4d_and_4colour(method: str) -> None:
	"""Verify exact_precision=False on 4-colour 2D/3D and 4D clouds against exact arithmetic.

	Exercises the dynamic-dimension (d >= 4) Gram paths as well as 4-colour simplex
	configurations (e.g. (1, 1, 1, 1), (2, 1, 1), (2, 2, 1), (3, 1, 1)) in both serial
	and parallel execution modes.
	"""
	fn = getattr(ch.chromatic, method)
	rng = np.random.default_rng(123)
	cases = [
		(rng.uniform(size=(2, 60)), rng.integers(0, 4, size=60).tolist()),
		(rng.uniform(size=(3, 35)), rng.integers(0, 4, size=35).tolist()),
		(rng.uniform(size=(4, 24)), [0] * 24),
		(rng.uniform(size=(4, 20)), rng.integers(0, 2, size=20).tolist()),
	]
	for pts, cols in cases:
		exact = fn(pts, cols, max_num_threads=1, exact_precision=True)
		double_st = fn(pts, cols, max_num_threads=1, exact_precision=False)
		double_mt = fn(pts, cols, max_num_threads=None, exact_precision=False)
		assert double_st.is_filtration()
		assert double_mt.is_filtration()
		assert _canonical_boundary_matrix(double_st) == _canonical_boundary_matrix(double_mt)
		_assert_filtrations_close(double_st, exact)
