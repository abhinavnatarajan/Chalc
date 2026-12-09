"""Tests for multiparameter chromatic Delaunay--Čech and alpha filtrations."""

from __future__ import annotations

import importlib.util
from itertools import pairwise

import numpy as np
import pytest

import chalc as ch
from chalc.multifiltration import ChromaticAlphaMultifiltration, ChromaticDelCechMultifiltration

HAS_MULTIPERS = importlib.util.find_spec("multipers") is not None


def _sample_2d(seed: int = 42, n: int = 20) -> tuple[np.ndarray, list[int]]:
	rng = np.random.default_rng(seed)
	points = rng.uniform(-1.0, 1.0, size=(2, n))
	colours = rng.integers(0, 2, size=n).tolist()
	return points, colours


def test_diagonal_slice_matches_one_parameter_filtrations_2d() -> None:
	"""Diagonal ray (1, 1) must recover 1-parameter chromatic alpha and Delaunay--Čech."""
	points, colours = _sample_2d(seed=42, n=22)

	alpha_1p = ch.chromatic.alpha(points, colours)
	delcech_1p = ch.chromatic.delaunay_cech(points, colours)

	alpha_mp = ChromaticAlphaMultifiltration(points, colours)
	delcech_mp = ChromaticDelCechMultifiltration(points, colours)

	alpha_diag = alpha_mp.slice_along_ray([1.0, 1.0], tol=1e-10)
	delcech_diag = delcech_mp.slice_along_ray([1.0, 1.0], tol=1e-10)

	assert len(alpha_diag) == len(alpha_1p)
	assert len(delcech_diag) == len(delcech_1p)
	for simplex in alpha_1p:
		if simplex.dimension == 0:
			continue
		verts = simplex.vertices
		assert alpha_diag.get_simplex(verts).filtration_value == pytest.approx(
			simplex.filtration_value, abs=1e-8
		)
		assert delcech_diag.get_simplex(verts).filtration_value == pytest.approx(
			delcech_1p.get_simplex(verts).filtration_value, abs=1e-8
		)


def test_diagonal_slice_matches_one_parameter_filtrations_1d() -> None:
	"""Verify exact 1D predicates match 1-parameter chromatic alpha and Delaunay--Čech."""
	rng = np.random.default_rng(7)
	points = rng.uniform(-2.0, 2.0, size=(1, 15))
	colours = rng.integers(0, 2, size=15).tolist()

	alpha_1p = ch.chromatic.alpha(points, colours)
	delcech_1p = ch.chromatic.delaunay_cech(points, colours)

	alpha_diag = ChromaticAlphaMultifiltration(points, colours).slice_along_ray(
		[1.0, 1.0], tol=1e-10
	)
	delcech_diag = ChromaticDelCechMultifiltration(points, colours).slice_along_ray(
		[1.0, 1.0], tol=1e-10
	)

	for simplex in alpha_1p:
		if simplex.dimension == 0:
			continue
		verts = simplex.vertices
		assert alpha_diag.get_simplex(verts).filtration_value == pytest.approx(
			simplex.filtration_value, abs=1e-8
		)
		assert delcech_diag.get_simplex(verts).filtration_value == pytest.approx(
			delcech_1p.get_simplex(verts).filtration_value, abs=1e-8
		)


def test_boundary_parameter_support_example() -> None:
	"""Reproduce Figure 4.2: Alpha_{infty q} restricts boundary support when r_1 = 0."""
	# a = (-1, 0), b = (1, 0) of colour 0; c = (-1, 1) of colour 1.
	points = np.array([[-1.0, 1.0, -1.0], [0.0, 0.0, 1.0]])
	colours = [0, 0, 1]

	delcech_mp = ChromaticDelCechMultifiltration(points, colours)
	alpha_mp = ChromaticAlphaMultifiltration(points, colours)

	# c lies in Vor(a, X_0) at distance 1 from a, so {a, c} enters at (1, 0).
	assert delcech_mp.is_born([0, 2], [1.0, 0.0])
	assert alpha_mp.is_born([0, 2], [1.0, 0.0])
	assert not delcech_mp.is_born([0, 2], [0.99, 0.0])
	assert not alpha_mp.is_born([0, 2], [0.99, 0.0])

	# c does NOT lie in Vor(b, X_0), so {b, c} never enters along r_1 = 0,
	# even for arbitrarily large r_0, but enters once r_1 > 0.
	assert not delcech_mp.is_born([1, 2], [10.0, 0.0])
	assert not alpha_mp.is_born([1, 2], [10.0, 0.0])
	assert delcech_mp.is_born([1, 2], [10.0, 1e-3])

	# Negative radii never contain any simplices.
	assert not delcech_mp.is_born([0], [-0.1, 0.0])
	assert not alpha_mp.is_born([0], [-0.1, 0.0])


def test_staircase_reproduces_exact_grid_membership_and_inclusion() -> None:
	"""Staircase corners are Pareto-minimal, exact on the grid, and obey Alpha <= DelCech."""
	points, colours = _sample_2d(seed=11, n=12)
	alpha_mp = ChromaticAlphaMultifiltration(points, colours)
	delcech_mp = ChromaticDelCechMultifiltration(points, colours)

	g0 = np.linspace(0.0, 1.0, 15)
	g1 = np.linspace(0.0, 1.0, 12)
	grid = [g0, g1]

	for mf in (alpha_mp, delcech_mp):
		crit_idx = mf.to_multicritical_grid(grid, as_indices=True)
		for dim_simplices in mf.simplices_by_dim:
			for verts in dim_simplices:
				corners = crit_idx.get(verts, [])
				# Corners must be strictly incomparable (strictly increasing in i, decreasing in j).
				for (i0, j0), (i1, j1) in pairwise(corners):
					assert i0 < i1
					assert j0 > j1
				# Exhaustively verify every grid point matches the staircase upper set.
				for i, r0 in enumerate(g0):
					for j, r1 in enumerate(g1):
						in_upper = any(ci <= i and cj <= j for ci, cj in corners)
						assert in_upper == mf.is_born(verts, [r0, r1])

	# Verify Alpha_r subseteq DelCech_r across the entire grid.
	a_idx = alpha_mp.to_multicritical_grid(grid, as_indices=True)
	dc_idx = delcech_mp.to_multicritical_grid(grid, as_indices=True)
	for verts, a_corners in a_idx.items():
		assert verts in dc_idx
		dc_corners = dc_idx[verts]
		for ai, aj in a_corners:
			assert any(di <= ai and dj <= aj for di, dj in dc_corners)


def test_filtration_at_and_rivet_export() -> None:
	"""filtration_at produces a valid complex matching is_born; RIVET export formats cleanly."""
	points, colours = _sample_2d(seed=99, n=10)
	delcech_mp = ChromaticDelCechMultifiltration(points, colours)

	sub = delcech_mp.filtration_at([0.4, 0.5])
	assert sub.is_filtration()
	assert sub.num_vertices == 10
	for dim_simplices in delcech_mp.simplices_by_dim:
		for verts in dim_simplices:
			assert (list(verts) in sub) == delcech_mp.is_born(verts, [0.4, 0.5])

	rivet_text = delcech_mp.to_rivet_bifiltration(
		[np.linspace(0.0, 0.8, 6), np.linspace(0.0, 0.8, 6)]
	)
	lines = rivet_text.strip().splitlines()
	assert lines[:3] == ["bifiltration", "r_0", "r_1"]
	assert len(lines) >= 3 + 10


@pytest.mark.skipif(not HAS_MULTIPERS, reason="multipers not installed in this Python environment")
def test_multipers_homotopy_equivalence_alpha_vs_delcech() -> None:
	"""Alpha and DelCech multifiltrations share identical multiparameter persistence invariants."""
	import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]

	points, colours = _sample_2d(seed=42, n=18)
	grid = [np.linspace(0.0, 0.9, 20), np.linspace(0.0, 0.9, 20)]

	st_a = ChromaticAlphaMultifiltration(points, colours).to_multipers(grid)
	st_dc = ChromaticDelCechMultifiltration(points, colours).to_multipers(grid)

	sm_h_a = mp.signed_measure(mp.Slicer(st_a), degrees=[0, 1], invariant="hilbert", grid=grid)
	sm_h_dc = mp.signed_measure(mp.Slicer(st_dc), degrees=[0, 1], invariant="hilbert", grid=grid)
	for deg in (0, 1):
		surf_a = mp.point_measure.integrate_measure(*sm_h_a[deg], filtration_grid=grid)
		surf_dc = mp.point_measure.integrate_measure(*sm_h_dc[deg], filtration_grid=grid)
		np.testing.assert_array_equal(surf_a, surf_dc)

	sm_r_a = mp.signed_measure(mp.Slicer(st_a), degrees=[0, 1], invariant="rank", grid=grid)
	sm_r_dc = mp.signed_measure(mp.Slicer(st_dc), degrees=[0, 1], invariant="rank", grid=grid)
	for deg in (0, 1):
		np.testing.assert_array_equal(sm_r_a[deg][0], sm_r_dc[deg][0])
		np.testing.assert_array_equal(sm_r_a[deg][1], sm_r_dc[deg][1])
