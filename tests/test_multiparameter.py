"""Tests for multiparameter chromatic Delaunay--Čech and alpha filtrations."""

from __future__ import annotations

import importlib.util
import math
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise

import numpy as np
import pytest

import chalc as ch
from chalc.multiparameter import (
	MulticriticalGrid,
	MultiparameterChromaticAlpha,
	MultiparameterChromaticDelCech,
	MultiparameterChromaticDelRips,
	MultiparameterChromaticFiltration,
	_core,
	_solve_ball_feasibility_nd,
)
from chalc.multiparameter.alpha import _intersect_halfplanes_2d, _solve_affine_subspace
from chalc.multiparameter.delaunay_cech import (
	_delcech_three_ball_dist_nd,
	_delcech_three_equal_ball_dist_nd,
)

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

	alpha_mp = MultiparameterChromaticAlpha(points, colours)
	delcech_mp = MultiparameterChromaticDelCech(points, colours)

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

	alpha_diag = MultiparameterChromaticAlpha(points, colours).slice_along_ray(
		[1.0, 1.0], tol=1e-10
	)
	delcech_diag = MultiparameterChromaticDelCech(points, colours).slice_along_ray(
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


def test_diagonal_slice_and_asymmetric_radii_3d() -> None:
	"""Verify 3D SLSQP predicates match 1-parameter filtrations and asymmetric radii."""
	rng = np.random.default_rng(19)
	points = rng.uniform(-1.0, 1.0, size=(3, 10))
	colours = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]

	alpha_1p = ch.chromatic.alpha(points, colours)
	delcech_1p = ch.chromatic.delaunay_cech(points, colours)

	alpha_mp = MultiparameterChromaticAlpha(points, colours)
	delcech_mp = MultiparameterChromaticDelCech(points, colours)

	alpha_diag = alpha_mp.slice_along_ray([1.0, 1.0], tol=1e-7)
	delcech_diag = delcech_mp.slice_along_ray([1.0, 1.0], tol=1e-7)

	assert len(alpha_diag) == len(alpha_1p)
	assert len(delcech_diag) == len(delcech_1p)
	for simplex in alpha_1p:
		if simplex.dimension == 0:
			continue
		verts = simplex.vertices
		assert alpha_diag.get_simplex(verts).filtration_value == pytest.approx(
			simplex.filtration_value, abs=1e-5
		)
		assert delcech_diag.get_simplex(verts).filtration_value == pytest.approx(
			delcech_1p.get_simplex(verts).filtration_value, abs=1e-5
		)

	# Deeply overlapping large radii (exercises strictly negative squared-slack optimum)
	# and asymmetric radii must satisfy Alpha_r <= DelCech_r and match direct is_born
	# (verifying Helly reduction on simplices of dimension > 3).
	assert alpha_mp.dimension >= 4
	for radii in ([0.4, 0.9], [0.9, 0.4], [5.0, 5.0]):
		sub_a = alpha_mp.filtration_at(radii)
		sub_dc = delcech_mp.filtration_at(radii)
		assert sub_a.is_filtration()
		assert sub_dc.is_filtration()
		for simplex in sub_a:
			assert simplex.vertices in sub_dc
		for dim_simplices in delcech_mp.simplices_by_dim[1:]:
			for verts in dim_simplices:
				assert (list(verts) in sub_a) == alpha_mp.is_born(verts, radii)
				assert (list(verts) in sub_dc) == delcech_mp.is_born(verts, radii)
	# At radii [5.0, 5.0] on [-1, 1]^3, every simplex in Del(X, mu) should be born.
	assert len(delcech_mp.filtration_at([5.0, 5.0])) == len(delcech_1p)
	assert len(alpha_mp.filtration_at([5.0, 5.0])) == len(alpha_1p)


def test_delrips_diagonal_and_interleaving() -> None:
	"""Verify DelRips matches 1-parameter delaunay_rips and interleaves DelCech."""
	for dim, n_pts, seed in ((1, 14, 7), (2, 20, 42), (3, 12, 19)):
		rng = np.random.default_rng(seed)
		points = rng.uniform(-1.0, 1.0, size=(dim, n_pts))
		colours = rng.integers(0, 2, size=n_pts).tolist()
		rips_1p = ch.chromatic.delaunay_rips(points, colours)
		rips_diag = MultiparameterChromaticDelRips(points, colours).slice_along_ray([1.0, 1.0])
		assert len(rips_diag) == len(rips_1p)
		for simplex in rips_1p:
			if simplex.dimension == 0:
				continue
			assert rips_diag.get_simplex(simplex.vertices).filtration_value == pytest.approx(
				simplex.filtration_value, abs=1e-12
			)

	pts2, cols2 = _sample_2d(seed=42, n=18)
	dc2 = MultiparameterChromaticDelCech(pts2, cols2)
	dr2 = MultiparameterChromaticDelRips(pts2, cols2)
	delta_2d = float(np.sqrt(4.0 / 3.0))
	for radii in ([0.35, 0.55], [0.6, 0.3], [0.45, 0.45]):
		r_arr = np.asarray(radii, dtype=np.float64)
		sub_dc = dc2.filtration_at(r_arr)
		sub_dr = dr2.filtration_at(r_arr)
		sub_dc_scaled = dc2.filtration_at(delta_2d * r_arr)
		for simplex in sub_dc:
			assert simplex.vertices in sub_dr
		for simplex in sub_dr:
			assert simplex.vertices in sub_dc_scaled


def test_delrips_3d_grids_without_scipy() -> None:
	"""Exhaustively verify DelRips 3D 2-colour and 3-colour grids match is_born."""
	rng3 = np.random.default_rng(19)
	pts3 = rng3.uniform(-1.0, 1.0, size=(3, 10))
	cols3 = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
	dr3 = MultiparameterChromaticDelRips(pts3, cols3)
	g0 = np.linspace(0.0, 1.3, 7)
	g1 = np.linspace(0.0, 1.3, 6)
	crit3 = dr3.to_multicritical_grid([g0, g1], as_indices=True).to_dict()
	for dim_simplices in dr3.simplices_by_dim:
		for verts in dim_simplices:
			corners = crit3.get(verts, [])
			for i, r0 in enumerate(g0):
				for j, r1 in enumerate(g1):
					in_upper = any(ci <= i and cj <= j for ci, cj in corners)
					assert in_upper == dr3.is_born(verts, [r0, r1])

	rng3c = np.random.default_rng(29)
	pts3c = rng3c.uniform(-1.0, 1.0, size=(3, 9))
	cols3c = [0, 0, 0, 1, 1, 1, 2, 2, 2]
	dr3c = MultiparameterChromaticDelRips(pts3c, cols3c)
	g3c = [np.linspace(0.0, 1.1, 4)] * 3
	crit3c = dr3c.to_multicritical_grid(g3c, as_indices=True).to_dict()
	for dim_simplices in dr3c.simplices_by_dim:
		for verts in dim_simplices:
			corners = crit3c.get(verts, [])
			for i, r0 in enumerate(g3c[0]):
				for j, r1 in enumerate(g3c[1]):
					for k, r2 in enumerate(g3c[2]):
						in_upper = any(ci <= i and cj <= j and ck <= k for ci, cj, ck in corners)
						assert in_upper == dr3c.is_born(verts, [r0, r1, r2])


def test_3d_specializations_match_slsqp() -> None:
	"""Verify 3D Alpha aff_dim reductions and DelCech 2/3-ball closed forms match SLSQP."""
	rng = np.random.default_rng(19)
	points = rng.uniform(-1.0, 1.0, size=(3, 10))
	colours = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]

	alpha_mp = MultiparameterChromaticAlpha(points, colours)
	delcech_mp = MultiparameterChromaticDelCech(points, colours)

	for verts in alpha_mp.simplices_by_dim[2]:
		if len({colours[v] for v in verts}) == 2:
			assert alpha_mp._poly_aff_dim(verts) == 2  # noqa: SLF001
	for verts in alpha_mp.simplices_by_dim[3]:
		if len({colours[v] for v in verts}) == 2:
			assert alpha_mp._poly_aff_dim(verts) == 1  # noqa: SLF001

	for radii in ([0.5, 0.8], [0.8, 0.5], [0.7, 0.7]):
		r_vec = np.asarray(radii, dtype=np.float64)
		for d in (2, 3):
			for verts in delcech_mp.simplices_by_dim[d]:
				if len({colours[v] for v in verts}) == 2:
					centers = points[:, list(verts)]
					s_radii = np.array([r_vec[colours[v]] for v in verts], dtype=np.float64)
					assert delcech_mp.is_born(verts, r_vec) == _solve_ball_feasibility_nd(
						centers, s_radii
					)


def test_3d_2colour_grid_matches_direct_oracle() -> None:
	"""Exhaustively verify 3D 2-parameter grids match is_born for every simplex (dims 0..4)."""
	rng = np.random.default_rng(19)
	points = rng.uniform(-1.0, 1.0, size=(3, 10))
	colours = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
	g0 = np.linspace(0.0, 1.3, 6)
	g1 = np.linspace(0.0, 1.3, 5)

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(points, colours)
		crit = mf.to_multicritical_grid([g0, g1], as_indices=True).to_dict()
		for dim_simplices in mf.simplices_by_dim:
			for verts in dim_simplices:
				corners = crit.get(verts, [])
				for i, r0 in enumerate(g0):
					for j, r1 in enumerate(g1):
						in_upper = any(ci <= i and cj <= j for ci, cj in corners)
						assert in_upper == mf.is_born(verts, [r0, r1])


def test_three_colour_3d_grid_dimension_drop() -> None:
	"""Verify 3-colour 3D grid dimension drop matches direct is_born on all simplices."""
	rng = np.random.default_rng(29)
	points = rng.uniform(-1.0, 1.0, size=(3, 9))
	colours = [0, 0, 0, 1, 1, 1, 2, 2, 2]
	grid = [np.linspace(0.0, 1.1, 4), np.linspace(0.0, 1.1, 4), np.linspace(0.0, 1.1, 4)]

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(points, colours)
		assert mf.dimension >= 4
		crit = mf.to_multicritical_grid(grid, as_indices=True).to_dict()
		for dim_simplices in mf.simplices_by_dim:
			for verts in dim_simplices:
				corners = crit.get(verts, [])
				for i, r0 in enumerate(grid[0]):
					for j, r1 in enumerate(grid[1]):
						for k, r2 in enumerate(grid[2]):
							in_upper = any(
								ci <= i and cj <= j and ck <= k for ci, cj, ck in corners
							)
							assert in_upper == mf.is_born(verts, [r0, r1, r2])


def test_helly_three_colour_2d_grid() -> None:
	"""Verify 3-colour 2D grid dimension drop and Helly match direct is_born on all simplices."""
	rng = np.random.default_rng(23)
	points = rng.uniform(-1.0, 1.0, size=(2, 12))
	colours = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2]
	grid = [np.linspace(0.0, 0.9, 4)] * 3

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(points, colours)
		assert mf.dimension >= 3
		crit = mf.to_multicritical_grid(grid, as_indices=True).to_dict()
		for dim_simplices in mf.simplices_by_dim:
			for verts in dim_simplices:
				corners = crit.get(verts, [])
				for i, r0 in enumerate(grid[0]):
					for j, r1 in enumerate(grid[1]):
						for k, r2 in enumerate(grid[2]):
							in_upper = any(
								ci <= i and cj <= j and ck <= k for ci, cj, ck in corners
							)
							assert in_upper == mf.is_born(verts, [r0, r1, r2])


def test_boundary_parameter_support_example() -> None:
	"""Verify Alpha_{infty q} restricts boundary support when r_1 = 0."""
	# a = (-1, 0), b = (1, 0) of colour 0; c = (-1, 1) of colour 1.
	points = np.array([[-1.0, 1.0, -1.0], [0.0, 0.0, 1.0]])
	colours = [0, 0, 1]

	delcech_mp = MultiparameterChromaticDelCech(points, colours)
	alpha_mp = MultiparameterChromaticAlpha(points, colours)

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
	alpha_mp = MultiparameterChromaticAlpha(points, colours)
	delcech_mp = MultiparameterChromaticDelCech(points, colours)

	g0 = np.linspace(0.0, 1.0, 15)
	g1 = np.linspace(0.0, 1.0, 12)
	grid = [g0, g1]

	for mf in (alpha_mp, delcech_mp):
		crit_idx = mf.to_multicritical_grid(grid, as_indices=True).to_dict()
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
	a_idx = alpha_mp.to_multicritical_grid(grid, as_indices=True).to_dict()
	dc_idx = delcech_mp.to_multicritical_grid(grid, as_indices=True).to_dict()
	for verts, a_corners in a_idx.items():
		assert verts in dc_idx
		dc_corners = dc_idx[verts]
		for ai, aj in a_corners:
			assert any(di <= ai and dj <= aj for di, dj in dc_corners)


def test_filtration_at_and_rivet_export() -> None:
	"""filtration_at produces a valid complex matching is_born; RIVET export formats cleanly."""
	points, colours = _sample_2d(seed=99, n=10)
	delcech_mp = MultiparameterChromaticDelCech(points, colours)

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
	"""Alpha and DelCech Slicers share identical multiparameter persistence invariants."""
	import multipers as mp  # noqa: PLC0415  # pyrefly: ignore [missing-import]

	points, colours = _sample_2d(seed=42, n=18)
	grid = [np.linspace(0.0, 0.9, 20), np.linspace(0.0, 0.9, 20)]

	for squeeze in (False, True):
		slicer_a = MultiparameterChromaticAlpha(points, colours).to_multipers(grid, squeeze=squeeze)
		slicer_dc = MultiparameterChromaticDelCech(points, colours).to_multipers(
			grid, squeeze=squeeze
		)
		assert mp.slicer.is_slicer(slicer_a)
		assert mp.slicer.is_slicer(slicer_dc)
		assert slicer_a.is_kcritical
		assert slicer_a.is_squeezed == squeeze

		sm_h_a = mp.signed_measure(slicer_a, degrees=[0, 1], invariant="hilbert", grid=grid)
		sm_h_dc = mp.signed_measure(slicer_dc, degrees=[0, 1], invariant="hilbert", grid=grid)
		for deg in (0, 1):
			surf_a = mp.point_measure.integrate_measure(*sm_h_a[deg], filtration_grid=grid)
			surf_dc = mp.point_measure.integrate_measure(*sm_h_dc[deg], filtration_grid=grid)
			np.testing.assert_array_equal(surf_a, surf_dc)

		sm_r_a = mp.signed_measure(slicer_a, degrees=[0, 1], invariant="rank", grid=grid)
		sm_r_dc = mp.signed_measure(slicer_dc, degrees=[0, 1], invariant="rank", grid=grid)
		for deg in (0, 1):
			np.testing.assert_array_equal(sm_r_a[deg][0], sm_r_dc[deg][0])
			np.testing.assert_array_equal(sm_r_a[deg][1], sm_r_dc[deg][1])


def test_input_validation_errors() -> None:
	"""Verify invalid inputs raise ValueError in __init__, filtration_at, and slice_along_ray."""
	with pytest.raises(ValueError, match="Ambient dimension"):
		MultiparameterChromaticDelCech(np.empty((0, 3), dtype=np.float64), [0, 1, 0])

	dup_pts = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]], dtype=np.float64)
	with pytest.raises(ValueError, match="duplicate"):
		MultiparameterChromaticAlpha(dup_pts, [0, 1, 0])

	pts, cols = _sample_2d(seed=5, n=8)
	mf = MultiparameterChromaticAlpha(pts, cols)
	with pytest.raises(ValueError, match="non-negative"):
		mf.filtration_at([-0.1, 0.5])
	with pytest.raises(ValueError, match="non-negative"):
		mf.slice_along_ray([1.0, 1.0], t_max=-0.5)


def test_scale_invariance_and_far_from_origin_2d() -> None:
	"""2D Alpha and DelCech must be invariant under tiny/large scales and large translations."""
	pts_base, cols = _sample_2d(seed=17, n=14)
	g_base = [np.linspace(0.0, 1.0, 10), np.linspace(0.0, 1.0, 9)]

	for cls in (MultiparameterChromaticAlpha, MultiparameterChromaticDelCech):
		ref_mf = cls(pts_base, cols)
		ref_grid = ref_mf.to_multicritical_grid(g_base, as_indices=True)
		ref_diag = ref_mf.slice_along_ray([1.0, 1.0], tol=1e-10)

		for scale, shift in ((1e-5, 0.0), (1e4, 0.0), (1.0, 1e6)):
			pts_mod = pts_base * scale + shift
			mf = cls(pts_mod, cols)
			g_mod = [g_base[0] * scale, g_base[1] * scale]
			mod_grid = mf.to_multicritical_grid(g_mod, as_indices=True)
			assert mod_grid == ref_grid

			mod_diag = mf.slice_along_ray([1.0, 1.0], tol=1e-10 * scale)
			for simplex in ref_diag:
				if simplex.dimension == 0:
					continue
				val = mod_diag.get_simplex(simplex.vertices).filtration_value
				assert val == pytest.approx(
					simplex.filtration_value * scale, rel=1e-6, abs=1e-9 * scale
				)


def test_scale_invariance_and_far_from_origin_3d() -> None:
	"""3D Alpha and DelCech must be invariant under tiny scales and large coordinate offsets."""
	rng = np.random.default_rng(19)
	pts_base = rng.uniform(-1.0, 1.0, size=(3, 10))
	cols = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
	g_base = [np.linspace(0.0, 1.3, 6), np.linspace(0.0, 1.3, 5)]

	for cls in (MultiparameterChromaticAlpha, MultiparameterChromaticDelCech):
		ref_mf = cls(pts_base, cols)
		ref_grid = ref_mf.to_multicritical_grid(g_base, as_indices=True)

		for scale, shift in ((1e-5, 0.0), (1.0, 1e6)):
			pts_mod = pts_base * scale + shift
			mf = cls(pts_mod, cols)
			g_mod = [g_base[0] * scale, g_base[1] * scale]
			assert mf.to_multicritical_grid(g_mod, as_indices=True) == ref_grid


def test_halfplane_pruning_2d() -> None:
	"""Verify _intersect_halfplanes_2d prunes redundant halfplanes and handles degeneracies."""
	# 1. Unit square [0, 1]^2 plus a far redundant halfplane and a corner-tangent at (1, 1).
	s2 = math.sqrt(0.5)
	sq_n = np.array(
		[[-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0], [1.0, 0.0], [s2, s2]],
		dtype=np.float64,
	)
	sq_b = np.array([0.0, 1.0, 0.0, 1.0, 5.0, 2.0 * s2], dtype=np.float64)
	res_sq = _intersect_halfplanes_2d(sq_n, sq_b)
	assert res_sq is not None
	act_n, _act_b, verts = res_sq
	assert act_n.shape[0] == 4
	assert verts.shape[0] == 4

	# 2. Unbounded first quadrant x >= 0, y >= 0 plus corner-tangent x + y >= 0.
	q_n = np.array([[-1.0, 0.0], [0.0, -1.0], [-s2, -s2]], dtype=np.float64)
	q_b = np.array([0.0, 0.0, 0.0], dtype=np.float64)
	res_q = _intersect_halfplanes_2d(q_n, q_b)
	assert res_q is not None
	act_qn, _act_qb, q_verts = res_q
	assert act_qn.shape[0] == 2
	assert q_verts.shape[0] == 1

	# 3. Degenerate 1D pinched segment: 0 <= x <= 1, y == 0.
	seg_n = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, -1.0]], dtype=np.float64)
	seg_b = np.array([0.0, 1.0, 0.0, 0.0], dtype=np.float64)
	res_seg = _intersect_halfplanes_2d(seg_n, seg_b)
	assert res_seg is not None
	act_sn, _act_sb, seg_verts = res_seg
	assert act_sn.shape[0] == 4
	assert seg_verts.shape[0] == 2

	# 4. Degenerate 0D single point: x >= 0, y >= 0, (x + y)/sqrt(2) <= 0.
	pt_n = np.array([[-1.0, 0.0], [0.0, -1.0], [s2, s2]], dtype=np.float64)
	pt_b = np.array([0.0, 0.0, 0.0], dtype=np.float64)
	res_pt = _intersect_halfplanes_2d(pt_n, pt_b)
	assert res_pt is not None
	act_pn, _act_pb, pt_verts = res_pt
	assert act_pn.shape[0] == 3
	assert pt_verts.shape[0] == 1

	# 5. Contradictory opposite parallel halfplanes: x <= 0 and -x <= -1.
	bad_n = np.array([[1.0, 0.0], [-1.0, 0.0]], dtype=np.float64)
	bad_b = np.array([0.0, -1.0], dtype=np.float64)
	assert _intersect_halfplanes_2d(bad_n, bad_b) is None


def test_overdetermined_affine_subspace_consistency() -> None:
	"""_solve_affine_subspace detects inconsistent overdetermined systems."""
	s2 = math.sqrt(0.5)
	eq_a = np.array([[1.0, 0.0], [0.0, 1.0], [s2, s2]], dtype=np.float64)
	assert _solve_affine_subspace(eq_a, np.array([0.0, 0.0, 1.0]), 2, 1.0) is None
	sol = _solve_affine_subspace(eq_a, np.array([1.0, 1.0, 2.0 * s2]), 2, 1.0)
	assert sol is not None
	rank, y0, q_basis = sol
	assert rank == 2
	assert q_basis is None
	np.testing.assert_allclose(y0, np.array([1.0, 1.0]), atol=1e-12)


def test_closed_form_ray_births_non_diagonal() -> None:
	"""Closed-form ray births (mono, DelCech bichromatic edges, Alpha aff_dim=0) match is_born."""
	pts, cols = _sample_2d(seed=42, n=16)
	for cls in (MultiparameterChromaticAlpha, MultiparameterChromaticDelCech):
		mf = cls(pts, cols)
		for q in ([1.0, 2.5], [2.0, 0.5], [0.0, 1.0]):
			q_arr = np.asarray(q, dtype=np.float64)
			sliced = mf.slice_along_ray(q_arr, tol=1e-10)
			assert sliced.is_filtration()
			for simplex in sliced:
				if simplex.dimension == 0:
					continue
				t = simplex.filtration_value
				assert mf.is_born(simplex.vertices, (t + 1e-6) * q_arr)
				if t > 1e-5:
					assert not mf.is_born(simplex.vertices, (t - 1e-6) * q_arr)


def test_3d_alpha_edge_and_delcech_tet_fast_paths_match_generic() -> None:
	"""3D Alpha (1,1) edge curve and 3D DelCech (3,1) vectorized tet must match generic oracles."""
	rng = np.random.default_rng(19)
	pts = rng.uniform(-1.0, 1.0, size=(3, 12))
	cols = [0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1]
	g0 = np.linspace(0.0, 1.4, 11)
	g1 = np.linspace(0.0, 1.4, 10)

	alpha_mp = MultiparameterChromaticAlpha(pts, cols)
	checked_edges = 0
	for verts in alpha_mp.simplices_by_dim[1]:
		if len({cols[v] for v in verts}) == 2:
			fast = alpha_mp._grid_corners_pair(verts, 0, 1, g0, g1)  # noqa: SLF001
			generic = alpha_mp._grid_corners_pair_generic(verts, 0, 1, g0, g1)  # noqa: SLF001
			assert fast == generic
			checked_edges += 1
	assert checked_edges > 0

	delcech_mp = MultiparameterChromaticDelCech(pts, cols)
	r_arr = np.linspace(0.0, 1.4, 15)
	checked_tets = 0
	for verts in delcech_mp.simplices_by_dim[3]:
		v0 = [v for v in verts if cols[v] == 0]
		v1 = [v for v in verts if cols[v] == 1]
		if len(v0) == 3 and len(v1) == 1:
			vec_d = _delcech_three_equal_ball_dist_nd(pts[:, v0], r_arr, pts[:, v1[0]])
			for idx, r_val in enumerate(r_arr):
				scalar_d = (
					math.inf
					if r_val <= 0.0
					else _delcech_three_ball_dist_nd(
						pts[:, v0], np.array([r_val, r_val, r_val]), pts[:, v1[0]]
					)
				)
				if math.isinf(scalar_d):
					assert math.isinf(vec_d[idx])
				else:
					assert float(vec_d[idx]) == pytest.approx(scalar_d, abs=1e-10)
			checked_tets += 1
	assert checked_tets > 0


def test_drop_axis_monotonicity_pruning_matches_brute_force() -> None:
	"""_grid_corners_drop_axis with monotonicity pruning matches _minimal_grid_indices_nd."""
	rng = np.random.default_rng(29)
	pts = rng.uniform(-1.0, 1.0, size=(3, 9))
	cols = [0, 0, 0, 1, 1, 1, 2, 2, 2]
	grids = [
		[np.linspace(0.0, 1.1, 5), np.linspace(0.0, 1.1, 5), np.linspace(0.0, 1.1, 5)],
		[np.linspace(0.1, 1.1, 5), np.linspace(0.1, 1.1, 5), np.linspace(0.1, 1.1, 5)],
	]
	for cls in (MultiparameterChromaticAlpha, MultiparameterChromaticDelCech):
		mf = cls(pts, cols)
		for axes in grids:
			for d in (2, 3):
				for verts in mf.simplices_by_dim[d]:
					present = sorted({cols[v] for v in verts})
					if len(present) != 3:
						continue
					drop_col = mf._pick_drop_colour(verts, present, axes)
					if drop_col is None:
						continue
					fast = mf._grid_corners_drop_axis(verts, present, drop_col, axes)
					brute = mf._minimal_grid_indices_nd(verts, present, axes)
					assert fast == brute


def test_cpp_solver_feasibility_projection_and_thread_safety() -> None:
	"""Verify C++ NLopt solver handles feasibility, projection, empty polyhedra, and threads."""
	# 1. Pure linear polyhedron projection onto unit cube [0, 1]^3.
	ineq_a = np.array(
		[[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]], dtype=np.float64
	)
	ineq_b = np.array([0, 1, 0, 1, 0, 1], dtype=np.float64)
	empty_c = np.zeros((3, 0), dtype=np.float64)
	empty_r = np.zeros(0, dtype=np.float64)
	dist, y_opt = _core.project_onto_ball_poly_nd_with_point(
		np.array([2.0, 3.0, -1.0]), empty_c, empty_r, ineq_a=ineq_a, ineq_b=ineq_b
	)
	assert dist == pytest.approx(math.sqrt(1.0 + 4.0 + 1.0), abs=1e-7)
	assert y_opt is not None
	np.testing.assert_allclose(y_opt, np.array([1.0, 1.0, 0.0]), atol=1e-6)

	# 2. Empty linear polyhedron (x <= 0 and -x <= -1) certifies infeasibility cleanly.
	bad_ineq_a = np.array([[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]], dtype=np.float64)
	bad_ineq_b = np.array([0.0, -1.0], dtype=np.float64)
	assert not _core.solve_ball_feasibility_nd(
		empty_c, empty_r, ineq_a=bad_ineq_a, ineq_b=bad_ineq_b
	)
	inf_dist, none_pt = _core.project_onto_ball_poly_nd_with_point(
		np.zeros(3), empty_c, empty_r, ineq_a=bad_ineq_a, ineq_b=bad_ineq_b
	)
	assert math.isinf(inf_dist)
	assert none_pt is None

	# 3. Equality + ball intersection with warm start, scale invariance, and far-from-origin shift.
	centers = np.array([[0.0, 2.0], [0.0, 0.0], [0.0, 0.0]], dtype=np.float64)
	radii = np.array([1.5, 1.5], dtype=np.float64)
	eq_a = np.array([[0.0, 0.0, 1.0]], dtype=np.float64)
	eq_b = np.array([0.5], dtype=np.float64)
	target = np.array([1.0, 2.0, 0.5], dtype=np.float64)
	# Ball intersection on z=0.5 has x=1, y^2 <= 1.5^2 - 1^2 - 0.5^2 = 1.0 => y_opt = (1, 1, 0.5).
	d_proj, pt_proj = _core.project_onto_ball_poly_nd_with_point(
		target,
		centers,
		radii,
		eq_a=eq_a,
		eq_b=eq_b,
		x0_hint=np.array([1.0, 0.2, 0.5]),
	)
	assert d_proj == pytest.approx(1.0, abs=1e-7)
	assert pt_proj is not None
	np.testing.assert_allclose(pt_proj, np.array([1.0, 1.0, 0.5]), atol=1e-6)

	# 4. Concurrent multi-threaded execution (free-threaded safety check).
	def _worker(offset: float) -> float:
		shift = np.array([offset, -offset, 0.5 * offset], dtype=np.float64)
		d_val, _ = _core.project_onto_ball_poly_nd_with_point(
			target + shift,
			centers + shift[:, None],
			radii,
			eq_a=eq_a,
			eq_b=eq_b + eq_a @ shift,
		)
		return d_val

	with ThreadPoolExecutor(max_workers=8) as pool:
		results = list(pool.map(_worker, [float(k) * 1e3 for k in range(32)]))
	assert all(math.isclose(val, 1.0, abs_tol=1e-6) for val in results)

	# 5. Dimension mismatch raises ValueError (std::invalid_argument).
	with pytest.raises(ValueError, match="radii"):
		_core.solve_ball_feasibility_nd(centers, np.array([1.0], dtype=np.float64))


def test_cpp_all_engines_validation_and_thread_safety() -> None:
	"""Verify all three C++ engines handle non-canonical colours, errors, and concurrency."""
	rng = np.random.default_rng(13)
	pts = rng.uniform(-1.0, 1.0, size=(3, 10))
	raw_cols = [10, 25, 10, 25, 10, 25, 10, 25, 10, 25]
	grid = [np.linspace(0.0, 1.2, 8), np.linspace(0.0, 1.2, 7)]

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelRips,
		MultiparameterChromaticDelCech,
	):
		mf = cls(pts, raw_cols)
		assert mf.colour_values == (10, 25)
		assert mf.num_parameters == 2

		# Out-of-range vertex returns False; negative or duplicate vertices raise ValueError.
		assert not mf.is_born([], [0.5, 0.5])
		assert not mf.is_born([999], [0.5, 0.5])
		with pytest.raises(ValueError, match="non-negative"):
			mf.is_born([-1, 0], [0.5, 0.5])
		with pytest.raises(ValueError, match="duplicate"):
			mf.is_born([0, 0], [0.5, 0.5])
		with pytest.raises(ValueError, match="strictly increasing"):
			mf.to_multicritical_grid([[0.0, 0.5, 0.5], [0.0, 1.0]])

		ref_idx = mf.to_multicritical_grid(grid, as_indices=True)
		ref_val = mf.to_multicritical_grid(grid, as_indices=False)
		assert isinstance(ref_idx, MulticriticalGrid)
		assert isinstance(ref_val, MulticriticalGrid)
		assert np.array_equal(ref_idx.vertices, ref_val.vertices)
		assert np.array_equal(ref_idx.simplex_offsets, ref_val.simplex_offsets)
		assert np.array_equal(ref_idx.corner_offsets, ref_val.corner_offsets)
		assert np.array_equal(ref_idx.dim_offsets, ref_val.dim_offsets)
		expected_vals = np.column_stack(
			[grid[0][ref_idx.corners[:, 0]], grid[1][ref_idx.corners[:, 1]]]
		)
		np.testing.assert_array_equal(ref_val.corners, expected_vals)

		# Concurrent queries on a shared C++ engine (exercises lazy polyhedron & boundary caches).
		def _worker(
			task_id: int,
			engine_mf: MultiparameterChromaticFiltration = mf,
			expected_idx: MulticriticalGrid = ref_idx,
		) -> bool:
			if task_id % 3 == 0:
				return engine_mf.to_multicritical_grid(grid, as_indices=True) == expected_idx
			if task_id % 3 == 1:
				sub = engine_mf.filtration_at([0.0, 0.9])
				return sub.is_filtration()
			sliced = engine_mf.slice_along_ray([1.0, 1.0], tol=1e-8)
			return sliced.is_filtration()

		with ThreadPoolExecutor(max_workers=8) as pool:
			assert all(pool.map(_worker, range(24)))


def _assert_grid_matches_is_born(
	mf: MultiparameterChromaticFiltration,
	axes: list[np.ndarray],
) -> None:
	crit = mf.to_multicritical_grid(axes, as_indices=True).to_dict()
	for dim_simplices in mf.simplices_by_dim:
		for verts in dim_simplices:
			corners = crit.get(verts, [])
			for idx_tuple in np.ndindex(*(ax.shape[0] for ax in axes)):
				radii = [float(axes[k][idx_tuple[k]]) for k in range(len(axes))]
				in_upper = any(all(c[k] <= idx_tuple[k] for k in range(len(axes))) for c in corners)
				assert in_upper == mf.is_born(verts, radii)


def test_diagonal_birth_pruning_truncated_and_asymmetric_2p_grids() -> None:
	"""Verify t*(sigma) downward-box pruning and brackets match is_born on 2-param grids."""
	rng = np.random.default_rng(19)
	pts3 = rng.uniform(-1.0, 1.0, size=(3, 10))
	cols3 = [0, 0, 0, 0, 0, 1, 1, 1, 1, 1]
	grids_2p = [
		[np.linspace(0.0, 0.45, 7), np.linspace(0.0, 0.45, 7)],
		[np.linspace(0.0, 0.35, 6), np.linspace(0.0, 1.35, 8)],
		[np.linspace(0.0, 1.35, 8), np.linspace(0.0, 0.35, 6)],
	]
	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(pts3, cols3)
		for g0, g1 in grids_2p:
			_assert_grid_matches_is_born(mf, [g0, g1])
			crit = mf.to_multicritical_grid([g0, g1], as_indices=True).to_dict()
			# Directly stress narrowed brackets in _grid_corners_pair_generic on bichromatic edges.
			for verts in mf.simplices_by_dim[1]:
				if len({cols3[v] for v in verts}) == 2:
					assert mf._grid_corners_pair_generic(verts, 0, 1, g0, g1) == crit.get(verts, [])


def test_diagonal_birth_pruning_truncated_and_asymmetric_3p_grids() -> None:
	"""Verify t*(sigma) pruning in _grid_corners_drop_axis on truncated/asymmetric 3-param grids."""
	rng3c = np.random.default_rng(29)
	pts3c = rng3c.uniform(-1.0, 1.0, size=(3, 9))
	cols3c = [0, 0, 0, 1, 1, 1, 2, 2, 2]
	grids_3p = [
		[np.linspace(0.0, 0.55, 5), np.linspace(0.0, 0.55, 5), np.linspace(0.0, 0.55, 5)],
		[np.linspace(0.0, 0.45, 5), np.linspace(0.0, 0.45, 5), np.linspace(0.0, 1.25, 5)],
	]
	alpha_3c = MultiparameterChromaticAlpha(pts3c, cols3c)
	for axes in grids_3p:
		_assert_grid_matches_is_born(alpha_3c, axes)


def _filtration_as_dict(filt: object) -> dict[tuple[int, ...], float]:
	"""Extract a deterministic {sorted_verts: filtration_value} mapping from a Filtration."""
	return {tuple(sorted(s.vertices)): float(s.filtration_value) for s in filt}


def test_parallel_matches_sequential_2d_and_3d() -> None:
	"""Verify parallel TBB execution produces identical results to sequential execution."""
	rng = np.random.default_rng(123)
	cases = [
		(
			rng.uniform(-1.0, 1.0, size=(2, 60)),
			rng.integers(0, 3, size=60),
			[np.linspace(0.0, 0.5, 6)] * 3,
			[0.25, 0.3, 0.2],
			[1.0, 1.5, 0.7],
		),
		(
			rng.uniform(-1.0, 1.0, size=(3, 45)),
			rng.integers(0, 2, size=45),
			[np.linspace(0.0, 0.6, 8)] * 2,
			[0.35, 0.4],
			[1.0, 0.8],
		),
		(
			rng.uniform(-1.0, 1.0, size=(3, 32)),
			rng.integers(0, 3, size=32),
			[np.linspace(0.0, 0.6, 5)] * 3,
			[0.35, 0.4, 0.3],
			[1.0, 1.2, 0.9],
		),
	]

	for pts, cols, axes, radii, ray_dir in cases:
		for cls in (
			MultiparameterChromaticAlpha,
			MultiparameterChromaticDelCech,
			MultiparameterChromaticDelRips,
		):
			mf_seq = cls(pts, cols, max_num_threads=1)
			mf_par = cls(pts, cols, max_num_threads=4)
			mf_auto = cls(pts, cols)

			assert mf_seq.max_num_threads == 1
			assert mf_par.max_num_threads == 4
			assert mf_auto.max_num_threads is None

			grid_seq = mf_seq.to_multicritical_grid(axes, as_indices=True)
			grid_par = mf_par.to_multicritical_grid(axes, as_indices=True)
			grid_auto = mf_auto.to_multicritical_grid(axes, as_indices=True)
			grid_override_par = mf_seq.to_multicritical_grid(
				axes, as_indices=True, max_num_threads=4
			)
			grid_override_seq = mf_par.to_multicritical_grid(
				axes, as_indices=True, max_num_threads=1
			)
			assert grid_par == grid_seq
			assert grid_auto == grid_seq
			assert grid_override_par == grid_seq
			assert grid_override_seq == grid_seq

			filt_seq = _filtration_as_dict(mf_seq.filtration_at(radii))
			filt_par = _filtration_as_dict(mf_par.filtration_at(radii))
			filt_override = _filtration_as_dict(mf_seq.filtration_at(radii, max_num_threads=4))
			assert filt_par == filt_seq
			assert filt_override == filt_seq

			ray_seq = _filtration_as_dict(mf_seq.slice_along_ray(ray_dir))
			ray_par = _filtration_as_dict(mf_par.slice_along_ray(ray_dir))
			ray_override = _filtration_as_dict(mf_seq.slice_along_ray(ray_dir, max_num_threads=4))
			assert ray_par.keys() == ray_seq.keys()
			assert ray_override.keys() == ray_seq.keys()
			for verts, val in ray_seq.items():
				assert ray_par[verts] == pytest.approx(val, abs=1e-12)
				assert ray_override[verts] == pytest.approx(val, abs=1e-12)


def test_max_num_threads_validation() -> None:
	"""Verify non-positive max_num_threads raises ValueError across __init__ and queries."""
	rng = np.random.default_rng(7)
	pts = rng.uniform(-1.0, 1.0, size=(2, 8))
	cols = [0, 0, 0, 0, 1, 1, 1, 1]
	axes = [np.linspace(0.0, 1.0, 4), np.linspace(0.0, 1.0, 4)]

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		for bad in (0, -1, -4):
			with pytest.raises(ValueError, match="max_num_threads"):
				cls(pts, cols, max_num_threads=bad)

		mf = cls(pts, cols, max_num_threads=2)
		for bad in (0, -1):
			with pytest.raises(ValueError, match="max_num_threads"):
				mf.filtration_at([0.5, 0.5], max_num_threads=bad)
			with pytest.raises(ValueError, match="max_num_threads"):
				mf.slice_along_ray([1.0, 1.0], max_num_threads=bad)
			with pytest.raises(ValueError, match="max_num_threads"):
				mf.to_multicritical_grid(axes, max_num_threads=bad)
			with pytest.raises(ValueError, match="max_num_threads"):
				mf.to_rivet_bifiltration(axes, max_num_threads=bad)


def test_multicritical_grid_csr_layout() -> None:
	"""Verify CSR MulticriticalGrid invariants, zero-copy helpers, and empty grids."""
	rng = np.random.default_rng(77)
	pts = rng.uniform(-1.0, 1.0, size=(3, 14))
	cols = rng.integers(0, 3, size=14)
	axes = [np.linspace(0.0, 1.0, 5)] * 3

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(pts, cols)
		csr_idx = mf.to_multicritical_grid(axes, as_indices=True)
		csr_val = mf.to_multicritical_grid(axes, as_indices=False)

		assert csr_idx.vertices.dtype == np.uint32
		assert csr_idx.simplex_offsets.dtype == np.int64
		assert csr_idx.corner_offsets.dtype == np.int64
		assert csr_idx.dim_offsets.dtype == np.int64
		assert csr_idx.corners.dtype == np.int32
		assert csr_val.corners.dtype == np.float64

		assert len(csr_idx) == csr_idx.num_simplices
		assert csr_idx.num_parameters == 3
		assert csr_idx.simplex_offsets[0] == 0
		assert csr_idx.simplex_offsets[-1] == csr_idx.vertices.shape[0]
		assert csr_idx.corner_offsets[0] == 0
		assert csr_idx.corner_offsets[-1] == csr_idx.num_corners
		assert csr_idx.dim_offsets[0] == 0
		assert csr_idx.dim_offsets[-1] == csr_idx.num_simplices

		as_dict = csr_idx.to_dict()
		assert len(as_dict) == csr_idx.num_simplices
		for dim in range(csr_idx.max_dimension + 1):
			dim_simplices = csr_idx.simplices_in_dimension(dim)
			s_lo = int(csr_idx.dim_offsets[dim])
			s_hi = int(csr_idx.dim_offsets[dim + 1])
			assert dim_simplices.shape == (s_hi - s_lo, dim + 1)
			for offset, global_idx in enumerate(range(s_lo, s_hi)):
				verts_view = csr_idx.simplex(global_idx)
				np.testing.assert_array_equal(verts_view, dim_simplices[offset])
				key = tuple(int(v) for v in verts_view)
				corners_view = csr_idx.corners_of(global_idx)
				assert [tuple(int(x) for x in row) for row in corners_view] == as_dict[key]

		# Negative indexing and bounds errors.
		last_idx = csr_idx.num_simplices - 1
		np.testing.assert_array_equal(csr_idx.simplex(-1), csr_idx.simplex(last_idx))
		np.testing.assert_array_equal(csr_idx.corners_of(-1), csr_idx.corners_of(last_idx))
		with pytest.raises(IndexError):
			csr_idx.simplex(csr_idx.num_simplices)
		with pytest.raises(IndexError):
			csr_idx.corners_of(-csr_idx.num_simplices - 1)
		with pytest.raises(IndexError):
			csr_idx.simplices_in_dimension(csr_idx.max_dimension + 1)

		# Negative-only grid yields a valid empty CSR structure.
		empty_csr = mf.to_multicritical_grid([np.array([-2.0, -1.0])] * 3, as_indices=False)
		assert empty_csr.num_simplices == 0
		assert empty_csr.num_corners == 0
		assert empty_csr.corners.shape == (0, 3)
		assert empty_csr.to_dict() == {}


def test_multipers_packed_chain_complex() -> None:
	"""Verify C++ packed multipers chain complex has sorted boundary columns and d^2 = 0 mod 2."""
	rng = np.random.default_rng(77)
	pts = rng.uniform(-1.0, 1.0, size=(3, 14))
	cols = rng.integers(0, 3, size=14)
	axes = [np.linspace(0.0, 1.0, 5)] * 3

	for cls in (
		MultiparameterChromaticAlpha,
		MultiparameterChromaticDelCech,
		MultiparameterChromaticDelRips,
	):
		mf = cls(pts, cols)
		csr_val = mf.to_multicritical_grid(axes, as_indices=False)
		b_indptr, b_flat, gen_dims, g_indptr, g_flat = mf._engine.to_multipers_packed(axes)
		num_gen = int(gen_dims.shape[0])
		assert num_gen == csr_val.num_simplices
		assert b_indptr.dtype == np.int64
		assert b_flat.dtype == np.int32
		assert gen_dims.dtype == np.int32
		assert g_indptr.dtype == np.int64
		assert g_flat.dtype == np.float64
		np.testing.assert_array_equal(g_indptr, csr_val.corner_offsets)
		np.testing.assert_array_equal(g_flat, csr_val.corners)

		for g in range(num_gen):
			col = b_flat[int(b_indptr[g]) : int(b_indptr[g + 1])]
			dim = int(gen_dims[g])
			if dim == 0:
				assert col.size == 0
				continue
			assert col.size == dim + 1
			assert np.all(col[:-1] < col[1:])
			assert int(col[-1]) < g
			assert np.all(gen_dims[col] == dim - 1)
			if dim >= 2:
				counts: dict[int, int] = {}
				for fid in col:
					sub = b_flat[int(b_indptr[int(fid)]) : int(b_indptr[int(fid) + 1])]
					for sf in sub:
						counts[int(sf)] = counts.get(int(sf), 0) + 1
				assert all(c % 2 == 0 for c in counts.values())


def test_projection_near_miss_ball_polyhedron_dead_zone() -> None:
	"""Verify projection never fails in the near-miss tolerance zone around a 3D vertex."""
	# Construct a 3D polyhedron P = {y : A y <= b} with a unique sharp 3-plane
	# vertex at the origin (condition number ~20, mirroring the Voronoi geometry
	# of a 3-colour 3D alpha triangle) and place a ball centered at c = (0, 0, -0.3)
	# whose exact distance to P is 0.3 at y* = 0.
	ineq_a = np.array(
		[
			[0.0, 0.0, -1.0],
			[0.95, 0.0, -0.3122498999199199],
			[-0.95, 0.0, -0.3122498999199199],
			[0.0, 0.95, -0.3122498999199199],
			[0.0, -0.95, -0.3122498999199199],
		],
		dtype=np.float64,
	)
	ineq_a /= np.linalg.norm(ineq_a, axis=1, keepdims=True)
	ineq_b = np.zeros(ineq_a.shape[0], dtype=np.float64)

	c_near = np.array([0.0, 0.0, -0.3], dtype=np.float64)
	c_slack = np.array([0.05, -0.05, 0.05], dtype=np.float64)
	centers = np.column_stack([c_slack, c_near])
	target = np.array([0.2, 0.15, 0.1], dtype=np.float64)
	exact_dist_target_to_origin = float(np.linalg.norm(target))

	# Sweep gaps delta = 0.3 - r_near across infeasible, dead-zone, tangential,
	# and strictly feasible regimes; none may raise RuntimeError.
	for delta in (1e-4, 1e-6, 5e-7, 1e-7, 5e-8, 2e-8, 1e-8, 5e-9, 1e-9, 5e-10, 1e-10, 0.0, -1e-6):
		radii = np.array([0.5, 0.3 - delta], dtype=np.float64)
		dist, witness = _core.project_onto_ball_poly_nd_with_point(
			target,
			centers,
			radii,
			ineq_a=ineq_a,
			ineq_b=ineq_b,
		)
		if delta >= 1e-7:
			assert math.isinf(dist)
			assert witness is None
		elif delta <= 0.0:
			assert math.isfinite(dist)
			assert witness is not None
			assert dist <= exact_dist_target_to_origin + 1e-6
		elif witness is not None:
			assert math.isfinite(dist)
			assert dist == pytest.approx(exact_dist_target_to_origin, abs=1e-4)


def test_alpha_3d_3c_uniform_1000_near_miss_regression() -> None:
	"""Regression test for the 3D 3-colour uniform (n=1000) near-miss alpha triangle."""
	seed = 100_000 * 1 + 10_000 * 3 + 1_000 * 3 + 1000
	rng = np.random.default_rng(seed)
	points = np.ascontiguousarray(rng.uniform(0.0, 1.0, size=(3, 1000)), dtype=np.float64)
	colours = np.ascontiguousarray(rng.integers(0, 3, size=1000, dtype=np.uint8))
	r_max = min(1.0, 2.5 * (1000 ** (-1.0 / 3.0)))
	axes = [np.linspace(0.0, r_max, 12) for _ in range(3)]

	engine = _core.AlphaEngine(points, colours)
	# Simplex (724, 833, 984) has dist(x_724, P) - axes[2][6] ~= 5.03e-7.
	verts = (724, 833, 984)
	drop_col = engine.pick_drop_colour(verts, axes)
	assert drop_col is not None
	corners = engine.grid_corners_drop_axis(verts, drop_col, axes)
	# Must certify infeasibility at j = 6 (r_2 < dist(x_724, P)) without raising.
	assert all(corner[2] >= 7 for corner in corners)
