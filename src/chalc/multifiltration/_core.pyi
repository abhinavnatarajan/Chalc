from __future__ import annotations

from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np

from chalc.filtration import Filtration

def pairwise_disks_compatible(centers: np.ndarray, radii: np.ndarray) -> bool: ...
def problem_scale(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	extra_pt: np.ndarray | None = None,
) -> float: ...
def is_feasible_point(
	point: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	tol: float,
) -> bool: ...
def find_feasible_point_nd(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> np.ndarray | None: ...
def solve_ball_feasibility_nd(
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> bool: ...
def project_onto_ball_poly_nd_with_point(
	target: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
	x0_hint: np.ndarray | None = None,
) -> tuple[float, np.ndarray | None]: ...
def project_onto_ball_poly_nd(
	target: np.ndarray,
	centers: np.ndarray,
	radii: np.ndarray,
	*,
	eq_a: np.ndarray | None = None,
	eq_b: np.ndarray | None = None,
	ineq_a: np.ndarray | None = None,
	ineq_b: np.ndarray | None = None,
) -> float: ...
def pareto_minimal(points: Iterable[tuple[int, ...]]) -> list[tuple[int, ...]]: ...
def intersect_staircases_2d(
	facet_corners: Sequence[Sequence[tuple[int, ...]]],
	num_axis_0: int,
	num_axis_1: int,
) -> list[tuple[int, ...]]: ...
def intersect_upper_sets_nd(
	facet_corners: Sequence[Sequence[tuple[int, ...]]],
) -> list[tuple[int, ...]]: ...
def corners_from_curve_2d(
	axis_0: np.ndarray,
	axis_1: np.ndarray,
	r1_threshold: np.ndarray,
	r1_at_zero_r0: float,
	r0_at_zero_r1: float,
	*,
	swapped: bool = False,
) -> list[tuple[int, ...]]: ...
def disks_intersect_2d(centers: np.ndarray, radii: np.ndarray) -> bool: ...
def delcech_two_ball_dist_nd(
	center_a: np.ndarray,
	center_b: np.ndarray,
	target: np.ndarray,
	radii_a: np.ndarray,
	radii_b: np.ndarray,
) -> np.ndarray: ...
def delcech_three_ball_dist_nd(
	centers: np.ndarray,
	radii: np.ndarray,
	target: np.ndarray,
) -> float: ...
def delcech_three_equal_ball_dist_nd(
	centers: np.ndarray,
	radii_arr: np.ndarray,
	target: np.ndarray,
) -> np.ndarray: ...
def solve_affine_subspace(
	eq_a: np.ndarray,
	eq_b: np.ndarray,
	ambient_dim: int,
	local_scale: float,
) -> tuple[int, np.ndarray, np.ndarray | None] | None: ...
def intersect_halfplanes_2d(
	normals: np.ndarray,
	rhs: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None: ...

class ChromaticMultifiltrationBase:
	@property
	def base_complex(self) -> Filtration: ...
	@property
	def num_parameters(self) -> int: ...
	@property
	def dimension(self) -> int: ...
	def simplices_by_dim(self) -> list[list[tuple[int, ...]]]: ...
	def is_born(self, simplex: Sequence[int], radii: np.ndarray) -> bool: ...
	def filtration_at(self, radii: np.ndarray) -> Filtration: ...
	def slice_along_ray(
		self,
		direction: np.ndarray,
		*,
		t_max: float | None = None,
		tol: float = 1e-10,
	) -> Filtration: ...
	def to_multicritical_grid(
		self,
		axes: Sequence[np.ndarray],
		*,
		as_indices: bool = False,
	) -> dict[tuple[int, ...], Any]: ...
	def pick_drop_colour(
		self,
		simplex: Sequence[int],
		axes: Sequence[np.ndarray],
	) -> int | None: ...
	def grid_corners_drop_axis(
		self,
		simplex: Sequence[int],
		drop_col: int,
		axes: Sequence[np.ndarray],
	) -> list[tuple[int, ...]]: ...
	def minimal_grid_indices_nd(
		self,
		simplex: Sequence[int],
		axes: Sequence[np.ndarray],
	) -> list[tuple[int, ...]]: ...
	def grid_corners_pair(
		self,
		simplex: Sequence[int],
		col_0: int,
		col_1: int,
		axis_0: np.ndarray,
		axis_1: np.ndarray,
	) -> list[tuple[int, ...]]: ...
	def grid_corners_pair_generic(
		self,
		simplex: Sequence[int],
		col_0: int,
		col_1: int,
		axis_0: np.ndarray,
		axis_1: np.ndarray,
	) -> list[tuple[int, ...]]: ...

class DelRipsEngine(ChromaticMultifiltrationBase):
	def __init__(self, points: np.ndarray, colours: np.ndarray) -> None: ...

class DelCechEngine(ChromaticMultifiltrationBase):
	def __init__(self, points: np.ndarray, colours: np.ndarray) -> None: ...

class AlphaEngine(ChromaticMultifiltrationBase):
	def __init__(self, points: np.ndarray, colours: np.ndarray) -> None: ...
	def poly_aff_dim(self, simplex: Sequence[int]) -> int: ...
