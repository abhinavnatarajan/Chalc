"""
C++ core geometry kernels and engines for chalc.multiparameter.
"""

from __future__ import annotations
import chalc.filtration
import collections.abc
import numpy
import numpy.typing
import typing

__all__: list[str] = [
	"AlphaEngine",
	"ChromaticMultifiltrationBase",
	"DelCechEngine",
	"DelRipsEngine",
	"corners_from_curve_2d",
	"delcech_three_ball_dist_nd",
	"delcech_three_equal_ball_dist_nd",
	"delcech_two_ball_dist_nd",
	"disks_intersect_2d",
	"find_feasible_point_nd",
	"intersect_halfplanes_2d",
	"intersect_staircases_2d",
	"intersect_upper_sets_nd",
	"is_feasible_point",
	"pairwise_disks_compatible",
	"pareto_minimal",
	"problem_scale",
	"project_onto_ball_poly_nd",
	"project_onto_ball_poly_nd_with_point",
	"solve_affine_subspace",
	"solve_ball_feasibility_nd",
]

class AlphaEngine(ChromaticMultifiltrationBase):
	def __init__(
		self,
		points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
		colours: typing.Annotated[numpy.typing.NDArray[numpy.uint8], "[m, 1]"],
		*,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> None: ...
	def poly_aff_dim(self, simplex: collections.abc.Sequence) -> int: ...

class ChromaticMultifiltrationBase:
	def filtration_at(
		self,
		radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
		*,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> chalc.filtration.Filtration: ...
	def grid_corners_drop_axis(
		self,
		simplex: collections.abc.Sequence,
		drop_col: typing.SupportsInt | typing.SupportsIndex,
		axes: collections.abc.Sequence[
			typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"]
		],
	) -> list: ...
	def grid_corners_pair(
		self,
		simplex: collections.abc.Sequence,
		col_0: typing.SupportsInt | typing.SupportsIndex,
		col_1: typing.SupportsInt | typing.SupportsIndex,
		axis_0: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
		axis_1: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	) -> list: ...
	def grid_corners_pair_generic(
		self,
		simplex: collections.abc.Sequence,
		col_0: typing.SupportsInt | typing.SupportsIndex,
		col_1: typing.SupportsInt | typing.SupportsIndex,
		axis_0: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
		axis_1: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	) -> list: ...
	def is_born(
		self,
		simplex: collections.abc.Sequence,
		radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	) -> bool: ...
	def minimal_grid_indices_nd(
		self,
		simplex: collections.abc.Sequence,
		axes: collections.abc.Sequence[
			typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"]
		],
	) -> list: ...
	def pick_drop_colour(
		self,
		simplex: collections.abc.Sequence,
		axes: collections.abc.Sequence[
			typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"]
		],
	) -> int | None: ...
	def simplices_by_dim(self) -> list: ...
	def slice_along_ray(
		self,
		direction: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
		*,
		t_max: typing.SupportsFloat | typing.SupportsIndex | None = None,
		tol: typing.SupportsFloat | typing.SupportsIndex = 1e-10,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> chalc.filtration.Filtration: ...
	def to_multicritical_grid(
		self,
		axes: collections.abc.Sequence[
			typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"]
		],
		*,
		as_indices: bool = False,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> tuple: ...
	def to_multipers_packed(
		self,
		axes: collections.abc.Sequence[
			typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"]
		],
		*,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> tuple: ...
	@property
	def base_complex(self) -> chalc.filtration.Filtration: ...
	@property
	def dimension(self) -> int: ...
	@property
	def max_num_threads(self) -> int | None: ...
	@property
	def num_parameters(self) -> int: ...

class DelCechEngine(ChromaticMultifiltrationBase):
	def __init__(
		self,
		points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
		colours: typing.Annotated[numpy.typing.NDArray[numpy.uint8], "[m, 1]"],
		*,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> None: ...

class DelRipsEngine(ChromaticMultifiltrationBase):
	def __init__(
		self,
		points: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
		colours: typing.Annotated[numpy.typing.NDArray[numpy.uint8], "[m, 1]"],
		*,
		max_num_threads: typing.SupportsInt | typing.SupportsIndex | None = None,
	) -> None: ...

def corners_from_curve_2d(
	axis_0: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	axis_1: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	r1_threshold: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	r1_at_zero_r0: typing.SupportsFloat | typing.SupportsIndex,
	r0_at_zero_r1: typing.SupportsFloat | typing.SupportsIndex,
	*,
	swapped: bool = False,
) -> list: ...
def delcech_three_ball_dist_nd(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	target: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> float: ...
def delcech_three_equal_ball_dist_nd(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii_arr: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	target: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"]: ...
def delcech_two_ball_dist_nd(
	center_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	center_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	target: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	radii_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	radii_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"]: ...
def disks_intersect_2d(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> bool: ...
def find_feasible_point_nd(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
) -> typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"] | None: ...
def intersect_halfplanes_2d(
	normals: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	rhs: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> (
	tuple[
		typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, n]"],
		typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"],
		typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, n]"],
	]
	| None
): ...
def intersect_staircases_2d(
	facet_corners: collections.abc.Sequence,
	num_axis_0: typing.SupportsInt | typing.SupportsIndex,
	num_axis_1: typing.SupportsInt | typing.SupportsIndex,
) -> list: ...
def intersect_upper_sets_nd(facet_corners: collections.abc.Sequence) -> list: ...
def is_feasible_point(
	point: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	tol: typing.SupportsFloat | typing.SupportsIndex,
) -> bool: ...
def pairwise_disks_compatible(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
) -> bool: ...
def pareto_minimal(points: collections.abc.Iterable) -> list: ...
def problem_scale(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	extra_pt: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
) -> float: ...
def project_onto_ball_poly_nd(
	target: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
) -> float: ...
def project_onto_ball_poly_nd_with_point(
	target: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	x0_hint: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
) -> tuple[float, typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"] | None]: ...
def solve_affine_subspace(
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	ambient_dim: typing.SupportsInt | typing.SupportsIndex,
	local_scale: typing.SupportsFloat | typing.SupportsIndex,
) -> (
	tuple[
		int,
		typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, 1]"],
		typing.Annotated[numpy.typing.NDArray[numpy.float64], "[m, n]"] | None,
	]
	| None
): ...
def solve_ball_feasibility_nd(
	centers: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"],
	radii: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"],
	*,
	eq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	eq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
	ineq_a: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, n]"] | None = None,
	ineq_b: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, "[m, 1]"] | None = None,
) -> bool: ...
