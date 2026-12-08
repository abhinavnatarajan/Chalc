import math
from itertools import combinations

import chalc as ch


def assert_clique_complex(
	filtration: ch.filtration.Filtration,
	n: int,
	k: int,
	*,
	is_filtered: bool,
	is_chromatic: bool,
) -> None:
	"""Assert that the filtration is the k-skeleton of the standard simplex of dimension n."""
	assert filtration.dimension == k
	assert len(filtration.simplices) == k + 1
	for i in range(k + 1):
		num_simplices = math.comb(n + 1, i + 1)
		dim_simplices = filtration.simplices[i]
		assert sorted(dim_simplices.keys()) == list(range(num_simplices)), (
			f"Dimension: {i}, Keys: {list(dim_simplices.keys())}, "
			f"Wanted: {list(range(num_simplices))}"
		)
		observed_vertices = set()
		for j in range(num_simplices):
			simplex = dim_simplices[j]
			assert simplex.dimension == i
			assert simplex.label == j
			verts = tuple(simplex.vertices)
			assert list(verts) == sorted(verts)
			observed_vertices.add(verts)
			if not is_chromatic:
				assert simplex.colours == [0]
			if not is_filtered:
				assert simplex.filtration_value == 0.0
		assert observed_vertices == set(combinations(range(n + 1), i + 1))
