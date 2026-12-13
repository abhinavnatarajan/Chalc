#include <boost/type_traits/type_with_alignment.hpp>
#include <chalc/chromatic/chromatic.h>
#include <optional>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <span>

PYBIND11_MODULE(chromatic, m, pybind11::mod_gil_not_used()) {  // NOLINT
	using chalc::alpha;
	using chalc::alpha_parallel;
	using chalc::ArithmeticPrecision;
	using chalc::Colour;
	using chalc::delaunay;
	using chalc::delaunay_cech;
	using chalc::delaunay_cech_parallel;
	using chalc::delaunay_rips;
	using chalc::delaunay_rips_parallel;
	using chalc::intersect_with_cech;
	using chalc::intersect_with_cech_parallel;
	using chalc::MAX_NUM_COLOURS;
	using std::span;
	using std::vector;
	namespace py = pybind11;

	m.doc() = "Module containing geometry routines to compute chromatic Delaunay filtrations.";
	m.attr("MaxColoursChromatic") = py::int_(MAX_NUM_COLOURS);
	m.def(
		 "delaunay",
		 [](const Eigen::MatrixXd&                          points,
		    const Eigen::Ref<const Eigen::VectorX<Colour>>& colours_ndarray,
		    bool                                            parallel) -> chalc::Filtration {
			 const span<const Colour> colours(
				 colours_ndarray.data(),
				 static_cast<size_t>(colours_ndarray.size())
			 );
			 if (parallel) {
				 return delaunay<CGAL::Parallel_tag>(points, colours);
			 } else {
				 return delaunay<CGAL::Sequential_tag>(points, colours);
			 }
		 },
		 py::arg("points"),
		 py::arg("colours"),
		 py::arg("parallel") = true
	)
		.def(
			"delaunay",
			[](const Eigen::MatrixXd& points,
			   const vector<Colour>&  colours,
			   bool                   parallel) -> chalc::Filtration {
				if (parallel) {
					return delaunay<CGAL::Parallel_tag>(points, colours);
				} else {
					return delaunay<CGAL::Sequential_tag>(points, colours);
				}
			},
			R"docstring(Compute the chromatic Delaunay triangulation of a coloured point cloud in Euclidean space.

Args:
	points : Numpy matrix whose columns are points in the point cloud.
	colours : List or numpy array of integers describing the colours of the points.
	parallel: If true, use parallel computation during the spatial sorting phase of the triangulation.

Raises:
	ValueError:
		If any value in ``colours`` is
		>= :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>` or < 0,
		or if the length of ``colours`` does not match the number of points.
	RuntimeError:
		If the number of points, simplices per dimension, or stratified dimension
		exceeds internal integer capacity.

Returns:
	The Delaunay triangulation.

)docstring",
			py::arg("points"),
			py::arg("colours"),
			py::arg("parallel") = true
		)
		.def(
			"delaunay_rips",
			[](const Eigen::MatrixXd&                          points,
			   const Eigen::Ref<const Eigen::VectorX<Colour>>& colours_ndarray,
			   const std::optional<int>                        max_num_threads,
			   const bool exact_precision) -> chalc::Filtration {
				const span<const Colour> colours(
					colours_ndarray.data(),
					static_cast<size_t>(colours_ndarray.size())
				);
				if (exact_precision) {
					if (max_num_threads == 1) {
						return delaunay_rips<ArithmeticPrecision::EXACT>(points, colours);
					}
					return delaunay_rips_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return delaunay_rips<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return delaunay_rips_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"delaunay_rips",
			[](const Eigen::MatrixXd&   points,
			   const vector<Colour>&    colours,
			   const std::optional<int> max_num_threads,
			   const bool               exact_precision) -> chalc::Filtration {
				if (exact_precision) {
					if (max_num_threads == 1) {
						return delaunay_rips<ArithmeticPrecision::EXACT>(points, colours);
					}
					return delaunay_rips_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return delaunay_rips<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return delaunay_rips_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			R"docstring(Compute the chromatic Delaunay--Rips filtration of a coloured point cloud.

Args:
	points : Numpy matrix whose columns are points in the point cloud.
	colours : List or numpy array of integers describing the colours of the points.
	max_num_threads: Keyword-only hint for the maximum number of parallel threads to use.
		If ``None``, the number of threads to use is automatically determined
		by the threading library (Intel OneAPI TBB). Note that this may be less
		than the number of available CPU cores depending on the number of points
		and the system load.
	exact_precision: Keyword-only flag selecting exact arithmetic vs. a hybrid approach
		(double precision with automatic exact-precision fallback). When ``False`` (default),
		edge lengths are computed in IEEE-754 ``double`` with automatic exact fallback on
		extreme coordinate scales that overflow or underflow. When ``True``, edge lengths
		are computed directly in exact rational arithmetic (``CGAL::Quotient<CGAL::Mpzf>``)
		before rounding to ``float``.

Returns:
	The chromatic Delaunay--Rips filtration.

Raises:
	ValueError:
		If any value in ``colours`` is
		>= :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>` or < 0,
		if the length of ``colours`` does not match the number of points,
		or if ``max_num_threads`` is non-positive.
	RuntimeError:
		If the number of points, simplices per dimension, or stratified dimension
		exceeds internal integer capacity.

Notes:
	The chromatic Delaunay--Rips filtration of the point cloud
	has the same set of simplices as the chromatic alpha filtration,
	but with Vietoris--Rips filtration times.
	The convention used is that the filtration time of a simplex
	is half the maximum edge length in that simplex.
	With this convention, the chromatic Delaunay--Rips filtration
	and chromatic alpha filtration have the same persistence diagrams
	in degree zero.

	Guarantees (for both ``exact_precision=True`` and ``exact_precision=False``):

	- The returned complex is always a valid monotonic filtration
	  (``filtration.is_filtration() == True``).
	- Single-threaded (``max_num_threads=1``) and parallel executions produce
	  bitwise-identical filtration values and canonical boundary matrices.

See Also:
	:func:`alpha`, :func:`delaunay_cech`

)docstring",
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"alpha",
			[](const Eigen::MatrixXd&                          points,
			   const Eigen::Ref<const Eigen::VectorX<Colour>>& colours_ndarray,
			   const std::optional<int>                        max_num_threads,
			   const bool exact_precision) -> chalc::Filtration {
				const span<const Colour> colours(
					colours_ndarray.data(),
					static_cast<size_t>(colours_ndarray.size())
				);
				if (exact_precision) {
					if (max_num_threads == 1) {
						return alpha<ArithmeticPrecision::EXACT>(points, colours);
					}
					return alpha_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return alpha<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return alpha_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"alpha",
			[](const Eigen::MatrixXd&   points,
			   const vector<Colour>&    colours,
			   const std::optional<int> max_num_threads,
			   const bool               exact_precision) -> chalc::Filtration {
				if (exact_precision) {
					if (max_num_threads == 1) {
						return alpha<ArithmeticPrecision::EXACT>(points, colours);
					}
					return alpha_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return alpha<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return alpha_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			R"docstring(Compute the chromatic alpha filtration of a coloured point cloud.

Args:
	points : Numpy matrix whose columns are points in the point cloud.
	colours : List or numpy array of integers describing the colours of the points.
	max_num_threads: Keyword-only hint for the maximum number of parallel threads to use.
		If ``None``, the number of threads to use is automatically determined
		by the threading library (Intel OneAPI TBB). Note that this may be less
		than the number of available CPU cores depending on the number of points
		and the system load.
	exact_precision: Keyword-only flag selecting exact arithmetic vs. a hybrid approach
		(fast double precision with automatic exact-precision fallback). When ``False``
		(default), the filtration value for each simplex is computed in IEEE-754
		``double`` using SVD with automatic single-simplex fallback to exact arithmetic
		whenever ill-conditioning, near-degeneracy, or an ambiguous empty-stack predicate
		is detected. When ``True``, constrained miniballs and empty-stack predicates are
		evaluated directly in exact arithmetic (``CGAL::Mpzf`` and CGAL's exact QP solver).

Returns:
	The chromatic alpha filtration.

Raises:
	ValueError:
		If any value in ``colours`` is
		>= :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>` or < 0,
		if the length of ``colours`` does not match the number of points,
		or if ``max_num_threads`` is non-positive.
	RuntimeError:
		If the number of points, simplices per dimension, or stratified dimension
		exceeds internal integer capacity.

Notes:
	:func:`chalc.chromatic.delaunay_cech` has the same 6-pack of persistent homology, and often
	has slightly better performance.

	Guarantees (for both ``exact_precision=True`` and ``exact_precision=False``):

	- The returned complex is always a valid monotonic filtration
	  (``filtration.is_filtration() == True``).
	- Single-threaded (``max_num_threads=1``) and parallel executions produce
	  bitwise-identical filtration values and canonical boundary matrices.

See Also:
	:func:`delaunay_rips`, :func:`delaunay_cech`

)docstring",
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"delaunay_cech",
			[](const Eigen::MatrixXd&                          points,
			   const Eigen::Ref<const Eigen::VectorX<Colour>>& colours_ndarray,
			   const std::optional<int>                        max_num_threads,
			   const bool exact_precision) -> chalc::Filtration {
				const span<const Colour> colours(
					colours_ndarray.data(),
					static_cast<size_t>(colours_ndarray.size())
				);
				if (exact_precision) {
					if (max_num_threads == 1) {
						return delaunay_cech<ArithmeticPrecision::EXACT>(points, colours);
					}
					return delaunay_cech_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return delaunay_cech<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return delaunay_cech_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"delaunay_cech",
			[](const Eigen::MatrixXd&   points,
			   const vector<Colour>&    colours,
			   const std::optional<int> max_num_threads,
			   const bool               exact_precision) -> chalc::Filtration {
				if (exact_precision) {
					if (max_num_threads == 1) {
						return delaunay_cech<ArithmeticPrecision::EXACT>(points, colours);
					}
					return delaunay_cech_parallel<ArithmeticPrecision::EXACT>(
						points,
						colours,
						max_num_threads
					);
				}
				if (max_num_threads == 1) {
					return delaunay_cech<ArithmeticPrecision::DOUBLE>(points, colours);
				}
				return delaunay_cech_parallel<ArithmeticPrecision::DOUBLE>(
					points,
					colours,
					max_num_threads
				);
			},
			R"docstring(Compute the chromatic Delaunay--Čech filtration of a coloured point cloud.

Args:
	points : Numpy matrix whose columns are points in the point cloud.
	colours : List or numpy array of integers describing the colours of the points.
	max_num_threads: Keyword-only hint for the maximum number of parallel threads to use.
		If ``None``, the number of threads to use is automatically determined
		by the threading library (Intel OneAPI TBB). Note that this may be less
		than the number of available CPU cores depending on the number of points
		and the system load.
	exact_precision: Keyword-only flag selecting exact arithmetic vs. a hybrid approach
		(fast double precision with automatic exact-precision fallback). When ``False``
		(default), minimum enclosing balls are computed in IEEE-754 ``double`` using
		SVD with automatic exact fallback on ill-conditioned, near-degenerate, or
		monotonicity-inverting simplices. When ``True``, minimum enclosing balls are
		computed directly in exact arithmetic (``CGAL::Mpzf`` and CGAL's exact QP solver).

Returns:
	The chromatic Delaunay--Čech filtration.

Raises:
	ValueError :
		If any value in ``colours`` is
		>= :attr:`MaxColoursChromatic <chalc.chromatic.MaxColoursChromatic>` or < 0,
		if the length of ``colours`` does not match the number of points,
		or if ``max_num_threads`` is non-positive.
	RuntimeError:
		If the number of points, simplices per dimension, or stratified dimension
		exceeds internal integer capacity.

Notes:
	The chromatic Delaunay--Čech filtration of the point cloud
	has the same set of simplices as the chromatic alpha filtration,
	but with Čech filtration times. Despite the different filtration values,
	it has the same persistent homology as the chromatic alpha filtration.

	Guarantees (for both ``exact_precision=True`` and ``exact_precision=False``):

	- The returned complex is always a valid monotonic filtration
	  (``filtration.is_filtration() == True``).
	- Single-threaded (``max_num_threads=1``) and parallel executions produce
	  bitwise-identical filtration values and canonical boundary matrices.

See Also:
	:func:`alpha`, :func:`delaunay_rips`

)docstring",
			py::arg("points"),
			py::arg("colours"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		)
		.def(
			"intersect_with_cech",
			[](chalc::Filtration&       filtration,
			   const Eigen::MatrixXd&   points,
			   const std::optional<int> max_num_threads,
			   const bool               exact_precision) -> void {
				if (exact_precision) {
					if (max_num_threads == 1) {
						intersect_with_cech<ArithmeticPrecision::EXACT>(filtration, points);
					} else {
						intersect_with_cech_parallel<ArithmeticPrecision::EXACT>(
							filtration,
							points,
							max_num_threads
						);
					}
					return;
				}
				if (max_num_threads == 1) {
					intersect_with_cech<ArithmeticPrecision::DOUBLE>(filtration, points);
				} else {
					intersect_with_cech_parallel<ArithmeticPrecision::DOUBLE>(
						filtration,
						points,
						max_num_threads
					);
				}
			},
			R"docstring(Assign Čech filtration values in-place on an existing simplicial complex.

Args:
	filtration : Existing :class:`chalc.filtration.Filtration` whose filtration values
		will be overwritten in-place.
	points : Numpy matrix of shape ``(d, filtration.num_vertices)`` whose columns are
		the Euclidean coordinates of the vertices.
	max_num_threads: Keyword-only hint for the maximum number of parallel threads to use.
		If ``None``, the number of threads is chosen automatically by Intel OneAPI TBB.
	exact_precision: Keyword-only flag selecting exact arithmetic vs. hybrid double
		precision with automatic exact fallback (default ``False``).

Raises:
	ValueError :
		If ``points`` does not have ``filtration.num_vertices`` columns, has non-positive
		ambient dimension, contains non-finite coordinates, or if ``max_num_threads`` is
		non-positive.

See Also:
	:func:`delaunay_cech`

)docstring",
			py::arg("filtration"),
			py::arg("points"),
			py::kw_only(),
			py::arg("max_num_threads") = py::none(),
			py::arg("exact_precision") = false
		);
}
