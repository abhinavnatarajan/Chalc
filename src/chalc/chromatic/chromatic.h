#pragma once
#ifndef CHROMATIC_H
	#define CHROMATIC_H

	#include <CGAL/tags.h>
	#include <Eigen/Dense>
	#include <chalc/filtration/filtration.h>
	#include <cstdint>
	#include <optional>
	#include <span>

namespace chalc {

// Arithmetic precision mode for computing chromatic filtration values.
// - EXACT: computes filtration values using exact CGAL::Mpzf / Quotient<Mpzf> arithmetic and
//   CGAL's exact QP solver.
// - DOUBLE: computes filtration values in IEEE-754 double precision (using Eigen SVD inside
//   ConstrainedMiniball) with automatic single-simplex fallback to exact arithmetic whenever
//   ill-conditioning, near-degeneracy, or monotonicity inversion is detected. Guarantees a valid
//   filtration (is_filtration() == true) and bitwise-identical results across single-threaded
//   and parallel executions.
enum class ArithmeticPrecision : std::uint8_t {
	EXACT,
	DOUBLE
};

// Compute the chromatic Delaunay triangulation of a coloured point cloud.
//
// Parameters:
//   points:  (ambient_dim x num_points) column-major matrix of finite, pairwise-
//            distinct Euclidean point coordinates in R^d.
//   colours: colour label for each point (length == points.cols()), with values
//            in [0, MAX_NUM_COLOURS - 1].
//
// Each point x_i of colour c_i is lifted to R^{d + s - 1} by appending the
// standard simplex vertex corresponding to c_i, triangulated with CGAL's
// Delaunay triangulation, and returned as an unweighted Filtration (all
// filtration values initialized to 0.0) with colour bitmasks propagated across
// all simplices.
template <typename Concurrency_tag = CGAL::Sequential_tag>
auto delaunay(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the 1-parameter chromatic Delaunay--Rips filtration (single-threaded).
// Each simplex's filtration value equals the maximum pairwise Euclidean distance
// among its vertices (with vertices at 0.0) inside the chromatic Delaunay complex.
//
// Parameters:
//   points:  (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours: colour label for each point (length == points.cols()).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_rips(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the 1-parameter chromatic Delaunay--Rips filtration with TBB
// parallelisation. Produces bitwise-identical filtration values to
// `delaunay_rips<Precision>` for both EXACT and DOUBLE precision modes.
//
// Parameters:
//   points:          (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours:         colour label for each point (length == points.cols()).
//   max_num_threads: optional cap on TBB worker concurrency (nullopt uses TBB default).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_rips_parallel(
	const Eigen::MatrixXd&  points,
	std::span<const Colour> colours,
	std::optional<int>      max_num_threads = std::nullopt
) -> Filtration;

// Compute the 1-parameter chromatic alpha filtration (single-threaded).
// Each simplex's filtration value is the minimum radius r >= 0 at which the
// chromatic Voronoi cells clipped by balls of radius r around its vertices have
// a non-empty common intersection (equivalently, the smallest constrained
// enclosing ball whose stack satisfies the empty-interior chromatic Delaunay
// condition), propagated downwards for monotonicity.
//
// Parameters:
//   points:  (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours: colour label for each point (length == points.cols()).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto alpha(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the 1-parameter chromatic alpha filtration with TBB parallelisation.
// Produces bitwise-identical filtration values to `alpha<Precision>` for both
// EXACT and DOUBLE precision modes.
//
// Parameters:
//   points:          (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours:         colour label for each point (length == points.cols()).
//   max_num_threads: optional cap on TBB worker concurrency (nullopt uses TBB default).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto alpha_parallel(
	const Eigen::MatrixXd&  points,
	std::span<const Colour> colours,
	std::optional<int>      max_num_threads = std::nullopt
) -> Filtration;

// Compute 1-parameter Čech filtration values in-place on an existing simplicial
// complex `filt` (single-threaded). Every simplex receives the radius of the
// minimum enclosing ball of its vertices in `points`, with exact monotonicity
// verification across faces.
//
// Parameters:
//   filt:   simplicial complex whose filtration values will be overwritten in-place.
//   points: (ambient_dim x num_points) matrix of finite, pairwise-distinct points
//           with `points.cols() == filt.num_vertices()`.
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
void intersect_with_cech(Filtration& filt, const Eigen::MatrixXd& points);

// Compute 1-parameter Čech filtration values in-place on an existing simplicial
// complex `filt` with TBB parallelisation. Produces bitwise-identical filtration
// values to `intersect_with_cech<Precision>` for both EXACT and DOUBLE modes.
//
// Parameters:
//   filt:            simplicial complex whose filtration values will be overwritten.
//   points:          (ambient_dim x num_points) matrix with `points.cols() == filt.num_vertices()`.
//   max_num_threads: optional cap on TBB worker concurrency (nullopt uses TBB default).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
void intersect_with_cech_parallel(
	Filtration&            filt,
	const Eigen::MatrixXd& points,
	std::optional<int>     max_num_threads = std::nullopt
);

// Compute the 1-parameter chromatic Delaunay--Čech filtration (single-threaded)
// by building the chromatic Delaunay complex and populating Čech minimum
// enclosing ball radii in-place via `intersect_with_cech<Precision>`.
//
// Parameters:
//   points:  (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours: colour label for each point (length == points.cols()).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_cech(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the 1-parameter chromatic Delaunay--Čech filtration with TBB
// parallelisation. Produces bitwise-identical filtration values to
// `delaunay_cech<Precision>` for both EXACT and DOUBLE precision modes.
//
// Parameters:
//   points:          (ambient_dim x num_points) matrix of finite, pairwise-distinct points.
//   colours:         colour label for each point (length == points.cols()).
//   max_num_threads: optional cap on TBB worker concurrency (nullopt uses TBB default).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_cech_parallel(
	const Eigen::MatrixXd&  points,
	std::span<const Colour> colours,
	std::optional<int>      max_num_threads = std::nullopt
) -> Filtration;
}  // namespace chalc

#endif
