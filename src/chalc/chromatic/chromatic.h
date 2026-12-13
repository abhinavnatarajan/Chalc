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

// Compute a Delaunay triangulation from a collection of coordinate vectors.
template <typename Concurrency_tag = CGAL::Sequential_tag>
auto delaunay(const Eigen::MatrixXd& X, std::span<const Colour> colours) -> Filtration;

// Compute the chromatic Delaunay--Rips filtration (single-threaded).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_rips(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the chromatic Delaunay--Rips filtration with TBB parallelisation.
// Produces bitwise-identical filtration values to delaunay_rips<Precision> for both
// EXACT and DOUBLE precision modes.
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_rips_parallel(
	const Eigen::MatrixXd&   points,
	std::span<const Colour>  colours,
	const std::optional<int> max_num_threads = std::nullopt
) -> Filtration;

// Compute the chromatic alpha filtration (single-threaded).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto alpha(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the chromatic alpha filtration with TBB parallelisation.
// Produces bitwise-identical filtration values to alpha<Precision> for both
// EXACT and DOUBLE precision modes.
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto alpha_parallel(
	const Eigen::MatrixXd&   points,
	std::span<const Colour>  colours,
	const std::optional<int> max_num_threads = std::nullopt
) -> Filtration;

// Compute Čech filtration values in-place on an existing simplicial complex (single-threaded).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
void intersect_with_cech(Filtration& filt, const Eigen::MatrixXd& points);

// Compute Čech filtration values in-place on an existing simplicial complex with TBB
// parallelisation. Produces bitwise-identical filtration values to
// intersect_with_cech<Precision> for both EXACT and DOUBLE precision modes.
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
void intersect_with_cech_parallel(
	Filtration&              filt,
	const Eigen::MatrixXd&   points,
	const std::optional<int> max_num_threads = std::nullopt
);

// Compute the chromatic Delaunay--Čech filtration (single-threaded).
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_cech(const Eigen::MatrixXd& points, std::span<const Colour> colours) -> Filtration;

// Compute the chromatic Delaunay--Čech filtration with TBB parallelisation.
// Produces bitwise-identical filtration values to delaunay_cech<Precision> for both
// EXACT and DOUBLE precision modes.
template <ArithmeticPrecision Precision = ArithmeticPrecision::EXACT>
auto delaunay_cech_parallel(
	const Eigen::MatrixXd&   points,
	std::span<const Colour>  colours,
	const std::optional<int> max_num_threads = std::nullopt
) -> Filtration;
}  // namespace chalc

#endif
