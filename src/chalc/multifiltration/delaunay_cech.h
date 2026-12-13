#pragma once

#include <Eigen/Core>
#include <chalc/multifiltration/base.h>
#include <vector>

namespace chalc::multifiltration {

// Test whether a finite family of closed Euclidean disks D(c_k, r_k) in R^2 has non-empty
// common intersection (exact finite witness test over disk centers and circle-circle crossings).
[[nodiscard]]
auto disks_intersect_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool;

// Exact Euclidean distance from `target` to the 2-ball intersection D(center_a, r_a) cap
// D(center_b, r_b) in R^d (d >= 2), or +inf if empty or either radius is non-positive.
[[nodiscard]]
auto delcech_two_ball_dist_nd_scalar(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	double                                   radius_a,
	double                                   radius_b
) -> double;

// Vectorized 2-ball intersection distance over paired 1D radius arrays (radii_a, radii_b).
[[nodiscard]]
auto delcech_two_ball_dist_nd(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& radii_a,
	const Eigen::Ref<const Eigen::VectorXd>& radii_b
) -> Eigen::VectorXd;

// Exact closed-form Euclidean distance from `target` to the intersection of three balls in R^d
// (d >= 3), enumerating all KKT active-set groups (0, 1, 2, and 3 active spheres).
[[nodiscard]]
auto delcech_three_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> double;

// Vectorized specialization of delcech_three_ball_dist_nd for three equal-radius balls swept
// across `radii_arr` (used for 2-colour (3, 1) tetrahedra in d >= 3).
[[nodiscard]]
auto delcech_three_equal_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii_arr,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> Eigen::VectorXd;

// C++ engine for the multiparameter chromatic Delaunay--Cech filtration.
// Precomputes exact 1-parameter Cech radii on monochromatic simplices only (via in-place
// chalc::intersect_with_cech_parallel) and dispatches closed-form 2-ball / 3-ball / 2D-disk
// paths before falling back to the C++ NLopt SLSQP solver in _solver.h for d >= 3.
class DelCechEngine final : public ChromaticMultifiltrationBase {
  public:
	DelCechEngine(Eigen::MatrixXd points, std::vector<Colour> colours);

  protected:
	[[nodiscard]]
	auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool override;

	[[nodiscard]]
	auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> override;

	[[nodiscard]]
	auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> override;

	[[nodiscard]]
	auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double> override;

	[[nodiscard]]
	auto pick_drop_colour(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour> override;

	[[nodiscard]]
	auto min_radius_for_colour(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> std::optional<double> override;

	[[nodiscard]]
	auto grid_corners_pair(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		Colour                                   col_0,
		Colour                                   col_1,
		const Eigen::Ref<const Eigen::VectorXd>& axis_0,
		const Eigen::Ref<const Eigen::VectorXd>& axis_1
	) const -> std::vector<GridTuple> override;

  private:
	struct SingletonInfo {
		Colour single_colour{0};
		Index  single_vert{INVALID_IDX};
	};

	[[nodiscard]]
	auto find_singleton_colour(
		std::span<const Index>              verts,
		const std::vector<Eigen::VectorXd>* axes = nullptr
	) const -> std::optional<SingletonInfo>;

	// Monochromatic Cech radii indexed by [dim][id] (NaN for polychromatic simplices).
	std::vector<std::vector<double>> mono_radius_by_dim_;
};

}  // namespace chalc::multifiltration
