#pragma once

#include <chalc/multifiltration/base.h>
#include <vector>

namespace chalc::multifiltration {

// C++ engine for the multiparameter chromatic Delaunay--Rips filtration.
//
// A simplex sigma in Del(X, mu) is born in the interior regime (all present
// colour radii strictly positive) iff every pair of vertices u, v in sigma has
// overlapping balls:
//     ||x_u - x_v||_2 <= (r_{mu(u)} + r_{mu(v)}) * (1 + GEOM_TOL).
// Because this condition depends solely on the 1-skeleton (flag property),
// `facet_determined_above_dim()` returns 1 so every simplex of dimension >= 2
// is obtained during grid discretization, `filtration_at`, and `slice_along_ray`
// directly from its codimension-1 facets, and every 1-simplex is solved in
// closed form with zero nonlinear solver calls.
class DelRipsEngine final : public ChromaticMultifiltrationBase {
  public:
	DelRipsEngine(Eigen::MatrixXd points, std::vector<Colour> colours);

  protected:
	[[nodiscard]]
	auto facet_determined_above_dim() const noexcept -> Index override {
		return 1;
	}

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
	auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> override {
		if (dim == 0) {
			return 0.0;
		}
		if (dim == 1) {
			return 0.5 * edge_lengths_[id];
		}
		return std::nullopt;
	}

	[[nodiscard]]
	auto ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		double                                   t_bound,
		double                                   lo_bound,
		bool                                     expand,
		double                                   tol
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
	// Precomputed Euclidean lengths of all 1-simplices in `base_complex_`,
	// indexed directly by dense edge ID.
	std::vector<double> edge_lengths_;
};

}  // namespace chalc::multifiltration
