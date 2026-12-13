#pragma once

#include <chalc/multifiltration/base.h>
#include <vector>

namespace chalc::multifiltration {

// C++ engine for the multiparameter chromatic Delaunay--Rips filtration.
// Every simplex of dimension >= 2 is determined purely by its codimension-1 facets (flag property),
// and ray births / 2-colour edge curves are computed in closed form with zero solver calls.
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
			return 0.5 * edge_len_[id];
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
	// Euclidean lengths of all 1-simplices in base_complex_, indexed directly by dense edge ID.
	std::vector<double> edge_len_;
};

}  // namespace chalc::multifiltration
