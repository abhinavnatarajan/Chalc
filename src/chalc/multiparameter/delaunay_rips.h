#pragma once

#include <chalc/multiparameter/base.h>
#include <vector>

namespace chalc::multiparameter {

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
	// Construct the multiparameter Delaunay--Rips engine on the unweighted
	// chromatic Delaunay complex Del(X, mu) and precompute all 1-simplex lengths.
	DelRipsEngine(
		Eigen::MatrixXd     points,
		std::vector<Colour> colours,
		std::optional<int>  max_num_threads = std::nullopt
	);

  protected:
	// Flag-complex cutoff: every simplex of dimension >= 2 is determined by its
	// codimension-1 facets (ultimately its 1-skeleton).
	[[nodiscard]]
	auto facet_determined_above_dim() const noexcept -> Index override {
		return 1;
	}

	// Interior membership test checking pairwise ball overlap across `verts`.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool override;

	// Return half the maximum edge length for a monochromatic simplex, or
	// std::nullopt if polychromatic. Precondition: `verts == verts_of(dim, id)`.
	[[nodiscard]]
	auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> override;

	// Return exact 1-parameter diagonal birth time (0.0 for vertices, half edge
	// length for edges, std::nullopt for dim >= 2 which are handled via facets).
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

	// Exact closed-form interior ray birth parameter:
	//     t*(sigma) = max_{u < v in sigma} ||x_u - x_v||_2 / (q_{mu(u)} + q_{mu(v)}).
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
		double                                   upper_ray_param,
		double                                   lower_ray_param,
		bool                                     expand_upper_bound,
		double                                   ray_param_tol
	) const -> std::optional<double> override;

	// Closed-form 2-colour grid corners for bichromatic edges (`dim == 1`),
	// delegating higher dimensions to `grid_corners_pair_generic`.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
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

}  // namespace chalc::multiparameter
