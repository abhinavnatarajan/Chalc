#pragma once

#include <Eigen/Core>
#include <chalc/multiparameter/base.h>
#include <vector>

namespace chalc::multiparameter {

// Test whether a finite family of closed Euclidean disks D(c_k, r_k) in R^2
// has non-empty common intersection, using the exact finite witness criterion:
// by Helly's theorem and the geometry of convex lens boundaries in the plane,
// \bigcap_k D(c_k, r_k) is non-empty iff at least one disk center c_i or
// pairwise circle-circle intersection point S_i \cap S_j lies in every disk.
//
// Parameters:
//   centers: matrix of shape (2, num_disks) whose k-th column is center c_k.
//   radii:   vector of length `num_disks` containing radii r_k.
//
// Throws std::invalid_argument on shape mismatch.
[[nodiscard]]
auto disks_intersect_2d(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) -> bool;

// Compute the exact Euclidean distance from `target` in R^d (d >= 2) to the
// intersection of two closed Euclidean balls D(center_a, radius_a) \cap
// D(center_b, radius_b), or +inf if the intersection is empty or either radius
// is non-positive.
//
// By rotational symmetry around the line through `center_a` and `center_b`,
// the entire configuration reduces to the 2D plane spanned by `center_b -
// center_a` and `target - center_a`, where the minimum distance is attained
// either at `target` (interior), a radial projection onto one sphere, or a
// lens corner on S_a \cap S_b.
[[nodiscard]]
auto delcech_two_ball_dist_nd_scalar(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	double                                   radius_a,
	double                                   radius_b
) -> double;

// Vectorized counterpart of `delcech_two_ball_dist_nd_scalar`, projecting
// `(center_a, center_b, target)` into the shared 2D symmetry plane once and
// evaluating the exact distance across paired radius arrays `(radii_a[i],
// radii_b[i])`. Used to sweep 2-colour (2, 1) triangles in O(N) time.
[[nodiscard]]
auto delcech_two_ball_dist_nd(
	const Eigen::Ref<const Eigen::VectorXd>& center_a,
	const Eigen::Ref<const Eigen::VectorXd>& center_b,
	const Eigen::Ref<const Eigen::VectorXd>& target,
	const Eigen::Ref<const Eigen::VectorXd>& radii_a,
	const Eigen::Ref<const Eigen::VectorXd>& radii_b
) -> Eigen::VectorXd;

// Compute the exact closed-form Euclidean distance from `target` in R^d
// (d >= 3) to the intersection of three closed Euclidean balls
// D(c_0, r_0) \cap D(c_1, r_1) \cap D(c_2, r_2), or +inf if empty.
//
// Enumerates all four Karush-Kuhn-Tucker (KKT) active-set groups for minimizing
// ||y - target||_2 over \bigcap_{k=0}^2 D(c_k, r_k):
//   - Group 0 (0 active spheres): `target` already lies inside all 3 balls -> 0.
//   - Group 1 (1 active sphere): radial projection of `target` onto S_i.
//   - Group 2 (2 active spheres): closest point to `target` on the codimension-2
//     sphere S_i \cap S_j, checked for membership in the third ball D_k.
//   - Group 3 (3 active spheres): closest point to `target` on the codimension-3
//     sphere S_0 \cap S_1 \cap S_2.
[[nodiscard]]
auto delcech_three_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> double;

// Vectorized specialization of `delcech_three_ball_dist_nd` for three balls
// sharing an identical swept radius `r = radii_arr[k]` (used for 2-colour
// (3, 1) tetrahedra in ambient dimensions d >= 3).
//
// When r_0 = r_1 = r_2 = r, every radical plane passes through an edge midpoint
// and the triple-sphere radical foot is the fixed triangle circumcenter, so all
// geometric projections for KKT Groups 0, 1, 2, and 3 are precomputed once
// before evaluating the scalar radius sweep in O(radii_arr.size()) time.
[[nodiscard]]
auto delcech_three_equal_ball_dist_nd(
	const Eigen::Ref<const Eigen::MatrixXd>& centers,
	const Eigen::Ref<const Eigen::VectorXd>& radii_arr,
	const Eigen::Ref<const Eigen::VectorXd>& target
) -> Eigen::VectorXd;

// C++ engine for the multiparameter chromatic Delaunay--Čech filtration.
//
// A simplex sigma in Del(X, mu) is born in the interior regime (all present
// colour radii strictly positive) iff the closed Euclidean balls
// { D(x_v, r_{mu(v)}) : v in sigma } have non-empty common intersection.
// During construction, `base_complex_` is populated once via
// `chalc::delaunay_cech_parallel<DOUBLE>` (BaseComplexKind::DelCech), giving
// exact 1-parameter Čech birth radii directly on `base_complex_` for both
// monochromatic fast paths and polychromatic diagonal birth bounds t*(sigma)
// used in grid pruning. Interior queries and grid sweeps dispatch closed-form
// 1D, 2D-disk, 2-ball, and 3-ball KKT formulas before falling back to NLopt
// SLSQP (`_solver.h`) for general d >= 3 configurations without a singleton colour.
class DelCechEngine final : public ChromaticMultifiltrationBase {
  public:
	// Construct the multiparameter Delaunay--Čech engine on the full 1-parameter
	// chromatic Delaunay--Čech filtration.
	DelCechEngine(
		Eigen::MatrixXd     points,
		std::vector<Colour> colours,
		std::optional<int>  max_num_threads = std::nullopt
	);

  protected:
	// Interior membership test checking whether {D(x_v, r_{mu(v)}) : v in verts}
	// has non-empty common intersection. Precondition: `verts == verts_of(dim, id)`.
	[[nodiscard]]
	auto is_born_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& radii
	) const -> bool override;

	// Return the precomputed 1-parameter Čech radius from `base_complex_` if
	// simplex `(dim, id)` is monochromatic (`dim >= 1`), or std::nullopt otherwise.
	[[nodiscard]]
	auto get_mono_radius(Index dim, Index id, std::span<const Index> verts) const
		-> std::optional<double> override;

	// Return the exact 1-parameter diagonal Čech birth time t*(sigma) stored on
	// `base_complex_` (0.0 for vertices, `base_complex_.value_at(dim, id)` for dim >= 1).
	[[nodiscard]]
	auto diagonal_birth_time(Index dim, Index id) const noexcept -> std::optional<double> override {
		if (dim == 0) {
			return 0.0;
		}
		return base_complex_.value_at(dim, id);
	}

	// Exact closed-form interior ray birth for monochromatic simplices and
	// bichromatic edges; returns std::nullopt for higher-dimensional polychromatic
	// simplices so `ray_birth_interior` bisects using closed-form ball predicates.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto closed_form_ray_birth_interior(
		Index                                    dim,
		Index                                    id,
		std::span<const Index>                   verts,
		const Eigen::Ref<const Eigen::VectorXd>& ray_dir
	) const -> std::optional<double> override;

	// Pick a singleton colour appearing on exactly one vertex of `verts` (preferring
	// the longest grid axis) to eliminate via Euclidean ball projection, or
	// std::nullopt if every present colour has multiplicity >= 2.
	// Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto pick_drop_colour(
		Index                               dim,
		Index                               id,
		std::span<const Index>              verts,
		std::span<const Colour>             present,
		const std::vector<Eigen::VectorXd>& axes
	) const -> std::optional<Colour> override;

	// Compute the exact minimum birth radius for a singleton colour `target_col`
	// via closed-form 1D/edge/2-ball/3-ball projection (or SLSQP for >= 4 other
	// vertices). Precondition: `(dim, id)` corresponds to sorted `verts` in `base_complex_`.
	[[nodiscard]]
	auto min_radius_for_colour(
		Index                                      dim,
		Index                                      id,
		std::span<const Index>                     verts,
		Colour                                     target_col,
		const std::array<double, MAX_NUM_COLOURS>& other_radii
	) const -> std::optional<double> override;

	// Closed-form 2-colour grid sweeps for bichromatic edges, (2, 1) triangles,
	// and (3, 1) tetrahedra; falls back to `grid_corners_pair_generic` otherwise.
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
	// Identifies a colour appearing on exactly one vertex of a simplex.
	// When such a singleton colour exists, its minimum birth radius equals the
	// Euclidean distance from `single_vert` to the intersection of the other
	// vertices' balls (a single convex projection / closed-form formula).
	struct SingletonColourInfo {
		Colour single_colour{0};
		Index  single_vert{INVALID_IDX};
	};

	// Return a colour appearing on exactly one vertex of `verts` (breaking ties
	// in favour of the longest grid axis when `axes` is non-null), or
	// std::nullopt if every colour in `verts` has multiplicity >= 2.
	[[nodiscard]]
	auto find_singleton_colour(
		std::span<const Index>              verts,
		const std::vector<Eigen::VectorXd>* axes = nullptr
	) const -> std::optional<SingletonColourInfo>;
};

}  // namespace chalc::multiparameter
