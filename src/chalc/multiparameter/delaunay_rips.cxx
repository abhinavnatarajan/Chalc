#include <algorithm>
#include <bit>
#include <chalc/multiparameter/delaunay_rips.h>
#include <utility>

namespace chalc::multiparameter {

DelRipsEngine::DelRipsEngine(
	Eigen::MatrixXd          points,
	std::vector<Colour>      colours,
	const std::optional<int> max_num_threads
) :
	ChromaticMultifiltrationBase(
		std::move(points),
		std::move(colours),
		BaseComplexKind::Delaunay,
		max_num_threads
	) {
	if (dimension() >= 1) {
		const Index num_edges = base_complex_.size_in_dimension(1);
		edge_lengths_.resize(num_edges);
		for (Index edge_id = 0; edge_id < num_edges; ++edge_id) {
			const auto verts       = verts_of(1, edge_id);
			edge_lengths_[edge_id] = (points_.col(static_cast<Eigen::Index>(verts[0])) -
			                          points_.col(static_cast<Eigen::Index>(verts[1])))
			                             .norm();
		}
	}
}

auto DelRipsEngine::get_mono_radius(
	const Index                  dim,
	const Index                  id,
	const std::span<const Index> verts
) const -> std::optional<double> {
	if (std::popcount(base_complex_.colours_at(dim, id)) != 1) {
		return std::nullopt;
	}
	if (dim == 1) {
		return 0.5 * edge_lengths_[id];
	}
	// For a monochromatic Delaunay--Rips simplex of dimension >= 2, the uniform
	// birth radius is half the Euclidean diameter of its vertex set.
	double max_edge_len = 0.0;
	for (size_t i = 0; i < verts.size(); ++i) {
		const auto point_u = points_.col(static_cast<Eigen::Index>(verts[i]));
		for (size_t j = i + 1; j < verts.size(); ++j) {
			const double edge_len =
				(point_u - points_.col(static_cast<Eigen::Index>(verts[j]))).norm();
			max_edge_len = std::max(edge_len, max_edge_len);
		}
	}
	return 0.5 * max_edge_len;
}

auto DelRipsEngine::is_born_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	if (dim == 1) {
		const double radius_sum = radii[colours_[verts[0]]] + radii[colours_[verts[1]]];
		return edge_lengths_[id] <= radius_sum * (1.0 + GEOM_TOL);
	}
	// Check every pairwise edge overlap condition ||x_u - x_v|| <= r_{mu(u)} + r_{mu(v)}.
	for (size_t i = 0; i < verts.size(); ++i) {
		const Index  vert_u  = verts[i];
		const double rad_u   = radii[colours_[vert_u]];
		const auto   point_u = points_.col(static_cast<Eigen::Index>(vert_u));
		for (size_t j = i + 1; j < verts.size(); ++j) {
			const Index  vert_v = verts[j];
			const double pair_dist =
				(point_u - points_.col(static_cast<Eigen::Index>(vert_v))).norm();
			if (pair_dist > (rad_u + radii[colours_[vert_v]]) * (1.0 + GEOM_TOL)) {
				return false;
			}
		}
	}
	return true;
}

auto DelRipsEngine::ray_birth_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& ray_dir,
	const double                             upper_ray_param,
	const double                             lower_ray_param,
	const bool                               expand_upper_bound,
	const double                             ray_param_tol
) const -> std::optional<double> {
	(void)ray_param_tol;
	// Exact closed-form birth along r(t) = t * ray_dir:
	//     t*(sigma) = max_{u < v in sigma} ||x_u - x_v||_2 / (q_{mu(u)} + q_{mu(v)}).
	double birth_time = std::max(0.0, lower_ray_param);
	if (dim == 1) {
		const double speed_sum = ray_dir[colours_[verts[0]]] + ray_dir[colours_[verts[1]]];
		birth_time             = std::max(birth_time, edge_lengths_[id] / speed_sum);
	} else {
		for (size_t i = 0; i < verts.size(); ++i) {
			const Index  vert_u  = verts[i];
			const double speed_u = ray_dir[colours_[vert_u]];
			const auto   point_u = points_.col(static_cast<Eigen::Index>(vert_u));
			for (size_t j = i + 1; j < verts.size(); ++j) {
				const Index  vert_v = verts[j];
				const double pair_dist =
					(point_u - points_.col(static_cast<Eigen::Index>(vert_v))).norm();
				const double edge_birth = pair_dist / (speed_u + ray_dir[colours_[vert_v]]);
				birth_time              = std::max(edge_birth, birth_time);
			}
		}
	}
	if (!expand_upper_bound && birth_time > upper_ray_param * (1.0 + GEOM_TOL)) {
		return std::nullopt;
	}
	return birth_time;
}

auto DelRipsEngine::grid_corners_pair(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Colour                             col_0,
	const Colour                             col_1,
	const Eigen::Ref<const Eigen::VectorXd>& axis_0,
	const Eigen::Ref<const Eigen::VectorXd>& axis_1
) const -> std::vector<GridTuple> {
	if (dim == 1) {
		return grid_corners_bichromatic_edge(
			verts,
			col_0,
			col_1,
			axis_0,
			axis_1,
			edge_lengths_[id]
		);
	}
	return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
}

}  // namespace chalc::multiparameter
