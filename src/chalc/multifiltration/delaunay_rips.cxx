#include <algorithm>
#include <bit>
#include <chalc/multifiltration/delaunay_rips.h>
#include <limits>
#include <utility>

namespace chalc::multifiltration {

DelRipsEngine::DelRipsEngine(Eigen::MatrixXd points, std::vector<Colour> colours) :
	ChromaticMultifiltrationBase(std::move(points), std::move(colours)) {
	if (dimension() >= 1) {
		const Index num_edges = base_complex_.size_in_dimension(1);
		edge_len_.resize(num_edges);
		for (Index id = 0; id < num_edges; ++id) {
			const auto verts = verts_of(1, id);
			edge_len_[id]    = (points_.col(static_cast<Eigen::Index>(verts[0])) -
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
		return 0.5 * edge_len_[id];
	}
	double max_len = 0.0;
	for (size_t i = 0; i < verts.size(); ++i) {
		const auto pt_u = points_.col(static_cast<Eigen::Index>(verts[i]));
		for (size_t j = i + 1; j < verts.size(); ++j) {
			const double d = (pt_u - points_.col(static_cast<Eigen::Index>(verts[j]))).norm();
			if (d > max_len) {
				max_len = d;
			}
		}
	}
	return 0.5 * max_len;
}

auto DelRipsEngine::is_born_interior(
	const Index                              dim,
	const Index                              id,
	const std::span<const Index>             verts,
	const Eigen::Ref<const Eigen::VectorXd>& radii
) const -> bool {
	if (dim == 1) {
		const double r_sum = radii[colours_[verts[0]]] + radii[colours_[verts[1]]];
		return edge_len_[id] <= r_sum * (1.0 + GEOM_TOL);
	}
	for (size_t i = 0; i < verts.size(); ++i) {
		const Index  u    = verts[i];
		const double r_u  = radii[colours_[u]];
		const auto   pt_u = points_.col(static_cast<Eigen::Index>(u));
		for (size_t j = i + 1; j < verts.size(); ++j) {
			const Index  v    = verts[j];
			const double dist = (pt_u - points_.col(static_cast<Eigen::Index>(v))).norm();
			if (dist > (r_u + radii[colours_[v]]) * (1.0 + GEOM_TOL)) {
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
	const double                             t_bound,
	const double                             lo_bound,
	const bool                               expand,
	const double                             tol
) const -> std::optional<double> {
	(void)tol;
	double birth_time = std::max(0.0, lo_bound);
	if (dim == 1) {
		const double speed_sum = ray_dir[colours_[verts[0]]] + ray_dir[colours_[verts[1]]];
		birth_time             = std::max(birth_time, edge_len_[id] / speed_sum);
	} else {
		for (size_t i = 0; i < verts.size(); ++i) {
			const Index  u       = verts[i];
			const double speed_u = ray_dir[colours_[u]];
			const auto   pt_u    = points_.col(static_cast<Eigen::Index>(u));
			for (size_t j = i + 1; j < verts.size(); ++j) {
				const Index  v          = verts[j];
				const double dist       = (pt_u - points_.col(static_cast<Eigen::Index>(v))).norm();
				const double edge_birth = dist / (speed_u + ray_dir[colours_[v]]);
				if (edge_birth > birth_time) {
					birth_time = edge_birth;
				}
			}
		}
	}
	if (!expand && birth_time > t_bound * (1.0 + GEOM_TOL)) {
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
		constexpr double inf      = std::numeric_limits<double>::infinity();
		const double     edge_len = edge_len_[id];
		Eigen::VectorXd  r1_star(axis_0.size());
		for (Eigen::Index i = 0; i < axis_0.size(); ++i) {
			r1_star[i] = (axis_0[i] > 0.0) ? std::max(0.0, edge_len - axis_0[i]) : inf;
		}
		const double r1_at_zero_r0 =
			axis_has_zero(axis_0) ? boundary_min_other_radius(verts, col_0) : inf;
		const double r0_at_zero_r1 =
			axis_has_zero(axis_1) ? boundary_min_other_radius(verts, col_1) : inf;
		return corners_from_curve_2d(axis_0, axis_1, r1_star, r1_at_zero_r0, r0_at_zero_r1);
	}
	return grid_corners_pair_generic(dim, id, verts, col_0, col_1, axis_0, axis_1);
}

}  // namespace chalc::multifiltration
