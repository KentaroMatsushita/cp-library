#pragma once
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("no-fast-math")
#endif
#include "base.hpp"
#include "delaunay.hpp"
#include "halfplane.hpp"
#include <algorithm>
#include <cstddef>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cp_geometry {

enum class VoronoiEdgeKind { segment, ray, line };

// origin + direction*t, with t in [0,1], [0,+inf), or (-inf,+inf).
// Site indices always refer to the ORIGINAL input, using its duplicate owner.
template <class T> struct VoronoiEdgeT {
    std::size_t first_site, second_site;
    VoronoiEdgeKind kind;
    PointT<T> origin, direction;

    bool contains_parameter(T parameter) const {
        if (kind == VoronoiEdgeKind::line) return true;
        if (parameter < -tolerance<T>()) return false;
        return kind == VoronoiEdgeKind::ray || parameter <= 1 + tolerance<T>();
    }

    // Clip any kind of edge to a closed finite rectangle. A point contact is
    // returned twice. No intersection => nullopt. O(1).
    std::optional<std::pair<PointT<T>, PointT<T>>> clip(PointT<T> lower, PointT<T> upper) const {
        if (!is_finite(lower.x) || !is_finite(lower.y) || !is_finite(upper.x) ||
            !is_finite(upper.y) || !(lower.x < upper.x && lower.y < upper.y)) {
            throw std::invalid_argument("invalid Voronoi clipping box");
        }
        std::optional<T> left, right;
        if (kind != VoronoiEdgeKind::line) left = T(0);
        if (kind == VoronoiEdgeKind::segment) right = T(1);
        auto restrict_axis = [&](T coordinate, T speed, T minimum, T maximum) {
            if (speed == 0) {
                return coordinate >= minimum - tolerance<T>() &&
                       coordinate <= maximum + tolerance<T>();
            }
            T a = (minimum - coordinate) / speed, b = (maximum - coordinate) / speed;
            if (a > b) std::swap(a, b);
            if (!left || a > *left) left = a;
            if (!right || b < *right) right = b;
            return !left || !right || *left <= *right;
        };
        if (!restrict_axis(origin.x, direction.x, lower.x, upper.x) ||
            !restrict_axis(origin.y, direction.y, lower.y, upper.y)) {
            return std::nullopt;
        }
        if (!left || !right) return std::nullopt;
        return std::pair<PointT<T>, PointT<T>>{origin + direction * (*left),
                                              origin + direction * (*right)};
    }

    // Intersection with a CLOSED segment. A coinciding overlap returns its
    // endpoints, not an infinite list. O(1), ordered from first toward second.
    std::vector<PointT<T>> segment_intersections(PointT<T> first, PointT<T> second) const {
        const T squared_length = norm2(direction);
        if (squared_length == 0) return {};
        const PointT<T> side = second - first, delta = first - origin;
        const auto collinear = [&] {
            if constexpr (is_floating_v<T>)
                return scalar_abs(cross(direction / length(direction), delta)) <= tolerance<T>();
            else
                return cross(direction, delta) == 0;
        };
        if (first.x == second.x && first.y == second.y) {
            T parameter = dot(delta, direction) / squared_length;
            if (contains_parameter(parameter) && collinear()) return {first};
            return {};
        }
        const T determinant = cross(direction, side);
        if (determinant != 0) {
            const T t = cross(delta, side) / determinant;
            const T u = cross(delta, direction) / determinant;
            if (!contains_parameter(t) || u < -tolerance<T>() || u > 1 + tolerance<T>()) return {};
            return {first + side * std::clamp(u, T(0), T(1))};
        }
        if (!collinear()) return {};
        T a = dot(first - origin, direction) / squared_length;
        T b = dot(second - origin, direction) / squared_length;
        T left = std::min(a, b), right = std::max(a, b);
        if (kind != VoronoiEdgeKind::line) left = std::max(left, T(0));
        if (kind == VoronoiEdgeKind::segment) right = std::min(right, T(1));
        if (left > right) return {};
        PointT<T> p = origin + direction * left, q = origin + direction * right;
        if (a > b) std::swap(p, q);
        if (near(p, q)) return {p};
        return {p, q};
    }
};

template <class T> struct VoronoiVertexT {
    PointT<T> point;
    std::size_t site; // One incident site, in the original input.
};

namespace voronoi_detail {
template <class T = Real> inline void validate_box(PointT<T> lower, PointT<T> upper) {
    if (!is_finite(lower.x) || !is_finite(lower.y) || !is_finite(upper.x) || !is_finite(upper.y) ||
        !(lower.x < upper.x && lower.y < upper.y)) {
        throw std::invalid_argument("invalid Voronoi clipping box");
    }
}

template <class T> inline PointT<T> triangle_center(PointT<T> a, PointT<T> b, PointT<T> c) {
    const PointT<T> u = b - a, v = c - a;
    if constexpr (!is_floating_v<T>) {
        const T determinant = cross(u, v);
        if (determinant == 0) throw std::invalid_argument("degenerate Delaunay triangle");
        return a + (perpendicular(u) * norm2(v) - perpendicular(v) * norm2(u)) / (2 * determinant);
    } else {
        const T positive = u.x * v.y, negative = u.y * v.x;
        const T determinant = positive - negative;
        PointT<T> center;
        if (is_finite(determinant) &&
            scalar_abs(determinant) >
                64 * ScalarTraits<T>::epsilon() * (scalar_abs(positive) + scalar_abs(negative))) {
            center =
                a + (perpendicular(u) * norm2(v) - perpendicular(v) * norm2(u)) / (2 * determinant);
        } else {
            // A certified noncollinear triangle can still have cross(u,v)==0 after
            // rounded products cancel. Evaluate the translated circumcenter's
            // determinant AND numerator with error-free expansions in scaled units.
            const T magnitude = (std::max)({scalar_abs(a.x), scalar_abs(a.y), scalar_abs(b.x),
                                            scalar_abs(b.y), scalar_abs(c.x), scalar_abs(c.y)});
            int exponent = 0;
            if (magnitude != 0) scalar_frexp(magnitude, &exponent);
            auto scaled = [&](PointT<T> p) {
                return PointT<T>(scalar_ldexp(p.x, -exponent), scalar_ldexp(p.y, -exponent));
            };
            const PointT<T> sa = scaled(a), sb = scaled(b), sc = scaled(c);
            const auto ux = delaunay_detail::difference(sb.x, sa.x),
                       uy = delaunay_detail::difference(sb.y, sa.y);
            const auto vx = delaunay_detail::difference(sc.x, sa.x),
                       vy = delaunay_detail::difference(sc.y, sa.y);
            const auto uu = delaunay_detail::add(delaunay_detail::multiply(ux, ux),
                                                 delaunay_detail::multiply(uy, uy));
            const auto vv = delaunay_detail::add(delaunay_detail::multiply(vx, vx),
                                                 delaunay_detail::multiply(vy, vy));
            const auto den = delaunay_detail::determinant(ux, uy, vx, vy);
            const auto x = delaunay_detail::add(delaunay_detail::multiply(uu, vy),
                                                delaunay_detail::multiply(vv, uy), -1);
            const auto y = delaunay_detail::add(delaunay_detail::multiply(vv, ux),
                                                delaunay_detail::multiply(uu, vx), -1);
            auto estimate = [](const delaunay_detail::ExpansionT<T>& expansion) {
                T result = 0;
                for (T part : expansion) result += part;
                return result;
            };
            const T denominator = 2 * estimate(den);
            if (denominator == 0) throw std::runtime_error("degenerate Delaunay triangle");
            center = {scalar_ldexp(sa.x + estimate(x) / denominator, exponent),
                      scalar_ldexp(sa.y + estimate(y) / denominator, exponent)};
        }
        if (!is_finite(center.x) || !is_finite(center.y))
            throw std::overflow_error("Voronoi vertex out of range");
        return center;
    }
}
} // namespace voronoi_detail

// Ordinary Euclidean Voronoi diagram via the Delaunay dual. O(N log N)
// construction and O(N) storage. See delaunay.hpp for predicate precision.
// Exact duplicate sites are owned by their smallest ORIGINAL index.
template <class T> class VoronoiDiagramT {
    std::vector<PointT<T>> input_;
    DelaunayTriangulationT<T> triangulation_;
    std::vector<std::vector<std::size_t>> neighbors_;
    std::vector<VoronoiEdgeT<T>> edges_;
    std::vector<VoronoiVertexT<T>> vertices_;

    void build_dual() {
        const auto& sites = triangulation_.sites;
        const auto& triangles = triangulation_.triangles;
        neighbors_.resize(sites.size());
        using Edge = std::pair<std::size_t, std::size_t>;
        std::map<Edge, std::vector<std::pair<std::size_t, std::size_t>>> faces;
        std::vector<PointT<T>> centers;
        centers.reserve(triangles.size());
        for (std::size_t t = 0; t < triangles.size(); ++t) {
            const auto& triangle = triangles[t];
            centers.push_back(voronoi_detail::triangle_center(
                sites[triangle[0]], sites[triangle[1]], sites[triangle[2]]));
            for (int k = 0; k < 3; ++k) {
                auto edge = std::minmax(triangle[k], triangle[(k + 1) % 3]);
                faces[edge].push_back({t, triangle[(k + 2) % 3]});
            }
        }
        const delaunay_detail::PredicatesT<T> predicates(sites);
        std::vector<std::size_t> parent(triangles.size());
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](std::size_t v) {
            while (parent[v] != v) {
                parent[v] = parent[parent[v]];
                v = parent[v];
            }
            return v;
        };
        // A triangulation may choose arbitrary diagonals on cocircular sites.
        // Merge their coincident circumcenters and omit the zero-length duals.
        for (const auto& item : faces) {
            if (item.second.size() == 2) {
                const auto a = item.second[0].first, b = item.second[1].first;
                const auto& triangle = triangles[a];
                if (predicates.incircle(triangle[0], triangle[1], triangle[2],
                                        item.second[1].second) == 0) {
                    parent[root(a)] = root(b);
                }
            }
        }
        for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = root(i);
        for (std::size_t i = 0; i < triangles.size(); ++i)
            if (parent[i] == i)
                vertices_.push_back({centers[i], triangulation_.representative[triangles[i][0]]});

        for (const auto& pair : triangulation_.edges) {
            const auto u = pair.first, v = pair.second;
            neighbors_[u].push_back(v);
            neighbors_[v].push_back(u);
            const PointT<T> delta = sites[v] - sites[u];
            PointT<T> normal = perpendicular(delta);
            if constexpr (is_floating_v<T>) normal = normal / length(delta);
            const auto found = faces.find(pair);
            const auto original_u = triangulation_.representative[u];
            const auto original_v = triangulation_.representative[v];
            if (found == faces.end()) {
                edges_.push_back(
                    {original_u, original_v, VoronoiEdgeKind::line, sites[u] + delta / 2, normal});
            } else if (found->second.size() == 1) {
                const auto face = found->second[0];
                // Use certified CCW topology instead of recomputing a rounded
                // orientation, which may be zero for nearly collinear sites.
                bool forward = false;
                const auto& triangle = triangles[face.first];
                for (int k = 0; k < 3; ++k)
                    if (triangle[k] == u && triangle[(k + 1) % 3] == v) forward = true;
                const PointT<T> outward = forward ? normal * -1 : normal;
                edges_.push_back({original_u, original_v, VoronoiEdgeKind::ray,
                                  centers[parent[face.first]], outward});
            } else {
                const auto a = parent[found->second[0].first], b = parent[found->second[1].first];
                if (a == b) continue;
                edges_.push_back({original_u, original_v, VoronoiEdgeKind::segment, centers[a],
                                  centers[b] - centers[a]});
            }
        }
    }

  public:
    explicit VoronoiDiagramT(std::vector<PointT<T>> sites)
        : input_(std::move(sites)), triangulation_(delaunay_triangulation(input_)) {
        build_dual();
    }

    const std::vector<PointT<T>>& sites() const { return input_; }

    const DelaunayTriangulationT<T>& triangulation() const { return triangulation_; }

    const std::vector<VoronoiEdgeT<T>>& edges() const { return edges_; }

    const std::vector<VoronoiVertexT<T>>& vertices() const { return vertices_; }

    std::size_t site_owner(std::size_t index) const {
        if (index >= input_.size()) throw std::out_of_range("Voronoi site index");
        return triangulation_.representative[triangulation_.original_to_site[index]];
    }

    // O(d log d) for d Delaunay neighbors. The original index must be used.
    // A duplicate non-owner or zero-area/empty clipped cell returns {}.
    std::vector<PointT<T>> cell(std::size_t index, PointT<T> lower, PointT<T> upper) const {
        voronoi_detail::validate_box(lower, upper);
        if (site_owner(index) != index) return {};
        const std::size_t unique = triangulation_.original_to_site[index];
        const PointT<T> origin = triangulation_.sites[unique];
        std::vector<HalfPlaneT<T>> constraints;
        constraints.reserve(neighbors_[unique].size());
        for (const auto other : neighbors_[unique]) {
            const PointT<T> delta = triangulation_.sites[other] - origin;
            constraints.push_back({delta.x, delta.y, norm2(delta) / 2});
        }
        auto polygon = half_plane_intersection(constraints, lower - origin, upper - origin);
        for (auto& point : polygon) point = point + origin;
        return polygon;
    }

    // All assigned cells, indexed like the original input. O(N log N) total,
    // O(N) total output for a RECTANGULAR domain (not N independent all-pair HPI).
    std::vector<std::vector<PointT<T>>> cells(PointT<T> lower, PointT<T> upper) const {
        voronoi_detail::validate_box(lower, upper);
        std::vector<std::vector<PointT<T>>> result(input_.size());
        for (const auto original : triangulation_.representative)
            result[original] = cell(original, lower, upper);
        return result;
    }
};

template <class T = Real> inline VoronoiDiagramT<T> voronoi_diagram(std::vector<PointT<T>> sites) {
    return VoronoiDiagramT<T>(std::move(sites));
}

template <class T = Real>
inline std::vector<std::vector<PointT<T>>> voronoi_cells(std::vector<PointT<T>> sites,
                                                         PointT<T> lower, PointT<T> upper) {
    return VoronoiDiagramT<T>(std::move(sites)).cells(lower, upper);
}

template <class T = Real>
inline std::vector<PointT<T>> voronoi_cell(std::vector<PointT<T>> sites, std::size_t index,
                                           PointT<T> lower, PointT<T> upper) {
    return VoronoiDiagramT<T>(std::move(sites)).cell(index, lower, upper);
}

template <class T> struct EmptyCircleResultT {
    PointT<T> center;
    T squared_radius;
    std::size_t nearest_site;
};

// Largest empty circle whose CENTER lies in the box. The disk itself need not
// fit inside the box. Input points are forbidden in its open interior.
// O(N log N), nullopt if there are no sites. This is NOT a disk-inscribed-in-box API.
template <class T = Real>
inline std::optional<EmptyCircleResultT<T>>
largest_empty_circle_in_box(const VoronoiDiagramT<T>& diagram, PointT<T> lower, PointT<T> upper) {
    auto cells = diagram.cells(lower, upper);
    std::optional<EmptyCircleResultT<T>> best;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        for (const auto& vertex : cells[i]) {
            const T squared_radius = norm2(vertex - diagram.sites()[i]);
            if (!best || squared_radius > best->squared_radius)
                best = EmptyCircleResultT<T>{vertex, squared_radius, i};
        }
    }
    return best;
}

// A SIMPLE polygon, in either orientation, may be concave. Only the CENTER is
// constrained to it, not the entire disk. O(N*M + N log N) with M polygon vertices.
// The diagram's finite vertices, boundary intersections and polygon vertices
// contain a maximizer. Nullopt for no sites or a polygon with fewer than 3 vertices.
template <class T = Real>
inline std::optional<EmptyCircleResultT<T>>
largest_empty_circle_in_polygon(const VoronoiDiagramT<T>& diagram,
                                const std::vector<PointT<T>>& polygon) {
    if (diagram.sites().empty() || polygon.size() < 3) return std::nullopt;
    std::optional<EmptyCircleResultT<T>> best;
    auto consider = [&](PointT<T> point, std::size_t site) {
        const T squared_radius = norm2(point - diagram.sites()[site]);
        if (!best || squared_radius > best->squared_radius)
            best = EmptyCircleResultT<T>{point, squared_radius, site};
    };
    for (const auto& vertex : diagram.vertices())
        if (contains(polygon, vertex.point) != Location::outside)
            consider(vertex.point, vertex.site);
    for (const auto& edge : diagram.edges()) {
        for (std::size_t i = 0; i < polygon.size(); ++i) {
            for (const auto& intersection :
                 edge.segment_intersections(polygon[i], polygon[(i + 1) % polygon.size()])) {
                consider(intersection, edge.first_site);
            }
        }
    }
    for (const auto& point : polygon) {
        std::size_t closest = 0;
        for (std::size_t i = 1; i < diagram.sites().size(); ++i)
            if (norm2(point - diagram.sites()[i]) < norm2(point - diagram.sites()[closest]))
                closest = i;
        consider(point, diagram.site_owner(closest));
    }
    return best;
}

using VoronoiEdge = VoronoiEdgeT<Real>;
using VoronoiVertex = VoronoiVertexT<Real>;
using VoronoiDiagram = VoronoiDiagramT<Real>;
using EmptyCircleResult = EmptyCircleResultT<Real>;

} // namespace cp_geometry
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
