#pragma once
#include <cstddef>
#include <stdexcept>
#include <vector>
#include "halfplane.hpp"
#include "circle.hpp"

namespace cp_geometry {

// The power distance to a site is |query-point|^2-weight.
// Larger weights enlarge the cell. Negative weights are allowed.
template <class T> struct PowerSiteT {
    PointT<T> point;
    T weight = 0;
};

namespace power_detail {
template <class T = Real> inline void validate_site(const PowerSiteT<T>& site) {
    if (!is_finite(site.point.x) || !is_finite(site.point.y) || !is_finite(site.weight))
        throw std::invalid_argument("power sites need finite coordinates and weights");
}

template <class T = Real> inline void validate_sites(const std::vector<PowerSiteT<T>>& sites) {
    for (const auto& site : sites) validate_site(site);
}

template <class T = Real> inline void validate_bounds(PointT<T> lower, PointT<T> upper) {
    if (!is_finite(lower.x) || !is_finite(lower.y) || !is_finite(upper.x) || !is_finite(upper.y) ||
        !(lower.x < upper.x && lower.y < upper.y)) {
        throw std::invalid_argument("power diagram needs a finite positive bounding rectangle");
    }
}

template <class T = Real> inline PointT<T> translated(PointT<T> point, PointT<T> origin) {
    const PointT<T> result = point - origin;
    if (!is_finite(result.x) || !is_finite(result.y))
        throw std::overflow_error("translated power coordinates are out of range");
    return result;
}

// The query is expressed relative to first.point. No large squared coordinates
// are subtracted. Unit normals also avoid squaring the center separation.
template <class T = Real>
inline HalfPlaneT<T> local_bisector(const PowerSiteT<T>& first, const PowerSiteT<T>& second) {
    const PointT<T> delta = translated(second.point, first.point);
    if constexpr (!is_floating_v<T>) {
        if (delta.x == 0 && delta.y == 0)
            return {0, 0, first.weight >= second.weight ? T(0) : T(-1)};
        return {delta.x, delta.y, (norm2(delta) + first.weight - second.weight) / 2};
    } else {
        const T separation = scalar_hypot(delta.x, delta.y);
        if (separation == 0) return {0, 0, first.weight >= second.weight ? T(0) : T(-1)};
        if (!is_finite(separation))
            throw std::overflow_error("power site separation is out of range");
        const PointT<T> unit = delta / separation;
        const T offset = separation / 2 + (first.weight / 2 - second.weight / 2) / separation;
        if (!is_finite(offset)) throw std::overflow_error("power bisector is out of range");
        return {unit.x, unit.y, offset};
    }
}

template <class T = Real>
inline std::vector<HalfPlaneT<T>> constraints(const std::vector<PowerSiteT<T>>& sites,
                                              std::size_t index) {
    if (index >= sites.size()) throw std::out_of_range("power cell site index");
    std::vector<HalfPlaneT<T>> result;
    result.reserve(sites.size() - 1);
    for (std::size_t other = 0; other < sites.size(); ++other) {
        if (other == index) continue;
        const auto& selected = sites[index];
        const auto& competing = sites[other];
        if (selected.point.x == competing.point.x && selected.point.y == competing.point.y &&
            selected.weight == competing.weight) {
            // Identical sites would otherwise share a positive-area cell.
            // The smallest original input index owns that cell.
            if (other < index) return {{0, 0, -1}};
            continue;
        }
        result.push_back(local_bisector(selected, competing));
    }
    return result;
}

template <class T = Real>
inline std::vector<PointT<T>> bounded_cell(const std::vector<PowerSiteT<T>>& sites,
                                           std::size_t index, PointT<T> lower, PointT<T> upper) {
    const auto halfplanes = constraints(sites, index);
    const PointT<T> origin = sites[index].point;
    auto polygon =
        half_plane_intersection(halfplanes, translated(lower, origin), translated(upper, origin));
    for (auto& point : polygon) point = point + origin;
    return polygon;
}

} // namespace power_detail

template <class T = Real> inline T power_value(const PowerSiteT<T>& site, PointT<T> query) {
    power_detail::validate_site(site);
    if (!is_finite(query.x) || !is_finite(query.y))
        throw std::invalid_argument("power query must be finite");
    const T result = norm2(power_detail::translated(query, site.point)) - site.weight;
    if (!is_finite(result)) throw std::overflow_error("power value is out of range");
    return result;
}

// Closed half-plane where first has no greater power distance than second.
// Same-position sites yield the entire plane or the impossible half-plane.
// The individual function keeps equality; index tie-breaking is applied by cells.
template <class T = Real>
inline HalfPlaneT<T> power_bisector(const PowerSiteT<T>& first, const PowerSiteT<T>& second) {
    power_detail::validate_site(first);
    power_detail::validate_site(second);
    HalfPlaneT<T> result = power_detail::local_bisector(first, second);
    result.c += result.a * first.point.x + result.b * first.point.y;
    if (!is_finite(result.c)) throw std::overflow_error("power bisector is out of range");
    return result;
}

// Intersect the selected cell with the explicit rectangle. O(N log N), O(N) memory.
// Empty, point, and segment cells return {}. Positive-area results are CCW.
template <class T = Real>
inline std::vector<PointT<T>> power_cell(const std::vector<PowerSiteT<T>>& sites, std::size_t index,
                                         PointT<T> lower, PointT<T> upper) {
    power_detail::validate_sites(sites);
    power_detail::validate_bounds(lower, upper);
    return power_detail::bounded_cell(sites, index, lower, upper);
}

// No artificial rectangle. Expected O(N log N), worst O(N^2), inherited from HPI.
// DEGENERATE reports one witness for a bounded point/segment, not its endpoints.
template <class T = Real>
inline HalfPlaneRegionT<T> power_cell(const std::vector<PowerSiteT<T>>& sites, std::size_t index) {
    power_detail::validate_sites(sites);
    auto region = half_plane_intersection(power_detail::constraints(sites, index));
    if (region.kind != RegionKind::EMPTY) {
        const PointT<T> origin = sites[index].point;
        region.witness = region.witness + origin;
        for (auto& point : region.polygon) point = point + origin;
    }
    return region;
}

// All cells in the same bounding rectangle, in original site order.
// O(N^2 log N) time, O(N^2) total output memory in this independent-cell method.
// This does not construct the adjacency graph of a power diagram.
template <class T = Real>
inline std::vector<std::vector<PointT<T>>> power_diagram(const std::vector<PowerSiteT<T>>& sites,
                                                         PointT<T> lower, PointT<T> upper) {
    power_detail::validate_sites(sites);
    power_detail::validate_bounds(lower, upper);
    std::vector<std::vector<PointT<T>>> result;
    result.reserve(sites.size());
    for (std::size_t index = 0; index < sites.size(); ++index)
        result.push_back(power_detail::bounded_cell(sites, index, lower, upper));
    return result;
}

// The power of a circle is |query-center|^2-radius^2.
template <class T = Real>
inline std::vector<PowerSiteT<T>> power_sites_from_circles(const std::vector<CircleT<T>>& circles) {
    std::vector<PowerSiteT<T>> sites;
    sites.reserve(circles.size());
    for (const auto& circle : circles) {
        if (!is_finite(circle.radius) || circle.radius < 0)
            throw std::invalid_argument("circle power needs a finite nonnegative radius");
        PowerSiteT<T> site{circle.center, circle.radius * circle.radius};
        power_detail::validate_site(site);
        sites.push_back(site);
    }
    return sites;
}

// Exact cells are retained up to the circular-area operation. Rational inputs
// return a Real approximation; floating inputs retain their scalar precision.
template <class T = Real>
inline auto circle_territory_area(const std::vector<CircleT<T>>& circles, std::size_t index,
                                  PointT<T> lower, PointT<T> upper) {
    using F = floating_t<T>;
    const auto polygon = power_cell(power_sites_from_circles(circles), index, lower, upper);
    if (polygon.empty()) return F(0);
    const F area = scalar_cast<F>(polygon_area(polygon));
    const F excluded = circle_polygon_intersection_area(circles[index], polygon);
    return (std::max)(F(0), area - excluded);
}

using PowerSite = PowerSiteT<Real>;

} // namespace cp_geometry
