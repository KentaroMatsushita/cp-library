#pragma once
#include "base.hpp"
#include <algorithm>
#include <cstddef>
#include <deque>
#include <optional>
#include <stdexcept>
#include <vector>
#include <cstdint>
#include <random>
#include <utility>
#include <cmath>
#include <limits>
#include <queue>
#include <type_traits>

namespace cp_geometry {

template<class T = Real> struct CircleIntersectionT {
    bool coincident = false;
    std::vector<PointT<T>> points;
};
using CircleIntersection = CircleIntersectionT<Real>;

template<class T = Real> struct CommonTangentT {
    PointT<T> first_contact, second_contact;
    LineT<T> line;
};
using CommonTangent = CommonTangentT<Real>;

template<class T = Real> struct CircleTangentsT {
    bool coincident = false;
    std::vector<CommonTangentT<T>> tangents;
};
using CircleTangents = CircleTangentsT<Real>;

namespace circle_detail {
template<class... T> using floating_common_t = std::common_type_t<floating_t<T>...>;

namespace floating {
template<class T>
inline CircleT<T> circle_from_diameter(PointT<T> first, PointT<T> second) {
    return CircleT<T>((first + second) / 2, scalar_hypot(first.x-second.x, first.y-second.y) / 2);
}

// Three noncollinear points; the computation is translated to the first point.
template<class T>
inline CircleT<T> circumcircle(PointT<T> first, PointT<T> second, PointT<T> third) {
    const PointT<T> second_delta = second-first, third_delta = third-first;
    const T determinant = 2 * cross(second_delta, third_delta);
    if (determinant == 0)
        throw std::invalid_argument("circumcircle needs three noncollinear points");
    const PointT<T> offset = (perpendicular(second_delta)*norm2(third_delta) -
                          perpendicular(third_delta)*norm2(second_delta)) / determinant;
    const PointT<T> center = first + offset;
    return CircleT<T>(center, scalar_hypot(offset.x, offset.y));
}

template<class T>
inline CircleT<T> incircle(PointT<T> first, PointT<T> second, PointT<T> third) {
    const T first_weight = scalar_hypot(second.x-third.x, second.y-third.y);
    const T second_weight = scalar_hypot(first.x-third.x, first.y-third.y);
    const T third_weight = scalar_hypot(first.x-second.x, first.y-second.y);
    const T perimeter = first_weight+second_weight+third_weight;
    const T twice_area = scalar_abs(cross(second-first, third-first));
    if (twice_area == 0 || perimeter == 0)
        throw std::invalid_argument("incircle needs three noncollinear points");
    return CircleT<T>((first*first_weight+second*second_weight+third*third_weight)/perimeter,
                  twice_area/perimeter);
}

// Boundary intersections, ordered along line.direction(); tangent points occur once.
template<class T>
inline std::vector<PointT<T>> line_circle_intersections(const LineT<T>& line, const CircleT<T>& circle) {
    const PointT<T> delta = line.direction();
    const T length = scalar_hypot(delta.x, delta.y);
    const PointT<T> unit = delta/length;
    const PointT<T> center_delta = circle.center-line.a;
    const T signed_distance = cross(unit, center_delta);
    const T distance = scalar_abs(signed_distance);
    if (distance > circle.radius+tolerance<T>()) return {};
    const PointT<T> foot = line.a+unit*dot(center_delta, unit);
    if (scalar_abs(distance-circle.radius) <= tolerance<T>()) return {foot};
    const T offset = scalar_sqrt(scalar_fmax(T(0),
        (circle.radius-distance)*(circle.radius+distance)));
    return {foot-unit*offset, foot+unit*offset};
}

// Segment endpoints may coincide. Points are ordered from first toward second.
template<class T>
inline std::vector<PointT<T>> segment_circle_intersections(PointT<T> first, PointT<T> second,
                                                      const CircleT<T>& circle) {
    const PointT<T> delta = second-first;
    const T length = scalar_hypot(delta.x, delta.y);
    if (length == 0) {
        const T distance = scalar_hypot(first.x-circle.center.x, first.y-circle.center.y);
        return scalar_abs(distance-circle.radius) <= tolerance<T>() ? std::vector<PointT<T>>{first}
                                                     : std::vector<PointT<T>>{};
    }
    const PointT<T> unit = delta/length;
    const PointT<T> center_delta = circle.center-first;
    const T distance = scalar_abs(cross(unit, center_delta));
    if (distance > circle.radius+tolerance<T>()) return {};
    const T along = dot(center_delta, unit);
    const T offset = scalar_abs(distance-circle.radius) <= tolerance<T>() ? 0 :
        scalar_sqrt(scalar_fmax(T(0), (circle.radius-distance)*(circle.radius+distance)));
    std::vector<PointT<T>> result;
    for (T coordinate : {along-offset, along+offset}) {
        if (coordinate < -tolerance<T>() || coordinate > length+tolerance<T>()) continue;
        coordinate = scalar_fmax(T(0), scalar_fmin(length, coordinate));
        const PointT<T> point = first+unit*coordinate;
        if (result.empty() || !near(result.back(), point)) result.push_back(point);
    }
    return result;
}


template<class T>
inline CircleIntersectionT<T> circle_intersections(const CircleT<T>& first, const CircleT<T>& second) {
    const PointT<T> delta = second.center-first.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) {
        if (first.radius != second.radius) return {};
        if (first.radius == 0) return {false, {first.center}};
        return {true, {}};
    }
    if (first.radius == 0) {
        return scalar_abs(distance-second.radius) <= tolerance<T>()
            ? CircleIntersectionT<T>{false, {first.center}} : CircleIntersectionT<T>{};
    }
    if (second.radius == 0) {
        return scalar_abs(distance-first.radius) <= tolerance<T>()
            ? CircleIntersectionT<T>{false, {second.center}} : CircleIntersectionT<T>{};
    }
    const T radius_sum = first.radius+second.radius;
    const T radius_difference = first.radius-second.radius;
    if (distance > radius_sum+tolerance<T>() || distance < scalar_abs(radius_difference)-tolerance<T>()) return {};
    const PointT<T> unit = delta/distance;
    const T along = (distance + radius_difference*radius_sum/distance)/2;
    const PointT<T> foot = first.center+unit*along;
    if (scalar_abs(distance-radius_sum) <= tolerance<T>() ||
        scalar_abs(distance-scalar_abs(radius_difference)) <= tolerance<T>()) return {false, {foot}};
    const T height = scalar_sqrt(scalar_fmax(T(0),
        (first.radius-along)*(first.radius+along)));
    const PointT<T> normal = perpendicular(unit)*height;
    return {false, {foot-normal, foot+normal}};
}

// Area of the intersection of the two closed disks. O(1).
template<class T>
inline T circle_overlap_area(const CircleT<T>& first, const CircleT<T>& second) {
    const T radius_min = scalar_fmin(first.radius, second.radius);
    if (radius_min == 0) return 0;
    const T distance = scalar_hypot(second.center.x-first.center.x,
                                   second.center.y-first.center.y);
    const T radius_sum = first.radius+second.radius;
    if (distance >= radius_sum) return 0;
    if (distance <= scalar_abs(first.radius-second.radius))
        return scalar_acos(T(-1))*radius_min*radius_min;
    const T along_first = (distance +
        (first.radius-second.radius)*radius_sum/distance)/2;
    const T along_second = distance-along_first;
    const T height = scalar_sqrt(scalar_fmax(T(0),
        (first.radius-along_first)*(first.radius+along_first)));
    const T first_angle = scalar_atan2(height, along_first);
    const T second_angle = scalar_atan2(height, along_second);
    const T result = first.radius*first.radius*
                            (first_angle-scalar_sin(2*first_angle)/2) +
                        second.radius*second.radius*
                            (second_angle-scalar_sin(2*second_angle)/2);
    return scalar_fmax(T(0), scalar_fmin(result, scalar_acos(T(-1))*radius_min*radius_min));
}

// Signed contribution of a directed polygon edge translated to the circle center.
// Splitting at circle intersections leaves either a triangle or a circular sector.
template<class T>
inline T edge_disk_area(PointT<T> first, PointT<T> second, T radius) {
    const PointT<T> delta = second-first;
    const T length = scalar_hypot(delta.x, delta.y);
    if (length == 0) return 0;
    const PointT<T> unit = delta/length;
    const T along = -dot(first, unit);
    const T distance = scalar_abs(cross(unit, first));
    std::array<T, 4> cuts{0, length, 0, 0};
    std::size_t cut_count = 2;
    if (distance < radius) {
        const T offset = scalar_sqrt((radius-distance)*(radius+distance));
        for (T coordinate : {along-offset, along+offset})
            if (0 < coordinate && coordinate < length) cuts[cut_count++] = coordinate;
    }
    std::sort(cuts.begin(), cuts.begin()+cut_count);
    T result = 0;
    for (std::size_t index = 1; index < cut_count; ++index) {
        const PointT<T> start = first+unit*cuts[index-1];
        const PointT<T> finish = first+unit*cuts[index];
        const PointT<T> middle = first+unit*((cuts[index-1]+cuts[index])/2);
        if (scalar_hypot(middle.x, middle.y) < radius)
            result += cross(start, finish)/2;
        else
            result += radius*radius*scalar_atan2(cross(start, finish), dot(start, finish))/2;
    }
    return result;
}

// A simple polygon, either orientation, including concave polygons. O(N).
// Empty polygons and fewer than three vertices have area zero.
template<class T>
inline T circle_polygon_intersection_area(const CircleT<T>& circle,
                                             const std::vector<PointT<T>>& polygon) {
    if (circle.radius == 0 || polygon.size() < 3) return 0;
    T result = 0, correction = 0;
    for (std::size_t index = 0; index < polygon.size(); ++index) {
        const T contribution = edge_disk_area(
            polygon[index]-circle.center, polygon[(index+1)%polygon.size()]-circle.center,
            circle.radius);
        const T adjusted = contribution-correction;
        const T updated = result+adjusted;
        correction = (updated-result)-adjusted;
        result = updated;
    }
    return scalar_abs(result);
}

// Contact points on a circle of tangent lines through point. O(1).
// For a radius-zero circle, the only contact point is its center.
template<class T>
inline std::vector<PointT<T>> tangent_points(const CircleT<T>& circle, PointT<T> point) {
    if (circle.radius == 0) return {circle.center};
    const PointT<T> delta = point-circle.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) return {};
    if (distance < circle.radius-tolerance<T>()) return {};
    const PointT<T> unit = delta/distance;
    if (scalar_abs(distance-circle.radius) <= tolerance<T>()) return {circle.center+unit*circle.radius};
    const T cosine = circle.radius/distance;
    const T sine = scalar_sqrt(scalar_fmax(T(0), (1-cosine)*(1+cosine)));
    const PointT<T> foot = circle.center+unit*(circle.radius*cosine);
    const PointT<T> offset = perpendicular(unit)*(circle.radius*sine);
    return {foot-offset, foot+offset};
}


// All distinct inner and outer common tangents, including touching/point circles. O(1).
template<class T>
inline CircleTangentsT<T> common_tangents(const CircleT<T>& first, const CircleT<T>& second) {
    const PointT<T> delta = second.center-first.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) return {first.radius == second.radius, {}};
    const PointT<T> unit = delta/distance;
    CircleTangentsT<T> result;
    for (T second_sign : {T(-1), T(1)}) {
        const T radius_difference = first.radius-second_sign*second.radius;
        if (scalar_abs(radius_difference) > distance+tolerance<T>()) continue;
        const T cosine = scalar_fmax(T(-1), scalar_fmin(T(1), radius_difference/distance));
        const T sine = scalar_sqrt(scalar_fmax(T(0), (1-cosine)*(1+cosine)));
        for (T turn : {T(-1), T(1)}) {
            const PointT<T> normal = unit*cosine+perpendicular(unit)*(sine*turn);
            const PointT<T> first_contact = first.center+normal*first.radius;
            const PointT<T> second_contact = second.center+normal*(second.radius*second_sign);
            const PointT<T> direction = perpendicular(normal);
            bool duplicate = false;
            for (const auto& tangent : result.tangents) {
                if (scalar_abs(cross(direction, tangent.line.direction())) <= tolerance<T>() &&
                    scalar_abs(cross(direction, tangent.line.a-first_contact)) <= tolerance<T>()) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) result.tangents.push_back(
                {first_contact, second_contact, LineT<T>(first_contact, first_contact+direction)});
        }
    }
    return result;
}


} // namespace floating
} // namespace circle_detail

template<class T> auto circle_from_diameter(const PointT<T>& first, const PointT<T>& second) {
    using F = floating_t<T>;
    return circle_detail::floating::circle_from_diameter(point_cast<F>(first), point_cast<F>(second));
}
template<class T> auto circumcircle(const PointT<T>& first, const PointT<T>& second, const PointT<T>& third) {
    using F = floating_t<T>;
    return circle_detail::floating::circumcircle(point_cast<F>(first), point_cast<F>(second), point_cast<F>(third));
}
template<class T> auto incircle(const PointT<T>& first, const PointT<T>& second, const PointT<T>& third) {
    using F = floating_t<T>;
    return circle_detail::floating::incircle(point_cast<F>(first), point_cast<F>(second), point_cast<F>(third));
}
template<class T, class C> auto line_circle_intersections(const LineT<T>& line, const C& circle) {
    using F = circle_detail::floating_common_t<T, circle_detail::scalar_t<C>>;
    return circle_detail::floating::line_circle_intersections(
        LineT<F>(point_cast<F>(line.a), point_cast<F>(line.b)), circle_detail::cast_circle<F>(circle));
}
template<class T, class C> auto segment_circle_intersections(const PointT<T>& first, const PointT<T>& second,
                                                            const C& circle) {
    using F = circle_detail::floating_common_t<T, circle_detail::scalar_t<C>>;
    return circle_detail::floating::segment_circle_intersections(
        point_cast<F>(first), point_cast<F>(second), circle_detail::cast_circle<F>(circle));
}
template<class First, class Second> auto circle_intersections(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::circle_intersections(
        circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}
template<class First, class Second> auto circle_overlap_area(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::circle_overlap_area(
        circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}
template<class C, class T> auto circle_polygon_intersection_area(const C& circle,
                                                               const std::vector<PointT<T>>& polygon) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<C>, T>;
    if constexpr (std::is_same_v<T,F>) {
        return circle_detail::floating::circle_polygon_intersection_area(circle_detail::cast_circle<F>(circle), polygon);
    } else {
        std::vector<PointT<F>> converted;
        converted.reserve(polygon.size());
        for (const auto& point : polygon) converted.push_back(point_cast<F>(point));
        return circle_detail::floating::circle_polygon_intersection_area(circle_detail::cast_circle<F>(circle), converted);
    }
}
template<class C, class T> auto tangent_points(const C& circle, const PointT<T>& point) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<C>, T>;
    return circle_detail::floating::tangent_points(circle_detail::cast_circle<F>(circle), point_cast<F>(point));
}
template<class First, class Second> auto common_tangents(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::common_tangents(circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}

// Real overloads preserve existing brace-initializer calls and function signatures.
inline Circle circle_from_diameter(Point a, Point b) { return circle_from_diameter<Real>(a,b); }
inline Circle circumcircle(Point a, Point b, Point c) { return circumcircle<Real>(a,b,c); }
inline Circle incircle(Point a, Point b, Point c) { return incircle<Real>(a,b,c); }
inline std::vector<Point> line_circle_intersections(const Line& line, const Circle& c) {
    return line_circle_intersections<Real,Circle>(line,c);
}
inline std::vector<Point> segment_circle_intersections(Point a, Point b, const Circle& c) {
    return segment_circle_intersections<Real,Circle>(a,b,c);
}
inline CircleIntersection circle_intersections(const Circle& a, const Circle& b) {
    return circle_intersections<Circle,Circle>(a,b);
}
inline Real circle_overlap_area(const Circle& a, const Circle& b) { return circle_overlap_area<Circle,Circle>(a,b); }
inline Real circle_polygon_intersection_area(const Circle& c, const std::vector<Point>& p) {
    return circle_polygon_intersection_area<Circle,Real>(c,p);
}
inline std::vector<Point> tangent_points(const Circle& c, Point p) { return tangent_points<Circle,Real>(c,p); }
inline CircleTangents common_tangents(const Circle& a, const Circle& b) { return common_tangents<Circle,Circle>(a,b); }

} // namespace cp_geometry

namespace cp_geometry {

template<class T=Real>
struct ClosestPairResultT {
    std::size_t first, second; // Indices in the original input, first != second.
    T squared_distance;
};
using ClosestPairResult=ClosestPairResultT<Real>;

// O(N log N) time, O(N) extra memory. Empty optional for fewer than two points.
// Ties are arbitrary. Arithmetic/comparison counts; exact types retain T.
template<class T=Real>
std::optional<ClosestPairResultT<T>> closest_pair(const std::vector<PointT<T>>& points) {
    using Point=PointT<T>;
    using Result=ClosestPairResultT<T>;
    struct IndexedPoint { Point point; std::size_t index; };
    std::vector<IndexedPoint> sorted;
    sorted.reserve(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!is_finite(points[i].x) || !is_finite(points[i].y))
            throw std::invalid_argument("closest_pair needs finite coordinates");
        sorted.push_back({points[i], i});
    }
    if (points.size() < 2) return std::nullopt;
    std::sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) {
        return a.point.x != b.point.x ? a.point.x < b.point.x : a.point.y < b.point.y;
    });
    for (std::size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i-1].point.x == sorted[i].point.x && sorted[i-1].point.y == sorted[i].point.y)
            return Result{sorted[i-1].index, sorted[i].index, T(0)};
    }
    Result best{0, 1, norm2(points[0] - points[1])};
    auto consider = [&](const IndexedPoint& a, const IndexedPoint& b) {
        T distance = norm2(a.point - b.point);
        if (distance < best.squared_distance) best = {a.index, b.index, distance};
    };
    auto by_y = [](const IndexedPoint& a, const IndexedPoint& b) {
        return a.point.y != b.point.y ? a.point.y < b.point.y : a.point.x < b.point.x;
    };
    std::vector<IndexedPoint> buffer(sorted.size());
    auto solve = [&](auto&& self, std::size_t left, std::size_t right) -> void {
        if (right - left <= 3) {
            for (std::size_t i = left; i < right; ++i)
                for (std::size_t j = left; j < i; ++j) consider(sorted[i], sorted[j]);
            std::sort(sorted.begin() + left, sorted.begin() + right, by_y);
            return;
        }
        std::size_t middle = left + (right - left) / 2;
        T split_x = sorted[middle].point.x;
        self(self, left, middle);
        self(self, middle, right);
        std::merge(sorted.begin() + left, sorted.begin() + middle,
                   sorted.begin() + middle, sorted.begin() + right,
                   buffer.begin() + left, by_y);
        std::copy(buffer.begin() + left, buffer.begin() + right, sorted.begin() + left);
        // The same buffer now holds the y-sorted strip. Packing bounds the
        // number of earlier points within sqrt(best.squared_distance).
        std::size_t count = 0;
        for (std::size_t i = left; i < right; ++i) {
            T dx = sorted[i].point.x - split_x;
            if (dx * dx >= best.squared_distance) continue;
            for (std::size_t j = count; j > 0; --j) {
                T dy = sorted[i].point.y - buffer[left + j - 1].point.y;
                if (dy * dy >= best.squared_distance) break;
                consider(sorted[i], buffer[left + j - 1]);
            }
            buffer[left + count++] = sorted[i];
        }
    };
    solve(solve, 0, sorted.size());
    return best;
}

namespace algorithms_detail {
template<class T>
void rotate_bottommost(std::vector<PointT<T>>& polygon) {
    if (polygon.empty()) return;
    auto first = std::min_element(polygon.begin(), polygon.end(), [](const PointT<T>& a, const PointT<T>& b) {
        return a.y != b.y ? a.y < b.y : a.x < b.x;
    });
    std::rotate(polygon.begin(), first, polygon.end());
}

// The input is already a convex boundary in CCW order. Remove redundant
// collinear vertices in linear time, including the closing two corners.
template<class T>
std::vector<PointT<T>> strict_boundary(const std::vector<PointT<T>>& polygon) {
    using Point=PointT<T>;
    std::deque<Point> boundary;
    for (const Point& point : polygon) {
        if (!boundary.empty() && near(boundary.back(), point)) continue;
        while (boundary.size() > 1 &&
               sign(cross(boundary.back() - boundary[boundary.size()-2], point - boundary.back())) <= 0)
            boundary.pop_back();
        boundary.push_back(point);
    }
    if (boundary.size() > 1 && near(boundary.front(), boundary.back())) boundary.pop_back();
    while (boundary.size() > 2) {
        if (sign(cross(boundary.back() - boundary[boundary.size()-2], boundary.front() - boundary.back())) <= 0) {
            boundary.pop_back();
        } else if (sign(cross(boundary.front() - boundary.back(), boundary[1] - boundary.front())) <= 0) {
            boundary.pop_front();
        } else break;
    }
    std::vector<Point> result(boundary.begin(), boundary.end());
    rotate_bottommost(result);
    return result;
}
} // namespace algorithms_detail

// O(N+M), including degeneracies. Inputs must be strict CCW convex boundaries
// without a repeated closing vertex, or an empty/one-point/two-point hull.
// Result is strict CCW, starting at its minimum (y,x) vertex.
template<class T=Real>
std::vector<PointT<T>> minkowski_sum_convex(std::vector<PointT<T>> a, std::vector<PointT<T>> b) {
    using Point=PointT<T>;
    if (a.empty() || b.empty()) return {};
    algorithms_detail::rotate_bottommost(a);
    algorithms_detail::rotate_bottommost(b);
    if (a.size() == 1) {
        for (auto& point : b) point = point + a[0];
        return b;
    }
    if (b.size() == 1) {
        for (auto& point : a) point = point + b[0];
        return a;
    }
    std::vector<Point> result;
    result.reserve(a.size() + b.size());
    std::size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        result.push_back(a[i % a.size()] + b[j % b.size()]);
        if (i == a.size()) { ++j; continue; }
        if (j == b.size()) { ++i; continue; }
        Point u = a[(i+1) % a.size()] - a[i];
        Point v = b[(j+1) % b.size()] - b[j];
        if (angle_less(u, v)) ++i;
        else if (angle_less(v, u)) ++j;
        else { ++i; ++j; }
    }
    return algorithms_detail::strict_boundary(result);
}

// Arbitrary point clouds are first replaced by their convex hulls.
// O(N log N + M log M); this is the sum of convex hulls, not a nonconvex union.
template<class T=Real>
std::vector<PointT<T>> minkowski_sum(std::vector<PointT<T>> a, std::vector<PointT<T>> b) {
    return minkowski_sum_convex(convex_hull(std::move(a)), convex_hull(std::move(b)));
}

// Area centroid of a simple polygon, in either orientation. O(N).
// Zero area is rejected exactly for rational types, with eps for floating types.
template<class T=Real>
PointT<T> polygon_centroid(const std::vector<PointT<T>>& polygon) {
    static_assert(!std::numeric_limits<T>::is_integer,"polygon_centroid requires rational or floating-point coordinates");
    using Point=PointT<T>;
    if (polygon.size() < 3) throw std::invalid_argument("polygon_centroid needs positive area");
    Point origin = polygon[0], moment{};
    T twice_area = 0;
    for (std::size_t i = 1; i + 1 < polygon.size(); ++i) {
        Point a = polygon[i] - origin, b = polygon[i+1] - origin;
        T triangle_area = cross(a, b);
        twice_area += triangle_area;
        moment = moment + (a + b) * triangle_area;
    }
    if (scalar_abs(twice_area) <= tolerance<T>()) throw std::invalid_argument("polygon_centroid needs positive area");
    return origin + moment / (T(3) * twice_area);
}

// Closed segments, including point segments. O(1).
template<class T=Real>
T squared_segment_segment_distance(const PointT<T>& a, const PointT<T>& b,
                                  const PointT<T>& c, const PointT<T>& d) {
    if (segments_intersect(a, b, c, d)) return 0;
    return (std::min)({squared_segment_distance(a, b, c), squared_segment_distance(a, b, d),
                       squared_segment_distance(c, d, a), squared_segment_distance(c, d, b)});
}

// The distance need not be rational; request its square for an exact result.
template<class T=Real>
auto segment_segment_distance(const PointT<T>& a, const PointT<T>& b,
                              const PointT<T>& c, const PointT<T>& d) {
    const T squared=squared_segment_segment_distance(a,b,c,d);
    if constexpr (is_floating_v<T>) return scalar_sqrt(squared);
    else return scalar_sqrt(approximate(squared));
}

// Reflection of a point across an infinite line. O(1).
template<class T=Real>
PointT<T> reflection(const LineT<T>& line, const PointT<T>& point) {
    return projection(line, point) * T(2) - point;
}

} // namespace cp_geometry

namespace cp_geometry {
namespace minimum_circle_detail {
template<class T> struct FloatingKernel {
    using Disk = CircleT<T>;
    Disk singleton(const PointT<T>& point) const { return {point,T(0)}; }
    bool contains(const Disk& circle, const PointT<T>& point) const {
        const T distance = scalar_hypot(point.x-circle.center.x,point.y-circle.center.y);
        const T magnitude = scalar_fmax(T(1),scalar_fmax(distance,circle.radius));
        return distance <= circle.radius+T(16)*ScalarTraits<T>::epsilon()*magnitude;
    }
    Disk diameter(const PointT<T>& first,const PointT<T>& second) const {
        const auto difference = second-first;
        return {first+difference/T(2),scalar_hypot(difference.x,difference.y)/T(2)};
    }
    Disk through_three(const PointT<T>& first,const PointT<T>& second,const PointT<T>& third) const {
        const auto second_difference = second-first, third_difference = third-first;
        const T scale = scalar_fmax(
            scalar_fmax(scalar_abs(second_difference.x),scalar_abs(second_difference.y)),
            scalar_fmax(scalar_abs(third_difference.x),scalar_abs(third_difference.y)));
        if (scale == 0) return singleton(first);
        const auto second_scaled = second_difference/scale, third_scaled = third_difference/scale;
        const T determinant = T(2)*cross(second_scaled,third_scaled);
        if (determinant == 0) {
            Disk best = diameter(first,second);
            for (const Disk& candidate : {diameter(first,third),diameter(second,third)})
                if (candidate.radius > best.radius) best = candidate;
            return best;
        }
        const auto offset = (perpendicular(second_scaled)*norm2(third_scaled)-
                             perpendicular(third_scaled)*norm2(second_scaled))/determinant*scale;
        const auto center = first+offset;
        const T radius = scalar_hypot(offset.x,offset.y);
        if (!is_finite(center.x) || !is_finite(center.y) || !is_finite(radius))
            throw std::overflow_error("minimum enclosing circle circumcenter is out of range");
        return {center,radius};
    }
};
template<class T> struct ExactKernel {
    using Disk = SquaredCircleT<T>;
    Disk singleton(const PointT<T>& point) const { return {point,T(0)}; }
    bool contains(const Disk& circle,const PointT<T>& point) const {
        return norm2(point-circle.center) <= circle.radius_squared;
    }
    Disk diameter(const PointT<T>& first,const PointT<T>& second) const {
        return circle_from_diameter_squared(first,second);
    }
    Disk through_three(const PointT<T>& first,const PointT<T>& second,const PointT<T>& third) const {
        if (cross(second-first,third-first) != 0) return circumcircle_squared(first,second,third);
        Disk best = diameter(first,second);
        for (const Disk& candidate : {diameter(first,third),diameter(second,third)})
            if (candidate.radius_squared > best.radius_squared) best = candidate;
        return best;
    }
};
// One incremental algorithm shared by the floating and exact kernels.
// Forced boundary triples use their circumcircle, even for obtuse triangles.
template<class T,class Kernel>
inline typename Kernel::Disk incremental(std::vector<PointT<T>>& points,
                                         std::uint64_t seed,const Kernel& kernel) {
    std::mt19937_64 random_engine(seed);
    std::shuffle(points.begin(),points.end(),random_engine);
    auto circle = kernel.singleton(points.front());
    for (std::size_t first = 0; first < points.size(); ++first) {
        if (kernel.contains(circle,points[first])) continue;
        circle = kernel.singleton(points[first]);
        for (std::size_t second = 0; second < first; ++second) {
            if (kernel.contains(circle,points[second])) continue;
            circle = kernel.diameter(points[first],points[second]);
            for (std::size_t third = 0; third < second; ++third)
                if (!kernel.contains(circle,points[third]))
                    circle = kernel.through_three(points[first],points[second],points[third]);
        }
    }
    return circle;
}
template<class T>
inline std::optional<CircleT<T>> floating_minimum(std::vector<PointT<T>> points,std::uint64_t seed) {
    for (const auto& point : points)
        if (!is_finite(point.x) || !is_finite(point.y))
            throw std::invalid_argument("minimum enclosing circle needs finite points");
    if (points.empty()) return std::nullopt;
    const auto origin = points.front();
    T scale = 0;
    std::vector<PointT<T>> normalized;
    normalized.reserve(points.size());
    for (const auto& point : points) {
        const auto difference = point-origin;
        if (!is_finite(difference.x) || !is_finite(difference.y))
            throw std::overflow_error("minimum enclosing circle point span is out of range");
        scale = scalar_fmax(scale,scalar_fmax(scalar_abs(difference.x),scalar_abs(difference.y)));
        normalized.push_back(difference);
    }
    if (scale == 0) return CircleT<T>(origin,T(0));
    for (auto& point : normalized) point = point/scale;
    const auto circle = incremental(normalized,seed,FloatingKernel<T>{});
    const auto center = origin+circle.center*scale;
    if (!is_finite(center.x) || !is_finite(center.y))
        throw std::overflow_error("minimum enclosing circle center is out of range");
    // Restoring the center rounds; recompute against original points.
    T radius = 0;
    for (const auto& point : points)
        radius = scalar_fmax(radius,scalar_hypot(point.x-center.x,point.y-center.y));
    if (!is_finite(radius)) throw std::overflow_error("minimum enclosing circle radius is out of range");
    return CircleT<T>(center,radius);
}
} // namespace minimum_circle_detail

// Numerical result: retain floating T (including __float128), approximate Rational
// as Real. Expected O(N), worst O(N^3), O(N) storage; no recursion.
template<class T>
inline std::optional<CircleT<floating_t<T>>> minimum_enclosing_circle(
        std::vector<PointT<T>> points,std::uint64_t seed = 0x8b5ad4cef1372960ULL) {
    if constexpr (is_floating_v<T>) {
        return minimum_circle_detail::floating_minimum(std::move(points),seed);
    } else {
        std::vector<Point> converted;
        converted.reserve(points.size());
        for (const auto& point : points) converted.push_back(point_cast<Real>(point));
        return minimum_circle_detail::floating_minimum(std::move(converted),seed);
    }
}
// Exact for ordered fields such as Rational: center and squared radius stay in T.
// Complexity counts field operations; arbitrary-precision bit costs are additional.
template<class T>
inline std::optional<SquaredCircleT<T>> minimum_enclosing_circle_squared(
        std::vector<PointT<T>> points,std::uint64_t seed = 0x8b5ad4cef1372960ULL) {
    require_field<T>();
    if (points.empty()) return std::nullopt;
    if constexpr (is_floating_v<T>) {
        const auto circle = minimum_circle_detail::floating_minimum(points,seed);
        T squared = 0;
        for (const auto& point : points) squared = scalar_fmax(squared,norm2(point-circle->center));
        if (!is_finite(squared)) throw std::overflow_error("minimum enclosing squared radius is out of range");
        return SquaredCircleT<T>(circle->center,squared);
    } else {
        for (const auto& point : points)
            if (!is_finite(point.x) || !is_finite(point.y))
                throw std::invalid_argument("minimum enclosing circle needs finite points");
        return minimum_circle_detail::incremental(points,seed,minimum_circle_detail::ExactKernel<T>{});
    }
}
inline std::optional<Circle> minimum_enclosing_circle(
        std::vector<Point> points,std::uint64_t seed = 0x8b5ad4cef1372960ULL) {
    return minimum_circle_detail::floating_minimum(std::move(points),seed);
}
} // namespace cp_geometry

namespace cp_geometry {

template<class T = Real> struct InscribedCircleResultT {
    PointT<T> center;
    T radius = 0;             // A feasible radius, subject to floating-point error.
    T upper_bound = 0;        // Upper bound on the optimal radius, with the same caveat.
    bool converged = true;       // upper_bound-radius <= requested absolute tolerance.
    std::size_t evaluations = 0; // General: cell evaluations; convex: HPI probes.
};

using InscribedCircleResult = InscribedCircleResultT<Real>;

namespace inscribed_circle_detail {
template<class T>
inline bool same(PointT<T> a, PointT<T> b) {
    return a.x == b.x && a.y == b.y;
}

template<class T> struct PreparedT {
    std::vector<PointT<T>> polygon;
    PointT<T> origin{};
    PointT<T> boundary{};
    T scale = 1;
    T half_width = 0;
    T half_height = 0;
    bool degenerate = true;
};

template<class T>
inline PreparedT<T> prepare(const std::vector<PointT<T>>& input) {
    PreparedT<T> result;
    if (input.empty()) {
        return result;
    }
    std::vector<PointT<T>> polygon;
    polygon.reserve(input.size());
    for (PointT<T> point : input) {
        if (!is_finite(point.x) || !is_finite(point.y)) {
            throw std::invalid_argument("maximum inscribed circle needs finite vertices");
        }
        if (polygon.empty() || !same(polygon.back(), point)) {
            polygon.push_back(point);
        }
    }
    if (polygon.size() > 1 && same(polygon.front(), polygon.back())) {
        polygon.pop_back();
    }
    result.boundary = polygon.front();
    PointT<T> lower = polygon.front();
    PointT<T> upper = lower;
    for (PointT<T> point : polygon) {
        lower.x = (std::min)(lower.x, point.x);
        lower.y = (std::min)(lower.y, point.y);
        upper.x = (std::max)(upper.x, point.x);
        upper.y = (std::max)(upper.y, point.y);
    }
    const PointT<T> span = upper - lower;
    if (!is_finite(span.x) || !is_finite(span.y)) {
        throw std::overflow_error("polygon bounding box is out of range");
    }
    result.origin = lower + span / 2;
    const T extent = (std::max)(span.x, span.y);
    int exponent = 0;
    if (extent > 0) {
        scalar_frexp(extent, &exponent);
        result.scale = scalar_ldexp(T(1), exponent - 1);
    }
    result.half_width = (span.x / result.scale) / 2;
    result.half_height = (span.y / result.scale) / 2;
    for (PointT<T> point : polygon) {
        const PointT<T> normalized = (point - result.origin) / result.scale;
        if (!result.polygon.empty() && same(result.polygon.back(), normalized)) {
            throw std::overflow_error("polygon edge is below the working coordinate precision");
        }
        result.polygon.push_back(normalized);
    }
    if (result.polygon.size() > 1 && same(result.polygon.front(), result.polygon.back())) {
        throw std::overflow_error("polygon edge is below the working coordinate precision");
    }
    if (polygon.size() < 3) {
        return result;
    }
    bool collinear = true;
    for (std::size_t i = 2; i < polygon.size(); ++i) {
        if (cross(result.polygon[1] - result.polygon[0], result.polygon[i] - result.polygon[0]) !=
            0) {
            collinear = false;
            break;
        }
    }
    if (collinear) {
        return result;
    }
    if (area2(result.polygon) == 0) {
        throw std::invalid_argument("a nondegenerate simple polygon is required");
    }
    result.degenerate = false;
    return result;
}

template<class T>
inline T boundary_distance(const std::vector<PointT<T>>& polygon, PointT<T> point) {
    T answer = ScalarTraits<T>::infinity();
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const PointT<T> a = polygon[i];
        const PointT<T> edge = polygon[(i + 1) % polygon.size()] - a;
        const T edge_length = scalar_hypot(edge.x, edge.y);
        const PointT<T> unit = edge / edge_length;
        const T parameter = std::clamp(dot(point - a, unit), T(0), edge_length);
        const PointT<T> delta = point - (a + unit * parameter);
        answer = (std::min)(answer, scalar_hypot(delta.x, delta.y));
    }
    return answer;
}

template<class T>
inline T signed_distance(const std::vector<PointT<T>>& polygon, PointT<T> point) {
    bool inside = false;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const PointT<T> a = polygon[i];
        const PointT<T> b = polygon[(i + 1) % polygon.size()];
        if ((a.y > point.y) != (b.y > point.y)) {
            const T at_x = a.x + (b.x - a.x) * ((point.y - a.y) / (b.y - a.y));
            if (at_x > point.x) {
                inside = !inside;
            }
        }
    }
    const T distance = boundary_distance(polygon, point);
    return inside ? distance : -distance;
}

template<class T>
inline bool angle_less_local(PointT<T> a, PointT<T> b) {
    const bool first_half = a.y < 0 || (a.y == 0 && a.x < 0);
    const bool second_half = b.y < 0 || (b.y == 0 && b.x < 0);
    return first_half != second_half ? first_half < second_half : cross(a, b) > 0;
}

template<class T> struct ConstraintT {
    PointT<T> outward;
    T limit;
};

template<class T>
inline std::vector<ConstraintT<T>> convex_constraints(std::vector<PointT<T>> polygon) {
    if (area2(polygon) < 0) {
        std::reverse(polygon.begin(), polygon.end());
    }
    std::vector<PointT<T>> directions;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        directions.push_back(polygon[(i + 1) % polygon.size()] - polygon[i]);
    }
    std::size_t wraps = 0;
    for (std::size_t i = 0; i < directions.size(); ++i) {
        PointT<T> a = directions[i];
        PointT<T> b = directions[(i + 1) % directions.size()];
        const T turn = cross(a, b);
        if (turn < 0 || (turn == 0 && dot(a, b) < 0)) {
            throw std::invalid_argument("convex polygon required; concave inputs are not hulled");
        }
        if (angle_less_local(b, a)) {
            ++wraps;
        }
    }
    if (wraps != 1) {
        throw std::invalid_argument("simple convex boundary required");
    }
    std::vector<ConstraintT<T>> constraints;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        PointT<T> edge = directions[i];
        PointT<T> outward{edge.y, -edge.x};
        outward = outward / scalar_hypot(outward.x, outward.y);
        constraints.push_back({outward, dot(outward, polygon[i])});
    }
    std::sort(constraints.begin(), constraints.end(), [](const auto& a, const auto& b) {
        return angle_less_local(a.outward, b.outward);
    });
    std::vector<ConstraintT<T>> unique;
    for (auto constraint : constraints) {
        if (!unique.empty() && cross(unique.back().outward, constraint.outward) == 0 &&
            dot(unique.back().outward, constraint.outward) > 0) {
            unique.back().limit = (std::min)(unique.back().limit, constraint.limit);
        } else {
            unique.push_back(constraint);
        }
    }
    return unique;
}

template<class T>
inline T convex_clearance(const std::vector<ConstraintT<T>>& constraints, PointT<T> point) {
    T answer = ScalarTraits<T>::infinity();
    for (auto constraint : constraints) {
        answer = (std::min)(answer, constraint.limit - dot(constraint.outward, point));
    }
    return answer;
}

template<class T>
inline PointT<T> intersection(ConstraintT<T> a, ConstraintT<T> b) {
    const T determinant = cross(a.outward, b.outward);
    return {(a.limit * b.outward.y - a.outward.y * b.limit) / determinant,
            (a.outward.x * b.limit - a.limit * b.outward.x) / determinant};
}

// The normals are already angle-sorted. Each probe is a linear deque HPI.
template<class T>
inline std::optional<PointT<T>> offset_center(const std::vector<ConstraintT<T>>& constraints, T radius) {
    std::vector<ConstraintT<T>> deque(constraints.size());
    std::size_t first = 0;
    std::size_t last = 0;
    auto outside = [](ConstraintT<T> line, PointT<T> point) {
        return dot(line.outward, point) > line.limit;
    };
    for (auto line : constraints) {
        line.limit -= radius;
        while (last - first > 1 && outside(line, intersection(deque[last - 2], deque[last - 1]))) {
            --last;
        }
        while (last - first > 1 && outside(line, intersection(deque[first], deque[first + 1]))) {
            ++first;
        }
        if (last > first && cross(deque[last - 1].outward, line.outward) == 0) {
            return std::nullopt;
        }
        deque[last++] = line;
    }
    while (last - first > 2 &&
           outside(deque[first], intersection(deque[last - 2], deque[last - 1]))) {
        --last;
    }
    while (last - first > 2 &&
           outside(deque[last - 1], intersection(deque[first], deque[first + 1]))) {
        ++first;
    }
    if (last - first < 3 || cross(deque[first].outward, deque[last - 1].outward) == 0) {
        return std::nullopt;
    }
    PointT<T> mean{};
    PointT<T> correction{};
    for (std::size_t i = first; i < last; ++i) {
        const PointT<T> point = intersection(deque[i], deque[i + 1 == last ? first : i + 1]);
        if (!is_finite(point.x) || !is_finite(point.y)) {
            return std::nullopt;
        }
        const PointT<T> contribution = point - correction;
        const PointT<T> updated = mean + contribution;
        correction = (updated - mean) - contribution;
        mean = updated;
    }
    return mean / T(last - first);
}

template <class T, class Clearance>
inline InscribedCircleResultT<T> finish(const PreparedT<T>& prepared, PointT<T> best, T upper,
                                    std::size_t evaluations, T tolerance, Clearance clearance) {
    PointT<T> center = prepared.origin + best * prepared.scale;
    T radius = clearance((center - prepared.origin) / prepared.scale);
    if (!(radius >= 0)) {
        center = prepared.boundary;
        radius = 0;
    } else {
        radius *= prepared.scale;
    }
    if (radius > 0) {
        radius = scalar_nextafter(radius, T(0));
    }
    const T upper_bound =
        (std::max)(radius,
                   scalar_nextafter(upper * prepared.scale, ScalarTraits<T>::infinity()));
    return {center, radius, upper_bound, upper_bound - radius <= tolerance, evaluations};
}

template<class T>
inline void validate_precision(T tolerance, std::size_t limit) {
    if (!(tolerance > 0) || !is_finite(tolerance)) {
        throw std::invalid_argument("tolerance must be finite and positive");
    }
    if (limit == 0) {
        throw std::invalid_argument("search limit must be positive");
    }
}

// Largest circle wholly contained in a simple polygon without holes, CW or CCW.
// Additive radius precision via best-first Lipschitz bounds. No polynomial-time
// guarantee in tolerance: Q cell evaluations cost O(Q*N + Q log Q), O(N+Q) space.
// max_cells bounds cell evaluations; exhausted budget returns converged=false.
// Simplicity is an input precondition; self-intersections are not fully checked.
template<class T>
inline std::optional<InscribedCircleResultT<T>>
general(const std::vector<PointT<T>>& polygon, T tolerance,
                         std::size_t max_cells) {
    validate_precision(tolerance, max_cells);
    if (polygon.empty()) {
        return std::nullopt;
    }
    const PreparedT<T> prepared = prepare(polygon);
    if (prepared.degenerate) {
        return InscribedCircleResultT<T>{prepared.boundary, 0, 0, true, 0};
    }
    const T precision = tolerance / prepared.scale;
    if (precision == 0) {
        throw std::invalid_argument("requested tolerance is below the coordinate scale");
    }
    const T global_upper = (std::min)(prepared.half_width, prepared.half_height);

    struct Cell {
        PointT<T> center;
        T half_width;
        T half_height;
        T upper;
        std::size_t serial;
    };

    struct LowerPriority {
        bool operator()(const Cell& a, const Cell& b) const {
            return a.upper != b.upper ? a.upper < b.upper : a.serial > b.serial;
        }
    };

    std::priority_queue<Cell, std::vector<Cell>, LowerPriority> queue;
    PointT<T> best = prepared.polygon[0];
    T best_radius = 0;
    std::size_t evaluations = 0;
    auto make_cell = [&](PointT<T> center, T half_width, T half_height) {
        const T distance = signed_distance(prepared.polygon, center);
        if (distance > best_radius) {
            best = center;
            best_radius = distance;
        }
        const T upper = (std::min)(global_upper, distance + scalar_hypot(half_width, half_height));
        return Cell{center, half_width, half_height, upper, evaluations++};
    };
    queue.push(make_cell({}, prepared.half_width, prepared.half_height));
    while (!queue.empty() && queue.top().upper - best_radius > precision) {
        if (max_cells - evaluations < 2) {
            break;
        }
        const Cell parent = queue.top();
        PointT<T> shift{};
        T half_width = parent.half_width;
        T half_height = parent.half_height;
        if (half_width >= half_height) {
            half_width /= 2;
            shift.x = half_width;
        } else {
            half_height /= 2;
            shift.y = half_height;
        }
        if (same(parent.center + shift, parent.center) ||
            same(parent.center - shift, parent.center)) {
            break;
        }
        queue.pop();
        const Cell first = make_cell(parent.center - shift, half_width, half_height);
        const Cell second = make_cell(parent.center + shift, half_width, half_height);
        if (first.upper > best_radius) {
            queue.push(first);
        }
        if (second.upper > best_radius) {
            queue.push(second);
        }
    }
    const T upper = queue.empty() ? best_radius : (std::max)(best_radius, queue.top().upper);
    return finish(prepared, best, upper, evaluations, tolerance, [&](PointT<T> point) {
        return signed_distance(prepared.polygon, point);
    });
}

// Convex boundary only: CW/CCW, closing/consecutive duplicates and forward
// collinear vertices accepted. Concavity/retracing/multiple winding is rejected.
// O(N log N + max_iterations*N) time, O(N) memory. Absolute radius tolerance.
template<class T>
inline std::optional<InscribedCircleResultT<T>>
convex(const std::vector<PointT<T>>& polygon, T tolerance,
                                        std::size_t max_iterations) {
    validate_precision(tolerance, max_iterations);
    if (polygon.empty()) {
        return std::nullopt;
    }
    const PreparedT<T> prepared = prepare(polygon);
    if (prepared.degenerate) {
        return InscribedCircleResultT<T>{prepared.boundary, 0, 0, true, 0};
    }
    const T precision = tolerance / prepared.scale;
    if (precision == 0) {
        throw std::invalid_argument("requested tolerance is below the coordinate scale");
    }
    const auto constraints = convex_constraints(prepared.polygon);
    PointT<T> best{};
    for (PointT<T> point : prepared.polygon) {
        best = best + point / T(prepared.polygon.size());
    }
    T best_radius = (std::max)(T(0), convex_clearance(constraints, best));
    T lower = best_radius;
    T upper = (std::min)(prepared.half_width, prepared.half_height);
    std::size_t evaluations = 0;
    const T arithmetic_margin =
        256 * ScalarTraits<T>::epsilon() * (constraints.size() + 1);
    while (evaluations < max_iterations && upper - best_radius > precision) {
        const T middle = lower + (upper - lower) / 2;
        if (middle == lower || middle == upper) {
            break;
        }
        ++evaluations;
        const auto candidate = offset_center(constraints, middle);
        const T clearance = candidate ? convex_clearance(constraints, *candidate) : -1;
        if (candidate && clearance >= middle - arithmetic_margin) {
            lower = middle;
            if (clearance > best_radius) {
                best = *candidate;
                best_radius = clearance;
            }
        } else {
            upper = (std::max)(best_radius, middle);
        }
    }
    return finish(prepared, best, (std::max)(best_radius, upper), evaluations, tolerance,
                  [&](PointT<T> point) {
                      return convex_clearance(constraints, point);
                  });
}
} // namespace inscribed_circle_detail

// Floating inputs retain their scalar type. Exact coordinates are explicitly
// approximated in Real: an optimal radius or center need not be rational.
template<class T>
inline std::optional<InscribedCircleResultT<floating_t<T>>> maximum_inscribed_circle(
        const std::vector<PointT<T>>& polygon, floating_t<T> tolerance = floating_t<T>(1e-6L),
        std::size_t max_cells = 1000000) {
    if constexpr (is_floating_v<T>) {
        return inscribed_circle_detail::general(polygon,tolerance,max_cells);
    } else {
        return inscribed_circle_detail::general(approximate(polygon),tolerance,max_cells);
    }
}
template<class T>
inline std::optional<InscribedCircleResultT<floating_t<T>>> convex_polygon_maximum_inscribed_circle(
        const std::vector<PointT<T>>& polygon, floating_t<T> tolerance = floating_t<T>(1e-9L),
        std::size_t max_iterations = 100) {
    if constexpr (is_floating_v<T>) {
        return inscribed_circle_detail::convex(polygon,tolerance,max_iterations);
    } else {
        return inscribed_circle_detail::convex(approximate(polygon),tolerance,max_iterations);
    }
}
inline std::optional<InscribedCircleResult> maximum_inscribed_circle(
        const std::vector<Point>& polygon,Real tolerance = 1e-6L,std::size_t max_cells = 1000000) {
    return inscribed_circle_detail::general(polygon,tolerance,max_cells);
}
inline std::optional<InscribedCircleResult> convex_polygon_maximum_inscribed_circle(
        const std::vector<Point>& polygon,Real tolerance = 1e-9L,std::size_t max_iterations = 100) {
    return inscribed_circle_detail::convex(polygon,tolerance,max_iterations);
}
} // namespace cp_geometry
