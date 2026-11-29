#pragma once
#include "base.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace cp_geometry {

template<class T = Real> struct CircleT {
    using Scalar = T;
    PointT<T> center;
    T radius;
    CircleT(PointT<T> center, T radius) : center(std::move(center)), radius(std::move(radius)) {
        if (!is_finite(this->center.x) || !is_finite(this->center.y) ||
            !is_finite(this->radius) || this->radius < 0)
            throw std::invalid_argument("circle needs a finite center and nonnegative radius");
    }
};
using Circle = CircleT<Real>;

// Rational centers and squared radii are closed under diameter/circumcircle
// constructions and minimum enclosing disks, even when the radius is irrational.
template<class T = Real> struct SquaredCircleT {
    using Scalar = T;
    PointT<T> center;
    T radius_squared;
    SquaredCircleT(PointT<T> center, T radius_squared)
        : center(std::move(center)), radius_squared(std::move(radius_squared)) {
        if (!is_finite(this->center.x) || !is_finite(this->center.y) ||
            !is_finite(this->radius_squared) || this->radius_squared < 0)
            throw std::invalid_argument("circle needs a finite center and nonnegative squared radius");
    }
};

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
template<class T> struct ScalarOf;
template<class T> struct ScalarOf<CircleT<T>> { using Type = T; };
template<class T> struct ScalarOf<SquaredCircleT<T>> { using Type = T; };
template<class C> using scalar_t = typename ScalarOf<std::decay_t<C>>::Type;
template<class... T> using floating_common_t = std::common_type_t<floating_t<T>...>;

template<class To, class From> CircleT<To> cast_circle(const CircleT<From>& circle) {
    return {point_cast<To>(circle.center), scalar_cast<To>(circle.radius)};
}
template<class To, class From> CircleT<To> cast_circle(const SquaredCircleT<From>& circle) {
    const To squared = scalar_cast<To>(circle.radius_squared);
    if (!is_finite(squared)) throw std::overflow_error("squared radius is outside the floating range");
    return {point_cast<To>(circle.center), scalar_sqrt(squared)};
}

namespace floating {
template<class T>
inline T circle_area(const CircleT<T>& circle) {
    return scalar_acos(T(-1)) * circle.radius * circle.radius;
}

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

// Numerical APIs retain floating input precision (including __float128).
// Exact-field inputs such as Rational are explicitly returned as Real approximations.
template<class C> auto circle_area(const C& circle) {
    using F = floating_t<circle_detail::scalar_t<C>>;
    return circle_detail::floating::circle_area(circle_detail::cast_circle<F>(circle));
}
template<class T> auto circle_area(const SquaredCircleT<T>& circle) {
    using F = floating_t<T>;
    return scalar_acos(F(-1))*scalar_cast<F>(circle.radius_squared);
}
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

template<class T> Circle approximate(const CircleT<T>& circle) { return circle_detail::cast_circle<Real>(circle); }
template<class T> Circle approximate(const SquaredCircleT<T>& circle) { return circle_detail::cast_circle<Real>(circle); }
template<class T> SquaredCircleT<T> as_squared_circle(const CircleT<T>& circle) {
    return {circle.center, circle.radius*circle.radius};
}
template<class T> const T& squared_radius(const SquaredCircleT<T>& circle) { return circle.radius_squared; }
template<class T> T squared_radius(const CircleT<T>& circle) { return circle.radius*circle.radius; }

// Field constructions: no sqrt, floating conversion, epsilon, or normalization.
template<class T> SquaredCircleT<T> circle_from_diameter_squared(const PointT<T>& first, const PointT<T>& second) {
    require_field<T>();
    return {(first+second)/T(2), norm2(first-second)/T(4)};
}
template<class T> SquaredCircleT<T> circumcircle_squared(const PointT<T>& first, const PointT<T>& second,
                                                        const PointT<T>& third) {
    require_field<T>();
    const auto second_delta = second-first, third_delta = third-first;
    const T determinant = T(2)*cross(second_delta, third_delta);
    if (determinant == 0) throw std::invalid_argument("circumcircle needs three noncollinear points");
    const auto offset = (perpendicular(second_delta)*norm2(third_delta)-
                         perpendicular(third_delta)*norm2(second_delta))/determinant;
    return {first+offset, norm2(offset)};
}
template<class C> bool circle_contains(const C& circle, const PointT<circle_detail::scalar_t<C>>& point) {
    return norm2(point-circle.center) <= squared_radius(circle);
}

// Real overloads preserve existing brace-initializer calls and function signatures.
inline Real circle_area(const Circle& c) { return circle_area<Circle>(c); }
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
