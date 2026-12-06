#pragma once
#include "float/base.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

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
