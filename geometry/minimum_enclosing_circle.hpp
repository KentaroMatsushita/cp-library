#pragma once
#include "detail/macro_push.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <vector>
#include "circle.hpp"

namespace cp_geometry {
namespace minimum_circle_detail {

// This predicate is used only after translating and scaling the point cloud.
// Its tolerance follows floating-point roundoff rather than geometry::eps.
inline bool contains(const Circle& circle, Point point) {
    const Real distance = std::hypot(point.x-circle.center.x, point.y-circle.center.y);
    const Real magnitude = std::fmax(Real(1), std::fmax(distance, circle.radius));
    const Real tolerance = 16*std::numeric_limits<Real>::epsilon()*magnitude;
    return distance <= circle.radius+tolerance;
}

inline Circle diameter_circle(Point first, Point second) {
    const Point difference = second-first;
    return Circle(first+difference/2, std::hypot(difference.x, difference.y)/2);
}

// The three points are forced boundary points in the incremental subproblem.
// An arbitrary obtuse triangle must not simply be replaced by its minimum disk:
// that could discard a forced boundary point and invalidate earlier points.
inline Circle boundary_circle(Point first, Point second, Point third) {
    const Point second_difference = second-first;
    const Point third_difference = third-first;
    const Real local_scale = std::fmax(
        std::fmax(std::abs(second_difference.x), std::abs(second_difference.y)),
        std::fmax(std::abs(third_difference.x), std::abs(third_difference.y)));
    if (local_scale == 0) return Circle(first, 0);
    const Point second_scaled = second_difference/local_scale;
    const Point third_scaled = third_difference/local_scale;
    const Real determinant = 2*cross(second_scaled, third_scaled);
    if (determinant == 0) {
        // Exact collinearity: retain the diameter of the farthest pair.
        Circle best = diameter_circle(first, second);
        const Circle first_third = diameter_circle(first, third);
        const Circle second_third = diameter_circle(second, third);
        if (first_third.radius > best.radius) best = first_third;
        if (second_third.radius > best.radius) best = second_third;
        return best;
    }
    const Point scaled_offset =
        (perpendicular(second_scaled)*norm2(third_scaled)-
         perpendicular(third_scaled)*norm2(second_scaled))/determinant;
    const Point offset = scaled_offset*local_scale;
    const Point center = first+offset;
    const Real radius = std::hypot(offset.x, offset.y);
    if (!std::isfinite(center.x) || !std::isfinite(center.y) || !std::isfinite(radius))
        throw std::overflow_error("minimum enclosing circle circumcenter is out of range");
    return Circle(center, radius);
}

} // namespace minimum_circle_detail

// Randomized incremental minimum enclosing disk, without recursion.
// Empty input -> nullopt; singleton/all-identical input -> a radius-zero circle.
// Expected O(N), worst O(N^3), O(N) memory. The caller's vector is unchanged.
// Finite inputs are required; coordinate differences and the result must fit Real.
inline std::optional<Circle> minimum_enclosing_circle(
        std::vector<Point> points, std::uint64_t seed = 0x8b5ad4cef1372960ULL) {
    for (Point point : points) {
        if (!std::isfinite(point.x) || !std::isfinite(point.y))
            throw std::invalid_argument("minimum enclosing circle needs finite points");
    }
    if (points.empty()) return std::nullopt;

    const Point origin = points.front();
    Real scale = 0;
    std::vector<Point> normalized;
    normalized.reserve(points.size());
    for (Point point : points) {
        const Point difference = point-origin;
        if (!std::isfinite(difference.x) || !std::isfinite(difference.y))
            throw std::overflow_error("minimum enclosing circle point span is out of range");
        scale = std::fmax(scale, std::fmax(std::abs(difference.x), std::abs(difference.y)));
        normalized.push_back(difference);
    }
    if (scale == 0) return Circle(origin, 0);
    for (auto& point : normalized) point = point/scale;

    std::mt19937_64 random_engine(seed);
    std::shuffle(normalized.begin(), normalized.end(), random_engine);
    Circle circle(normalized.front(), 0);
    for (std::size_t first = 0; first < normalized.size(); ++first) {
        if (minimum_circle_detail::contains(circle, normalized[first])) continue;
        circle = Circle(normalized[first], 0);
        for (std::size_t second = 0; second < first; ++second) {
            if (minimum_circle_detail::contains(circle, normalized[second])) continue;
            circle = minimum_circle_detail::diameter_circle(normalized[first], normalized[second]);
            for (std::size_t third = 0; third < second; ++third) {
                if (minimum_circle_detail::contains(circle, normalized[third])) continue;
                circle = minimum_circle_detail::boundary_circle(
                    normalized[first], normalized[second], normalized[third]);
            }
        }
    }

    const Point center = origin+circle.center*scale;
    if (!std::isfinite(center.x) || !std::isfinite(center.y))
        throw std::overflow_error("minimum enclosing circle center is out of range");
    // Undoing the coordinate transform can round the center. Recompute the
    // radius from original points so the returned disk still encloses them.
    Real radius = 0;
    for (Point point : points) {
        const Real distance = std::hypot(point.x-center.x, point.y-center.y);
        radius = std::fmax(radius, distance);
    }
    if (!std::isfinite(radius))
        throw std::overflow_error("minimum enclosing circle radius is out of range");
    return Circle(center, radius);
}

} // namespace cp_geometry
#include "detail/macro_pop.hpp"
