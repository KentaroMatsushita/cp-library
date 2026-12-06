#pragma once
#include "float/base.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <type_traits>
#include <vector>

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
