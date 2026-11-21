#pragma once
#include "detail/macro_push.hpp"
#include "base.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cp_geometry {

struct InscribedCircleResult {
    Point center;
    Real radius = 0;             // A feasible radius, subject to floating-point error.
    Real upper_bound = 0;        // Upper bound on the optimal radius, with the same caveat.
    bool converged = true;       // upper_bound-radius <= requested absolute tolerance.
    std::size_t evaluations = 0; // General: cell evaluations; convex: HPI probes.
};

namespace inscribed_circle_detail {
inline bool same(Point a, Point b) {
    return a.x == b.x && a.y == b.y;
}

struct Prepared {
    std::vector<Point> polygon;
    Point origin{};
    Point boundary{};
    Real scale = 1;
    Real half_width = 0;
    Real half_height = 0;
    bool degenerate = true;
};

inline Prepared prepare(const std::vector<Point>& input) {
    Prepared result;
    if (input.empty()) {
        return result;
    }
    std::vector<Point> polygon;
    polygon.reserve(input.size());
    for (Point point : input) {
        if (!std::isfinite(point.x) || !std::isfinite(point.y)) {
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
    Point lower = polygon.front();
    Point upper = lower;
    for (Point point : polygon) {
        lower.x = (std::min)(lower.x, point.x);
        lower.y = (std::min)(lower.y, point.y);
        upper.x = (std::max)(upper.x, point.x);
        upper.y = (std::max)(upper.y, point.y);
    }
    const Point span = upper - lower;
    if (!std::isfinite(span.x) || !std::isfinite(span.y)) {
        throw std::overflow_error("polygon bounding box is out of range");
    }
    result.origin = lower + span / 2;
    const Real extent = (std::max)(span.x, span.y);
    int exponent = 0;
    if (extent > 0) {
        std::frexp(extent, &exponent);
        result.scale = std::ldexp(Real(1), exponent - 1);
    }
    result.half_width = (span.x / result.scale) / 2;
    result.half_height = (span.y / result.scale) / 2;
    for (Point point : polygon) {
        const Point normalized = (point - result.origin) / result.scale;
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

inline Real boundary_distance(const std::vector<Point>& polygon, Point point) {
    Real answer = std::numeric_limits<Real>::infinity();
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const Point a = polygon[i];
        const Point edge = polygon[(i + 1) % polygon.size()] - a;
        const Real edge_length = std::hypot(edge.x, edge.y);
        const Point unit = edge / edge_length;
        const Real parameter = std::clamp(dot(point - a, unit), Real(0), edge_length);
        const Point delta = point - (a + unit * parameter);
        answer = (std::min)(answer, std::hypot(delta.x, delta.y));
    }
    return answer;
}

inline Real signed_distance(const std::vector<Point>& polygon, Point point) {
    bool inside = false;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        const Point a = polygon[i];
        const Point b = polygon[(i + 1) % polygon.size()];
        if ((a.y > point.y) != (b.y > point.y)) {
            const Real at_x = a.x + (b.x - a.x) * ((point.y - a.y) / (b.y - a.y));
            if (at_x > point.x) {
                inside = !inside;
            }
        }
    }
    const Real distance = boundary_distance(polygon, point);
    return inside ? distance : -distance;
}

inline bool angle_less_local(Point a, Point b) {
    const bool first_half = a.y < 0 || (a.y == 0 && a.x < 0);
    const bool second_half = b.y < 0 || (b.y == 0 && b.x < 0);
    return first_half != second_half ? first_half < second_half : cross(a, b) > 0;
}

struct Constraint {
    Point outward;
    Real limit;
};

inline std::vector<Constraint> convex_constraints(std::vector<Point> polygon) {
    if (area2(polygon) < 0) {
        std::reverse(polygon.begin(), polygon.end());
    }
    std::vector<Point> directions;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        directions.push_back(polygon[(i + 1) % polygon.size()] - polygon[i]);
    }
    std::size_t wraps = 0;
    for (std::size_t i = 0; i < directions.size(); ++i) {
        Point a = directions[i];
        Point b = directions[(i + 1) % directions.size()];
        const Real turn = cross(a, b);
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
    std::vector<Constraint> constraints;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        Point edge = directions[i];
        Point outward{edge.y, -edge.x};
        outward = outward / std::hypot(outward.x, outward.y);
        constraints.push_back({outward, dot(outward, polygon[i])});
    }
    std::sort(constraints.begin(), constraints.end(), [](const auto& a, const auto& b) {
        return angle_less_local(a.outward, b.outward);
    });
    std::vector<Constraint> unique;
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

inline Real convex_clearance(const std::vector<Constraint>& constraints, Point point) {
    Real answer = std::numeric_limits<Real>::infinity();
    for (auto constraint : constraints) {
        answer = (std::min)(answer, constraint.limit - dot(constraint.outward, point));
    }
    return answer;
}

inline Point intersection(Constraint a, Constraint b) {
    const Real determinant = cross(a.outward, b.outward);
    return {(a.limit * b.outward.y - a.outward.y * b.limit) / determinant,
            (a.outward.x * b.limit - a.limit * b.outward.x) / determinant};
}

// The normals are already angle-sorted. Each probe is a linear deque HPI.
inline std::optional<Point> offset_center(const std::vector<Constraint>& constraints, Real radius) {
    std::vector<Constraint> deque(constraints.size());
    std::size_t first = 0;
    std::size_t last = 0;
    auto outside = [](Constraint line, Point point) {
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
    Point mean{};
    Point correction{};
    for (std::size_t i = first; i < last; ++i) {
        const Point point = intersection(deque[i], deque[i + 1 == last ? first : i + 1]);
        if (!std::isfinite(point.x) || !std::isfinite(point.y)) {
            return std::nullopt;
        }
        const Point contribution = point - correction;
        const Point updated = mean + contribution;
        correction = (updated - mean) - contribution;
        mean = updated;
    }
    return mean / Real(last - first);
}

template <class Clearance>
inline InscribedCircleResult finish(const Prepared& prepared, Point best, Real upper,
                                    std::size_t evaluations, Real tolerance, Clearance clearance) {
    Point center = prepared.origin + best * prepared.scale;
    Real radius = clearance((center - prepared.origin) / prepared.scale);
    if (!(radius >= 0)) {
        center = prepared.boundary;
        radius = 0;
    } else {
        radius *= prepared.scale;
    }
    if (radius > 0) {
        radius = std::nextafter(radius, Real(0));
    }
    const Real upper_bound =
        (std::max)(radius,
                   std::nextafter(upper * prepared.scale, std::numeric_limits<Real>::infinity()));
    return {center, radius, upper_bound, upper_bound - radius <= tolerance, evaluations};
}

inline void validate_precision(Real tolerance, std::size_t limit) {
    if (!(tolerance > 0) || !std::isfinite(tolerance)) {
        throw std::invalid_argument("tolerance must be finite and positive");
    }
    if (limit == 0) {
        throw std::invalid_argument("search limit must be positive");
    }
}
} // namespace inscribed_circle_detail

// Largest circle wholly contained in a simple polygon without holes, CW or CCW.
// Additive radius precision via best-first Lipschitz bounds. No polynomial-time
// guarantee in tolerance: Q cell evaluations cost O(Q*N + Q log Q), O(N+Q) space.
// max_cells bounds cell evaluations; exhausted budget returns converged=false.
// Simplicity is an input precondition; self-intersections are not fully checked.
inline std::optional<InscribedCircleResult>
maximum_inscribed_circle(const std::vector<Point>& polygon, Real tolerance = 1e-6L,
                         std::size_t max_cells = 1000000) {
    using namespace inscribed_circle_detail;
    validate_precision(tolerance, max_cells);
    if (polygon.empty()) {
        return std::nullopt;
    }
    const Prepared prepared = prepare(polygon);
    if (prepared.degenerate) {
        return InscribedCircleResult{prepared.boundary, 0, 0, true, 0};
    }
    const Real precision = tolerance / prepared.scale;
    if (precision == 0) {
        throw std::invalid_argument("requested tolerance is below the coordinate scale");
    }
    const Real global_upper = (std::min)(prepared.half_width, prepared.half_height);

    struct Cell {
        Point center;
        Real half_width;
        Real half_height;
        Real upper;
        std::size_t serial;
    };

    struct LowerPriority {
        bool operator()(const Cell& a, const Cell& b) const {
            return a.upper != b.upper ? a.upper < b.upper : a.serial > b.serial;
        }
    };

    std::priority_queue<Cell, std::vector<Cell>, LowerPriority> queue;
    Point best = prepared.polygon[0];
    Real best_radius = 0;
    std::size_t evaluations = 0;
    auto make_cell = [&](Point center, Real half_width, Real half_height) {
        const Real distance = signed_distance(prepared.polygon, center);
        if (distance > best_radius) {
            best = center;
            best_radius = distance;
        }
        const Real upper = (std::min)(global_upper, distance + std::hypot(half_width, half_height));
        return Cell{center, half_width, half_height, upper, evaluations++};
    };
    queue.push(make_cell({}, prepared.half_width, prepared.half_height));
    while (!queue.empty() && queue.top().upper - best_radius > precision) {
        if (max_cells - evaluations < 2) {
            break;
        }
        const Cell parent = queue.top();
        Point shift{};
        Real half_width = parent.half_width;
        Real half_height = parent.half_height;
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
    const Real upper = queue.empty() ? best_radius : (std::max)(best_radius, queue.top().upper);
    return finish(prepared, best, upper, evaluations, tolerance, [&](Point point) {
        return signed_distance(prepared.polygon, point);
    });
}

// Convex boundary only: CW/CCW, closing/consecutive duplicates and forward
// collinear vertices accepted. Concavity/retracing/multiple winding is rejected.
// O(N log N + max_iterations*N) time, O(N) memory. Absolute radius tolerance.
inline std::optional<InscribedCircleResult>
convex_polygon_maximum_inscribed_circle(const std::vector<Point>& polygon, Real tolerance = 1e-9L,
                                        std::size_t max_iterations = 100) {
    using namespace inscribed_circle_detail;
    validate_precision(tolerance, max_iterations);
    if (polygon.empty()) {
        return std::nullopt;
    }
    const Prepared prepared = prepare(polygon);
    if (prepared.degenerate) {
        return InscribedCircleResult{prepared.boundary, 0, 0, true, 0};
    }
    const Real precision = tolerance / prepared.scale;
    if (precision == 0) {
        throw std::invalid_argument("requested tolerance is below the coordinate scale");
    }
    const auto constraints = convex_constraints(prepared.polygon);
    Point best{};
    for (Point point : prepared.polygon) {
        best = best + point / Real(prepared.polygon.size());
    }
    Real best_radius = (std::max)(Real(0), convex_clearance(constraints, best));
    Real lower = best_radius;
    Real upper = (std::min)(prepared.half_width, prepared.half_height);
    std::size_t evaluations = 0;
    const Real arithmetic_margin =
        256 * std::numeric_limits<Real>::epsilon() * (constraints.size() + 1);
    while (evaluations < max_iterations && upper - best_radius > precision) {
        const Real middle = lower + (upper - lower) / 2;
        if (middle == lower || middle == upper) {
            break;
        }
        ++evaluations;
        const auto candidate = offset_center(constraints, middle);
        const Real clearance = candidate ? convex_clearance(constraints, *candidate) : -1;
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
                  [&](Point point) {
                      return convex_clearance(constraints, point);
                  });
}
} // namespace cp_geometry

#include "detail/macro_pop.hpp"
