#pragma once
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("no-fast-math")
#endif
#include "delaunay.hpp" // Reuse the filtered exact orientation predicate.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "detail/directed_line_arrangement.hpp"

namespace cp_geometry {
namespace directed_line_detail {

using Wide = __int128;
using UnsignedWide = unsigned __int128;

struct IntegerPoint {
    Wide x;
    Wide y;
};

template <class PointType> inline void validate_distinct(const std::vector<PointType>& points) {
    std::vector<std::size_t> order(points.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    std::sort(order.begin(), order.end(), [&](std::size_t first, std::size_t second) {
        if (points[first].x != points[second].x) return points[first].x < points[second].x;
        if (points[first].y != points[second].y) return points[first].y < points[second].y;
        return first < second;
    });
    for (std::size_t index = 1; index < order.size(); ++index) {
        const auto& first = points[order[index - 1]];
        const auto& second = points[order[index]];
        if (first.x == second.x && first.y == second.y)
            throw std::invalid_argument("directed lines need distinct point coordinates");
    }
}

template <class PointType>
inline int angle_half(const std::vector<PointType>& points, std::size_t origin,
                      std::size_t target) {
    // Compare coordinates instead of subtracting: this also avoids overflow.
    if (points[target].y != points[origin].y) return points[target].y < points[origin].y;
    return points[target].x < points[origin].x;
}

class IntegerPredicates {
    std::vector<IntegerPoint> points_;

    static int value_sign(Wide value) { return (value > 0) - (value < 0); }

    static UnsignedWide magnitude(Wide value) {
        return static_cast<UnsignedWide>(value < 0 ? -value : value);
    }

  public:
    explicit IntegerPredicates(std::vector<IntegerPoint> points) : points_(std::move(points)) {}

    std::size_t size() const { return points_.size(); }

    int compare_x(std::size_t first, std::size_t second) const {
        return (points_[first].x > points_[second].x) - (points_[first].x < points_[second].x);
    }

    int compare_y(std::size_t first, std::size_t second) const {
        return (points_[first].y > points_[second].y) - (points_[first].y < points_[second].y);
    }

    int half(std::size_t origin, std::size_t target) const {
        return angle_half(points_, origin, target);
    }

    int orient(std::size_t origin, std::size_t first, std::size_t second) const {
        const Wide ax = points_[first].x - points_[origin].x;
        const Wide ay = points_[first].y - points_[origin].y;
        const Wide bx = points_[second].x - points_[origin].x;
        const Wide by = points_[second].y - points_[origin].y;
        const int positive_sign = value_sign(ax) * value_sign(by);
        const int negative_sign = value_sign(ay) * value_sign(bx);
        if (positive_sign != negative_sign) return positive_sign > negative_sign ? 1 : -1;
        if (positive_sign == 0) return 0;
        // A difference of two 64-bit coordinates has magnitude < 2^64.
        // Each product fits unsigned128, but their signed difference need not.
        // Its sign is determined without forming the possibly overflowing sum.
        const UnsignedWide positive = magnitude(ax) * magnitude(by);
        const UnsignedWide negative = magnitude(ay) * magnitude(bx);
        return positive_sign * ((positive > negative) - (positive < negative));
    }
};

template <class T> class FieldPredicates {
    std::vector<PointT<T>> points_;
    delaunay_detail::PredicatesT<T> predicates_;

  public:
    explicit FieldPredicates(std::vector<PointT<T>> points)
        : points_(std::move(points)), predicates_(points_) {}

    std::size_t size() const { return points_.size(); }

    int compare_x(std::size_t first, std::size_t second) const {
        return (points_[first].x > points_[second].x) - (points_[first].x < points_[second].x);
    }

    int compare_y(std::size_t first, std::size_t second) const {
        return (points_[first].y > points_[second].y) - (points_[first].y < points_[second].y);
    }

    int half(std::size_t origin, std::size_t target) const {
        return angle_half(points_, origin, target);
    }

    int orient(std::size_t origin, std::size_t first, std::size_t second) const {
        return predicates_.orient(origin, first, second);
    }
};

template <class PointType, class Operation>
inline void with_snapshot(const std::vector<PointType>& input, Operation&& operation) {
    using X = std::remove_cv_t<std::remove_reference_t<decltype(std::declval<PointType>().x)>>;
    using Y = std::remove_cv_t<std::remove_reference_t<decltype(std::declval<PointType>().y)>>;
    static_assert((!std::is_integral_v<X> || sizeof(X) <= 8) &&
                      (!std::is_integral_v<Y> || sizeof(Y) <= 8),
                  "integral coordinates must have at most 64 bits");
    if constexpr (std::is_integral_v<X> && std::is_integral_v<Y>) {
        std::vector<IntegerPoint> points;
        points.reserve(input.size());
        for (const auto& point : input) points.push_back({Wide(point.x), Wide(point.y)});
        validate_distinct(points);
        if (points.size() < 2) return;
        operation(IntegerPredicates(std::move(points)));
    } else if constexpr (std::is_arithmetic_v<X> && std::is_arithmetic_v<Y>) {
#if defined(__FAST_MATH__) && (defined(__clang__) || !defined(__GNUC__))
        // Reject before isfinite/trunc/casts: fast-math may assume away NaNs.
        throw std::invalid_argument("directed-line floating predicates require no fast-math");
#else
        std::vector<Point> points;
        points.reserve(input.size());
        bool integral = true;
        const Real limit = std::ldexp(Real(1), 63);
        for (const auto& point : input) {
            const Point converted{Real(point.x), Real(point.y)};
            // Avoid inheriting a std::isfinite wrapper compiled with fast-math.
            if (!__builtin_isfinite(converted.x) || !__builtin_isfinite(converted.y))
                throw std::invalid_argument("directed lines need finite point coordinates");
            points.push_back(converted);
            for (Real coordinate : {converted.x, converted.y}) {
                if (!(coordinate >= -limit && coordinate < limit &&
                      std::trunc(coordinate) == coordinate)) {
                    integral = false;
                }
            }
        }
        validate_distinct(points);
        if (points.size() < 2) return;
        if (integral) {
            // Common Point inputs with integer coordinates need no expansion arithmetic.
            std::vector<IntegerPoint> exact;
            exact.reserve(points.size());
            for (Point point : points) exact.push_back({Wide(point.x), Wide(point.y)});
            operation(IntegerPredicates(std::move(exact)));
        } else {
            operation(FieldPredicates<Real>(std::move(points)));
        }
#endif
    } else {
        static_assert(std::is_same_v<X, Y>,
                      "exact point coordinates must have the same scalar type");
#if defined(__FAST_MATH__) && (defined(__clang__) || !defined(__GNUC__))
        if constexpr (is_floating_v<X>)
            throw std::invalid_argument("directed-line floating predicates require no fast-math");
#endif
        std::vector<PointT<X>> points;
        points.reserve(input.size());
        for (const auto& point : input) {
            if (!is_finite(point.x) || !is_finite(point.y))
                throw std::invalid_argument("directed lines need finite point coordinates");
            points.push_back({point.x, point.y});
        }
        validate_distinct(points);
        if (points.size() < 2) return;
        operation(FieldPredicates<X>(std::move(points)));
    }
}

template <class Predicates, class Callback>
inline void enumerate(const Predicates& predicates, Callback& callback) {
    const std::size_t count = predicates.size();
    if (count > std::numeric_limits<std::size_t>::max() / 2)
        throw std::length_error("too many points for directed-line enumeration");
    const std::size_t directions = count - 1;
    std::vector<std::size_t> order;
    order.reserve(directions);
    for (std::size_t origin = 0; origin < count; ++origin) {
        order.clear();
        for (std::size_t target = 0; target < count; ++target)
            if (origin != target) order.push_back(target);
        std::sort(order.begin(), order.end(), [&](std::size_t first, std::size_t second) {
            const int first_half = predicates.half(origin, first);
            const int second_half = predicates.half(origin, second);
            if (first_half != second_half) return first_half < second_half;
            const int orientation = predicates.orient(origin, first, second);
            return orientation != 0 ? orientation > 0 : first < second;
        });
        std::size_t right = 0;
        for (std::size_t start = 0; start < directions;) {
            std::size_t end = start + 1;
            while (end < directions &&
                   predicates.half(origin, order[start]) == predicates.half(origin, order[end]) &&
                   predicates.orient(origin, order[start], order[end]) == 0) {
                ++end;
            }
            // Skip the entire same-ray group before starting the open semicircle.
            // cross >= 0 would incorrectly include points on the opposite ray.
            if (right < end) right = end;
            while (right < start + directions &&
                   predicates.orient(origin, order[start], order[right % directions]) > 0) {
                ++right;
            }
            const std::size_t left_count = right - end;
            for (std::size_t position = start; position < end; ++position) {
                std::invoke(callback, std::size_t(origin), std::size_t(order[position]),
                            std::size_t(left_count));
            }
            start = end;
        }
    }
}

} // namespace directed_line_detail

// callback(from, to, left_count) for all N*(N-1) ordered pairs of distinct sites.
// Collinear sites are excluded from the strict left side. Duplicate coordinates
// are rejected. Order: input origin, then angle in [0, 2*pi), then original ID.
// O(N^2 + callback cost) time and O(N^2) extra memory, using a dual arrangement.
// The input is snapshotted before building the arrangement or invoking callbacks.
template <class PointType, class Callback>
inline void for_each_directed_line(const std::vector<PointType>& points, Callback&& callback) {
    static_assert(std::is_invocable_v<Callback&, std::size_t, std::size_t, std::size_t>,
                  "callback must accept (from, to, left_count)");
    directed_line_detail::with_snapshot(points, [&](const auto& predicates) {
        directed_line_detail::arrangement_enumerate(predicates, callback);
    });
}

// Same callback records/order with O(N) extra memory and O(N^2 log N) time.
// This alternative sorts directions independently for each origin.
template <class PointType, class Callback>
inline void for_each_directed_line_low_memory(const std::vector<PointType>& points,
                                              Callback&& callback) {
    static_assert(std::is_invocable_v<Callback&, std::size_t, std::size_t, std::size_t>,
                  "callback must accept (from, to, left_count)");
    directed_line_detail::with_snapshot(points, [&](const auto& predicates) {
        directed_line_detail::enumerate(predicates, callback);
    });
}

// Same records in nondecreasing left_count order, stable within each count.
// O(N^2 + callback cost) time, O(N^2) extra memory. All records are collected
// before the first callback. An encoded (from,to) uses one size_t in its bucket.
template <class PointType, class Callback>
inline void for_each_directed_line_by_left_count(const std::vector<PointType>& points,
                                                 Callback&& callback) {
    static_assert(std::is_invocable_v<Callback&, std::size_t, std::size_t, std::size_t>,
                  "callback must accept (from, to, left_count)");
    directed_line_detail::with_snapshot(points, [&](const auto& predicates) {
        const std::size_t count = predicates.size();
        const std::size_t width = count - 1;
        if (count > std::numeric_limits<std::size_t>::max() / width)
            throw std::length_error("too many directed lines to encode");
        std::vector<std::vector<std::size_t>> buckets(width);
        auto collect = [&](std::size_t from, std::size_t to, std::size_t left_count) {
            const std::size_t offset = to < from ? to : to - 1;
            buckets[left_count].push_back(from * width + offset);
        };
        directed_line_detail::arrangement_enumerate(predicates, collect);
        for (std::size_t left_count = 0; left_count < width; ++left_count) {
            for (std::size_t encoded : buckets[left_count]) {
                const std::size_t from = encoded / width;
                const std::size_t offset = encoded % width;
                const std::size_t to = offset < from ? offset : offset + 1;
                std::invoke(callback, std::size_t(from), std::size_t(to), std::size_t(left_count));
            }
        }
    });
}

} // namespace cp_geometry
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
