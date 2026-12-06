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

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cp_geometry {
namespace directed_line_detail {

// The dual of (x_i,y_i) is y=x_i*t-y_i. Intersections are represented only by
// their two line IDs. No intersection coordinates, divisions, or large box
// coordinates are needed. The outer frame is formally t=+-M, y=+-M^2.
template<class Predicates>
class DirectedLineArrangement {
    using Index = std::uint32_t;
    static constexpr Index missing = std::numeric_limits<Index>::max();

    enum class EdgeKind { line, left_frame, right_frame, bottom_frame, top_frame };
    enum class VertexKind { finite, left_endpoint, right_endpoint, bottom_corner, top_corner };

    struct Edge {
        EdgeKind kind;
        Index line;
        Index node;
        int direction;
    };

    struct Vertex {
        VertexKind kind;
        Index line = 0;
        Index other = 0;
    };

    struct Crossing {
        Index line;
        Index before;
        Index after;
    };

    const Predicates& predicates_;
    std::size_t count_;
    std::size_t stride_;
    Index left_endpoint_;
    Index right_endpoint_;
    // In frame lists the same sentinel IDs mean bottom and top, respectively.
    std::vector<Index> previous_;
    std::vector<Index> next_;
    std::vector<Index> left_frame_next_;
    std::vector<Index> right_frame_next_;
    std::vector<Crossing> crossings_;

    std::size_t offset(Index line, Index node) const {
        return std::size_t(line)*stride_+node;
    }

    Index next_node(const Edge& edge) const {
        if (edge.kind == EdgeKind::line) {
            return edge.direction > 0 ? next_[offset(edge.line, edge.node)]
                                      : previous_[offset(edge.line, edge.node)];
        }
        if (edge.kind == EdgeKind::left_frame) return left_frame_next_[edge.node];
        if (edge.kind == EdgeKind::right_frame) return right_frame_next_[edge.node];
        throw std::logic_error("horizontal frame edges have no indexed endpoint");
    }

    Vertex line_vertex(Index line, Index node) const {
        if (node == left_endpoint_) return {VertexKind::left_endpoint, line, 0};
        if (node == right_endpoint_) return {VertexKind::right_endpoint, line, 0};
        return {VertexKind::finite, line, node};
    }

    Vertex frame_vertex(EdgeKind side, Index node) const {
        if (node == left_endpoint_) return {VertexKind::bottom_corner, 0, 0};
        if (node == right_endpoint_) return {VertexKind::top_corner, 0, 0};
        return {side == EdgeKind::left_frame ? VertexKind::left_endpoint
                                             : VertexKind::right_endpoint, node, 0};
    }

    Vertex tail(const Edge& edge) const {
        if (edge.kind == EdgeKind::line) return line_vertex(edge.line, edge.node);
        if (edge.kind == EdgeKind::bottom_frame) return {VertexKind::bottom_corner, 0, 0};
        if (edge.kind == EdgeKind::top_frame) return {VertexKind::top_corner, 0, 0};
        return frame_vertex(edge.kind, edge.node);
    }

    Vertex head(const Edge& edge) const {
        if (edge.kind == EdgeKind::line) return line_vertex(edge.line, next_node(edge));
        if (edge.kind == EdgeKind::bottom_frame) return {VertexKind::bottom_corner, 0, 0};
        if (edge.kind == EdgeKind::top_frame) return {VertexKind::top_corner, 0, 0};
        return frame_vertex(edge.kind, next_node(edge));
    }

    // Follow the boundary of the face on the halfedge's left. At a finite
    // crossing, a left turn determines the next halfedge from the slope order.
    Edge face_successor(const Edge& edge) const {
        if (edge.kind == EdgeKind::line) {
            const Index reached = next_node(edge);
            if (reached == left_endpoint_) return {EdgeKind::left_frame, 0, edge.line, 0};
            if (reached == right_endpoint_) return {EdgeKind::right_frame, 0, edge.line, 0};
            const int turn = predicates_.compare_x(reached, edge.line);
            return {EdgeKind::line, reached, edge.line, edge.direction*turn};
        }
        if (edge.kind == EdgeKind::bottom_frame)
            return {EdgeKind::right_frame, 0, left_endpoint_, 0};
        if (edge.kind == EdgeKind::top_frame)
            return {EdgeKind::left_frame, 0, right_endpoint_, 0};
        const Index reached = next_node(edge);
        if (reached == left_endpoint_) return {EdgeKind::bottom_frame, 0, 0, 0};
        if (reached == right_endpoint_) return {EdgeKind::top_frame, 0, 0, 0};
        if (edge.kind == EdgeKind::left_frame)
            return {EdgeKind::line, reached, left_endpoint_, 1};
        return {EdgeKind::line, reached, right_endpoint_, -1};
    }

    // Symbolically replace y_i by y_i+epsilon^(i+1), while keeping x_i fixed.
    // Parallel dual lines remain parallel. Every finite crossing has distinct
    // slopes, so the first nonzero coefficient below always exists.
    int perturbed_orientation(Index first, Index second, Index third) const {
        if (first == second || first == third || second == third) return 0;
        const int original = predicates_.orient(first, second, third);
        if (original != 0) return original;
        const std::array<std::pair<Index, int>, 3> coefficients{{
            {first, predicates_.compare_x(third, second)},
            {second, predicates_.compare_x(first, third)},
            {third, predicates_.compare_x(second, first)}
        }};
        Index earliest = missing;
        int answer = 0;
        for (const auto& coefficient : coefficients) {
            if (coefficient.second != 0 && coefficient.first < earliest) {
                earliest = coefficient.first;
                answer = coefficient.second;
            }
        }
        if (answer == 0) throw std::logic_error("parallel lines cannot form a finite crossing");
        return answer;
    }

    // Sign of vertex.y - (x_inserted*vertex.t-y_inserted).
    int side(const Vertex& vertex, Index inserted) const {
        if (vertex.kind == VertexKind::bottom_corner) return -1;
        if (vertex.kind == VertexKind::top_corner) return 1;
        if (vertex.kind == VertexKind::left_endpoint || vertex.kind == VertexKind::right_endpoint) {
            const int slope = vertex.kind == VertexKind::left_endpoint
                ? predicates_.compare_x(inserted, vertex.line)
                : predicates_.compare_x(vertex.line, inserted);
            return slope != 0 ? slope : predicates_.compare_y(inserted, vertex.line);
        }
        return perturbed_orientation(vertex.line, vertex.other, inserted)*
               predicates_.compare_x(vertex.other, vertex.line);
    }

    bool crossed(const Edge& edge, Index inserted) const {
        return side(tail(edge), inserted) != side(head(edge), inserted);
    }

    void insert_line(Index inserted) {
        // Frame endpoints are ordered formally, so a linear scan locates the
        // first face in O(inserted). Its left boundary is directed downward.
        Edge entry{EdgeKind::left_frame, 0, right_endpoint_, 0};
        while (!crossed(entry, inserted)) {
            entry.node = next_node(entry);
        }
        const Edge left_entry = entry;
        Edge right_exit{EdgeKind::right_frame, 0, left_endpoint_, 0};
        crossings_.clear();
        for (;;) {
            Edge exit = face_successor(entry);
            while (!crossed(exit, inserted)) exit = face_successor(exit);
            if (exit.kind != EdgeKind::line) {
                if (exit.kind != EdgeKind::right_frame)
                    throw std::logic_error("a dual line must leave through the right frame");
                right_exit = exit;
                break;
            }
            const Index reached = next_node(exit);
            crossings_.push_back({exit.line, exit.direction > 0 ? exit.node : reached,
                                  exit.direction > 0 ? reached : exit.node});
            // Cross to the twin face, without changing the old arrangement.
            entry = {EdgeKind::line, exit.line, reached, -exit.direction};
        }

        const Index left_after = left_frame_next_[left_entry.node];
        left_frame_next_[left_entry.node] = inserted;
        left_frame_next_[inserted] = left_after;
        const Index right_after = right_frame_next_[right_exit.node];
        right_frame_next_[right_exit.node] = inserted;
        right_frame_next_[inserted] = right_after;

        Index previous = left_endpoint_;
        for (const Crossing& crossing : crossings_) {
            next_[offset(inserted, previous)] = crossing.line;
            previous_[offset(inserted, crossing.line)] = previous;
            previous = crossing.line;
        }
        next_[offset(inserted, previous)] = right_endpoint_;
        previous_[offset(inserted, right_endpoint_)] = previous;
        for (const Crossing& crossing : crossings_) {
            next_[offset(crossing.line, crossing.before)] = inserted;
            previous_[offset(crossing.line, inserted)] = crossing.before;
            next_[offset(crossing.line, inserted)] = crossing.after;
            previous_[offset(crossing.line, crossing.after)] = inserted;
        }
    }

public:
    explicit DirectedLineArrangement(const Predicates& predicates)
        : predicates_(predicates), count_(predicates.size()), stride_(0),
          left_endpoint_(0), right_endpoint_(0) {
        if (count_ > std::size_t(std::numeric_limits<Index>::max())-2 ||
            count_ > std::numeric_limits<std::size_t>::max()-2)
            throw std::length_error("too many sites for a directed-line arrangement");
        stride_ = count_+2;
        if (count_ != 0 && stride_ > std::numeric_limits<std::size_t>::max()/count_)
            throw std::length_error("directed-line arrangement storage is too large");
        const std::size_t cells = count_*stride_;
        if (cells > previous_.max_size() || cells > next_.max_size())
            throw std::length_error("directed-line arrangement storage is too large");
        left_endpoint_ = Index(count_);
        right_endpoint_ = Index(count_+1);
        previous_.assign(cells, missing);
        next_.assign(cells, missing);
        left_frame_next_.assign(stride_, missing);
        right_frame_next_.assign(stride_, missing);
        left_frame_next_[right_endpoint_] = left_endpoint_;
        right_frame_next_[left_endpoint_] = right_endpoint_;
        crossings_.reserve(count_);
        for (std::size_t inserted = 0; inserted < count_; ++inserted) insert_line(Index(inserted));
    }

    template<class Callback>
    void enumerate(Callback& callback) const {
        if (count_ < 2) return;
        const std::size_t key_stride = count_+1;
        if (key_stride > std::numeric_limits<std::size_t>::max()/5)
            throw std::length_error("directed-line angle buckets are too large");
        std::vector<std::size_t> keys(count_), left_counts(count_);
        std::vector<std::size_t> bucket_offsets(5*key_stride);
        std::vector<Index> angular_order(count_-1);
        for (std::size_t origin = 0; origin < count_; ++origin) {
            std::size_t smaller_x = 0, larger_x = 0, below = 0;
            for (std::size_t target = 0; target < count_; ++target) {
                if (target == origin) continue;
                const int horizontal = predicates_.compare_x(target, origin);
                if (horizontal < 0) ++smaller_x;
                if (horizontal > 0) { ++larger_x; ++below; }
                else if (horizontal == 0 && predicates_.compare_y(target, origin) > 0) ++below;
            }

            Index first = next_[offset(Index(origin), left_endpoint_)];
            std::size_t group_index = 0;
            while (first != right_endpoint_) {
                Index after = first;
                std::size_t group_size = 0, rightward = 0;
                do {
                    ++group_size;
                    if (predicates_.compare_x(after, origin) > 0) ++rightward;
                    after = next_[offset(Index(origin), after)];
                } while (after != right_endpoint_ && predicates_.orient(origin, first, after) == 0);
                if (below < rightward) throw std::logic_error("invalid directed-line level");
                const std::size_t strict_below = below-rightward;
                if (strict_below > count_-1-group_size)
                    throw std::logic_error("invalid directed-line collinear group");
                const std::size_t strict_above = count_-1-group_size-strict_below;
                for (Index target = first; target != after; target = next_[offset(Index(origin), target)]) {
                    const int horizontal = predicates_.compare_x(target, origin);
                    const std::size_t phase = horizontal < 0 ? 2 :
                        (predicates_.compare_y(target, origin) >= 0 ? 0 : 4);
                    keys[target] = phase*key_stride+group_index;
                    left_counts[target] = horizontal > 0 ? strict_below : strict_above;
                }
                below = below-rightward+(group_size-rightward);
                first = after;
                ++group_index;
            }
            for (std::size_t target = 0; target < count_; ++target) {
                if (target == origin || predicates_.compare_x(target, origin) != 0) continue;
                const bool upward = predicates_.compare_y(target, origin) > 0;
                keys[target] = (upward ? 1 : 3)*key_stride;
                left_counts[target] = upward ? smaller_x : larger_x;
            }

            // Iterate original IDs before stable counting sort, so every
            // original same-ray group is emitted in original-index order.
            std::fill(bucket_offsets.begin(), bucket_offsets.end(), std::size_t(0));
            for (std::size_t target = 0; target < count_; ++target)
                if (target != origin) ++bucket_offsets[keys[target]];
            std::size_t position = 0;
            for (auto& bucket : bucket_offsets) {
                const std::size_t amount = bucket;
                bucket = position;
                position += amount;
            }
            for (std::size_t target = 0; target < count_; ++target)
                if (target != origin) angular_order[bucket_offsets[keys[target]]++] = Index(target);
            for (Index target : angular_order)
                std::invoke(callback, std::size_t(origin), std::size_t(target), std::size_t(left_counts[target]));
        }
    }
};

// Incremental zone walks take O(N^2) time by the zone theorem. Symbolic
// perturbation removes finite concurrency, then original collinear groups are
// restored before reporting strict-left counts. Extra storage is about 8*N^2
// bytes for uint32 predecessor/successor tables, plus O(N) workspace.
template<class Predicates, class Callback>
inline void arrangement_enumerate(const Predicates& predicates, Callback& callback) {
    if (predicates.size() < 2) return;
    DirectedLineArrangement<Predicates> arrangement(predicates);
    arrangement.enumerate(callback);
}

} // namespace directed_line_detail
} // namespace cp_geometry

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
