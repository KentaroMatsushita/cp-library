#pragma once
#include "../geometry/float/base.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cp_spatial {

template<class T=long double>
struct KDPoint2DT {
    T x = 0;
    T y = 0;
};
using KDPoint2D=KDPoint2DT<long double>;

template<class T=long double>
struct KDNeighbor2DT {
    std::size_t id;
    T squared_distance;
};
using KDNeighbor2D=KDNeighbor2DT<long double>;

// Static, balanced two-dimensional KD-tree. IDs are original input indices.
// Build uses alternating x/y median splits, including for duplicate points.
// Distances are retained in T: rational types use only exact arithmetic.
// Nearest queries have no guaranteed sublinear worst-case bound.
template<class T=long double>
class KDTree2DT {
    using Real = T;
    using KDPoint2D = KDPoint2DT<T>;
    using KDNeighbor2D = KDNeighbor2DT<T>;
    static constexpr std::size_t no_node = std::numeric_limits<std::size_t>::max();

    struct Node {
        std::size_t id;
        std::size_t left = no_node;
        std::size_t right = no_node;
        std::size_t count = 1;
        std::size_t minimum_id;
        KDPoint2D lower;
        KDPoint2D upper;
    };

    struct NeighborLess {
        bool operator()(const KDNeighbor2D& first, const KDNeighbor2D& second) const {
            if (first.squared_distance != second.squared_distance) {
                return first.squared_distance < second.squared_distance;
            }
            return first.id < second.id;
        }
    };

    struct Bound {
        std::size_t node = no_node;
        Real squared_distance = 0; // Ignored when node == no_node.
    };

    using NeighborHeap = std::priority_queue<KDNeighbor2D, std::vector<KDNeighbor2D>, NeighborLess>;
    std::vector<KDPoint2D> points_;
    std::vector<Node> nodes_;
    std::size_t root_ = no_node;

    static void validate_point(const KDPoint2D& point) {
        if (!cp_geometry::is_finite(point.x) || !cp_geometry::is_finite(point.y)) {
            throw std::invalid_argument("KD-tree coordinates must be finite");
        }
    }

    void validate_query(const KDPoint2D& query, std::optional<std::size_t> excluded_id) const {
        validate_point(query);
        if (excluded_id && *excluded_id >= points_.size()) {
            throw std::out_of_range("KD-tree excluded ID is out of range");
        }
    }

    static void validate_box(const KDPoint2D& lower, const KDPoint2D& upper) {
        validate_point(lower);
        validate_point(upper);
        if (lower.x > upper.x || lower.y > upper.y) {
            throw std::invalid_argument("KD-tree range bounds are reversed");
        }
    }

    static Real squared_distance(const KDPoint2D& first, const KDPoint2D& second) {
        const Real dx = first.x - second.x;
        const Real dy = first.y - second.y;
        return cp_geometry::scalar_fma(dx, dx, Real(dy * dy));
    }

    static void validate_result(const KDNeighbor2D& result) {
        if (!cp_geometry::is_finite(result.squared_distance)) {
            throw std::overflow_error("KD-tree result squared distance is out of range");
        }
    }

    template <typename PointType>
    static std::vector<KDPoint2D> convert_points(const std::vector<PointType>& points) {
        std::vector<KDPoint2D> converted;
        converted.reserve(points.size());
        for (const auto& point : points) {
            converted.push_back({cp_geometry::scalar_cast<Real>(point.x), cp_geometry::scalar_cast<Real>(point.y)});
        }
        return converted;
    }

    std::size_t build(std::vector<std::size_t>& order, std::size_t first,
                      std::size_t last, bool y_axis) {
        if (first == last) {
            return no_node;
        }
        const std::size_t middle = first + (last - first) / 2;
        std::nth_element(order.begin() + first, order.begin() + middle, order.begin() + last,
            [&](std::size_t left, std::size_t right) {
                const Real& a = y_axis ? points_[left].y : points_[left].x;
                const Real& b = y_axis ? points_[right].y : points_[right].x;
                return a != b ? a < b : left < right;
            });
        const std::size_t index = nodes_.size();
        const std::size_t id = order[middle];
        nodes_.push_back({id, no_node, no_node, last - first, id, points_[id], points_[id]});
        const std::size_t left = build(order, first, middle, !y_axis);
        const std::size_t right = build(order, middle + 1, last, !y_axis);
        Node& node = nodes_[index];
        node.left = left;
        node.right = right;
        for (const std::size_t child : {left, right}) {
            if (child == no_node) {
                continue;
            }
            const Node& descendant = nodes_[child];
            node.minimum_id = std::min(node.minimum_id, descendant.minimum_id);
            node.lower.x = std::min(node.lower.x, descendant.lower.x);
            node.lower.y = std::min(node.lower.y, descendant.lower.y);
            node.upper.x = std::max(node.upper.x, descendant.upper.x);
            node.upper.y = std::max(node.upper.y, descendant.upper.y);
        }
        return index;
    }

    Real box_distance(std::size_t index, const KDPoint2D& query) const {
        const Node& node = nodes_[index];
        Real dx = 0;
        Real dy = 0;
        if (query.x < node.lower.x) {
            dx = node.lower.x - query.x;
        } else if (query.x > node.upper.x) {
            dx = query.x - node.upper.x;
        }
        if (query.y < node.lower.y) {
            dy = node.lower.y - query.y;
        } else if (query.y > node.upper.y) {
            dy = query.y - node.upper.y;
        }
        return cp_geometry::scalar_fma(dx, dx, Real(dy * dy));
    }

    bool bound_less(const Bound& first, const Bound& second) const {
        if (first.node == no_node || second.node == no_node) {
            return first.node != no_node;
        }
        if (first.squared_distance != second.squared_distance) {
            return first.squared_distance < second.squared_distance;
        }
        return nodes_[first.node].minimum_id < nodes_[second.node].minimum_id;
    }

    std::array<Bound, 2> ordered_children(const Node& node, const KDPoint2D& query) const {
        std::array<Bound, 2> result{};
        if (node.left != no_node) {
            result[0] = {node.left, box_distance(node.left, query)};
        }
        if (node.right != no_node) {
            result[1] = {node.right, box_distance(node.right, query)};
        }
        if (bound_less(result[1], result[0])) {
            std::swap(result[0], result[1]);
        }
        return result;
    }

    bool can_improve(const Bound& bound, const KDNeighbor2D& worst) const {
        if (bound.squared_distance != worst.squared_distance) {
            return bound.squared_distance < worst.squared_distance;
        }
        return nodes_[bound.node].minimum_id < worst.id;
    }

    void nearest_search(const Bound& bound, const KDPoint2D& query,
                        std::optional<std::size_t> excluded_id,
                        std::optional<KDNeighbor2D>& best) const {
        if (bound.node == no_node || (best && !can_improve(bound, *best))) {
            return;
        }
        const Node& node = nodes_[bound.node];
        if (!excluded_id || node.id != *excluded_id) {
            const KDNeighbor2D candidate{node.id, squared_distance(points_[node.id], query)};
            if (!best || NeighborLess{}(candidate, *best)) {
                best = candidate;
            }
        }
        for (const Bound& child : ordered_children(node, query)) {
            nearest_search(child, query, excluded_id, best);
        }
    }

    void k_nearest_search(const Bound& bound, const KDPoint2D& query, std::size_t limit,
                          std::optional<std::size_t> excluded_id, NeighborHeap& heap) const {
        if (bound.node == no_node ||
            (heap.size() == limit && !can_improve(bound, heap.top()))) {
            return;
        }
        const Node& node = nodes_[bound.node];
        if (!excluded_id || node.id != *excluded_id) {
            const KDNeighbor2D candidate{node.id, squared_distance(points_[node.id], query)};
            if (heap.size() < limit) {
                heap.push(candidate);
            } else if (NeighborLess{}(candidate, heap.top())) {
                heap.pop();
                heap.push(candidate);
            }
        }
        for (const Bound& child : ordered_children(node, query)) {
            k_nearest_search(child, query, limit, excluded_id, heap);
        }
    }

    static bool point_in_box(const KDPoint2D& point, const KDPoint2D& lower, const KDPoint2D& upper) {
        return lower.x <= point.x && point.x <= upper.x &&
               lower.y <= point.y && point.y <= upper.y;
    }

    static bool disjoint(const Node& node, const KDPoint2D& lower, const KDPoint2D& upper) {
        return node.upper.x < lower.x || upper.x < node.lower.x ||
               node.upper.y < lower.y || upper.y < node.lower.y;
    }

    static bool contained(const Node& node, const KDPoint2D& lower, const KDPoint2D& upper) {
        return point_in_box(node.lower, lower, upper) && point_in_box(node.upper, lower, upper);
    }

    void collect(std::size_t index, std::vector<std::size_t>& result) const {
        if (index == no_node) {
            return;
        }
        const Node& node = nodes_[index];
        result.push_back(node.id);
        collect(node.left, result);
        collect(node.right, result);
    }

    void range_search(std::size_t index, const KDPoint2D& lower, const KDPoint2D& upper,
                      std::vector<std::size_t>& result) const {
        if (index == no_node || disjoint(nodes_[index], lower, upper)) {
            return;
        }
        const Node& node = nodes_[index];
        if (contained(node, lower, upper)) {
            collect(index, result);
            return;
        }
        if (point_in_box(points_[node.id], lower, upper)) {
            result.push_back(node.id);
        }
        range_search(node.left, lower, upper, result);
        range_search(node.right, lower, upper, result);
    }

    std::size_t range_count_search(std::size_t index, const KDPoint2D& lower, const KDPoint2D& upper) const {
        if (index == no_node || disjoint(nodes_[index], lower, upper)) {
            return 0;
        }
        const Node& node = nodes_[index];
        if (contained(node, lower, upper)) {
            return node.count;
        }
        return std::size_t(point_in_box(points_[node.id], lower, upper)) +
               range_count_search(node.left, lower, upper) +
               range_count_search(node.right, lower, upper);
    }

    void radius_search_impl(std::size_t index, const KDPoint2D& query, const Real& squared_radius,
                            std::optional<std::size_t> excluded_id,
                            std::vector<KDNeighbor2D>& result) const {
        if (index == no_node || box_distance(index, query) > squared_radius) {
            return;
        }
        const Node& node = nodes_[index];
        if (!excluded_id || node.id != *excluded_id) {
            const Real value = squared_distance(points_[node.id], query);
            if (value <= squared_radius) {
                result.push_back({node.id, value});
            }
        }
        radius_search_impl(node.left, query, squared_radius, excluded_id, result);
        radius_search_impl(node.right, query, squared_radius, excluded_id, result);
    }

    std::vector<KDNeighbor2D> radius_results(const KDPoint2D& query, const Real& squared_radius,
                                           std::optional<std::size_t> excluded_id) const {
        std::vector<KDNeighbor2D> result;
        radius_search_impl(root_, query, squared_radius, excluded_id, result);
        std::sort(result.begin(), result.end(), NeighborLess{});
        return result;
    }

public:
    KDTree2DT() = default;
    KDTree2DT(const KDTree2DT&) = default;
    KDTree2DT& operator=(const KDTree2DT&) = default;

    KDTree2DT(KDTree2DT&& other) noexcept
        : points_(std::move(other.points_)), nodes_(std::move(other.nodes_)),
          root_(std::exchange(other.root_, no_node)) {
        other.points_.clear();
        other.nodes_.clear();
    }

    KDTree2DT& operator=(KDTree2DT&& other) noexcept {
        if (this != &other) {
            points_ = std::move(other.points_);
            nodes_ = std::move(other.nodes_);
            root_ = std::exchange(other.root_, no_node);
            other.points_.clear();
            other.nodes_.clear();
        }
        return *this;
    }

    explicit KDTree2DT(std::vector<KDPoint2D> points) : points_(std::move(points)) {
        for (const KDPoint2D& point : points_) {
            validate_point(point);
        }
        nodes_.reserve(points_.size());
        std::vector<std::size_t> order(points_.size());
        std::iota(order.begin(), order.end(), std::size_t(0));
        root_ = build(order, 0, order.size(), false);
    }

    // Adapter for types with public .x and .y members, including geometry::Point.
    template <typename PointType>
    explicit KDTree2DT(const std::vector<PointType>& points) : KDTree2DT(convert_points(points)) {}

    std::size_t size() const { return points_.size(); }
    bool empty() const { return points_.empty(); }
    const std::vector<KDPoint2D>& points() const { return points_; }

    // Exact-distance ties choose the smallest original ID. Empty => nullopt.
    std::optional<KDNeighbor2D> nearest(const KDPoint2D& query,
                                       std::optional<std::size_t> excluded_id = std::nullopt) const {
        validate_query(query, excluded_id);
        std::optional<KDNeighbor2D> best;
        if (root_ != no_node) {
            nearest_search({root_, box_distance(root_, query)}, query, excluded_id, best);
        }
        if (best) {
            validate_result(*best);
        }
        return best;
    }

    // Sorted by squared distance, then original ID. k may exceed the site count.
    std::vector<KDNeighbor2D> k_nearest(const KDPoint2D& query, std::size_t k,
                                       std::optional<std::size_t> excluded_id = std::nullopt) const {
        validate_query(query, excluded_id);
        const std::size_t available = points_.size() - std::size_t(excluded_id.has_value());
        k = std::min(k, available);
        if (k == 0) {
            return {};
        }
        NeighborHeap heap;
        k_nearest_search({root_, box_distance(root_, query)}, query, k, excluded_id, heap);
        std::vector<KDNeighbor2D> result(heap.size());
        for (std::size_t i = result.size(); i-- > 0;) {
            validate_result(heap.top());
            result[i] = heap.top();
            heap.pop();
        }
        return result;
    }

    // CLOSED rectangle. Reporting order is tree traversal order, not ID order.
    // Equal lower/upper coordinates are allowed, including a single point.
    std::vector<std::size_t> range_report(const KDPoint2D& lower, const KDPoint2D& upper) const {
        validate_box(lower, upper);
        std::vector<std::size_t> result;
        range_search(root_, lower, upper, result);
        return result;
    }

    std::size_t range_count(const KDPoint2D& lower, const KDPoint2D& upper) const {
        validate_box(lower, upper);
        return range_count_search(root_, lower, upper);
    }

    // CLOSED disk. Sorted by squared distance, then ID; radius is NOT squared.
    std::vector<KDNeighbor2D> radius_search(const KDPoint2D& query, const Real& radius,
                                           std::optional<std::size_t> excluded_id = std::nullopt) const {
        validate_query(query, excluded_id);
        if (!cp_geometry::is_finite(radius) || radius < 0) {
            throw std::invalid_argument("KD-tree radius must be finite and nonnegative");
        }
        const Real squared_radius = radius * radius;
        if (!cp_geometry::is_finite(squared_radius)) {
            throw std::overflow_error("KD-tree squared radius is out of range");
        }
        return radius_results(query, squared_radius, excluded_id);
    }

    // CLOSED disk supplied by radius squared; no square root is required.
    std::vector<KDNeighbor2D> radius_search_squared(const KDPoint2D& query, const Real& squared_radius,
                                                  std::optional<std::size_t> excluded_id = std::nullopt) const {
        validate_query(query, excluded_id);
        if (!cp_geometry::is_finite(squared_radius) || squared_radius < 0) {
            throw std::invalid_argument("KD-tree squared radius must be finite and nonnegative");
        }
        return radius_results(query, squared_radius, excluded_id);
    }
};
using KDTree2D=KDTree2DT<long double>;

} // namespace cp_spatial
