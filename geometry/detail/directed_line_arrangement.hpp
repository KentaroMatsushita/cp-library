#pragma once
#include "macro_push.hpp"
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
#include "macro_pop.hpp"
