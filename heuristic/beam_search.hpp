#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cp_search {
struct BeamSearchOptions {
    std::size_t width = 100;
    std::size_t max_depth = 100;
};

struct BeamSearchStats {
    std::size_t expanded = 0;
    std::size_t generated = 0;
    std::size_t peak_nodes = 0; // Live history nodes, including the initial root.
    std::size_t peak_candidates = 0;
    std::size_t recycled_nodes = 0; // Allocations served by the free list.
};

template <class Action, class Score> struct BeamSearchResult {
    std::vector<Action> actions;
    std::optional<Score> score; // No initial-state score is requested.
    std::size_t depth = 0;
    bool stopped = false;
    BeamSearchStats stats;
};

struct BeamSearchNeverStop {
    bool operator()() const { return false; }
};

// expand(state, emit) calls emit(action, score[, uint64_t key]). Actions describe
// one transition; apply/undo borrow them by const reference and must be inverses.
// Expansion must leave state unchanged.
// Only the selected histories are stored. State is never copied and is restored
// on return or if expand/score comparison throws. apply/undo must not throw.
// Action must be copy constructible or nothrow move constructible so relocating
// the history arena cannot damage an action needed to restore the current state.
// Optional keys deduplicate one layer: equal keys MUST mean equivalent states;
// hash collisions are deliberately not distinguished. better is a strict weak
// ordering: greater maximizes, less minimizes. Equal scores retain the first emit.
// A stop during expansion discards that partial layer. The returned path is the
// best at the deepest completed layer, or the initial state if none completed.
// emit returns false only on stop; an expansion loop can then return promptly.
template <class Action, class Score, class State, class Expand, class Apply, class Undo,
          class Better = std::greater<Score>, class Stop = BeamSearchNeverStop>
BeamSearchResult<Action, Score> beam_search(State& state, BeamSearchOptions options,
                                            Expand&& expand, Apply&& apply, Undo&& undo,
                                            Better better = {}, Stop stop = {}) {
    BeamSearchResult<Action, Score> result;
    if (options.width == 0 || options.max_depth == 0) return result;
    constexpr auto none = std::numeric_limits<std::size_t>::max();

    struct Node {
        std::optional<Action> action;
        std::size_t parent = std::numeric_limits<std::size_t>::max();
        std::size_t child = parent, previous = parent, next = parent;
    };

    static_assert(std::is_nothrow_move_constructible_v<Node> || std::is_copy_constructible_v<Node>,
                  "beam history actions need a noexcept move or copy constructor");

    struct Candidate {
        std::size_t parent;
        Action action;
        Score score;
        std::size_t serial;
        std::optional<std::uint64_t> key;
        std::size_t position;
    };

    std::vector<Node> nodes(1);
    std::vector<std::size_t> frontier{0};
    std::size_t free_head = none, live_nodes = 1;
    std::size_t anchor = 0, current = 0, best_node = 0;
    result.stats.peak_nodes = 1;

    auto enter = [&](std::size_t node) {
        std::invoke(apply, state, std::as_const(*nodes[node].action));
        current = node;
    };
    auto leave = [&] {
        const auto parent = nodes[current].parent;
        std::invoke(undo, state, std::as_const(*nodes[current].action));
        current = parent;
    };
    auto restore = [&](std::size_t target) {
        while (current != target) leave();
    };
    auto preferred = [&](const Score& a, std::size_t a_serial, const Score& b,
                         std::size_t b_serial) {
        if (std::invoke(better, a, b)) return true;
        if (std::invoke(better, b, a)) return false;
        return a_serial < b_serial;
    };
    auto allocate = [&](Candidate& candidate) {
        std::size_t id;
        if (free_head == none) {
            id = nodes.size();
            nodes.emplace_back();
        } else {
            id = free_head;
            free_head = nodes[id].next;
            ++result.stats.recycled_nodes;
        }
        auto& node = nodes[id];
        node.action.emplace(std::move(candidate.action));
        node.parent = candidate.parent;
        node.child = node.previous = none;
        node.next = nodes[node.parent].child;
        if (node.next != none) nodes[node.next].previous = id;
        nodes[node.parent].child = id;
        result.stats.peak_nodes = (std::max)(result.stats.peak_nodes, ++live_nodes);
        return id;
    };
    auto prune = [&](std::size_t id) {
        while (id != anchor && nodes[id].child == none) {
            auto& node = nodes[id];
            const auto parent = node.parent;
            if (node.previous == none)
                nodes[parent].child = node.next;
            else
                nodes[node.previous].next = node.next;
            if (node.next != none) nodes[node.next].previous = node.previous;
            node.action.reset();
            node.next = free_head;
            free_head = id;
            --live_nodes;
            id = parent;
        }
    };

    try {
        for (std::size_t depth = 0; depth < options.max_depth; ++depth) {
            if (std::invoke(stop)) {
                result.stopped = true;
                break;
            }
            std::vector<std::optional<Candidate>> candidates;
            std::vector<std::size_t> heap;
            std::unordered_map<std::uint64_t, std::size_t> keyed;
            auto better_slot = [&](std::size_t a, std::size_t b) {
                return preferred(candidates[a]->score, candidates[a]->serial, candidates[b]->score,
                                 candidates[b]->serial);
            };
            auto swap_heap = [&](std::size_t a, std::size_t b) {
                std::swap(heap[a], heap[b]);
                candidates[heap[a]]->position = a;
                candidates[heap[b]]->position = b;
            };
            auto sift_up = [&](std::size_t position) {
                while (position > 0) {
                    const auto parent = (position - 1) / 2;
                    if (!better_slot(heap[parent], heap[position])) break;
                    swap_heap(parent, position);
                    position = parent;
                }
            };
            auto sift_down = [&](std::size_t position) {
                while (position < heap.size() / 2) {
                    auto child = position * 2 + 1;
                    if (child + 1 < heap.size() && better_slot(heap[child], heap[child + 1]))
                        ++child;
                    if (!better_slot(heap[position], heap[child])) break;
                    swap_heap(position, child);
                    position = child;
                }
            };
            auto emit = [&](auto&& action, auto&& score, auto... key_values) {
                static_assert(sizeof...(key_values) <= 1, "emit accepts at most one key");
                if (result.stats.generated == none)
                    throw std::length_error("too many beam candidates");
                const auto serial = result.stats.generated++;
                if (result.stopped || std::invoke(stop)) {
                    result.stopped = true;
                    return false;
                }
                Score evaluated(std::forward<decltype(score)>(score));
                std::optional<std::uint64_t> key;
                if constexpr (sizeof...(key_values) == 1) key = (std::uint64_t(key_values), ...);
                std::size_t slot = none, position = none;
                if (key) {
                    const auto found = keyed.find(*key);
                    if (found != keyed.end()) {
                        slot = found->second;
                        if (!preferred(evaluated, serial, candidates[slot]->score,
                                       candidates[slot]->serial))
                            return true;
                        position = candidates[slot]->position;
                    }
                }
                if (slot == none) {
                    if (heap.size() < options.width) {
                        slot = candidates.size();
                        position = heap.size();
                        candidates.emplace_back();
                        heap.push_back(slot);
                    } else {
                        slot = heap.front();
                        if (!preferred(evaluated, serial, candidates[slot]->score,
                                       candidates[slot]->serial))
                            return true;
                        position = 0;
                        if (candidates[slot]->key) keyed.erase(*candidates[slot]->key);
                    }
                }
                candidates[slot].emplace(Candidate{current,
                                                   Action(std::forward<decltype(action)>(action)),
                                                   std::move(evaluated), serial, key, position});
                if (key) keyed[*key] = slot;
                sift_up(position);
                sift_down(candidates[slot]->position);
                result.stats.peak_candidates =
                    (std::max)(result.stats.peak_candidates, heap.size());
                return true;
            };

            // Iterative DFS of the alive tree. The common prefix remains applied.
            while (true) {
                if (nodes[current].child != none) {
                    enter(nodes[current].child);
                    continue;
                }
                if (std::invoke(stop)) result.stopped = true;
                if (!result.stopped) {
                    ++result.stats.expanded;
                    std::invoke(expand, state, emit);
                }
                if (result.stopped) {
                    restore(anchor);
                    break;
                }
                while (current != anchor && nodes[current].next == none) leave();
                if (current == anchor) break;
                const auto sibling = nodes[current].next;
                leave();
                enter(sibling);
            }
            if (result.stopped || heap.empty()) break;
            std::sort(heap.begin(), heap.end(), better_slot);
            result.score.emplace(std::move(candidates[heap.front()]->score));
            std::vector<std::size_t> next_frontier;
            next_frontier.reserve(heap.size());
            for (auto slot : heap) next_frontier.push_back(allocate(*candidates[slot]));
            best_node = next_frontier.front();
            for (auto node : frontier)
                if (nodes[node].child == none) prune(node);
            frontier = std::move(next_frontier);
            result.depth = depth + 1;
            while (nodes[anchor].child != none && nodes[nodes[anchor].child].next == none) {
                enter(nodes[anchor].child);
                anchor = current;
            }
        }
        restore(0);
        std::vector<std::size_t> path;
        for (auto node = best_node; node != 0; node = nodes[node].parent) path.push_back(node);
        result.actions.reserve(path.size());
        for (auto i = path.size(); i-- > 0;)
            result.actions.push_back(std::move(*nodes[path[i]].action));
        return result;
    } catch (...) {
        restore(0);
        throw;
    }
}
} // namespace cp_search
