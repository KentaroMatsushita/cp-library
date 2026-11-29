#include "heuristic/beam_search.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace cp_search;

struct State {
    std::uint64_t code = 1;
    std::size_t depth = 0;
};

void apply(State& state, const int& action) {
    state.code = state.code * 7 + action;
    ++state.depth;
}

void undo(State& state, const int&) {
    state.code /= 7;
    --state.depth;
}

std::uint64_t score(std::uint64_t code, std::uint64_t multiplier) {
    return code * multiplier + 0x1e67a541aa0386d5ULL;
}

struct NaiveResult {
    std::vector<int> actions;
    std::optional<std::uint64_t> score;
};

template <class Better>
NaiveResult naive(BeamSearchOptions options, int branching, std::uint64_t multiplier,
                  Better better) {
    struct Item {
        State state;
        std::vector<int> actions;
        std::uint64_t score = 0;
    };

    std::vector<Item> beam(1);
    bool completed = false;
    for (std::size_t depth = 0; depth < options.max_depth && options.width; ++depth) {
        std::vector<Item> candidates;
        for (const auto& item : beam) {
            if (item.state.code % 13 == 0) continue;
            for (int action = 1; action <= branching; ++action) {
                Item next = item;
                apply(next.state, action);
                next.actions.push_back(action);
                next.score = score(next.state.code, multiplier);
                candidates.push_back(std::move(next));
            }
        }
        if (candidates.empty()) break;
        std::sort(candidates.begin(), candidates.end(),
                  [&](const Item& a, const Item& b) { return better(a.score, b.score); });
        if (candidates.size() > options.width) candidates.resize(options.width);
        beam = std::move(candidates);
        completed = true;
    }
    return completed ? NaiveResult{beam.front().actions, beam.front().score} : NaiveResult{};
}

template <class Better>
void differential(BeamSearchOptions options, int branching, std::uint64_t multiplier,
                  Better better) {
    State state;
    auto expand = [&](const State& current, auto emit) {
        if (current.code % 13 == 0) return;
        for (int action = 1; action <= branching; ++action)
            emit(action, score(current.code * 7 + action, multiplier));
    };
    const auto expected = naive(options, branching, multiplier, better);
    const auto actual =
        beam_search<int, std::uint64_t>(state, options, expand, apply, undo, better);
    assert(state.code == 1 && state.depth == 0);
    assert(actual.score == expected.score && actual.actions == expected.actions);
    assert(actual.depth == actual.actions.size() && !actual.stopped);
    assert(actual.stats.peak_candidates <= options.width);
}

void keyed_regressions() {
    struct Position {
        int value = 0, depth = 0;
    };

    auto step = [](Position& state, const int& action) {
        state.value += action;
        ++state.depth;
    };
    auto back = [](Position& state, const int& action) {
        state.value -= action;
        --state.depth;
    };
    auto evaluate = [](int value, int depth) {
        return (value - depth / 2) * (value - depth / 2) * 100 + value;
    };
    for (std::size_t width = 1; width <= 8; ++width) {
        Position state;
        auto expand = [&](const Position& current, auto emit) {
            for (int action = -2; action <= 2; ++action) {
                const int value = current.value + action;
                emit(action, evaluate(value, current.depth + 1),
                     std::uint64_t(std::uint32_t(value)));
            }
        };
        const auto result =
            beam_search<int, int>(state, {width, 20}, expand, step, back, std::less<int>{});
        assert(state.value == 0 && state.depth == 0);
        std::vector<int> beam{0};
        for (int depth = 1; depth <= 20; ++depth) {
            std::map<int, int> unique;
            for (int value : beam)
                for (int action = -2; action <= 2; ++action)
                    unique[value + action] = evaluate(value + action, depth);
            beam.clear();
            for (const auto& item : unique) beam.push_back(item.first);
            std::sort(beam.begin(), beam.end(),
                      [&](int a, int b) { return evaluate(a, depth) < evaluate(b, depth); });
            if (beam.size() > width) beam.resize(width);
        }
        assert(result.score && *result.score == evaluate(beam[0], 20));
        for (int action : result.actions) step(state, action);
        assert(state.value == beam[0]);
    }
    Position state;
    auto duplicates = [](const Position&, auto emit) {
        emit(1, 1, std::uint64_t(1));
        emit(2, 2, std::uint64_t(2));
        emit(3, 3, std::uint64_t(3));
        emit(4, 40, std::uint64_t(2)); // Improve an already retained key.
        emit(5, 5, std::uint64_t(1));  // Previously evicted key can return.
        emit(6, 6, std::uint64_t(6));
    };
    const auto best = beam_search<int, int>(state, {2, 1}, duplicates, step, back);
    assert(best.actions == std::vector<int>{4} && best.score == 40);
}

struct MoveAction {
    std::unique_ptr<int> value;

    explicit MoveAction(int value) : value(std::make_unique<int>(value)) {}

    MoveAction(MoveAction&&) = default;
    MoveAction(const MoveAction&) = delete;
    MoveAction& operator=(MoveAction&&) = delete;
};

struct LargeState {
    std::array<int, 200000> data{};
    std::size_t depth = 0;
    long long value = 0;
    LargeState() = default;
    LargeState(const LargeState&) = delete;
    LargeState(LargeState&&) = delete;
};

void move_only_and_recycling() {
    LargeState state;
    auto step = [](LargeState& s, const MoveAction& action) {
        s.data[s.depth++] += *action.value;
        s.value += *action.value;
    };
    auto back = [](LargeState& s, const MoveAction& action) {
        s.data[--s.depth] -= *action.value;
        s.value -= *action.value;
    };
    auto expand = [](const LargeState& s, auto emit) {
        for (int action = 0; action < 5; ++action) emit(MoveAction(action), s.value + action);
    };
    const auto result = beam_search<MoveAction, long long>(state, {4, 2000}, expand, step, back);
    assert(result.depth == 2000 && result.score == 8000);
    for (const auto& action : result.actions) assert(*action.value == 4);
    assert(state.depth == 0 && state.value == 0);
    for (int value : state.data) assert(value == 0);
    assert(result.stats.recycled_nodes > 0 && result.stats.peak_candidates == 4);
    assert(result.stats.peak_nodes < 4 * 2000 + 10);
}

void long_chain() {
    int state = 0;
    std::size_t applications = 0, reversals = 0;
    auto expand = [](const int& value, auto emit) { emit(1, value + 1); };
    auto step = [&](int& value, const int& action) {
        value += action;
        ++applications;
    };
    auto back = [&](int& value, const int& action) {
        value -= action;
        ++reversals;
    };
    constexpr std::size_t depth = 100000;
    const auto result = beam_search<int, int>(state, {1, depth}, expand, step, back);
    assert(state == 0 && result.depth == depth && result.score == int(depth));
    assert(applications == depth && reversals == depth);
    assert(result.stats.peak_nodes == depth + 1 && result.stats.peak_candidates == 1);
}

void stopping_and_exceptions() {
    State state;
    bool cancelled = false;
    auto stop = [&] { return cancelled; };
    auto expand = [&](const State& s, auto emit) {
        emit(1, s.code * 7 + 1);
        if (s.depth == 2) cancelled = true;
        emit(2, s.code * 7 + 2);
    };
    const auto stopped = beam_search<int, std::uint64_t>(state, {3, 10}, expand, apply, undo,
                                                         std::greater<std::uint64_t>{}, stop);
    assert(stopped.stopped && stopped.depth == 2 && stopped.actions.size() == 2);
    assert(stopped.score == 65 && state.code == 1 && state.depth == 0);
    const auto immediate = beam_search<int, std::uint64_t>(state, {3, 10}, expand, apply, undo,
                                                           std::greater<std::uint64_t>{}, stop);
    assert(immediate.stopped && !immediate.score && immediate.actions.empty());
    cancelled = false;
    std::size_t attempts = 0;
    auto cooperative = [&](const State& s, auto emit) {
        const int count = s.depth == 2 ? 1000000 : 2;
        for (int action = 1; action <= count; ++action) {
            ++attempts;
            if (s.depth == 2 && action == 18) cancelled = true;
            if (!emit(action, s.code * 7 + action)) return;
        }
    };
    const auto interrupted = beam_search<int, std::uint64_t>(
        state, {2, 10}, cooperative, apply, undo, std::greater<std::uint64_t>{}, stop);
    assert(interrupted.stopped && interrupted.depth == 2 && interrupted.score == 65);
    assert(interrupted.actions == std::vector<int>({2, 2}));
    assert(attempts == 24 && interrupted.stats.generated == attempts);
    assert(state.code == 1 && state.depth == 0);
    bool threw = false;
    auto throwing = [](const State& s, auto emit) {
        emit(1, s.code * 7 + 1);
        if (s.depth == 3) throw std::runtime_error("expansion failed");
        emit(2, s.code * 7 + 2);
    };
    try {
        (void)beam_search<int, std::uint64_t>(state, {4, 10}, throwing, apply, undo);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    assert(threw && state.code == 1 && state.depth == 0);
}

void copyable_action_relocation() {
    struct Action {
        int value;
        mutable bool applied = false;

        explicit Action(int value) : value(value) {}

        Action(const Action&) = default;

        Action(Action&& other) : value(other.value) {
            if (other.applied) throw std::runtime_error("moving an applied action");
            other.value = 0;
        }
    };

    int state = 0;
    auto expand = [](const int& s, auto emit) { emit(Action(1), s + 1); };
    auto step = [](int& s, const Action& action) {
        s += action.value;
        action.applied = true;
    };
    auto back = [](int& s, const Action& action) {
        s -= action.value;
        action.applied = false;
    };
    const auto result = beam_search<Action, int>(state, {1, 1000}, expand, step, back);
    assert(state == 0 && result.depth == 1000 && result.score == 1000);
    for (const auto& action : result.actions) assert(action.value == 1 && !action.applied);
}

void typed_scores_and_streaming() {
    struct Score {
        const long long value;

        explicit Score(long long value) : value(value) {}

        Score(Score&&) = default;
        Score(const Score&) = delete;
    };

    int state = 0;
    auto step = [](int& s, const int& a) { s += a; };
    auto back = [](int& s, const int& a) { s -= a; };
    auto expand = [](const int& s, auto emit) {
        for (int action = 0; action < 100000; ++action) emit(action, Score(s + action));
    };
    auto better = [](const Score& a, const Score& b) { return a.value > b.value; };
    const auto result = beam_search<int, Score>(state, {3, 3}, expand, step, back, better);
    assert(state == 0 && result.score && result.score->value == 299997);
    assert(result.stats.generated == 700000 && result.stats.peak_candidates == 3);
    auto equal_scores = [](const int&, auto emit) {
        assert(emit(7, 0));
        assert(emit(3, 0));
        assert(emit(9, 0));
    };
    const auto stable = beam_search<int, int>(state, {1, 1}, equal_scores, step, back);
    assert(stable.actions == std::vector<int>{7});
    auto none = [](const int&, auto) {};
    const auto terminal = beam_search<int, int>(state, {5, 10}, none, step, back);
    assert(!terminal.score && terminal.depth == 0 && state == 0);
}
} // namespace

int main() {
    std::mt19937_64 random(712367);
    for (int trial = 0; trial < 400; ++trial) {
        const BeamSearchOptions options{std::size_t(random() % 8), std::size_t(random() % 9)};
        const int branching = 1 + random() % 5;
        const std::uint64_t multiplier = random() | 1;
        differential(options, branching, multiplier, std::greater<std::uint64_t>{});
        differential(options, branching, multiplier, std::less<std::uint64_t>{});
    }
    keyed_regressions();
    move_only_and_recycling();
    long_chain();
    stopping_and_exceptions();
    copyable_action_relocation();
    typed_scores_and_streaming();
    std::cout << "Beam search: 800 naive comparisons, keyed pruning, move-only actions/scores, "
                 "noncopyable large state, 100000-deep chain, stop/exception restoration and "
                 "streaming memory passed\n";
}
