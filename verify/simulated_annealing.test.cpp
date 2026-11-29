#include "heuristic/simulated_annealing.hpp"
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

using namespace cp_search;

struct Position { int x = 12, y = -9; };
struct Move { int old_x, old_y, dx, dy; };
static long double score(const Position& state, AnnealingGoal goal) {
    const long double value = (state.x - 3) * (state.x - 3) + (state.y + 2) * (state.y + 2);
    return goal == AnnealingGoal::minimize ? value : -value;
}
static Move propose_move(const Position& state, SearchRandom& random) {
    const auto choice = random.index(4);
    return {state.x, state.y, choice == 0 ? 1 : choice == 1 ? -1 : 0,
                                  choice == 2 ? 1 : choice == 3 ? -1 : 0};
}

// An independent acceptance oracle computes the candidate's full objective and
// compares U with exp(-cost/T), rather than using the tested log comparison.
static std::pair<Position, AnnealingResult> reference(AnnealingOptions options, std::uint64_t seed) {
    Position state;
    SearchRandom random(seed);
    AnnealingResult result{score(state, options.goal), score(state, options.goal)};
    const auto count = *options.iteration_limit;
    const auto batch = (std::min)(std::uint64_t(options.batch_size), (std::max)(std::uint64_t(1), count / 1024));
    long double temperature = options.start_temperature;
    for (std::uint64_t step = 0; step < count; ++step) {
        if (step % batch == 0) {
            const long double progress = count <= 1 ? 0 : static_cast<long double>(step) / (count - 1);
            temperature = options.schedule == AnnealingSchedule::linear
                ? (1 - progress) * options.start_temperature + progress * options.end_temperature
                : options.start_temperature * std::pow(options.end_temperature / options.start_temperature, progress);
        }
        const Move move = propose_move(state, random);
        Position candidate{state.x + move.dx, state.y + move.dy};
        const long double next = score(candidate, options.goal);
        const long double cost = options.goal == AnnealingGoal::minimize
            ? next - result.current_score : result.current_score - next;
        const bool accept = cost <= 0 || random.uniform_open() < std::exp(-cost / temperature);
        ++result.steps;
        if (!accept) continue;
        state = candidate;
        result.current_score = next;
        ++result.accepted;
        if (options.goal == AnnealingGoal::minimize ? next < result.best_score : next > result.best_score) {
            result.best_score = next;
            ++result.improvements;
        }
    }
    return {state, result};
}

static void reference_tests() {
    for (auto goal : {AnnealingGoal::minimize, AnnealingGoal::maximize}) {
        for (auto schedule : {AnnealingSchedule::linear, AnnealingSchedule::exponential}) {
            for (std::uint64_t seed = 0; seed < 30; ++seed) {
                AnnealingOptions options;
                options.iteration_limit = 5000;
                options.start_temperature = 8;
                options.end_temperature = 0.03125L;
                options.batch_size = 19;
                options.goal = goal;
                options.schedule = schedule;
                const auto expected = reference(options, seed);
                Position state, saved;
                SearchRandom random(seed);
                std::uint64_t proposals = 0, undo_count = 0, snapshots = 0;
                long double saved_score = score(state, goal);
                const auto actual = simulated_annealing(state, score(state, goal),
                    [&](const Position& current, SearchRandom& rng) { ++proposals; return propose_move(current, rng); },
                    [&](Position& current, Move& move) {
                        const auto before = score(current, goal);
                        current.x += move.dx;
                        current.y += move.dy;
                        return score(current, goal) - before;
                    },
                    [&](Position& current, const Move& move) {
                        ++undo_count;
                        current.x = move.old_x;
                        current.y = move.old_y;
                    }, options, random,
                    [&](const Position& current, long double current_score) {
                        assert(current_score == score(current, goal));
                        if (snapshots) assert(goal == AnnealingGoal::minimize ? current_score < saved_score : current_score > saved_score);
                        saved = current;
                        saved_score = current_score;
                        ++snapshots;
                    });
                assert(state.x == expected.first.x && state.y == expected.first.y);
                assert(actual.current_score == expected.second.current_score);
                assert(actual.best_score == expected.second.best_score);
                assert(actual.accepted == expected.second.accepted);
                assert(actual.improvements == expected.second.improvements);
                assert(proposals == actual.steps && actual.steps == *options.iteration_limit);
                assert(undo_count + actual.accepted == actual.steps);
                assert(snapshots == actual.improvements + 1);
                assert(score(saved, goal) == actual.best_score);
                assert(actual.best_score == 0);
            }
        }
    }
}

struct FixedRandom {
    double value;
    std::uint64_t calls = 0;
    double uniform_open() { ++calls; return value; }
};
static AnnealingResult constant_delta(int& state, long double initial, long double delta,
                                     AnnealingOptions options, FixedRandom& random,
                                     std::uint64_t& undos, std::uint64_t& snapshots) {
    return simulated_annealing(state, initial,
        [](int&, FixedRandom&) { return 1; },
        [=](int& current, int) { ++current; return delta; },
        [&](int& current, int) { --current; ++undos; }, options, random,
        [&](const int&, long double) { ++snapshots; });
}

static void boundary_tests() {
    AnnealingOptions options;
    options.iteration_limit = 1;
    options.start_temperature = options.end_temperature = 1;
    for (double uniform : {0x1p-53, 1 - 0x1p-53}) {
        FixedRandom random{uniform};
        std::uint64_t undos = 0, snapshots = 0;
        int state = 0;
        const auto result = constant_delta(state, 0, 1, options, random, undos, snapshots);
        assert(result.accepted == (uniform < std::exp(-1.0L)));
        assert(state == static_cast<int>(result.accepted));
        assert(undos == 1 - result.accepted && random.calls == 1 && snapshots == 1);
    }
    // Improving and equal moves draw no acceptance random number.
    for (long double delta : {-1.0L, 0.0L}) {
        FixedRandom random{0.5};
        std::uint64_t undos = 0, snapshots = 0;
        int state = 0;
        const auto result = constant_delta(state, 0, delta, options, random, undos, snapshots);
        assert(result.accepted == 1 && random.calls == 0 && undos == 0);
        assert(snapshots == (delta < 0 ? 2 : 1));
    }
    // With one-step batches the last proposal uses the end temperature. N=1
    // instead uses the start, and small default batches also shrink to one.
    for (auto schedule : {AnnealingSchedule::linear, AnnealingSchedule::exponential}) {
        options.schedule = schedule;
        options.start_temperature = 100;
        options.end_temperature = 0.001L;
        for (std::uint64_t count : {1, 2, 3}) {
            options.iteration_limit = count;
            FixedRandom random{0.5};
            std::uint64_t undos = 0, snapshots = 0;
            int state = 0;
            const auto result = constant_delta(state, 0, 1, options, random, undos, snapshots);
            const std::uint64_t expected = count == 3 && schedule == AnnealingSchedule::linear ? 2 : 1;
            assert(result.accepted == expected);
        }
    }
    options.iteration_limit = 0;
    FixedRandom random{0.5};
    std::uint64_t undos = 0, snapshots = 0;
    int state = 7;
    const auto empty = constant_delta(state, 42, 1, options, random, undos, snapshots);
    assert(state == 7 && snapshots == 1 && !empty.steps && !empty.accepted && empty.best_score == 42);
}

template<class Exception, class Function> static void throws(Function&& function) {
    bool caught = false;
    try { function(); } catch (const Exception&) { caught = true; }
    assert(caught);
}
static void invalid_and_large_score_tests() {
    const auto invoke = [](AnnealingOptions options, long double initial = 0, long double delta = 1) {
        FixedRandom random{0.5};
        std::uint64_t undos = 0, snapshots = 0;
        int state = 0;
        return constant_delta(state, initial, delta, options, random, undos, snapshots);
    };
    for (long double value : {0.0L, -1.0L, std::numeric_limits<long double>::infinity(),
                              std::numeric_limits<long double>::quiet_NaN()}) {
        AnnealingOptions options;
        options.start_temperature = value;
        throws<std::invalid_argument>([&] { invoke(options); });
        options.start_temperature = 1;
        options.end_temperature = value;
        throws<std::invalid_argument>([&] { invoke(options); });
    }
    AnnealingOptions options;
    options.batch_size = 0;
    throws<std::invalid_argument>([&] { invoke(options); });
    options.batch_size = 1;
    options.iteration_limit.reset();
    throws<std::invalid_argument>([&] { invoke(options); });
    options.time_limit_seconds = -1;
    throws<std::invalid_argument>([&] { invoke(options); });
    options.time_limit_seconds = std::numeric_limits<double>::infinity();
    throws<std::invalid_argument>([&] { invoke(options); });
    options = AnnealingOptions{};
    options.iteration_limit = 1;
    throws<std::invalid_argument>([&] { invoke(options, std::numeric_limits<long double>::quiet_NaN()); });
    const long double largest = (std::numeric_limits<long double>::max)();
    for (long double delta : {largest, -largest, std::numeric_limits<long double>::denorm_min()}) {
        auto result = invoke(options, 0, delta);
        assert(std::isfinite(result.current_score) && std::isfinite(result.best_score));
    }
    for (long double delta : {std::numeric_limits<long double>::infinity(),
                              std::numeric_limits<long double>::quiet_NaN(), largest}) {
        FixedRandom random{0.5};
        std::uint64_t undos = 0, snapshots = 0;
        int state = 0;
        try {
            constant_delta(state, largest, delta, options, random, undos, snapshots);
            assert(false);
        } catch (const std::invalid_argument&) { assert(!std::isfinite(delta)); }
          catch (const std::overflow_error&) { assert(delta == largest); }
        assert(state == 0 && undos == 1 && snapshots == 1);
    }
    // Extreme finite temperatures cannot produce NaN, a zero schedule
    // temperature, or undefined acceptance arithmetic.
    for (auto schedule : {AnnealingSchedule::linear, AnnealingSchedule::exponential}) {
        options.iteration_limit = 4;
        options.start_temperature = largest;
        options.end_temperature = std::numeric_limits<long double>::denorm_min();
        options.schedule = schedule;
        assert(invoke(options).steps == 4);
    }
}

static void no_copy_and_time_tests() {
    struct State {
        int value = 0;
        std::vector<int> data = std::vector<int>(100000, 17);
        State() = default;
        State(const State&) = delete;
        State& operator=(const State&) = delete;
    } state;
    AnnealingOptions options;
    options.iteration_limit = 200000;
    options.goal = AnnealingGoal::maximize;
    SearchRandom random(999);
    const auto result = simulated_annealing(state, 0,
        [](const State&, SearchRandom&) { return 1; },
        [](State& current, int) { ++current.value; return 1; },
        [](State& current, int) { --current.value; }, options, random);
    assert(result.accepted == 200000 && state.value == 200000 && state.data[99999] == 17);

    options.iteration_limit.reset();
    options.time_limit_seconds = 0;
    auto timed = simulated_annealing(state, result.current_score,
        [](const State&, SearchRandom&) { return 1; },
        [](State& current, int) { ++current.value; return 1; },
        [](State& current, int) { --current.value; }, options, random);
    assert(timed.steps == 0 && state.value == 200000);
    options.time_limit_seconds = 0.001;
    timed = simulated_annealing(state, result.current_score,
        [](const State&, SearchRandom&) { return 1; },
        [](State& current, int) { ++current.value; return 1; },
        [](State& current, int) { --current.value; }, options, random,
        [](const State&, long double) { std::this_thread::sleep_for(std::chrono::milliseconds(3)); });
    assert(timed.steps == 0 && state.value == 200000);
    options.time_limit_seconds = 0.002;
    options.batch_size = 3;
    const auto started = std::chrono::steady_clock::now();
    timed = simulated_annealing(state, result.current_score,
        [](const State&, SearchRandom&) { std::this_thread::sleep_for(std::chrono::milliseconds(1)); return 1; },
        [](State& current, int) { ++current.value; return 1; },
        [](State& current, int) { --current.value; }, options, random);
    assert(timed.steps == 0 || timed.steps == 3);
    assert(state.value == 200000 + static_cast<int>(timed.accepted));
    assert(std::chrono::steady_clock::now() - started < std::chrono::seconds(2));
}

int main() {
    reference_tests();
    boundary_tests();
    invalid_and_large_score_tests();
    no_copy_and_time_tests();
    std::cout << "simulated annealing: 120 independent seeded comparisons, min/max, undo, best snapshots, limits and noncopyable state passed\n";
}
