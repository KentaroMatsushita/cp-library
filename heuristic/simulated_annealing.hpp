#pragma once
#include "search_common.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace cp_search {

enum class AnnealingGoal { minimize, maximize };
enum class AnnealingSchedule { linear, exponential };

struct AnnealingOptions {
    std::optional<std::uint64_t> iteration_limit = 100000;
    std::optional<double> time_limit_seconds;
    long double start_temperature = 1;
    long double end_temperature = 0.01L;
    AnnealingGoal goal = AnnealingGoal::minimize;
    AnnealingSchedule schedule = AnnealingSchedule::exponential;
    std::size_t batch_size = 256;
};

struct AnnealingResult {
    long double current_score, best_score;
    std::uint64_t steps = 0, accepted = 0, improvements = 0;
};

namespace annealing_detail {
struct IgnoreBest {
    template<class State> void operator()(const State&, long double) const {}
};

inline void validate(const AnnealingOptions& options, long double score) {
    if (!std::isfinite(score)) throw std::invalid_argument("initial score must be finite");
    if (!(options.start_temperature > 0) || !std::isfinite(options.start_temperature) ||
        !(options.end_temperature > 0) || !std::isfinite(options.end_temperature))
        throw std::invalid_argument("annealing temperatures must be finite and positive");
    if (!options.iteration_limit && !options.time_limit_seconds)
        throw std::invalid_argument("annealing needs an iteration or time limit");
    if (options.time_limit_seconds &&
        (!std::isfinite(*options.time_limit_seconds) || *options.time_limit_seconds < 0))
        throw std::invalid_argument("annealing time limit must be finite and nonnegative");
    if (!options.batch_size) throw std::invalid_argument("annealing batch size must be positive");
    if ((options.goal != AnnealingGoal::minimize && options.goal != AnnealingGoal::maximize) ||
        (options.schedule != AnnealingSchedule::linear && options.schedule != AnnealingSchedule::exponential))
        throw std::invalid_argument("invalid annealing goal or schedule");
}

inline long double temperature(const AnnealingOptions& options, long double progress,
                               long double log_start, long double log_end) {
    if (progress <= 0) return options.start_temperature;
    if (progress >= 1) return options.end_temperature;
    if (options.start_temperature == options.end_temperature) return options.start_temperature;
    const long double value = options.schedule == AnnealingSchedule::linear
        ? options.start_temperature + (options.end_temperature - options.start_temperature) * progress
        : std::exp(log_start + (log_end - log_start) * progress);
    return std::clamp(value, (std::min)(options.start_temperature, options.end_temperature),
                             (std::max)(options.start_temperature, options.end_temperature));
}
} // namespace annealing_detail

// propose(state, random) -> Move; apply(state, move) -> new_score-old_score;
// undo(state, move) restores the state. Only rejected moves are undone.
// No state is copied here. on_best(const state, score) runs initially and after
// every strict improvement; saving a best-state snapshot is optional.
//
// Temperature and time checks are batched. Small fixed searches shrink the batch
// to at most max(1, iteration_limit/1024). With batch_size=1, fixed iteration i
// uses i/(N-1), or 0 when N=1. Combined budgets use the larger progress.
// Fixed-iteration-only searches never read a clock. A time budget can overrun by
// one batch of proposals. Reset iteration_limit for a time-only search.
//
// Random supplies uniform_open() in (0,1), as SearchRandom does. The acceptance
// test uses a logarithm only for worsening moves; exp is used only for temperature
// updates. Nonfinite deltas/scores are undone and throw. Other callback exceptions
// propagate directly; callbacks are responsible for their own exception safety.
template<class State, class Propose, class Apply, class Undo, class Random = SearchRandom,
         class OnBest = annealing_detail::IgnoreBest>
AnnealingResult simulated_annealing(
        State& state, long double initial_score, Propose&& propose, Apply&& apply, Undo&& undo,
        const AnnealingOptions& options, Random& random,
        OnBest&& on_best = annealing_detail::IgnoreBest{}) {
    annealing_detail::validate(options, initial_score);
    AnnealingResult result{initial_score, initial_score};
    std::optional<SearchTimer> timer;
    if (options.time_limit_seconds) timer.emplace(*options.time_limit_seconds);
    on_best(std::as_const(state), initial_score);
    const auto limit = options.iteration_limit.value_or((std::numeric_limits<std::uint64_t>::max)());
    if (!limit) return result;
    std::uint64_t batch_size = options.batch_size;
    if (options.iteration_limit)
        batch_size = (std::min)(batch_size, (std::max)(std::uint64_t(1), limit / 1024));
    const long double log_start = options.schedule == AnnealingSchedule::exponential
        ? std::log(options.start_temperature) : 0;
    const long double log_end = options.schedule == AnnealingSchedule::exponential
        ? std::log(options.end_temperature) : 0;
    long double temperature = options.start_temperature;
    std::uint64_t remaining_in_batch = 0;
    const bool maximize = options.goal == AnnealingGoal::maximize;
    while (result.steps < limit) {
        if (!remaining_in_batch) {
            long double progress = options.iteration_limit && limit > 1
                ? static_cast<long double>(result.steps) / static_cast<long double>(limit - 1) : 0;
            if (timer) {
                const double time_progress = timer->progress();
                if (time_progress >= 1) break;
                progress = (std::max)(progress, static_cast<long double>(time_progress));
            }
            temperature = annealing_detail::temperature(options, progress, log_start, log_end);
            remaining_in_batch = batch_size;
        }
        --remaining_in_batch;
        auto move = propose(state, random);
        const long double delta = apply(state, move);
        if (!std::isfinite(delta)) {
            undo(state, move);
            throw std::invalid_argument("annealing score delta must be finite");
        }
        const long double candidate = result.current_score + delta;
        if (!std::isfinite(candidate)) {
            undo(state, move);
            throw std::overflow_error("annealing score is out of range");
        }
        const long double cost = maximize ? -delta : delta;
        const bool accept = cost <= 0 || cost / temperature < -std::log(static_cast<long double>(random.uniform_open()));
        ++result.steps;
        if (!accept) {
            undo(state, move);
            continue;
        }
        ++result.accepted;
        result.current_score = candidate;
        if (maximize ? candidate > result.best_score : candidate < result.best_score) {
            result.best_score = candidate;
            ++result.improvements;
            on_best(std::as_const(state), candidate);
        }
    }
    return result;
}
} // namespace cp_search
