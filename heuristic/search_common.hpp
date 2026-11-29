#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

namespace cp_search {

// SplitMix64, Sebastiano Vigna (public domain): https://prng.di.unimi.it/splitmix.c
class SearchRandom {
    std::uint64_t state_;
public:
    using result_type=std::uint64_t;
    explicit SearchRandom(result_type seed=0) noexcept : state_(seed) {}
    static constexpr result_type min() noexcept { return 0; }
    static constexpr result_type max() noexcept { return ~result_type(0); }
    result_type operator()() noexcept {
        result_type value=(state_+=0x9e3779b97f4a7c15ULL);
        value=(value^(value>>30))*0xbf58476d1ce4e5b9ULL;
        value=(value^(value>>27))*0x94d049bb133111ebULL;
        return value^(value>>31);
    }
    double uniform() noexcept { return double((*this)()>>11)*0x1.0p-53; }
    double uniform_open() noexcept {
        double value;
        do { value=uniform(); } while(value==0);
        return value;
    }
    // Rejection removes the modulo bias, including for n close to 2^64.
    std::size_t index(std::size_t n) {
        static_assert(sizeof(std::size_t)<=sizeof(result_type),"index requires size_t no wider than 64 bits");
        if(n==0) throw std::invalid_argument("random index needs a positive bound");
        const result_type bound=n, threshold=(result_type(0)-bound)%bound;
        result_type value;
        do { value=(*this)(); } while(value<threshold);
        return std::size_t(value%bound);
    }
};

class SearchTimer {
public:
    using Clock=std::chrono::steady_clock;
private:
    Clock::time_point started_;
    double seconds_;
public:
    // Reuse another timer's started() to share an overall time budget.
    explicit SearchTimer(double seconds,Clock::time_point started=Clock::now())
        : started_(started), seconds_(seconds) {
        if(!std::isfinite(seconds)||seconds<0)
            throw std::invalid_argument("time limit must be finite and nonnegative");
    }
    Clock::time_point started() const noexcept { return started_; }
    double elapsed() const noexcept {
        return (std::max)(0.0,std::chrono::duration<double>(Clock::now()-started_).count());
    }
    double remaining() const noexcept { return (std::max)(0.0,seconds_-elapsed()); }
    bool expired() const noexcept { return elapsed()>=seconds_; }
    double progress() const noexcept { return seconds_==0?1.0:(std::min)(1.0,elapsed()/seconds_); }
};

} // namespace cp_search
