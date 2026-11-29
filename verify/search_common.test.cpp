#include "heuristic/search_common.hpp"
#include <array>
#include <cassert>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

using cp_search::SearchRandom;
using cp_search::SearchTimer;

int main() {
    // Frozen outputs from the canonical zero-seed SplitMix64 sequence.
    constexpr std::array<std::uint64_t,8> expected{
        0xe220a8397b1dcdafULL,0x6e789e6aa1b965f4ULL,
        0x06c45d188009454fULL,0xf88bb8a8724c81ecULL,
        0x1b39896a51a8749bULL,0x53cb9f0c747ea2eaULL,
        0x2c829abe1f4532e1ULL,0xc584133ac916ab3cULL
    };
    static_assert(SearchRandom::min()==0);
    static_assert(SearchRandom::max()==std::numeric_limits<std::uint64_t>::max());
    SearchRandom sequence;
    for(auto value:expected) assert(sequence()==value);
    SearchRandom first(1234567),second(1234567),different(1234568);
    assert(first()!=different());
    first=SearchRandom(1234567);
    for(int i=0;i<10000;++i) {
        assert(first()==second());
        const double closed=sequence.uniform(),open=sequence.uniform_open();
        assert(0<=closed&&closed<1);
        assert(0<open&&open<1);
        const std::size_t bound=1+std::size_t(i)*7919;
        assert(sequence.index(bound)<bound);
    }

    // This seed produces a first raw value of exactly zero, not merely a rare
    // sampled value. It deterministically exercises both rejection paths.
    constexpr std::uint64_t before_zero=std::uint64_t(0)-0x9e3779b97f4a7c15ULL;
    SearchRandom zero(before_zero);
    assert(zero.uniform()==0);
    SearchRandom open(before_zero);
    assert(open.uniform_open()==double(expected[0]>>11)*0x1.0p-53);
    assert(open()==expected[1]);
    SearchRandom rejected(before_zero);
    assert(rejected.index(3)==expected[0]%3);
    assert(rejected()==expected[1]);
    SearchRandom power_two(before_zero);
    assert(power_two.index(8)==0);
    assert(power_two()==expected[0]);
    if constexpr(std::numeric_limits<std::size_t>::digits>=64) {
        const std::size_t bound=std::size_t((std::uint64_t(1)<<63)+1);
        SearchRandom large;
        assert(large.index(bound)==expected[0]-bound);
        assert(large.index(bound)==expected[3]-bound);
        assert(large()==expected[4]);
    }
    const std::size_t maximum=std::numeric_limits<std::size_t>::max();
    SearchRandom max_bound(before_zero);
    assert(max_bound.index(maximum)==expected[0]%maximum);
    SearchRandom invalid;
    bool threw=false;
    try { (void)invalid.index(0); }
    catch(const std::invalid_argument&) { threw=true; }
    assert(threw&&invalid()==expected[0]);
    assert(invalid.index(1)==0);
    std::vector<int> permutation(100);
    std::iota(permutation.begin(),permutation.end(),0);
    std::shuffle(permutation.begin(),permutation.end(),invalid);
    std::sort(permutation.begin(),permutation.end());
    for(int i=0;i<100;++i) assert(permutation[i]==i);

    const auto shared=SearchTimer::Clock::now()-std::chrono::seconds(10);
    const SearchTimer elapsed(1,shared),running(1e9,shared),zero_limit(0),negative_zero(-0.0);
    assert(elapsed.started()==shared&&running.started()==shared);
    assert(elapsed.elapsed()>=10&&elapsed.expired());
    assert(elapsed.remaining()==0&&elapsed.progress()==1);
    assert(zero_limit.expired()&&zero_limit.remaining()==0&&zero_limit.progress()==1);
    assert(negative_zero.expired()&&negative_zero.progress()==1);
    const double earlier=running.elapsed();
    assert(running.elapsed()>=earlier);
    assert(running.remaining()>=0&&running.remaining()<=1e9);
    assert(running.progress()>=0&&running.progress()<=1);
    const SearchTimer nested(0,running.started());
    assert(nested.started()==shared&&nested.expired());
    for(double limit:{-1.0,std::numeric_limits<double>::infinity(),
                      -std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        threw=false;
        try { const SearchTimer bad(limit); }
        catch(const std::invalid_argument&) { threw=true; }
        assert(threw);
    }
    std::cout<<"search common: canonical RNG, deterministic rejection/open endpoints, URBG and timer boundaries passed\n";
}
