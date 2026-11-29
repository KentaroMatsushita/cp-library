#include "my_template.hpp"
#include "heuristic/search.hpp"
#include <cassert>

int main() {
    namespace hs=cp_search;
    struct State { int value=0; } state;
    auto beam=hs::beam_search<int,int>(state,{16,6},
        [](const State& s,auto&& emit) {
            for(int action:{1,2}) emit(action,-std::abs(10-(s.value+action)));
        },
        [](State& s,const int& action){s.value+=action;},
        [](State& s,const int& action){s.value-=action;});
    assert(state.value==0 && beam.score && *beam.score==0 && beam.depth==6);
    for(int action:beam.actions) state.value+=action;
    assert(state.value==10);

    state.value=0;
    State best;
    auto score=[](int value){return (1LL*value-3)*(1LL*value-3);};
    hs::AnnealingOptions options;
    options.iteration_limit=10000;
    options.start_temperature=10; options.end_temperature=0.01L;
    hs::SearchRandom random(42);
    std::size_t snapshots=0;
    auto annealing=hs::simulated_annealing(state,score(state.value),
        [](const State&,auto& rng){return rng.index(2) ? 1:-1;},
        [&](State& s,int move){auto before=score(s.value);s.value+=move;return score(s.value)-before;},
        [](State& s,int move){s.value-=move;},options,random,
        [&](const State& s,long double value){best=s;++snapshots;assert(value==score(s.value));});
    assert(annealing.steps==10000 && annealing.current_score==score(state.value));
    assert(annealing.best_score==score(best.value) && snapshots==annealing.improvements+1);
    assert(annealing.best_score<=9);
}
