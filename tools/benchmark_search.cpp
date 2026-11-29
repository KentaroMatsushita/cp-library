// Optional benchmark; timings are observations, never pass/fail thresholds.
// g++ -std=c++17 -O2 -DNDEBUG -iquote . tools/benchmark_search.cpp -o /tmp/search-bench
#include "heuristic/search.hpp"
#include <array>
#include <chrono>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
using Score=std::pair<long long,std::uint64_t>;
struct State {
    inline static std::size_t copies=0,alive=0,peak=0;
    std::array<int,4096> board{};
    long long score=0;
    std::uint64_t hash=1;
    int depth=0;
    State() { for(int i=0;i<int(board.size());++i) board[i]=i%7; ++alive; peak=(std::max)(peak,alive); }
    State(const State& other) : board(other.board),score(other.score),hash(other.hash),depth(other.depth) {
        ++copies; ++alive; peak=(std::max)(peak,alive);
    }
    ~State() { --alive; }
    Score value() const { return {score,hash}; }
};
struct Action { std::size_t index; int old_value,new_value; long long gain; std::uint64_t old_hash,new_hash; };
Action move(const State& state,std::size_t choice) {
    const auto index=(std::size_t(state.depth)*17+choice*193+(state.hash&127))%state.board.size();
    const int old=state.board[index], next=(old+int(choice)+1)%23;
    return {index,old,next,(next-old)*static_cast<long long>(index%31+1),
            state.hash,(state.hash*6364136223846793005ULL+choice+1)};
}
void apply(State& state,const Action& action) {
    state.board[action.index]=action.new_value; state.score+=action.gain;
    state.hash=action.new_hash; ++state.depth;
}
void undo(State& state,const Action& action) {
    state.board[action.index]=action.old_value; state.score-=action.gain;
    state.hash=action.old_hash; --state.depth;
}
Score naive(const State& initial,std::size_t width,std::size_t depth) {
    std::vector<std::unique_ptr<State>> frontier;
    frontier.push_back(std::make_unique<State>(initial));
    for(std::size_t turn=0;turn<depth;++turn) {
        std::vector<std::unique_ptr<State>> next;
        next.reserve(frontier.size()*8);
        for(const auto& parent:frontier) for(std::size_t choice=0;choice<8;++choice) {
            auto child=std::make_unique<State>(*parent);
            apply(*child,move(*parent,choice));
            next.push_back(std::move(child));
        }
        std::sort(next.begin(),next.end(),[](const auto& a,const auto& b){return a->value()>b->value();});
        if(next.size()>width) next.resize(width);
        frontier=std::move(next);
    }
    return frontier.front()->value();
}
template<class Function> double milliseconds(Function&& function) {
    const auto start=std::chrono::steady_clock::now(); function();
    return std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
}
void require(bool condition) { if(!condition) throw std::runtime_error("search benchmark mismatch"); }
} // namespace

int main() {
    constexpr std::size_t width=128,depth=120;
    State state;
    Score reference;
    State::copies=0; State::peak=State::alive;
    const double naive_ms=milliseconds([&]{reference=naive(state,width,depth);});
    const auto naive_copies=State::copies,naive_peak=State::peak;
    State::copies=0; State::peak=State::alive;
    cp_search::BeamSearchResult<Action,Score> beam;
    const double tree_ms=milliseconds([&]{
        beam=cp_search::beam_search<Action,Score>(state,{width,depth},
            [](const State& current,auto&& emit) {
                for(std::size_t choice=0;choice<8;++choice) {
                    auto action=move(current,choice);
                    emit(action,Score{current.score+action.gain,action.new_hash});
                }
            },apply,undo);
    });
    require(beam.score && *beam.score==reference && beam.actions.size()==depth);
    require(state.depth==0 && state.score==0 && state.hash==1 && State::copies==0);
    for(std::size_t i=0;i<state.board.size();++i) require(state.board[i]==int(i%7));
    const auto tree_peak=State::peak;
    cp_search::AnnealingOptions options;
    options.iteration_limit=1000000;
    options.goal=cp_search::AnnealingGoal::maximize;
    options.start_temperature=10; options.end_temperature=0.1L;
    cp_search::SearchRandom random(42);
    cp_search::AnnealingResult annealing{};
    const double annealing_ms=milliseconds([&]{
        annealing=cp_search::simulated_annealing(state,0,
            [](const State& current,auto& rng){return move(current,rng.index(8));},
            [](State& current,const Action& action){apply(current,action);return action.gain;},
            undo,options,random);
    });
    require(annealing.steps==*options.iteration_limit && annealing.current_score==state.score && State::copies==0);
    std::cout<<"{\n  \"state_bytes\": "<<sizeof(State)
             <<",\n  \"beam_width\": "<<width<<",\n  \"beam_depth\": "<<depth
             <<",\n  \"naive_ms\": "<<naive_ms<<",\n  \"tree_ms\": "<<tree_ms
             <<",\n  \"naive_state_copies\": "<<naive_copies
             <<",\n  \"tree_state_copies\": 0,\n  \"naive_peak_states\": "<<naive_peak
             <<",\n  \"tree_peak_states\": "<<tree_peak
             <<",\n  \"tree_peak_history_nodes\": "<<beam.stats.peak_nodes
             <<",\n  \"tree_peak_candidates\": "<<beam.stats.peak_candidates
             <<",\n  \"annealing_steps\": "<<annealing.steps
             <<",\n  \"annealing_accepted\": "<<annealing.accepted
             <<",\n  \"annealing_ms\": "<<annealing_ms
             <<",\n  \"annealing_state_copies\": 0\n}\n";
}
