// Walkers taking trials in turns: how the core runs a search of walkers of
// their own on more than one thread without the threads deciding the result.

#pragma once

#include <map>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace michi2 {

/// Runs `trials` trials with `walkers` walkers taking turns, 0, 1, ..., each
/// with one trial in hand. A walker takes its next trial only once the trial
/// it had in hand is fitted, so that what it takes can depend on how that one
/// came out; the fits run where `submit` puts them, so the walkers are fitted
/// at the same time. The trials are taken in one order whatever order the
/// fits finish in, and `write` gets their results in the order of the trials.
///
///   take(walker, trial)   the next trial of that walker; false when it has none left
///   submit(trial)         starts the fit, giving what get() of a std::future gives
///   record(walker, result)  what the walker makes of the result
///   write(result)         the row of the result
///
/// Returns the number of rows written.
template <typename Trial, typename Take, typename Submit, typename Record, typename Write>
long take_turns(size_t walkers, long trials, Take take, Submit submit, Record record, Write write) {
    using Handle = decltype(submit(std::declval<Trial>()));
    using Result = std::decay_t<decltype(std::declval<Handle&>().get())>;
    static_assert(std::is_default_constructible<Handle>::value, "the handle of a fit is none before it is submitted");
    std::vector<Handle> running(walkers);
    std::vector<long> number(walkers, 0);  // of the trial each walker has in hand
    std::vector<char> exhausted(walkers, 0);
    std::map<long, Result> waiting;  // fitted, for rows after one that is not fitted yet
    size_t turn = 0;
    long taken = 0, written = 0;
    // The trial a walker had in hand is fitted: the walker is told, and the
    // trial is written as soon as the trials taken before it are.
    const auto collect = [&](size_t walker) {
        Result result = running[walker].get();
        running[walker] = Handle();
        record(walker, result);
        waiting.emplace(number[walker], std::move(result));
        while (!waiting.empty() && waiting.begin()->first == written) {
            write(waiting.begin()->second);
            waiting.erase(waiting.begin());
            ++written;
        }
    };
    while (taken < trials) {
        size_t walker = turn, looked = 0;
        for (; exhausted[walker] && looked < walkers; ++looked) walker = (walker + 1) % walkers;
        if (looked == walkers) break;  // every walker is out of trials
        turn = (walker + 1) % walkers;
        if (running[walker].valid()) collect(walker);
        Trial trial;
        if (take(walker, trial)) {
            number[walker] = taken;
            running[walker] = submit(std::move(trial));
            ++taken;
        } else {
            exhausted[walker] = 1;
        }
    }
    for (size_t walker = 0; walker < walkers; ++walker) {
        if (running[walker].valid()) collect(walker);
    }
    return written;
}

}  // namespace michi2
