// Walkers taking trials in turns: a walker with one trial in hand at a time,
// the trials taken in one order whatever order the fits finish in, and the
// rows the trials in that order.

#include "michi2/turns.hpp"

#include "check.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <future>
#include <numeric>
#include <random>
#include <thread>
#include <vector>

namespace {

struct Outcome {
    std::vector<long> rows;     // what was written, in order
    std::vector<size_t> turns;  // the walker of every trial taken, in order
    long taken = 0;             // trials taken
    bool taken_once = true;     // no trial twice
};

/// `trials` trials of `walkers` walkers on a pool of `pool`, every fit
/// sleeping a random while on a thread of its own. A trial is its number in
/// the pool; the walkers take the last one left.
Outcome run(size_t walkers, long trials, long pool, unsigned seed) {
    std::vector<long> left(static_cast<size_t>(pool), 0L);
    std::iota(left.begin(), left.end(), 0L);
    std::vector<long> hand(walkers, 0);      // the trial a walker has in hand
    std::vector<char> in_hand(walkers, 0), seen(size_t(pool), 0);
    Outcome outcome;
    std::mt19937 random(seed);
    const long written = michi2::take_turns<long>(
        walkers, trials,
        [&](size_t walker, long& trial) {
            CHECK(!in_hand[walker]);  // the trial in hand is done with before the next is taken
            if (left.empty()) return false;
            outcome.turns.push_back(walker);
            trial = left.back();
            left.pop_back();
            hand[walker] = trial;
            in_hand[walker] = 1;
            outcome.taken_once = outcome.taken_once && !seen[size_t(trial)];
            seen[size_t(trial)] = 1;
            ++outcome.taken;
            return true;
        },
        [&](long trial) {
            const long micros = long(random() % 1000);
            return std::async(std::launch::async, [trial, micros] {
                std::this_thread::sleep_for(std::chrono::microseconds(micros));
                return 10 * trial;
            });
        },
        [&](size_t walker, long result) {
            CHECK(in_hand[walker]);
            CHECK(result == 10 * hand[walker]);  // the walker is told of the trial it had in hand
            in_hand[walker] = 0;
        },
        [&](long result) { outcome.rows.push_back(result); });
    CHECK(written == long(outcome.rows.size()));
    outcome.taken_once = outcome.taken_once && outcome.taken == written;
    return outcome;
}

void test_the_rows_are_the_trials_in_order() {
    for (size_t walkers = 1; walkers <= 5; ++walkers) {
        // every way the last round of the walkers can end
        for (long trials = 0; trials <= 3 * long(walkers) + 2; ++trials) {
            for (const long pool : {40L, 3L}) {  // the trials run out first, then the pool
                const Outcome outcome = run(walkers, trials, pool, 7919u * unsigned(walkers) + unsigned(trials) + unsigned(pool));
                std::vector<long> expected(size_t(std::min(trials, pool)));
                for (long i = 0; i < long(expected.size()); ++i) expected[size_t(i)] = 10 * (pool - 1 - i);  // the last one left, so counted down
                bool turns = outcome.turns.size() == expected.size();
                for (size_t i = 0; turns && i < outcome.turns.size(); ++i) turns = outcome.turns[i] == i % walkers;
                if (outcome.rows != expected || !turns || !outcome.taken_once) {
                    char message[200];
                    std::snprintf(message, sizeof message, "%zu walkers, %ld trials, pool of %ld: %zu rows, %zu turns, taken once: %d",
                                  walkers, trials, pool, outcome.rows.size(), outcome.turns.size(), int(outcome.taken_once));
                    check::fail(__FILE__, __LINE__, message);
                }
            }
        }
    }
}

}  // namespace

static void run_tests() {
    test_the_rows_are_the_trials_in_order();
}

TEST_MAIN()
