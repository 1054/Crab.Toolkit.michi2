// The exact enumeration: every combination of the searched libraries fitted,
// and summarised as it comes.
#pragma once

#include "michi2/logsum.hpp"
#include "michi2/progress.hpp"
#include "michi2/model.hpp"

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace michi2 {

/// What the exact enumeration found.
///
/// The prior is the same for every fitted combination -- one that is allowed
/// by the constraints --, so the posterior of a combination is its weight
/// exp(-chi2/2) divided by the sum of them all (`log_sum`), and the evidence
/// is that sum divided by the number of fitted combinations. The likelihood
/// is taken as exp(-chi2/2), without the factor of (2 pi)^(-m/2) / prod(sigma)
/// that a set of observations has once for all: it would be the same in every
/// model compared on the same observations.
struct Enumeration {
    unsigned long long total = 0;     // combinations there are
    unsigned long long fitted = 0;    // ... that are allowed, and have a chi2
    unsigned long long outside = 0;   // an index assignment gives a template outside its library
    unsigned long long rejected = 0;  // a condition does not hold
    unsigned long long failed = 0;    // allowed, but the chi2 is not a number: the library has values in it that are not
    unsigned long long not_integrated = 0;  // the coefficients integrated out: fitted, but too light to be worth integrating (their weight counts as nothing)
    Integration coefficients;        // what was done about the coefficients
    /// With them integrated out: combinations whose weight cannot be more than exp(-floor / 2) count as nothing.
    double floor = INFINITY;
    double log_sum = -INFINITY;       // the logarithm of the sum over the fitted combinations of exp(-chi2/2)
    double information = NAN;         // H, in nats: the mean of the logarithm of the likelihood over the posterior, less the logarithm of the evidence
    State best;                       // the lowest chi2 of them all
    unsigned long long best_at = 0;   // the number of that combination

    /// Of every library, of every one of its templates: the logarithm of the
    /// sum of the weights of the fitted combinations that have that template,
    /// and the lowest chi2 among them -- the chi2 that the weights are of,
    /// which is not the profile's when the coefficients are integrated out
    /// (`lowest_profile_at` is that). -infinity and infinity where there is
    /// none. The posterior of the template is exp(log_sum_at - log_sum).
    std::vector<std::vector<double>> log_sum_at, lowest_at, lowest_profile_at;

    /// The same for every value of every parameter of every library: all the
    /// templates holding that value taken together.
    struct Table {
        std::vector<double> log_sum, lowest, lowest_profile;
    };
    std::vector<std::vector<Table>> tables;  // [library][parameter], over Model::parameters(..)[.].value

    /// The local minima of chi2: a fitted combination none of whose fitted
    /// neighbours -- one step of one searched library away -- has a lower
    /// chi2. Combinations of one chi2 next to each other are said once, with
    /// how many they are. The lowest `minima` of them, lowest first.
    std::vector<State> minima;
    std::vector<unsigned long long> minima_plateau;
    unsigned long long minima_total = 0;
    /// False when there were too many combinations to keep their chi2: no
    /// minimum was looked for then, and `sample` is empty.
    bool minima_searched = true;

    /// `samples` draws from the posterior, every one of the weight of one
    /// (a combination can be drawn more than once), by systematic resampling
    /// over all the combinations: what the posterior is, exactly, in as many
    /// draws. Empty when none were asked for, or when there were too many
    /// combinations to keep their chi2.
    std::vector<State> sample;

    /// Every combination that is fitted, by its number, when asked for
    /// (`keep_states`): empty else. Not more than two millions of them.
    std::vector<State> states;
};

/// With the coefficients integrated out: what is had of every combination
/// without integrating anything out -- a bound of its weight (State::chi2
/// from below), which is cheap --, by `threads` threads over stretches of the
/// combinations.
struct Bounds {
    unsigned long long total = 0, fitted = 0, outside = 0, rejected = 0, failed = 0;
    double highest = -INFINITY;         // the largest chi2 bound (the lowest): -2 ln of the largest bound of a weight
    unsigned long long highest_at = 0;  // the number of the combination it is that of
    /// Of the fitted combinations: how many have their bound of chi2 in [c, c + 1) for every whole number `c`, by how many of their
    /// coefficients are within reach of the ends of their prior (0, 1, 2, 3 or more). (The order is that of chi2: less is more.)
    std::map<long, unsigned long long[4]> bins;
    double seconds = 0.0;  // how long it took
    /// How many fitted combinations have a bound of chi2 at most `floor`: that is, a weight that may be at least exp(-floor / 2).
    unsigned long long above(double floor) const {
        unsigned long long by[4] = {0, 0, 0, 0};
        return above(floor, by);
    }
    /// The same, and `by` gets the count by the number of coefficients within reach of the ends of their prior.
    unsigned long long above(double floor, unsigned long long by[4]) const {
        for (size_t k = 0; k < 4; ++k) by[k] = 0;
        for (const auto& bin : bins) {  // a bin is [c, c + 1): taken whole as soon as it begins at or below the floor
            if (double(bin.first) > floor) continue;
            for (size_t k = 0; k < 4; ++k) by[k] += bin.second[k];
        }
        return by[0] + by[1] + by[2] + by[3];
    }
    unsigned long long degenerate = 0;  // ... whose columns were a combination of each other: their weight is had, not bounded
};
Bounds bound_weights(const Model& model, size_t threads);

/// Every combination of the searched libraries, `threads` threads each taking
/// a stretch of them, and every thread summing what it saw by itself: the
/// result is the same, to the last bit, whatever the number of threads.
///
/// With the coefficients integrated out, a combination whose weight cannot be
/// more than exp(-floor / 2) is not integrated out: its weight counts as
/// nothing, and it is among `not_integrated`. Without a floor, the bounds of
/// every combination are had first (bound_weights), and the floor is 60 below
/// the weight of the combination of the largest bound: what is left out is
/// then below what the best combination is worth by e^60, at least.
///
/// The chi2 of every combination is kept -- 4 bytes a combination, for the
/// minima and the sample -- when there are not more than `keep_limit` of
/// them. `seed` is for the one draw of the resampling. With `keep_states`
/// every fitted combination is kept besides, by its number: an error when
/// there are more than two millions of combinations. `progress`, when given,
/// is told how far the enumeration is, now and then; nothing of the result
/// depends on it.
Enumeration enumerate(const Model& model, size_t threads, size_t samples = 0, uint64_t seed = 1u, size_t minima = 50,
                       unsigned long long keep_limit = 1ull << 27, bool keep_states = false, double floor = NAN,
                       Progress* progress = nullptr);

}  // namespace michi2
