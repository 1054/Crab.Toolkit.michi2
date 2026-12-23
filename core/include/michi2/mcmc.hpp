// Markov chain Monte Carlo on the templates: a random-walk Metropolis on the
// index of every searched library, several chains, and what they say of
// whether the chains have converged.
#pragma once

#include "michi2/diagnostics.hpp"
#include "michi2/model.hpp"
#include "michi2/progress.hpp"

#include <cstdint>
#include <vector>

namespace michi2 {

/// How the chains are run.
struct McmcOptions {
    uint64_t seed = 1u;
    size_t chains = 4;      // of their own; the number of them is not that of the threads
    long burn_in = 2000;    // proposals before anything is kept, and the only ones during which the step is changed
    long draws = 10000;     // kept by every chain
    long thin = 1;          // one proposal in so many is kept
    double jump = 0.1;      // the chance of a proposal to any template of a library, instead of a step
    double target = 0.3;    // the acceptance the step is brought to in the burn-in
    double rhat_max = 1.01; // what counts as converged: the Rhat of every quantity at most this ...
    double ess_min = 100;   // ... and its effective sample size at least this, and the chains not in different clusters
    // The combinations the chains start from, one a chain, as the numbers of them (the minima of an
    // enumeration of a coarser grid say them, for instance): started apart, the chains stay overdispersed,
    // and the R-hat of them means what it says. The chains beyond the list start anywhere, as always.
    std::vector<unsigned long long> starts;
};

/// One chain.
struct Chain {
    /// What was kept, in order: the chain stays where it is when a proposal
    /// is not taken, so a combination is in as many times as it was there.
    std::vector<State> states;
    std::vector<unsigned char> taken;  // of the proposals after the burn-in: whether the chain moved
    std::vector<double> step;          // of every searched library, as the burn-in left it
    double acceptance = 0.0;           // of the proposals after the burn-in
    unsigned long long start = 0;      // the number of the combination it started from
    unsigned long long evaluations = 0;
    unsigned long long not_allowed = 0;  // proposals to combinations the constraints do not allow
    Integration coefficients;             // what was done about the coefficients of the combinations that were fitted
};

/// What the chains gave.
struct Mcmc {
    std::vector<Chain> chains;
    State best;                               // of every combination the chains were at
    Integration coefficients;                  // what was done about the coefficients of the combinations that were fitted
    unsigned long long evaluations = 0;
    Convergence chi2;                         // over the chains
    std::vector<Convergence> index;           // of every searched library, over the chains
    Clustering clusters;                      // of the combinations kept, by weight
    /// Of every chain: the share of its kept states in every cluster, and one
    /// more at the end: in none of them.
    std::vector<std::vector<double>> share;
    bool split = false;      // the chains lie mostly in different clusters
    bool converged = false;  // not split, and every Rhat and effective sample size within McmcOptions
};

/// Every chain is that of its seed and its number, whatever the thread that
/// ran it and whatever the other chains did: two runs with the same options
/// give the same chains, to the last bit, with any number of threads.
/// `progress`, when given, is told how many steps are made and the best state
/// a chain is at, now and then; nothing of the result depends on it.
Mcmc run_mcmc(const Model& model, const McmcOptions& options, size_t threads, Progress* progress = nullptr);

}  // namespace michi2
