// Nested sampling on the templates: every index on a coordinate of its own
// in [0, 1), a template to an equal stretch of it, so that the prior is flat
// over the unit cube; the evidence, and draws of one weight from the
// posterior.
#pragma once

#include "michi2/model.hpp"
#include "michi2/progress.hpp"

#include <cstdint>
#include <vector>

namespace michi2 {

/// How the evidence is had. Every run is made from its seed and its number
/// alone, whatever the thread that made it: two calls with the same options
/// are the same to the last bit, with any number of threads.
struct NestedOptions {
    uint64_t seed = 1u;
    long live = 1000;        // live points
    long runs = 4;           // runs of their own: the evidence is their mean, and their scatter its error
    long samples = 10000;    // draws of one weight from the posterior, over every run
    /// A run stops when the most the live points could still add to the
    /// evidence -- the largest likelihood of them, over all the prior volume
    /// that is left -- is this share of the evidence gathered; the evidence
    /// is then low by at most about that share. 0 (the default): never. A run
    /// then ends where a likelihood that is the same over a whole cell ends
    /// of itself, with every live point at the highest level met, and nothing
    /// is left out.
    double tolerance = 0.0;
    long steps = 2;          // moves made from a live point to get a point that takes the place of one that went
    long max_iterations = 10000000;  // a stop when a run does not end
};

/// What the runs gave.
struct Nested {
    /// The logarithm of the evidence: the likelihood is exp(-chi2/2), the
    /// prior the same for every combination the constraints allow. The mean
    /// of the evidence over the runs.
    double log_z = NAN;
    /// The standard error of that, from the scatter of the runs over their
    /// number; with one run only, the square root of H over the live points,
    /// which is rough.
    double log_z_error = NAN;
    std::vector<double> log_z_runs;  // the logarithm of the evidence of every run
    double information = NAN;        // H, in nats, the mean over the runs: how much the data said of the combination
    State best;                      // the lowest chi2 met
    unsigned long long iterations = 0;   // levels that went, over the runs
    unsigned long long evaluations = 0;  // combinations fitted, not those met before
    bool stopped = true;             // every run ended as it should
    /// The logarithm of the share of all the combinations of the searched
    /// libraries that the constraints allow -- 0 when there are none --, and
    /// its standard error: an estimate, from the draws it took to start the
    /// runs. The evidence with the prior over every combination, allowed or
    /// not, is log_z + log_allowed.
    double log_allowed = 0.0;
    double log_allowed_error = 0.0;
    /// Draws of one weight from the posterior, every run's share of them in
    /// its turn (a combination more than once).
    std::vector<State> sample;
    Integration coefficients;  // what was done about the coefficients of the combinations that were fitted
};

/// `progress`, when given, is told of every level that goes -- the evidence so far and what the live points could still add
/// to it --, a line now and then; nothing of the result depends on it.
Nested run_nested(const Model& model, const NestedOptions& options, size_t threads = 1, Progress* progress = nullptr);

}  // namespace michi2
