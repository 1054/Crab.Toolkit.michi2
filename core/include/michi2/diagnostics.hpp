// Whether chains have converged: the rank-normalized split-Rhat and the
// effective sample size of a quantity over several chains (Gelman et al.;
// Vehtari, Gelman, Simpson, Carpenter & Buerkner 2021), made here so that
// they are the same on every platform.
#pragma once

#include "michi2/gaussian.hpp"
#include "michi2/logsum.hpp"

#include <cmath>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace michi2 {

class Model;

/// What several chains say of one quantity.
struct Convergence {
    double rhat = NAN;       // the rank-normalized split-Rhat: near 1 when the chains agree
    double ess = NAN;        // the rank-normalized bulk effective sample size, of all the chains together
    double mean = NAN;       // of the quantity, over all the chains
    double sd = NAN;
    bool constant = false;   // the quantity is the same in every chain: there is nothing to say (rhat is 1, ess the count)
    double ess_tail = NAN;   // the effective sample size of the tails: the smaller of those of the 5 % and the 95 % quantiles
};

/// The chains of a quantity, every one as long as every other (at least 4
/// long, or there is nothing to say: rhat and ess are NaN).
Convergence converge(const std::vector<std::vector<double>>& chains);

/// The effective sample size of one series, by its autocorrelation (Geyer's
/// initial monotone sequence).
double effective_size(const std::vector<double>& series);

/// States of high posterior that lie next to each other -- one step of one
/// searched library apart -- gathered into clusters: what the modes are, for
/// a report of several of them.
struct Cluster {
    double log_mass = -INFINITY;        // the logarithm of the sum of the weights of its states
    unsigned long long size = 0;        // how many states
    unsigned long long best = 0;        // the number of the one of them with the largest weight
    double best_log_weight = -INFINITY;
};

struct Clustering {
    std::vector<Cluster> cluster;  // by mass, the largest first
    double log_mass = -INFINITY;   // of every state given
    double covered = 0.0;          // the share of that mass which is in the clusters
    std::string note;              // why there is no cluster, when there is none
    /// Of every state that is in a cluster: which one.
    std::unordered_map<unsigned long long, size_t> where;
};

/// The states given -- a combination of the searched libraries by its number,
/// with the logarithm of its weight -- taken in order of weight until they
/// hold `share` of all the weight (0.99 by default), and those gathered into
/// clusters of neighbours. A state that is not in a cluster is in none: a
/// chain can be in a cluster of its own, below the cut.
Clustering cluster(const Model& model, const std::vector<std::pair<unsigned long long, double>>& states, double share = 0.99);

}  // namespace michi2
