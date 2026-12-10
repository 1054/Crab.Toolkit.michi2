#include "michi2/diagnostics.hpp"

#include "michi2/model.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace michi2 {
namespace {

/// The ranks of values, 1 first, and the average of them for values that are equal.
std::vector<double> ranks(const std::vector<double>& values) {
    const size_t n = values.size();
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), size_t(0));
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return values[a] < values[b]; });
    std::vector<double> rank(n, 0.0);
    size_t i = 0;
    while (i < n) {
        size_t j = i;
        while (j + 1 < n && values[order[j + 1]] == values[order[i]]) ++j;
        for (size_t k = i; k <= j; ++k) rank[order[k]] = 0.5 * double(i + j) + 1.0;
        i = j + 1;
    }
    return rank;
}

double mean_of(const std::vector<double>& values) {
    double sum = 0.0;
    for (double value : values) sum += value;
    return sum / double(values.size());
}

/// The variance with the mean estimated (n - 1 below). Of values that are
/// all the same exactly 0: the mean of them, added up, need not be their
/// value to the last bit, and a variance of 1e-30 is not what they have.
double variance_of(const std::vector<double>& values, double mean) {
    double sum = 0.0;
    double low = values.front(), high = values.front();
    for (double value : values) {
        sum += (value - mean) * (value - mean);
        low = std::min(low, value);
        high = std::max(high, value);
    }
    return low == high ? 0.0 : sum / double(values.size() - 1);
}

/// The autocovariance of a series, with its mean taken out, at one lag: the
/// sum of the products of the n - lag pairs, divided by n.
double autocovariance(const std::vector<double>& series, double mean, size_t lag) {
    double sum = 0.0;
    for (size_t i = 0; i + lag < series.size(); ++i) sum += (series[i] - mean) * (series[i + lag] - mean);
    return sum / double(series.size());
}

/// tau = 1 + 2 * (rho_1 + rho_2 + ...) from the correlations, by Geyer's
/// initial positive sequence made monotone.
double integrated_time(const std::vector<double>& rho) {
    std::vector<double> pairs;
    for (size_t t = 0; 2 * t + 1 < rho.size(); ++t) {
        const double pair = rho[2 * t] + rho[2 * t + 1];
        if (pair <= 0.0) break;
        pairs.push_back(pair);
    }
    for (size_t t = 1; t < pairs.size(); ++t) pairs[t] = std::min(pairs[t], pairs[t - 1]);
    double sum = 0.0;
    for (double pair : pairs) sum += pair;
    return std::max(2.0 * sum - 1.0, 1e-3);
}

/// Rhat and the effective sample size of chains already split and already put on the scale looked at.
struct Basic {
    double rhat = NAN, ess = NAN;
};

Basic basic(const std::vector<std::vector<double>>& split) {
    Basic out;
    const size_t m = split.size(), n = m != 0 ? split[0].size() : 0;
    if (m < 2 || n < 4) return out;
    std::vector<double> means(m), variances(m);
    for (size_t i = 0; i < m; ++i) {
        means[i] = mean_of(split[i]);
        variances[i] = variance_of(split[i], means[i]);
    }
    const double within = mean_of(variances);
    const double between = double(n) * variance_of(means, mean_of(means));
    if (!(within > 0.0)) {  // every chain on one value: they agree, or not at all
        out.rhat = between > 0.0 ? INFINITY : 1.0;
        return out;
    }
    const double total = double(n - 1) / double(n) * within + between / double(n);
    out.rhat = std::sqrt(total / within);
    // The correlation at a lag, over the chains together: 1 - (W - the mean
    // autocovariance) / var+. Lag by lag, each chain as far as the others,
    // until a pair of lags is not positive: that is where the sum ends.
    std::vector<double> rho;
    for (size_t lag = 0; lag < n; ++lag) {
        double covariance = 0.0;
        for (size_t i = 0; i < m; ++i) covariance += autocovariance(split[i], means[i], lag);
        rho.push_back(1.0 - (within - covariance / double(m)) / total);
        if (lag % 2 == 1 && rho[lag - 1] + rho[lag] <= 0.0) break;
    }
    const double tau = integrated_time(rho);
    const double count = double(m * n);
    out.ess = std::min(count / tau, count * std::log10(count));  // and no chain is better than independent points, to the order of it
    return out;
}

/// Each chain in two halves (an odd last value left out).
std::vector<std::vector<double>> halved(const std::vector<std::vector<double>>& chains) {
    std::vector<std::vector<double>> split;
    for (const std::vector<double>& chain : chains) {
        const size_t half = chain.size() / 2;
        split.emplace_back(chain.begin(), chain.begin() + long(half));
        split.emplace_back(chain.end() - long(half), chain.end());
    }
    return split;
}

/// The chains with every value put on the normal scale by its rank.
std::vector<std::vector<double>> rank_normalised(const std::vector<std::vector<double>>& chains) {
    std::vector<double> flat;
    for (const std::vector<double>& chain : chains) flat.insert(flat.end(), chain.begin(), chain.end());
    const std::vector<double> rank = ranks(flat);
    const double size = double(flat.size());
    std::vector<std::vector<double>> out;
    size_t at = 0;
    for (const std::vector<double>& chain : chains) {
        std::vector<double> values;
        for (size_t i = 0; i < chain.size(); ++i, ++at) values.push_back(normal_quantile((rank[at] - 0.375) / (size + 0.25)));
        out.push_back(values);
    }
    return out;
}

/// The quantile of all the values together (the one nearest, of the sorted values).
double quantile_of(const std::vector<std::vector<double>>& chains, double q) {
    std::vector<double> flat;
    for (const std::vector<double>& chain : chains) flat.insert(flat.end(), chain.begin(), chain.end());
    std::sort(flat.begin(), flat.end());
    return flat[size_t(std::min(double(flat.size() - 1), std::floor(q * double(flat.size()))))];
}

}  // namespace

double effective_size(const std::vector<double>& series) {
    if (series.size() < 4) return NAN;
    const double mean = mean_of(series);
    double low = series[0], high = series[0];
    for (double value : series) {
        low = std::min(low, value);
        high = std::max(high, value);
    }
    const double count = double(series.size());
    if (low == high) return count;
    // the autocovariances themselves stand for the correlations (their ratios are the same), lag by lag until a pair is not positive
    std::vector<double> lags;
    for (size_t lag = 0; lag < series.size(); ++lag) {
        lags.push_back(autocovariance(series, mean, lag));
        if (lag % 2 == 1 && lags[lag - 1] + lags[lag] <= 0.0) break;
    }
    const double tau = integrated_time(lags);
    return std::min(count / tau, count * std::log10(count));
}

Convergence converge(const std::vector<std::vector<double>>& chains) {
    Convergence out;
    if (chains.empty()) return out;
    const size_t n = chains.front().size();
    std::vector<double> flat;
    for (const std::vector<double>& chain : chains) {
        if (chain.size() != n) return out;
        flat.insert(flat.end(), chain.begin(), chain.end());
    }
    if (n < 4) return out;
    out.mean = mean_of(flat);
    out.sd = std::sqrt(variance_of(flat, out.mean));
    double low = flat[0], high = flat[0];
    for (double value : flat) {
        low = std::min(low, value);
        high = std::max(high, value);
    }
    const double count = double(flat.size());
    if (low == high) {  // nothing varies: the chains agree, and every value says the same
        out.constant = true;
        out.rhat = 1.0;
        out.ess = count;
        out.ess_tail = count;
        return out;
    }
    const std::vector<std::vector<double>> split = halved(chains);
    const Basic bulk = basic(rank_normalised(split));
    out.rhat = bulk.rhat;
    out.ess = bulk.ess;
    // the tails: the effective size of the indicators of the lowest and the highest 5 % of the values
    out.ess_tail = INFINITY;
    for (double q : {0.05, 0.95}) {
        const double edge = quantile_of(chains, q);
        std::vector<std::vector<double>> indicator;
        for (const std::vector<double>& chain : split) {
            std::vector<double> flags;
            for (double value : chain) flags.push_back(q < 0.5 ? (value <= edge ? 1.0 : 0.0) : (value <= edge ? 0.0 : 1.0));
            indicator.push_back(flags);
        }
        bool varies = false;
        for (const std::vector<double>& chain : indicator) {
            for (double flag : chain) varies = varies || flag != indicator[0][0];
        }
        if (!varies) continue;
        const Basic tail = basic(indicator);
        if (std::isfinite(tail.ess)) out.ess_tail = std::min(out.ess_tail, tail.ess);
    }
    if (!std::isfinite(out.ess_tail)) out.ess_tail = NAN;
    return out;
}

namespace {

/// A set of things, with the question which of them are in one set together.
struct Joined {
    std::vector<size_t> parent;

    explicit Joined(size_t count) : parent(count) {
        for (size_t i = 0; i < count; ++i) parent[i] = i;
    }
    size_t root(size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void join(size_t a, size_t b) {
        a = root(a);
        b = root(b);
        if (a != b) parent[std::max(a, b)] = std::min(a, b);
    }
};

}  // namespace

Clustering cluster(const Model& model, const std::vector<std::pair<unsigned long long, double>>& states, double share) {
    Clustering out;
    if (!(share > 0.0 && share <= 1.0)) throw Error("cluster: the share has to be above 0 and at most 1");
    // every state once, with the largest weight it was seen with
    std::map<unsigned long long, double> weight;
    for (const auto& state : states) {
        if (!(state.second > -INFINITY)) continue;  // a weight of 0, or not a number
        const auto inserted = weight.emplace(state.first, state.second);
        if (!inserted.second) inserted.first->second = std::max(inserted.first->second, state.second);
    }
    if (weight.empty()) {
        out.note = "no state was seen that has a weight";
        return out;
    }
    // by weight, the largest first
    std::vector<std::pair<unsigned long long, double>> ordered(weight.begin(), weight.end());
    std::sort(ordered.begin(), ordered.end(), [](const std::pair<unsigned long long, double>& a, const std::pair<unsigned long long, double>& b) {
        return a.second != b.second ? a.second > b.second : a.first < b.first;
    });
    LogSum whole;
    for (const auto& state : ordered) whole.add(state.second);
    out.log_mass = whole.log();
    // the states of the cut, in that order, until they hold `share` of the weight
    LogSum high;
    size_t count = 0;
    for (const auto& state : ordered) {
        if (std::exp(high.log() - out.log_mass) >= share) break;
        high.add(state.second);
        ++count;
    }
    out.covered = std::exp(high.log() - out.log_mass);
    if (count == 0) {
        out.note = "no state is above the cut";
        return out;
    }
    // neighbours are one step of one searched library apart: that far in the numbering
    const std::vector<size_t>& widths = model.widths();
    const size_t k = widths.size();
    std::vector<unsigned long long> stride(k, 1);
    for (size_t d = k - 1; d-- > 0;) stride[d] = stride[d + 1] * widths[d + 1];
    std::unordered_map<unsigned long long, size_t> place;  // of a state of the cut: where it is in `ordered`
    for (size_t i = 0; i < count; ++i) place.emplace(ordered[i].first, i);
    Joined joined(count);
    std::vector<long> index(k, 0);
    for (size_t i = 0; i < count; ++i) {
        model.decode(ordered[i].first, index);
        for (size_t d = 0; d < k; ++d) {
            for (long step : {-1L, 1L}) {
                const long next = index[d] + step;
                if (next < 0 || size_t(next) >= widths[d]) continue;
                const auto found = place.find(ordered[i].first + static_cast<unsigned long long>(step) * stride[d]);
                if (found != place.end()) joined.join(i, found->second);
            }
        }
    }
    // what was joined: its members, in the order of the weights
    std::map<size_t, size_t> group_of_root;
    std::vector<std::vector<size_t>> members;
    for (size_t i = 0; i < count; ++i) {
        const size_t root = joined.root(i);
        auto found = group_of_root.find(root);
        if (found == group_of_root.end()) {
            members.emplace_back();
            found = group_of_root.emplace(root, members.size() - 1).first;
        }
        members[found->second].push_back(i);
    }
    // a cluster is the mass of its states, how many, and its best one: the first of them, for the order is by weight
    std::vector<Cluster> made;
    for (const std::vector<size_t>& group : members) {
        Cluster cluster;
        LogSum mass;
        for (size_t i : group) mass.add(ordered[i].second);
        cluster.log_mass = mass.log();
        cluster.size = group.size();
        cluster.best = ordered[group.front()].first;
        cluster.best_log_weight = ordered[group.front()].second;
        made.push_back(cluster);
    }
    std::vector<size_t> order(made.size());
    std::iota(order.begin(), order.end(), size_t(0));
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        if (made[a].log_mass != made[b].log_mass) return made[a].log_mass > made[b].log_mass;
        return made[a].best < made[b].best;
    });
    std::vector<size_t> renumbered(made.size(), 0);
    for (size_t position = 0; position < order.size(); ++position) {
        renumbered[order[position]] = position;
        out.cluster.push_back(made[order[position]]);
    }
    for (size_t g = 0; g < members.size(); ++g) {
        for (size_t i : members[g]) out.where.emplace(ordered[i].first, renumbered[g]);
    }
    return out;
}

}  // namespace michi2
