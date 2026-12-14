#include "michi2/enumerate.hpp"

#include "michi2/random.hpp"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <exception>
#include <thread>
#include <vector>

namespace michi2 {
namespace {

/// The stream of the one draw the resampling makes.
constexpr uint64_t RESAMPLING_STREAM = 1ull << 40;

/// What one thread saw.
struct Part {
    unsigned long long total = 0, fitted = 0, outside = 0, rejected = 0, failed = 0, not_integrated = 0;
    LogSum sum;
    LogMoment moment;  // the same terms, to say what they make of the likelihood on average
    bool has_best = false;
    State best;
    unsigned long long best_at = 0;
    std::vector<std::vector<LogSum>> at;        // [library][template]
    std::vector<std::vector<double>> lowest;    // of the chi2 the weights are of
    std::vector<std::vector<std::vector<LogSum>>> table_sum;  // [library][parameter][value]
    std::vector<std::vector<std::vector<double>>> table_lowest;
    std::vector<std::vector<double>> lowest_profile;  // the same of the profile's chi2: other numbers when the coefficients are integrated out
    std::vector<std::vector<std::vector<double>>> table_lowest_profile;
    std::vector<State> states;  // every fitted combination, in the order of the numbers, when asked for
    Integration coefficients;

    explicit Part(const Model& model) {
        const size_t n = model.nlib();
        at.resize(n);
        lowest.resize(n);
        lowest_profile.resize(n);
        table_sum.resize(n);
        table_lowest.resize(n);
        table_lowest_profile.resize(n);
        for (size_t j = 0; j < n; ++j) {
            const size_t templates = size_t(model.libraries()[j].ntpl);
            at[j].resize(templates);
            lowest[j].assign(templates, INFINITY);
            lowest_profile[j].assign(templates, INFINITY);
            const std::vector<Parameter>& parameters = model.parameters(j);
            table_sum[j].resize(parameters.size());
            table_lowest[j].resize(parameters.size());
            table_lowest_profile[j].resize(parameters.size());
            for (size_t k = 0; k < parameters.size(); ++k) {
                table_sum[j][k].resize(parameters[k].value.size());
                table_lowest[j][k].assign(parameters[k].value.size(), INFINITY);
                table_lowest_profile[j][k].assign(parameters[k].value.size(), INFINITY);
            }
        }
    }

    /// The profile of a fitted combination: the lowest chi2 with a >= 0, whatever the combination is worth.
    void profile(const Model& model, const State& state) {
        for (size_t j = 0; j < state.indices.size(); ++j) {
            const size_t t = size_t(state.indices[j]);
            lowest_profile[j][t] = std::min(lowest_profile[j][t], state.profile_chi2);
            const std::vector<Parameter>& parameters = model.parameters(j);
            for (size_t k = 0; k < parameters.size(); ++k) {
                const size_t slot = size_t(parameters[k].slot[t]);
                table_lowest_profile[j][k][slot] = std::min(table_lowest_profile[j][k][slot], state.profile_chi2);
            }
        }
    }

    /// A fitted combination, of number `number`.
    void take(const Model& model, const State& state, unsigned long long number) {
        ++fitted;
        const double log_weight = -0.5 * state.chi2;
        sum.add(log_weight);
        moment.add(log_weight);
        // the lowest chi2, and of two that are equal the one with the lower number
        if (!has_best || state.chi2 < best.chi2) {
            best = state;
            has_best = true;
            best_at = number;
        }
        for (size_t j = 0; j < state.indices.size(); ++j) {
            const size_t t = size_t(state.indices[j]);
            at[j][t].add(log_weight);
            if (state.chi2 < lowest[j][t]) lowest[j][t] = state.chi2;
            const std::vector<Parameter>& parameters = model.parameters(j);
            for (size_t k = 0; k < parameters.size(); ++k) {
                const size_t slot = size_t(parameters[k].slot[t]);
                table_sum[j][k][slot].add(log_weight);
                if (state.chi2 < table_lowest[j][k][slot]) table_lowest[j][k][slot] = state.chi2;
            }
        }
        profile(model, state);
    }

    /// A fitted combination whose weight counts as nothing: with the coefficients integrated out it is too light to be worth it.
    void leave(const Model& model, const State& state) {
        ++fitted;
        ++not_integrated;
        profile(model, state);
    }
};

/// A local minimum, as the scan over the kept chi2 finds it.
struct Minimum {
    float chi2;
    unsigned long long number, plateau;
};

/// The local minima over the chi2 of every combination, kept as floats (a
/// NaN: not fitted). A minimum is a fitted combination none of whose fitted
/// neighbours has a lower chi2, and none earlier in the numbering an equal
/// one. The combinations of its own chi2 that are joined to it -- a plateau,
/// templates the data cannot tell apart -- are counted with it and said once.
std::vector<Minimum> local_minima(const Model& model, const std::vector<float>& kept, unsigned long long total) {
    const std::vector<size_t>& widths = model.widths();
    const size_t k = widths.size();
    // how far a step of each library is in the numbering: the last library varies fastest
    std::vector<unsigned long long> stride(k, 1);
    for (size_t d = k - 1; d-- > 0;) stride[d] = stride[d + 1] * widths[d + 1];

    std::vector<unsigned char> seen(size_t(total / 8) + 1, 0);
    const auto looked = [&](unsigned long long number) { return (seen[size_t(number >> 3)] >> (number & 7)) & 1; };
    const auto mark = [&](unsigned long long number) { seen[size_t(number >> 3)] |= static_cast<unsigned char>(1u << (number & 7)); };

    // the fitted neighbours of a combination that is decoded in `index`, by their numbers
    std::vector<long> index(k, 0);
    std::vector<unsigned long long> neighbours;
    const auto around = [&]() {
        neighbours.clear();
        unsigned long long number = model.encode(index);
        for (size_t d = 0; d < k; ++d) {
            if (index[d] > 0) neighbours.push_back(number - stride[d]);
            if (size_t(index[d]) + 1 < widths[d]) neighbours.push_back(number + stride[d]);
        }
    };

    std::vector<Minimum> found;
    std::vector<unsigned long long> frontier;
    for (unsigned long long number = 0; number < total; ++number) {
        const float chi2 = kept[size_t(number)];
        if (std::isnan(chi2) || looked(number)) continue;
        model.decode(number, index);
        around();
        bool lowest = true;
        for (unsigned long long other : neighbours) {
            const float there = kept[size_t(other)];
            if (std::isnan(there)) continue;  // not fitted: no neighbour
            if (there < chi2 || (there == chi2 && other < number)) {
                lowest = false;
                break;
            }
        }
        if (!lowest) continue;
        // the plateau: everything of this chi2 joined to it
        unsigned long long plateau = 0;
        frontier.clear();
        frontier.push_back(number);
        mark(number);
        while (!frontier.empty()) {
            const unsigned long long here = frontier.back();
            frontier.pop_back();
            ++plateau;
            model.decode(here, index);
            around();
            for (unsigned long long other : neighbours) {
                if (!looked(other) && kept[size_t(other)] == chi2) {
                    mark(other);
                    frontier.push_back(other);
                }
            }
        }
        found.push_back(Minimum{chi2, number, plateau});
    }
    std::sort(found.begin(), found.end(), [](const Minimum& a, const Minimum& b) {
        if (a.chi2 != b.chi2) return a.chi2 < b.chi2;
        return a.number < b.number;
    });
    return found;
}

/// The numbers of `samples` draws from the posterior, by systematic
/// resampling over the chi2 of every combination: one number in [0, 1) is
/// drawn, and the combinations are taken where the running sum of the weights
/// crosses u, u + 1/samples, u + 2/samples, ... A combination is taken as many
/// times as its share of the posterior has room for.
std::vector<unsigned long long> resample(const std::vector<float>& kept, unsigned long long total, size_t samples, uint64_t seed) {
    // the weights are exp(-(chi2 - lowest)/2), so that the largest is 1
    float lowest = INFINITY;
    for (float chi2 : kept) {
        if (!std::isnan(chi2) && chi2 < lowest) lowest = chi2;
    }
    double sum = 0.0;
    for (float chi2 : kept) {
        if (!std::isnan(chi2)) sum += std::exp(-0.5 * (static_cast<double>(chi2) - static_cast<double>(lowest)));
    }
    Rng rng(seed, RESAMPLING_STREAM);
    const double first = rng.unit() / double(samples);
    std::vector<unsigned long long> drawn;
    drawn.reserve(samples);
    // the running sum is added up in the same order as `sum` was, so that it ends at the same number
    double running = 0.0;
    size_t next = 0;
    for (unsigned long long number = 0; number < total && next < samples; ++number) {
        const float chi2 = kept[size_t(number)];
        if (std::isnan(chi2)) continue;
        running += std::exp(-0.5 * (static_cast<double>(chi2) - static_cast<double>(lowest)));
        while (next < samples && (first + double(next) / double(samples)) * sum <= running) {
            drawn.push_back(number);
            ++next;
        }
    }
    // the last draws can be left by the rounding of the sums: they take the last combination
    while (next < samples) {
        drawn.push_back(drawn.back());
        ++next;
    }
    return drawn;
}

}  // namespace

Bounds bound_weights(const Model& model, size_t threads) {
    if (threads == 0) threads = 1;
    const unsigned long long total = model.count();
    std::vector<Bounds> parts;
    parts.resize(size_t(threads));
    std::vector<std::exception_ptr> errors(threads);
    const auto began = std::chrono::steady_clock::now();
    // thread i does a stretch of the combinations of its own: what is had is a count and a largest, and neither depends on how they are shared out
    std::vector<std::thread> pool;
    for (size_t i = 0; i < threads; ++i) {
        pool.emplace_back([&, i] {
            try {
                Bounds& part = parts[i];
                const Evaluator evaluator(model);
                State state;
                std::vector<long> searched;
                const unsigned long long from = total / threads * i + total % threads * i / threads;
                const unsigned long long up_to = total / threads * (i + 1) + total % threads * (i + 1) / threads;
                bool have = false;  // a combination with a bound was met
                for (unsigned long long number = from; number < up_to; ++number) {
                    model.decode(number, searched);
                    switch (evaluator.evaluate(searched, state, false)) {
                        case Outcome::Fitted:
                            ++part.fitted;
                            if (state.degenerate) {
                                ++part.degenerate;  // had, not bounded
                            } else if (std::isfinite(state.chi2)) {
                                if (!have || state.chi2 < part.highest) {
                                    have = true;
                                    part.highest = state.chi2;
                                    part.highest_at = number;
                                }
                                ++part.bins[long(std::floor(state.chi2))][std::min(size_t(state.in_doubt), size_t(3))];
                            }
                            break;
                        case Outcome::Outside:
                            ++part.outside;
                            break;
                        case Outcome::Rejected:
                            ++part.rejected;
                            break;
                        case Outcome::Failed:
                            ++part.failed;
                            break;
                    }
                }
            } catch (...) {
                errors[i] = std::current_exception();
            }
        });
    }
    for (std::thread& thread : pool) thread.join();
    for (const std::exception_ptr& error : errors) {
        if (error) std::rethrow_exception(error);
    }
    Bounds out;
    bool have = false;  // a combination with a bound was met
    for (const Bounds& part : parts) {
        out.total += part.total;
        out.fitted += part.fitted;
        out.outside += part.outside;
        out.rejected += part.rejected;
        out.failed += part.failed;
        out.degenerate += part.degenerate;
        if (!part.bins.empty() && (!have || part.highest < out.highest)) {
            out.highest = part.highest;
            out.highest_at = part.highest_at;
            have = true;
        }
        for (const auto& bin : part.bins) {
            for (size_t k = 0; k < 4; ++k) out.bins[bin.first][k] += bin.second[k];
        }
    }
    out.total = total;
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();
    return out;
}

/// The combinations in so many stretches of one length -- always the same
/// stretches, whatever the threads. Each is summed by itself, in the order of
/// the combinations, and the stretches are merged in their order: the sums
/// then are the same to the last bit whether one thread did all of it or many
/// shared them out. Not more than 256, and fewer where their sums would take
/// more room than half a gigabyte (a thread more than there are stretches has
/// nothing to do).
unsigned long long stretches(const Model& model, unsigned long long total) {
    size_t bytes = 0;  // what one stretch's sums take
    for (size_t j = 0; j < model.nlib(); ++j) {
        bytes += size_t(model.libraries()[j].ntpl) * (sizeof(LogSum) + sizeof(double));
        for (const Parameter& parameter : model.parameters(j)) bytes += parameter.value.size() * (sizeof(LogSum) + sizeof(double));
    }
    unsigned long long count = std::min<unsigned long long>(total, 256);
    while (count > 1 && bytes * count > (512ull << 20)) count /= 2;
    return count;
}

Enumeration enumerate(const Model& model, size_t threads, size_t samples, uint64_t seed, size_t minima, unsigned long long keep_limit,
                       bool keep_states, double floor, Progress* progress) {
    if (threads == 0) threads = 1;
    const unsigned long long total = model.count();
    // With the coefficients integrated out and no floor given: the bounds of every combination first, and the floor 60 below
    // the weight of the combination of the largest bound (a weight no combination can be below ... by more than it is worth).
    if (model.marginal() && std::isnan(floor)) {
        const Bounds bounds = bound_weights(model, threads);
        Evaluator evaluator(model);
        State state;
        std::vector<long> searched;
        model.decode(bounds.highest_at, searched);
        if (evaluator.evaluate(searched, state) == Outcome::Fitted) floor = state.chi2 + 60.0;
    }
    if (std::isnan(floor)) floor = INFINITY;
    if (keep_states && total > 2000000ull) throw Error("there are more than two millions of combinations: every one of them cannot be kept");
    if (samples == 0 && minima == 0) keep_limit = 0;  // nothing is asked of the chi2 of every combination
    const bool keep = total <= keep_limit;
    std::vector<float> kept(keep ? size_t(total) : 0, NAN);

    // Stretch s has the combinations from start(s) up to start(s + 1).
    const unsigned long long n = total, count = stretches(model, total);
    const auto start = [n, count](unsigned long long s) { return (n / count) * s + (n % count) * s / count; };
    std::vector<Part> parts;
    for (unsigned long long s = 0; s < count; ++s) parts.emplace_back(model);
    std::vector<Integration> seen(threads);  // what each thread's evaluator did over all of its stretches
    std::vector<std::exception_ptr> errors(threads);
    // thread i does every `threads`-th stretch; which thread did a stretch changes nothing
    std::vector<std::thread> pool;
    for (size_t i = 0; i < threads; ++i) {
        pool.emplace_back([&, i] {
            try {
                const Evaluator evaluator(model);
                State state;
                std::vector<long> searched;
                for (unsigned long long s = i; s < count; s += threads) {
                    Part& part = parts[size_t(s)];
                    for (unsigned long long number = start(s); number < start(s + 1); ++number) {
                        model.decode(number, searched);
                        ++part.total;
                        switch (evaluator.evaluate(searched, state, false)) {
                            case Outcome::Fitted:
                                // with the coefficients integrated out a combination comes as a bound of its weight: one that
                                // may reach the floor is integrated out, one below it is left there
                                if (!state.integrated && state.chi2 <= floor) evaluator.evaluate(searched, state);
                                if (state.integrated && std::isfinite(state.chi2)) {  // (worth exactly nothing: as good as not integrated out)
                                    part.take(model, state, number);
                                    if (keep) kept[size_t(number)] = static_cast<float>(state.chi2);
                                } else {
                                    part.leave(model, state);
                                    if (keep) kept[size_t(number)] = NAN;
                                }
                                if (keep_states) part.states.push_back(state);
                                break;
                            case Outcome::Outside:
                                ++part.outside;
                                break;
                            case Outcome::Rejected:
                                ++part.rejected;
                                break;
                            case Outcome::Failed:
                                ++part.failed;
                                break;
                        }
                    }
                    if (progress) {  // between two stretches: how far, and the best of the stretch (the profile's chi2; with the
                        // coefficients integrated out the chi2 of a state is not one, and nothing is offered)
                        progress->step(double(total), double(start(s + 1) - start(s)));
                        if (part.has_best && !model.marginal()) progress->offer(part.best.chi2, part.best.indices);
                    }
                }
                seen[i] = evaluator.integration();
            } catch (...) {
                errors[i] = std::current_exception();
            }
        });
    }
    for (std::thread& thread : pool) thread.join();
    for (const std::exception_ptr& error : errors) {
        if (error) std::rethrow_exception(error);
    }

    // merged stretch by stretch, always in their order
    Enumeration found;
    found.floor = floor;
    found.total = total;
    found.minima_searched = keep;
    const size_t libraries = model.nlib();
    found.log_sum_at.resize(libraries);
    found.lowest_at.resize(libraries);
    found.lowest_profile_at.resize(libraries);
    found.tables.resize(libraries);
    for (size_t j = 0; j < libraries; ++j) {
        const size_t templates = size_t(model.libraries()[j].ntpl);
        found.log_sum_at[j].resize(templates);
        found.lowest_at[j].resize(templates);
        found.lowest_profile_at[j].resize(templates);
        found.tables[j].resize(model.parameters(j).size());
        for (size_t k = 0; k < found.tables[j].size(); ++k) {
            found.tables[j][k].log_sum.resize(model.parameters(j)[k].value.size());
            found.tables[j][k].lowest.resize(model.parameters(j)[k].value.size());
            found.tables[j][k].lowest_profile.resize(model.parameters(j)[k].value.size());
        }
        for (size_t t = 0; t < templates; ++t) {
            LogSum cell;
            double lowest = INFINITY, profile = INFINITY;
            for (const Part& part : parts) {
                cell.add(part.at[j][t]);
                lowest = std::min(lowest, part.lowest[j][t]);
                profile = std::min(profile, part.lowest_profile[j][t]);
            }
            found.log_sum_at[j][t] = cell.log();
            found.lowest_at[j][t] = lowest;
            found.lowest_profile_at[j][t] = profile;
        }
        for (size_t k = 0; k < found.tables[j].size(); ++k) {
            for (size_t v = 0; v < found.tables[j][k].log_sum.size(); ++v) {
                LogSum cell;
                double lowest = INFINITY, profile = INFINITY;
                for (const Part& part : parts) {
                    cell.add(part.table_sum[j][k][v]);
                    lowest = std::min(lowest, part.table_lowest[j][k][v]);
                    profile = std::min(profile, part.table_lowest_profile[j][k][v]);
                }
                found.tables[j][k].log_sum[v] = cell.log();
                found.tables[j][k].lowest[v] = lowest;
                found.tables[j][k].lowest_profile[v] = profile;
            }
        }
    }
    LogSum sum;
    LogMoment moment;
    bool have_best = false;
    for (const Part& part : parts) {
        found.fitted += part.fitted;
        found.outside += part.outside;
        found.rejected += part.rejected;
        found.failed += part.failed;
        found.not_integrated += part.not_integrated;
        sum.add(part.sum);
        moment.add(part.moment);
        if (part.has_best && (!have_best || part.best.chi2 < found.best.chi2)) {
            found.best = part.best;
            found.best_at = part.best_at;
            have_best = true;
        }
    }
    for (const Integration& integration : seen) found.coefficients += integration;
    found.log_sum = sum.log();
    // the information: the mean of the logarithm of the likelihood over the posterior, less that of the evidence
    found.information = moment.mean() - found.log_sum + std::log(double(found.fitted));  // NaN when nothing is fitted
    for (const Part& part : parts) found.states.insert(found.states.end(), part.states.begin(), part.states.end());  // the stretches in their order
    if (!keep) return found;

    if (minima > 0) {
        const std::vector<Minimum> all = local_minima(model, kept, total);
        found.minima_total = all.size();
        Evaluator evaluator(model);
        std::vector<long> searched;
        State state;
        for (size_t i = 0; i < all.size() && i < minima; ++i) {
            model.decode(all[i].number, searched);
            evaluator.evaluate(searched, state);  // the combination again: its chi2 in full, not the float kept of it
            found.minima.push_back(state);
            found.minima_plateau.push_back(all[i].plateau);
        }
    }
    if (samples > 0 && std::isfinite(found.log_sum)) {  // (with the coefficients integrated out, everything can be worth nothing)
        const std::vector<unsigned long long> drawn = resample(kept, total, samples, seed);
        Evaluator evaluator(model);
        std::vector<long> searched;
        State state;
        found.sample.reserve(drawn.size());
        for (unsigned long long number : drawn) {
            model.decode(number, searched);
            evaluator.evaluate(searched, state);
            found.sample.push_back(state);
        }
    }
    return found;
}

}  // namespace michi2
