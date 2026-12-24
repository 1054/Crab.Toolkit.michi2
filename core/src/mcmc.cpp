#include "michi2/mcmc.hpp"

#include "michi2/random.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <map>
#include <exception>
#include <thread>

namespace michi2 {
namespace {

/// The slabs that equality ties cut the libraries into: of every library, its tied parameters (those a
/// condition of the form LIBa_PARc == LIBb_PARd holds equal with another library's) and the templates
/// that share the values of them, and the libraries tied with it. Built once for a run of the chains:
/// the moves of them are look-ups, and no condition is evaluated for one. A library of no ties has
/// none, and is jumped in alone, as chains without constraints always jumped.
struct Slabs {
    struct OfOne {
        std::vector<size_t> columns;                      // the tied parameters of the library
        std::map<std::vector<double>, std::vector<long>> of;  // their values: the templates that have them
    };
    std::vector<OfOne> of_one;                            // of every library
    std::vector<std::vector<size_t>> others;              // of every library: those tied with it
    std::vector<std::vector<double>> keys;                // the values of a slab, of the libraries of one group

    bool tied(size_t lib) const { return !of_one[lib].columns.empty(); }
    const std::vector<size_t>& tied_with(size_t lib) const { return others[lib]; }
    std::vector<long> group_of;                           // of every library: the group of its ties, -1 of none
    /// The templates of the library that share the values `key` of the tied parameters (none: the
    /// library has no slab of them, which the identical values of the axes do not let happen).
    const std::vector<long>& slab(size_t lib, const std::vector<double>& key) const {
        static const std::vector<long> none;
        const auto found = of_one[lib].of.find(key);
        return found == of_one[lib].of.end() ? none : found->second;
    }
};

Slabs build_slabs(const Model& model) {
    Slabs slabs;
    const size_t nlib = model.libraries().size();
    slabs.of_one.assign(nlib, {});
    slabs.others.assign(nlib, {});
    slabs.group_of.assign(nlib, -1);
    const auto pairs = model.own_constraints().tied_parameter_pairs();
    // the groups of the pairs: libraries tied with one another, of the same parameter every pair
    std::vector<int> group(nlib, -1);
    for (const auto& pair : pairs) {
        if (pair.par_a != pair.par_b) continue;  // of columns that do not line up: no joint move of them
        const int a = int(pair.lib_a), b = int(pair.lib_b);
        if (group[a] < 0 && group[b] < 0) { const int fresh = *std::max_element(group.begin(), group.end()) + 1; group[a] = group[b] = fresh; }
        else if (group[a] < 0) group[a] = group[b];
        else if (group[b] < 0) group[b] = group[a];
        else if (group[a] != group[b]) { const int from = group[b], into = group[a]; for (int& g : group) if (g == from) g = into; }
        if (slabs.of_one[size_t(pair.lib_a)].columns.empty() || slabs.of_one[size_t(pair.lib_a)].columns.back() < pair.par_a)
            slabs.of_one[size_t(pair.lib_a)].columns.push_back(pair.par_a);
        if (slabs.of_one[size_t(pair.lib_b)].columns.empty() || slabs.of_one[size_t(pair.lib_b)].columns.back() < pair.par_b)
            slabs.of_one[size_t(pair.lib_b)].columns.push_back(pair.par_b);
    }
    std::vector<double> nothing;
    for (size_t lib = 0; lib < nlib; ++lib) {
        if (!slabs.tied(lib)) continue;
        const Library& library = model.libraries()[lib];
        for (long t = 0; t < library.ntpl; ++t) {
            std::vector<double> key;
            for (size_t column : slabs.of_one[lib].columns) key.push_back(library.params[size_t(t) * size_t(library.npar) + column]);
            slabs.of_one[lib].of[std::move(key)].push_back(t);
        }
    }
    for (size_t lib = 0; lib < nlib; ++lib) {
        slabs.group_of[lib] = group[lib];
        if (group[lib] < 0) continue;
        for (size_t other = 0; other < nlib; ++other)
            if (other != lib && group[other] == group[lib]) slabs.others[lib].push_back(other);
    }
    // the keys the group has: those every library of it has a slab of (the values of the tied
    // parameters are the same in all of them, so this is all of them, unless one failed)
    const int any_group = *std::max_element(group.begin(), group.end());
    if (any_group < 0) return slabs;  // nothing is tied: the chains jump as they always have
    for (const auto& [key, templates] : slabs.of_one[size_t(any_group)].of) {
        (void)templates;
        bool everywhere = true;
        for (size_t lib = 0; lib < nlib && everywhere; ++lib) if (group[lib] >= 0) everywhere = slabs.of_one[lib].of.count(key) > 0;
        if (everywhere) slabs.keys.push_back(key);
    }
    return slabs;
}

/// One chain, from its start to its end. Throws on what the model refuses.
void run_chain(const Model& model, const McmcOptions& options, const Slabs& slabs, size_t chain, Chain& out, Progress* progress) {
    const Evaluator evaluator(model, true);  // what it had exactly it keeps: a chain comes back
    Rng rng(options.seed, static_cast<uint64_t>(chain));
    const std::vector<size_t>& widths = model.widths();
    const size_t count = widths.size();
    out.step.assign(count, 1.0);
    std::vector<double> log_step(count, 0.0);
    std::vector<size_t> movable;  // the libraries that have more than one template
    for (size_t d = 0; d < count; ++d) {
        if (widths[d] > 1) movable.push_back(d);
    }
    std::vector<long> at(size_t(count), 0), proposal(size_t(count), 0);
    State state, trial;

    // where to start: the combination given for this chain, or combinations drawn anywhere until one is allowed
    bool inside = false;
    if (chain < options.starts.size()) {
        if (options.starts[chain] >= model.count())
            throw Error("the combination chain " + std::to_string(chain) + " is to start from (" + std::to_string(options.starts[chain]) +
                        ") is beyond the " + std::to_string(model.count()) + " combinations of the model");
        model.decode(options.starts[chain], at);
        inside = evaluator.evaluate(at, state) == Outcome::Fitted && std::isfinite(state.chi2);
        if (!inside) throw Error("the combination chain " + std::to_string(chain) + " is to start from (" +
                                 std::to_string(options.starts[chain]) + ") is not allowed by the constraints, or is worth nothing");
    }
    for (long attempt = 0; attempt < 100000 && !inside; ++attempt) {
        for (size_t d = 0; d < count; ++d) at[d] = rng.below(long(widths[d]));
        inside = evaluator.evaluate(at, state) == Outcome::Fitted && std::isfinite(state.chi2);
    }
    if (!inside) throw Error("no combination the constraints allow was found in 100000 draws: the chains cannot start");
    out.coefficients = evaluator.integration();
    out.start = model.encode(at);

    if (movable.empty()) {  // one combination, and nothing to propose: the chain is there throughout
        out.states.assign(size_t(options.draws), state);
        out.taken.assign(size_t(options.draws) * size_t(options.thin), 0);
        return;
    }

    // the step is changed in the burn-in only: every `window` steps proposed
    // to a library, towards the acceptance wanted
    const long window = 50;
    std::vector<long> proposed(count, 0), accepted(count, 0), windows(count, 0);
    long moved = 0;
    const long after = options.draws * options.thin;
    // For the progress: every so many steps, and then the state the chain is at when it is the lowest met at a report (the
    // profile's chi2: with the coefficients integrated out the chi2 of a state is not one, and nothing is offered).
    constexpr long REPORT_EVERY = 256;
    const double every_step = double(options.chains) * double(options.burn_in + after);
    double lowest = INFINITY;
    const auto told = [&](long steps) {
        progress->step(every_step, double(steps));
        if (!model.marginal() && state.chi2 < lowest) {
            lowest = state.chi2;
            progress->offer(state.chi2, state.indices);
        }
    };
    for (long number = 0; number < options.burn_in + after; ++number) {
        const bool burning = number < options.burn_in;
        const size_t d = movable[size_t(rng.below(long(movable.size())))];
        proposal = at;
        const bool step = !rng.chance(options.jump);
        if (step) {
            long move = 0;
            do {
                move = long(std::lround(rng.normal() * out.step[d]));
            } while (move == 0);
            proposal[d] = at[d] + move;
        } else if (slabs.tied(size_t(d))) {
            // The joint move: a slab of the tied parameters -- their values, the same in every library
            // tied with this one --, and, for every library of the group, a template of that slab. The
            // shared values change with the slab, and the equality of the proposal holds by the
            // construction of it: no condition is evaluated for the move. A proposal to one library
            // alone such an equality refuses nearly every time, and the chain was a prisoner of the
            // slab of its start (the trial of NGC3351: the abundances of the two clouds tied, the
            // chains sat in the slab of their starts, and the peaks of their corners were the slabs,
            // not the posterior).
            const auto& keys = slabs.keys;
            const auto& key = keys[size_t(rng.below(long(keys.size())))];
            bool jumped = true;
            for (size_t lib = 0; lib < slabs.of_one.size() && jumped; ++lib) {
                if (slabs.group_of[lib] < 0) continue;
                const auto& there = slabs.slab(lib, key);
                if (there.empty()) jumped = false;
            }
            if (jumped) {
                for (size_t lib = 0; lib < slabs.of_one.size(); ++lib) {
                    if (slabs.group_of[lib] < 0) continue;
                    proposal[lib] = slabs.slab(lib, key)[size_t(rng.below(long(slabs.slab(lib, key).size())))];
                }
            } else {
                // no slab that every library shares: a jump in the library alone
                do {
                    proposal[d] = rng.below(long(widths[d]));
                } while (proposal[d] == at[d]);
            }
        } else {
            // any template of that library but the one it is at
            do {
                proposal[d] = rng.below(long(widths[d]));
            } while (proposal[d] == at[d]);
        }
        // A step off the end of the library's templates is not made: the chain
        // stays. (Bouncing it back would not do: a bounce lands elsewhere
        // than a step of the same size from there lands here, and the chain
        // would pile up at the ends.) The proposal is as likely forwards as
        // backwards, as Metropolis needs.
        bool goes = false;
        if (proposal[d] >= 0 && size_t(proposal[d]) < widths[d]) {
            ++out.evaluations;
            if (evaluator.evaluate(proposal, trial, false) == Outcome::Fitted) {
                // the ratio of the posteriors is that of exp(-chi2/2). With the coefficients integrated out a combination
                // comes as a bound of its weight first, which is enough to refuse it; it is integrated out when it may be taken.
                double log_ratio = 0.5 * (state.chi2 - trial.chi2);
                bool taken = log_ratio >= 0.0;
                if (!trial.integrated) {
                    const double drawn = std::log(rng.open());
                    if (drawn < log_ratio && evaluator.evaluate(proposal, trial) == Outcome::Fitted) {  // (Failed when it is worth nothing)
                        log_ratio = 0.5 * (state.chi2 - trial.chi2);
                        taken = drawn < log_ratio;
                    }
                } else if (!taken) {
                    taken = std::log(rng.open()) < log_ratio;
                }
                if (taken) {
                    std::swap(state, trial);
                    at = proposal;
                    goes = true;
                }
            } else {
                ++out.not_allowed;
            }
        }
        if (burning) {
            if (step) {  // a jump says nothing of the step
                ++proposed[d];
                accepted[d] += goes ? 1 : 0;
                if (proposed[d] >= window) {
                    ++windows[d];
                    const double gain = 1.0 / std::sqrt(double(windows[d]));
                    log_step[d] += 2.0 * gain * (double(accepted[d]) / double(proposed[d]) - options.target);
                    // a step from half a template -- below that the moves would be 0, and drawn again -- to a good many widths of the library
                    log_step[d] = std::min(std::max(log_step[d], -0.6931471805599453), std::log(10.0 + 2.0 * double(widths[d])));
                    out.step[d] = std::exp(log_step[d]);
                    proposed[d] = 0;
                    accepted[d] = 0;
                }
            }
        } else {
            out.taken.push_back(char(goes));
            moved += goes ? 1 : 0;
            if ((number - options.burn_in) % options.thin == options.thin - 1) out.states.push_back(state);
        }
        if (progress && (number + 1) % REPORT_EVERY == 0) told(REPORT_EVERY);
    }
    if (progress) told((options.burn_in + after) % REPORT_EVERY);
    out.acceptance = double(moved) / double(after);
    out.coefficients += evaluator.integration();
}

/// The searched part of a combination, as the numbering of the model has it.
unsigned long long number_of(const Model& model, const State& state) {
    std::vector<long> searched(model.searched().size());
    for (size_t k = 0; k < searched.size(); ++k) searched[k] = state.indices[model.searched()[k]];
    return model.encode(searched);
}

}  // namespace

Mcmc run_mcmc(const Model& model, const McmcOptions& options, size_t threads, Progress* progress) {
    if (threads == 0) threads = 1;
    if (options.chains == 0) throw Error("at least one chain is needed");
    if (options.burn_in < 0 || options.draws < 1 || options.thin < 1) throw Error("the burn-in cannot be negative, and the draws and the thinning at least 1");
    if (!(options.jump >= 0.0 && options.jump < 1.0)) throw Error("the chance of a jump is 0 up to less than 1");
    if (!(options.target > 0.0 && options.target < 1.0)) throw Error("the acceptance aimed at is above 0 and below 1");
    const Slabs slabs = build_slabs(model);
    Mcmc out;
    out.chains.resize(options.chains);
    std::vector<std::exception_ptr> errors(threads);
    // the chains are handed out as a thread is free; which thread ran a chain changes nothing
    std::atomic<size_t> next(0);
    std::vector<std::thread> pool;
    for (size_t i = 0; i < threads; ++i) {
        pool.emplace_back([&, i] {
            try {
                for (size_t chain = next++; chain < options.chains; chain = next++) run_chain(model, options, slabs, chain, out.chains[chain], progress);
            } catch (...) {
                errors[i] = std::current_exception();
            }
        });
    }
    for (std::thread& thread : pool) thread.join();
    for (const std::exception_ptr& error : errors) {
        if (error) std::rethrow_exception(error);
    }

    // what the chains say
    bool have_best = false;
    std::vector<std::vector<double>> chi2(options.chains);
    std::vector<std::vector<std::vector<double>>> index(model.searched().size(), std::vector<std::vector<double>>(options.chains));
    for (size_t c = 0; c < options.chains; ++c) {
        const Chain& chain = out.chains[c];
        out.evaluations += chain.evaluations;
        out.coefficients += chain.coefficients;
        for (const State& state : chain.states) {
            if (!have_best || state.chi2 < out.best.chi2) {
                out.best = state;
                have_best = true;
            }
            chi2[c].push_back(state.chi2);
            for (size_t k = 0; k < index.size(); ++k) index[k][c].push_back(double(state.indices[model.searched()[k]]));
        }
    }
    out.chi2 = converge(chi2);
    for (const std::vector<std::vector<double>>& quantity : index) out.index.push_back(converge(quantity));

    // the combinations kept, and their clusters: is a chain in another one than the rest?
    std::vector<std::pair<unsigned long long, double>> seen;
    for (const Chain& chain : out.chains) {
        for (const State& state : chain.states) seen.emplace_back(number_of(model, state), -0.5 * state.chi2);
    }
    out.clusters = cluster(model, seen);
    const size_t clusters = out.clusters.cluster.size();
    out.share.assign(options.chains, std::vector<double>(clusters + 1, 0.0));
    std::vector<size_t> dominant(options.chains, clusters);
    for (size_t c = 0; c < options.chains; ++c) {
        for (const State& state : out.chains[c].states) {
            const auto found = out.clusters.where.find(number_of(model, state));
            const size_t at = found == out.clusters.where.end() ? clusters : found->second;
            out.share[c][at] += 1.0 / double(out.chains[c].states.size());
        }
        for (size_t g = 0; g <= clusters; ++g) {
            if (out.share[c][g] > out.share[c][dominant[c]]) dominant[c] = g;
        }
    }
    out.split = false;
    for (size_t c = 1; c < options.chains; ++c) out.split = out.split || dominant[c] != dominant[0];

    out.converged = !out.split;
    const auto within = [&](const Convergence& quantity) {
        if (quantity.constant) return true;
        return quantity.rhat <= options.rhat_max && quantity.ess >= options.ess_min;
    };
    out.converged = out.converged && within(out.chi2);
    for (const Convergence& quantity : out.index) out.converged = out.converged && within(quantity);
    return out;
}

}  // namespace michi2
