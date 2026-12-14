#include "michi2/nested.hpp"

#include "michi2/logsum.hpp"

#include "michi2/random.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <memory>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace michi2 {
namespace {

/// What became of a combination: whether it is allowed, and its fit.
struct Seen {
    Outcome outcome = Outcome::Rejected;
    State state;
};

/// The logarithm of the likelihood of a combination that is allowed: ln L = -chi2/2.
double log_likelihood(const Seen& seen) { return -0.5 * seen.state.chi2; }

/// Every combination met, by its number. The likelihood is the same all over
/// a cell of the cube, and a line through the cube meets a cell many times
/// over: a combination is fitted once. Not more than a million of them are
/// kept; one met after that is fitted every time it is met.
class Cells {
public:
    explicit Cells(const Model& model) : model_(model), evaluator_(model), index_(model.searched().size(), 0), width_(model.widths()) {}

    /// The number of the combination of a point of the cube: the cell the point is in.
    unsigned long long number_of(const std::vector<double>& u) {
        for (size_t d = 0; d < index_.size(); ++d) {
            index_[d] = long(std::min(double(width_[d] - 1), std::floor(u[d] * double(width_[d]))));
        }
        return model_.encode(index_);
    }

    /// What became of the combination of a point of the cube.
    Seen at(const std::vector<double>& u) { return numbered(number_of(u)); }

    /// What became of the combination of a number.
    Seen numbered(unsigned long long number) {
        const auto found = cache_.find(number);
        if (found != cache_.end()) return found->second;
        model_.decode(number, index_);
        Seen seen;
        seen.outcome = evaluator_.evaluate(index_, seen.state, false);
        ++evaluations;
        // (a combination worth exactly nothing is allowed all the same, with a likelihood of 0: it counts in the prior. Leaving it
        // out as if it were not allowed, the evidence came out 0.3 high on 120 combinations of which 30 were worth nothing)
        if (seen.outcome == Outcome::Fitted) {
            // With the coefficients integrated out a combination comes as a bound of its weight. One that may come within 60
            // of the best weight had exactly so far is integrated out; one far below it stays as it is: it is below what matters.
            if (!seen.state.integrated && -0.5 * seen.state.chi2 >= top_ - 60.0) {
                seen.outcome = evaluator_.evaluate(index_, seen.state);  // (Failed when it turns out to be worth nothing)
            }
            // the top is the best weight had exactly, never a bound: a bound can be far above the weight (the evidence was 0.3 high
            // when the bounds were taken for it)
            if (seen.outcome == Outcome::Fitted && seen.state.integrated) top_ = std::max(top_, -0.5 * seen.state.chi2);
        }
        if (seen.outcome == Outcome::Fitted && seen.state.integrated && std::isfinite(seen.state.chi2) && (!have_best_ || seen.state.chi2 < best_.chi2)) {
            best_ = seen.state;
            have_best_ = true;
        }
        if (cache_.size() < 1000000ull) cache_.emplace(number, seen);
        return seen;
    }

    unsigned long long evaluations = 0;  // combinations met that were not met before

    /// The best combination met (the lowest chi2), and whether there is one.
    State best() const { return best_; }
    bool have_best() const { return have_best_; }

private:
    const Model& model_;
    Evaluator evaluator_;
    std::vector<long> index_;
    const std::vector<size_t>& width_;
    std::unordered_map<unsigned long long, Seen> cache_;
    State best_;
    bool have_best_ = false;
    double top_ = -INFINITY;  // the best weight had exactly so far, as its logarithm
public:
    Integration coefficients() const { return evaluator_.integration(); }
};

/// One run.
struct One {
    std::vector<double> log_weight;           // the logarithm of the weight in the evidence, of every point that went and of every live one at the end
    std::vector<double> likelihood;           // the logarithm of the likelihood of each
    std::vector<unsigned long long> number;   // the number of the combination of each
    std::vector<State> sample;                // the draws of one weight, this run's share
    double log_z = NAN;                       // of this run
    double information = NAN;
    unsigned long long iterations = 0;        // levels that went
    unsigned long long draws = 0;             // draws from the prior it took to get the live points
    bool stopped = true;
};

/// One run, with the seed `seed`: a stream of random numbers of its own.
One run_once(const Model& model, const NestedOptions& options, uint64_t seed, long draws_wanted, Cells& cells, Progress* progress) {
    Rng rng(seed, 1u);
    const size_t k = model.searched().size();
    const size_t live = size_t(options.live);
    One one;
    std::vector<double> logl(live, 0.0);
    std::vector<std::vector<double>> point(live, std::vector<double>(k, 0.0));

    // The live points, drawn from the prior: the cube, wherever a combination
    // is allowed. A model in which hardly anything is allowed cannot be
    // started in a reasonable number of draws: that is said, not waited out.
    const unsigned long long start_limit = 2000000ull;
    for (size_t i = 0; i < live; ++i) {
        Seen seen;
        while (seen.outcome != Outcome::Fitted) {
            if (one.draws >= start_limit) {
                throw Error("nested sampling: no combination the constraints allow was met in " + std::to_string(start_limit) +
                            " draws from the prior: the run cannot start");
            }
            for (size_t d = 0; d < k; ++d) point[i][d] = rng.unit();
            seen = cells.at(point[i]);
            ++one.draws;
        }
        logl[i] = log_likelihood(seen);
    }

    std::vector<double> direction(k, 0.0), current(k, 0.0), candidate(k, 0.0);
    double spent = 0.0;  // -log X: the logarithm of the prior volume that is left, negated
    LogSum evidence;
    std::vector<size_t> leaving;  // the live points of the level that goes

    // What takes the place of a point that went: a point of the prior of a
    // likelihood above the level that went, found by slice sampling from a
    // live point (`steps` lines over). Along a line through the cube the
    // likelihood is a step function; the slice is all of it above the level.
    // A point of the line is drawn; one not in the slice cuts the line short
    // on its side, and another is drawn, until one is in: that leaves the
    // slice as likely as it was (Neal 2003), and a point of it comes out
    // anywhere in it. False when no live point is above the level.
    const auto replace = [&](size_t slot, double gone) {
        // from a live point above the level: a point on that level is no start, for it is not in the slice
        size_t above = 0;
        for (double value : logl) above += value > gone ? 1 : 0;
        if (above == 0) return false;
        size_t count = size_t(rng.below(long(above))), i = 0;  // any one of them
        for (;;) {
            if (logl[i] > gone) {
                if (count == 0) break;
                --count;
            }
            ++i;
        }
        current = point[i];
        for (long step = 0; step < options.steps; ++step) {
            double length = 0.0;
            do {
                length = 0.0;
                for (size_t d = 0; d < k; ++d) {
                    direction[d] = rng.normal();
                    length += direction[d] * direction[d];
                }
            } while (!(length > 0.0));
            length = std::sqrt(length);
            // the line meets the cube from low to high, measured from the point it is drawn from
            double low = -INFINITY, high = INFINITY;
            for (size_t d = 0; d < k; ++d) {
                direction[d] /= length;
                if (direction[d] > 0.0) {
                    high = std::min(high, (1.0 - current[d]) / direction[d]);
                    low = std::max(low, -current[d] / direction[d]);
                } else if (direction[d] < 0.0) {
                    high = std::min(high, -current[d] / direction[d]);
                    low = std::max(low, (1.0 - current[d]) / direction[d]);
                }
            }
            for (;;) {
                const double r = low + rng.unit() * (high - low);
                for (size_t d = 0; d < k; ++d) {
                    candidate[d] = std::min(1.0 - 1e-12, std::max(0.0, current[d] + r * direction[d]));
                }
                const Seen seen = cells.at(candidate);
                if (seen.outcome == Outcome::Fitted && log_likelihood(seen) > gone) {
                    current = candidate;
                    break;
                }
                if (r < 0.0) {
                    low = r;
                } else {
                    high = r;
                }
            }
        }
        point[slot] = current;
        logl[slot] = log_likelihood(cells.at(current));
        return true;
    };

    for (;;) {
        ++one.iterations;  // a level goes
        // The level that goes is the lowest one among the live points: every
        // live point of it, not one. The likelihood is the same over a whole
        // cell -- over cells that are not next to each other even --, and the
        // points of a level cannot be replaced by others of it: they only go.
        // So they go together, and the share of the prior volume they stood
        // for goes with them as it should. Of `going` points out of `live`
        // that go at once, what is left of the volume is as the smallest of
        // `going` numbers drawn at ease from [0, 1] (Chopin & Robert 2010):
        // not as `going` steps of mean 1 / live each, which would leave too
        // much -- with a cell of any size in the prior, far too much, and by
        // the same amount however many the live points.
        const double gone = *std::min_element(logl.begin(), logl.end());
        leaving.clear();
        for (size_t i = 0; i < live; ++i) {
            if (logl[i] == gone) leaving.push_back(i);
        }
        const size_t going = leaving.size();
        double shrink = 0.0;  // -log of what is left of the volume, a share
        for (size_t j = 0; j < going; ++j) shrink += rng.exponential() / double(live - j);
        const double log_slice = -spent + std::log1p(-std::exp(-shrink));  // the volume this level stood for
        // The weight of the level in the evidence is that volume times its
        // own likelihood -- not the mean of its likelihood and that of the
        // level below it, for the volume is the level's whole and alone --,
        // shared between its points.
        const double log_share = gone + log_slice - std::log(double(going));
        for (const size_t slot : leaving) {
            one.log_weight.push_back(log_share);
            one.likelihood.push_back(gone);
            one.number.push_back(cells.number_of(point[slot]));
        }
        spent += shrink;
        evidence.add(gone + log_slice);
        const double largest = *std::max_element(logl.begin(), logl.end());
        // for the progress: the logarithm of the share of the evidence the live points could still add
        if (progress) progress->nested(one.iterations, evidence.log(), largest - spent - evidence.log(), one.draws);
        if (options.tolerance > 0.0 && largest - spent <= evidence.log() + std::log(options.tolerance)) break;
        if (one.iterations >= static_cast<unsigned long long>(options.max_iterations)) {
            one.stopped = false;
            break;
        }
        bool anywhere = true;  // false: every live point is at the level, and all the prior volume left is there
        for (const size_t slot : leaving) {
            if (!replace(slot, gone)) {
                anywhere = false;
                break;
            }
        }
        if (!anywhere) break;
    }

    // the live points share what is left of the prior volume
    for (size_t i = 0; i < live; ++i) {
        one.log_weight.push_back(logl[i] - spent - std::log(double(live)));
        one.likelihood.push_back(logl[i]);
        one.number.push_back(cells.number_of(point[i]));
    }

    // The evidence and the information, every term brought to the largest.
    double peak = -INFINITY;
    for (double w : one.log_weight) peak = std::max(peak, w);
    double rest = 0.0, moment = 0.0;
    for (size_t i = 0; i < one.log_weight.size(); ++i) {
        const double term = std::exp(one.log_weight[i] - peak);
        rest += term;
        if (one.log_weight[i] > -INFINITY) moment += term * one.likelihood[i];  // (a point worth nothing: 0 times -infinity is not a number)
    }
    one.log_z = std::isfinite(peak) ? peak + std::log(rest) : -INFINITY;
    one.information = std::isfinite(peak) ? moment / rest - one.log_z : NAN;

    // The draws: one number in [0, 1), and a point taken wherever the running
    // weight crosses it, and its echoes a draw's worth apart: draws of one
    // weight from the posterior, a combination as many times as its weight.
    if (draws_wanted > 0 && rest > 0.0) {
        std::vector<double> running(one.log_weight.size(), 0.0);
        double sum = 0.0;
        for (size_t j = 0; j < one.log_weight.size(); ++j) {
            sum += std::exp(one.log_weight[j] - peak);
            running[j] = sum;
        }
        Rng drawing(seed, 2u);
        const double first = drawing.unit() / double(draws_wanted);
        one.sample.reserve(size_t(draws_wanted));
        size_t next = 0;
        for (size_t j = 0; j < one.log_weight.size() && next < size_t(draws_wanted); ++j) {
            while (next < size_t(draws_wanted) && (first + double(next) / double(draws_wanted)) * rest <= running[j]) {
                one.sample.push_back(cells.numbered(one.number[j]).state);
                ++next;
            }
        }
        while (next < size_t(draws_wanted)) {  // what the rounding of the sums can leave: the last of all
            one.sample.push_back(cells.numbered(one.number.back()).state);
            ++next;
        }
    }
    return one;
}

}  // namespace

Nested run_nested(const Model& model, const NestedOptions& options, size_t threads, Progress* progress) {
    if (threads == 0) threads = 1;
    if (options.live < 2) throw Error("nested sampling needs at least two live points");
    if (options.runs < 1) throw Error("nested sampling needs at least one run");
    if (options.samples < 0 || options.steps < 1 || options.max_iterations < 1) {
        throw Error("nested sampling: the steps and the iterations at least 1, and the draws not negative");
    }
    if (!(options.tolerance >= 0.0)) throw Error("nested sampling: the tolerance is 0 or more");
    const size_t runs = size_t(options.runs);
    // the draws of the posterior are shared out among the runs, the earlier ones getting the odd ones
    std::vector<long> wanted(runs, options.samples / options.runs);
    for (long r = 0; r < options.samples % options.runs; ++r) ++wanted[size_t(r)];

    // the runs are handed out as a thread is free; which thread made a run changes nothing
    std::vector<One> ones(runs);
    std::vector<std::unique_ptr<Cells>> caches;
    for (size_t r = 0; r < runs; ++r) caches.push_back(std::make_unique<Cells>(model));
    std::vector<std::exception_ptr> errors(threads);
    std::atomic<size_t> next(0);
    std::vector<std::thread> pool;
    for (size_t i = 0; i < threads; ++i) {
        pool.emplace_back([&, i] {
            try {
                for (size_t r = next++; r < runs; r = next++) {
                    ones[r] = run_once(model, options, options.seed + uint64_t(r), wanted[r], *caches[r], progress);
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

    Nested out;
    unsigned long long draws = 0;
    bool have_best = false;
    for (const std::unique_ptr<Cells>& cache : caches) {
        out.evaluations += cache->evaluations;
        out.coefficients += cache->coefficients();
        if (cache->have_best() && (!have_best || cache->best().chi2 < out.best.chi2)) {
            out.best = cache->best();
            have_best = true;
        }
    }
    double information = 0.0, sum_log = 0.0, sum_square = 0.0;
    LogSum sum;
    for (size_t r = 0; r < runs; ++r) {
        const One& one = ones[r];
        out.log_z_runs.push_back(one.log_z);
        sum.add(one.log_z);
        information += one.information / double(runs);
        sum_log += one.log_z / double(runs);
        sum_square += one.log_z * one.log_z / double(runs);
        out.iterations += one.iterations;
        draws += one.draws;
        out.stopped = out.stopped && one.stopped;
        out.sample.insert(out.sample.end(), one.sample.begin(), one.sample.end());
    }
    out.log_z = sum.log() - std::log(double(runs));  // the mean of the evidence over the runs
    out.information = information;
    if (runs > 1) {
        // the standard error of the mean of the runs, from their scatter: the
        // standard deviation with the mean estimated, over the root of their number
        out.log_z_error = std::sqrt(std::max(0.0, (sum_square - sum_log * sum_log) / double(runs - 1)));
    } else {
        out.log_z_error = std::sqrt(std::max(out.information, 0.0) / double(options.live));
    }
    if (model.has_constraints()) {
        // the share of the cube the allowed combinations cover: the live points, of the draws made for them
        const double share = double(options.live) * double(runs) / double(draws);
        out.log_allowed = std::log(share);
        out.log_allowed_error = share < 1.0 ? std::sqrt((1.0 - share) / (share * double(draws))) : 0.0;
    }
    return out;
}

}  // namespace michi2
