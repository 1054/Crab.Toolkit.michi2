// What the solvers say of how far they are, now and then: a line on stderr that the
// Python layer reads while the core runs (`michi2 fit` shows it as its progress), at most
// one every so many seconds, and none unless asked for. Nothing of what a solver finds
// depends on it: the lines come between the steps, from whichever thread gets there.
//
//   michi2-core progress enumerate 0.612 248000 427680 best_chi2=586.61 best=8,0,22,22,2
//   michi2-core progress mcmc 3.201 61300 80000 best_chi2=586.61 best=8,0,22,22,2
//   michi2-core progress legacy 3.201 5030 10000 best_chi2=586.61 best=8,0,22,22,2
//   michi2-core progress nested 4.012 iteration=2310 logz=-34.2318 left=-2.1 evaluations=6400 best_chi2=52.3793 best=3620
//
// (seconds since the solver began; done and total; `best` the template of each library in
// the best solution met so far; of nested sampling the iterations over its runs, the
// logarithm of the evidence of the run that reported, and `left` the logarithm of the share
// the live points could still add to it.)

#pragma once

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>

namespace michi2 {

class Progress {
public:
    /// `what`: the solver, in the line. Nothing is said unless `every` is above 0: then at most a line every `every` seconds.
    explicit Progress(std::string what, double every = 0.0, FILE* to = stderr) : what_(std::move(what)), every_(every), to_(to) {
        if (on()) started_ = Clock::now();
    }

    bool on() const { return every_ > 0.0 && to_ != nullptr; }

    /// `more` of the work is done, of `total`: said when its time has come.
    void step(double total, double more = 1.0) {
        if (!on()) return;
        const double done = done_.fetch_add(more) + more;
        std::lock_guard<std::mutex> guard(lock_);
        say(0ull, total, done, NAN, NAN, 0ull);
    }

    /// A solution met: kept while it is the best met anywhere, to be in the lines.
    void offer(double chi2, const std::vector<long>& indices) {
        if (!on()) return;
        bool mine = false;
        double seen = best_.load(std::memory_order_relaxed);
        while (chi2 < seen && !(mine = best_.compare_exchange_weak(seen, chi2, std::memory_order_relaxed))) {
        }
        if (!mine) return;
        std::lock_guard<std::mutex> guard(lock_);
        best_at_ = indices;
    }

    /// Nested sampling: a level went. `iteration` over the runs, `log_z` the evidence of the run that reports, `log_left` the
    /// logarithm of what the live points could still add to it.
    void nested(unsigned long long iteration, double log_z, double log_left, unsigned long long evaluations) {
        if (!on()) return;
        std::lock_guard<std::mutex> guard(lock_);
        say(iteration, NAN, NAN, log_z, log_left, evaluations);
    }

private:
    using Clock = std::chrono::steady_clock;

    void say(unsigned long long iteration, double total, double done, double log_z, double log_left, unsigned long long evaluations) {
        const double seconds = std::chrono::duration<double>(Clock::now() - started_).count();
        if (seconds - said_ < every_) return;
        said_ = seconds;
        std::fprintf(to_, "michi2-core progress %s %.3f", what_.c_str(), seconds);
        if (std::isnan(total)) {
            std::fprintf(to_, " iteration=%llu logz=%.6g left=%.6g evaluations=%llu", iteration, log_z, log_left, evaluations);
        } else {
            std::fprintf(to_, " %llu %llu", static_cast<unsigned long long>(done + 0.5), static_cast<unsigned long long>(total + 0.5));
        }
        const double best = best_.load(std::memory_order_relaxed);
        if (best < INFINITY) {
            std::fprintf(to_, " best_chi2=%.10g best=", best);
            for (size_t k = 0; k < best_at_.size(); ++k) std::fprintf(to_, "%s%ld", k ? "," : "", best_at_[k]);
        }
        std::fputc('\n', to_);
        std::fflush(to_);
    }

    std::string what_;
    double every_;
    FILE* to_;
    std::chrono::time_point<Clock> started_ = Clock::now();
    double said_ = -INFINITY;  // when the last line was; the first step is said
    std::atomic<double> done_{0.0};
    std::atomic<double> best_{INFINITY};
    std::mutex lock_;  // one line at a time, and the best solution with its line
    std::vector<long> best_at_;
};

}  // namespace michi2
