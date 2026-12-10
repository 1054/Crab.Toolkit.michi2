// A sum of positive terms, each given by its logarithm.
#pragma once

#include <cmath>

namespace michi2 {

/// The same sum, with the terms counted once more by their logarithm: what
/// is needed for a mean under the distribution the terms make.
struct LogMoment {
    double peak = -INFINITY;
    double rest = 0.0;      // the sum of the terms, the largest counted as 1
    double weighted = 0.0;  // the sum of the terms times their logarithms

    /// A term of logarithm `log_term` (one of -infinity adds nothing).
    void add(double log_term) {
        if (!(log_term > -INFINITY)) return;
        if (log_term > peak) {
            const double factor = std::exp(peak - log_term);
            rest = rest * factor + 1.0;
            weighted = weighted * factor + log_term;
            peak = log_term;
        } else {
            const double factor = std::exp(log_term - peak);
            rest += factor;
            weighted += factor * log_term;
        }
    }
    /// Another, in its entirety.
    void add(const LogMoment& other) {
        if (other.rest == 0.0) return;
        if (rest == 0.0) {
            *this = other;
        } else if (other.peak > peak) {
            const double factor = std::exp(peak - other.peak);
            rest = other.rest + rest * factor;
            weighted = other.weighted + weighted * factor;
            peak = other.peak;
        } else {
            const double factor = std::exp(other.peak - peak);
            rest += other.rest * factor;
            weighted += other.weighted * factor;
        }
    }
    /// The logarithm of the sum (-infinity when there is no term).
    double log() const { return rest > 0.0 ? peak + std::log(rest) : -INFINITY; }
    /// The mean of the logarithms of the terms under the distribution they make (NaN when there is none).
    double mean() const { return rest > 0.0 ? weighted / rest : NAN; }
};

/// A sum of positive terms given by their logarithms, kept so that no term
/// is too large or too small for a double: the logarithm of the largest term
/// seen, and the sum of them all with that one counted as 1.
struct LogSum {
    double peak = -INFINITY;
    double rest = 0.0;

    /// A term of logarithm `log_term` (one of -infinity adds nothing).
    void add(double log_term) {
        if (!(log_term > -INFINITY)) return;  // -infinity, or a NaN: no term
        if (log_term > peak) {
            rest = rest * std::exp(peak - log_term) + 1.0;
            peak = log_term;
        } else {
            rest += std::exp(log_term - peak);
        }
    }
    /// Another sum, in its entirety.
    void add(const LogSum& other) {
        if (other.rest == 0.0) return;
        if (rest == 0.0) {
            *this = other;
        } else if (other.peak > peak) {
            rest = other.rest + rest * std::exp(peak - other.peak);
            peak = other.peak;
        } else {
            rest += other.rest * std::exp(other.peak - peak);
        }
    }
    /// The logarithm of the sum (-infinity when there is no term).
    double log() const { return rest > 0.0 ? peak + std::log(rest) : -INFINITY; }
};

}  // namespace michi2
