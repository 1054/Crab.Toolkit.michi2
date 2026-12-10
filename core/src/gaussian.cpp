#include "michi2/gaussian.hpp"

#include "michi2/michi2.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace michi2 {

double normal_below(double x) { return 0.5 * std::erfc(-x * 0.70710678118654752440); }

namespace {

/// Acklam's rational approximation of the quantile (to 1.15e-9 relative):
/// the one step of Halley's method in normal_quantile makes it exact to the
/// rounding where it matters.
double approximate_quantile(double p) {
    const double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02,
                        -3.066479806614716e+01, 2.506628277459239e+00};
    const double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
    const double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00,
                        4.374664141464968e+00, 2.938163982698783e+00};
    const double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
    const double edge = 0.02425;
    double q, r;
    if (p < edge) {
        q = std::sqrt(-2.0 * std::log(p));
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
    if (p <= 1.0 - edge) {
        q = p - 0.5;
        r = q * q;
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    }
    q = std::sqrt(-2.0 * std::log(1.0 - p));
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
}

/// A quadrature rule on [0, 1].
struct Rule {
    std::vector<double> node, weight;
};

/// The Legendre polynomial of degree n at x, and its derivative.
void legendre(long n, double x, double& value, double& derivative) {
    double p0 = 1.0, p1 = x;
    for (long k = 2; k <= n; ++k) {  // by the three-term recurrence
        const double p2 = (double(2 * k - 1) * x * p1 - double(k - 1) * p0) / double(k);
        p0 = p1;
        p1 = p2;
    }
    value = p1;
    derivative = double(n) * (x * p1 - p0) / (x * x - 1.0);
}

/// Gauss–Legendre of `count` points on [0, 1]: the zeros of the Legendre polynomial of that degree, found by Newton's method.
Rule legendre(unsigned count) {
    Rule rule;
    const long n = long(count);
    for (long i = 1; i <= n / 2; ++i) {
        double x = std::cos(3.14159265358979323846 * (double(i) - 0.25) / double(n + 0.5)), value = 0.0, derivative = 0.0;
        for (int step = 0; step < 100; ++step) {
            legendre(n, x, value, derivative);
            const double move = value / derivative;
            x -= move;
            if (std::fabs(move) < 1e-15) break;
        }
        legendre(n, x, value, derivative);
        const double w = 2.0 / ((1.0 - x * x) * derivative * derivative);
        rule.node.push_back(0.5 * (1.0 + x));  // on [0, 1]
        rule.weight.push_back(0.5 * w);
    }
    for (long i = long(rule.node.size()) - 1; i >= 0; --i) {  // the other half, by symmetry
        rule.node.push_back(1.0 - rule.node[size_t(i)]);
        rule.weight.push_back(rule.weight[size_t(i)]);
    }
    if (n % 2 == 1) {  // the zero in the middle
        double value = 0.0, derivative = 0.0;
        legendre(n, 0.0, value, derivative);
        rule.node.push_back(0.5);
        rule.weight.push_back(1.0 / (derivative * derivative));
    }
    return rule;
}

/// The primes, for the Halton sequence.
const long primes[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113};

/// The `index`-th number of the Halton sequence of the base `base`: 0, 1/base, 2/base, ..., turned around (the digits of `index` in that base read after the point).
double radical_inverse(unsigned long index, long base) {
    double result = 0.0, factor = 1.0 / double(base);
    while (index != 0) {
        result += double(index % static_cast<unsigned long>(base)) * factor;
        index /= static_cast<unsigned long>(base);
        factor /= double(base);
    }
    return result;
}

/// The Cholesky factor of a symmetric positive matrix (row by row), false when it is not positive.
bool cholesky(const std::vector<double>& a, size_t n, std::vector<double>& l) {
    l.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = a[i * n + j];
            for (size_t k = 0; k < j; ++k) sum -= l[i * n + k] * l[j * n + k];
            if (i == j) {
                if (!(sum > 0.0)) return false;
                l[i * n + i] = std::sqrt(sum);
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    return true;
}

constexpr double density_at_zero = 0.3989422804014327;  // of the standard normal at 0

/// How far in t a normal number has to be gone through when z = a + t^2: up to where the density is below exp(-40), whatever a is.
double reach(double a) { return std::sqrt(a > 0.0 ? std::sqrt(a * a + 80.0) - a : std::sqrt(80.0) - a); }

/// The chance of a normal number between two limits.
double between(double low, double high) {
    if (!(high > low)) return 0.0;
    if (low >= 0.0) return normal_below(-low) - normal_below(-high);  // both above 0: said by the tails, which are what is small
    return normal_below(high) - normal_below(low);
}

/// The integral over one normal number gone through, of the density in t and of `rest(z)`: z = a + t^2 from the limit `a` up to `top`
/// (infinitely far when `top` is not finite).
///
/// In panels of 0.25 with Gauss–Legendre of 8 points in each; the density is wider in t than that where it matters.
/// Finer where `rest` changes fast: `slope(z)` is how fast (its logarithm moves by it for one of z), and in t by 2 t times that;
/// the panels are cut where `rest` has its steps (`cut_low`, `cut_high`: in t, below 0 where there is none).
template <class Rest, class Slope>
double over_one(double a, double top, Slope&& slope, double cut_low, double cut_high, Rest&& rest) {
    static const Rule rule = legendre(8);
    const double far = reach(a);
    const double end = top < a ? 0.0 : top < a + far * far ? std::sqrt(top - a) : far;
    double integral = 0.0, from = 0.0;
    while (from < end) {
        double width = 0.25;
        for (int pass = 0; pass < 8; ++pass) {  // the panel is narrowed until it is narrow enough where `rest` changes fastest in it
            const double to = std::min(from + width, end);
            const double wanted = 1.0 / (6.0 * std::max(to, 0.05) * slope(a + to * to));
            if (!(wanted < width)) break;
            width = wanted;
        }
        width = std::max(width, end / 100000.0);  // a limit to the panels: however steep `rest` is said to be
        double to = std::min(from + width, end);
        for (const double cut : {cut_low, cut_high}) {
            if (from < cut && cut < to) to = cut;
        }
        const double h = to - from;
        for (size_t p = 0; p < rule.node.size(); ++p) {
            const double t = from + rule.node[p] * h;
            const double z = a + t * t;
            integral += rule.weight[p] * h * 2.0 * t * density_at_zero * std::exp(-0.5 * z * z) * rest(z);
        }
        from = to;
    }
    return integral;
}

}  // namespace

double normal_quantile(double p) {
    if (std::isnan(p)) return p;
    if (p <= 0.0) return -INFINITY;
    if (p >= 1.0) return INFINITY;
    double x = approximate_quantile(p);
    // Halley's step on the error of the normal distribution below x
    const double error = 0.5 * std::erfc(-x * 0.70710678118654752440) - p;
    const double u = error * 2.5066282746310005024 * std::exp(0.5 * x * x);
    return x - u / (1.0 + 0.5 * x * u);
}

Orthant orthant_probability(const std::vector<double>& mean, const std::vector<double>& correlation, double doubt) {
    return box_probability(mean, correlation, {}, doubt);
}

Orthant box_probability(const std::vector<double>& mean, const std::vector<double>& correlation, const std::vector<double>& upper, double doubt) {
    const size_t n = mean.size();
    const bool boxed = !upper.empty();
    if (correlation.size() != n * n) throw Error("box_probability: a correlation for every pair of variables is needed");
    if (boxed && upper.size() != n) throw Error("box_probability: an upper limit for every variable, or none");
    if (!(doubt >= 0.0)) throw Error("box_probability: the doubt is 0 or more");
    if (n > 31) throw Error("box_probability: at most 31 variables");
    Orthant out;
    // those in doubt of being within their bounds, the least likely first
    const auto chance_of = [&](size_t j) { return boxed ? between(-mean[j], upper[j] - mean[j]) : normal_below(mean[j]); };
    std::vector<size_t> order;
    for (size_t j = 0; j < n; ++j) {
        if (normal_below(-mean[j]) > 0.5 * doubt || (boxed && normal_below(mean[j] - upper[j]) > 0.5 * doubt)) order.push_back(j);
    }
    out.in_doubt = unsigned(order.size());
    if (order.empty()) return out;  // 1, short by at most as much as their number times the doubt
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return chance_of(a) < chance_of(b); });
    const size_t k = order.size();
    if (k == 1) {  // nothing to go through: the chance that the one in doubt is where it should be
        out.probability = chance_of(order[0]);
        return out;
    }

    // One after the other, each given the ones before (Genz 1992): with L
    // the Cholesky factor of their correlation, the i-th is its mean, the
    // ones before it through L, and a normal number z_i of its own; the
    // variable is within its bounds when z_i is above a limit and below another.
    const size_t m = k - 1;  // the numbers to go through; of the last variable nothing is left to go through
    std::vector<double> r(k * k, 0.0), l;
    for (size_t i = 0; i < k; ++i) {
        for (size_t j = 0; j < k; ++j) r[i * k + j] = correlation[order[i] * n + order[j]];
    }
    if (!cholesky(r, k, l)) throw Error("box_probability: the correlation is not that of independent directions (it is not positive definite)");
    std::vector<double> z(k, 0.0), limit(k, 0.0), top(k, INFINITY);  // the normal numbers, and the limits they have to be above and below
    const auto set_limits = [&](size_t i) {
        double above = mean[order[i]];
        for (size_t j = 0; j < i; ++j) above += l[i * k + j] * z[j];
        limit[i] = -above / l[i * k + i];
        top[i] = boxed ? (upper[order[i]] - above) / l[i * k + i] : INFINITY;
    };
    set_limits(0);
    if (k == 2) {
        // One number to go through, the other given it: by the rule, which is right to rounding.
        out.method = 1;
        const double step = -l[k] / l[k + 1];  // how the limits of the second move with the first number
        const double a = limit[0];
        z[0] = a;
        set_limits(1);  // the limits of the second where the first number is at its own limit: from there they move by `step`
        const double low = limit[1], high = top[1];
        const auto density_at = [&](double x) { return density_at_zero * std::exp(-0.5 * x * x); };
        const auto chance_at = [&](double own) { return between(low + step * (own - a), high + step * (own - a)); };
        const auto cut_at = [&](double edge) {
            const double t2 = edge / step;  // where the limit is 0: t^2 from the lower limit of the first
            return t2 > 0.0 ? std::sqrt(t2) : -1.0;
        };
        out.probability = over_one(
            a, top[0],
            [&](double own) {
                const double chance = chance_at(own);
                if (!(chance > 0.0)) return 1e6;
                // the logarithm of the chance moves by at most this for one of the first number
                return std::fabs(step) * std::max(density_at(low + step * (own - a)), density_at(high + step * (own - a))) / chance;
            },
            cut_at(-low), cut_at(-high), chance_at);
        return out;
    }

    // More of them: with the variable u_i the allowed part of each of the first m normal numbers is flat, and the probability is the
    // integral over [0, 1]^m of the product of the chances -- every factor between 0 and 1. It is had by a Halton sequence, gone
    // through in rounds of twice the points: 16384, and more until two rounds agree to 1e-4 (at most 1048576 points). The error is
    // about what two rounds differ by (see the tests: within 1e-4 of what is known exactly, as a rule far less).
    out.method = 2;
    const auto integrand = [&](const double* u) {
        double product = 1.0;
        for (size_t i = 0; i < m; ++i) {
            if (i > 0) set_limits(i);
            const double chance = between(limit[i], top[i]);  // that the i-th is within its bounds, given the ones before
            if (!(chance > 0.0)) return 0.0;                   // nothing is left to go through: this point of the cube is worth nothing
            // the number that has the chance `chance` of being between its limits, given the ones before (said by the tail that is the
            // small one); 37 stands for infinity, where the double no longer tells 1 from what is below it
            const double p = limit[i] >= 0.0 ? 1.0 - (normal_below(-limit[i]) - u[i] * chance) : normal_below(limit[i]) + u[i] * chance;
            z[i] = std::min(normal_quantile(p), 37.0);
            product *= chance;
        }
        set_limits(m);
        return product * between(limit[m], top[m]);  // the last one: nothing left to go through
    };
    std::vector<double> u(m, 0.0);
    double total = 0.0, estimate = 0.0;
    unsigned long index = 0;
    for (unsigned long round = 0; round < 7; ++round) {
        const unsigned long points = 16384ul << round;
        while (index < points) {
            ++index;
            for (size_t i = 0; i < m; ++i) u[i] = radical_inverse(index, primes[i]);
            total += integrand(u.data());
        }
        const double next = total / double(points);
        const bool settled = round > 0 && std::fabs(next - estimate) <= 1e-4 * next;
        estimate = next;
        if (settled) break;
    }
    out.probability = estimate;
    return out;
}

}  // namespace michi2
