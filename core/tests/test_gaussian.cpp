// The normal distribution in several dimensions: the probability that
// correlated normal variables are all of one sign -- in a closed form, by a
// rule, and by a Halton sequence -- against what is known exactly, and against
// counts of random numbers.

#include "check.hpp"

#include "michi2/gaussian.hpp"
#include "michi2/michi2.hpp"
#include "michi2/random.hpp"

#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

using namespace michi2;

namespace {

constexpr double density = 0.3989422804014327;  // of the standard normal at 0

/// A correlation matrix of n variables made of a matrix of normal numbers (its rows, correlated by construction).
std::vector<double> random_correlation(Rng& rng, size_t n) {
    std::vector<double> a(n * n, 0.0);
    for (double& value : a) value = rng.normal();
    std::vector<double> c(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < n; ++k) c[i * n + j] += a[i * n + k] * a[j * n + k];
        }
    }
    std::vector<double> d(n);  // the diagonal first: it is used all along
    for (size_t i = 0; i < n; ++i) d[i] = std::sqrt(c[i * n + i]);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) c[i * n + j] /= d[i] * d[j];
    }
    return c;
}

std::vector<double> identity(size_t n) {
    std::vector<double> c(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) c[i * n + i] = 1.0;
    return c;
}

/// The chance that all are 0 or more, counted with random numbers drawn from the normal distributions (a Cholesky factor made by hand).
double count_with_random_numbers(Rng& rng, const std::vector<double>& mean, const std::vector<double>& correlation, long draws) {
    const size_t n = mean.size();
    // the Cholesky factor of the correlation, by the square-root-free steps of Gauss
    std::vector<double> l(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = correlation[i * n + j];
            for (size_t k = 0; k < j; ++k) sum -= l[i * n + k] * l[j * n + k];
            l[i * n + j] = i == j ? std::sqrt(sum) : sum / l[j * n + j];
        }
    }
    long all = 0;
    std::vector<double> z(n, 0.0);
    for (long draw = 0; draw < draws; ++draw) {
        for (size_t i = 0; i < n; ++i) z[i] = rng.normal();
        bool positive = true;
        for (size_t i = 0; i < n && positive; ++i) {
            double value = mean[i];
            for (size_t k = 0; k <= i; ++k) value += l[i * n + k] * z[k];
            positive = value >= 0.0;
        }
        all += positive ? 1 : 0;
    }
    return double(all) / double(draws);
}

/// Two variables: the chance that both are 0 or more, by the trapezoid rule over the first of them (the second is its mean, the first through the
/// correlation, and one of its own). Slow, and right to rounding: the step is fine enough for the narrowest structure of the integrand, at the lower limit.
double two_by_trapezoid(double m0, double m1, double rho) {
    const double s = std::sqrt(1.0 - rho * rho);
    const auto integrand = [&](double z) { return density * std::exp(-0.5 * z * z) * normal_below((m1 + rho * z) / s); };
    const double a = -m0;
    const double moving = std::fabs(rho) / s;                               // how far the limit of the second moves for one of the first
    const double narrowest = 1.0 / std::max(1.0, moving * std::max(1.0, std::fabs((m1 + rho * a) / s)));  // the least scale of the integrand, at a
    const double far = 14.0 - a;
    long count = long(std::ceil(far / (narrowest / 64.0) / 2.0));         // an even number of steps of half the size
    if (count > 4000000) count = 4000000;
    const auto sum = [&](long steps) {
        const double h = far / double(steps);
        double total = 0.5 * (integrand(a) + integrand(14.0));
        for (long i = 1; i < steps; ++i) total += integrand(a + double(i) * h);
        return total * h;
    };
    return (4.0 * sum(2 * count) - sum(count)) / 3.0;  // put together so that what is of the order of the step squared is gone
}

/// Whether `found` is within `tolerance` (relative) of `exact`; a failure says how far off it is.
void against(const char* what, double found, double exact, double tolerance) {
    if (!(std::fabs(found - exact) <= tolerance * exact)) {
        char message[256];
        std::snprintf(message, sizeof message, "%s: found %.12g, exact %.12g (%.3g relative, tolerance %g)", what, found, exact,
                      std::fabs(found - exact) / exact, tolerance);
        check::fail(__FILE__, __LINE__, message);
    }
}

void test_the_distribution_below() {
    CHECK_CLOSE(normal_below(0.0), 0.5, 1e-16);
    CHECK_CLOSE(normal_below(1.959963984540054), 0.975, 1e-15);
    CHECK_CLOSE(normal_below(-1.0), 0.15865525393145707, 1e-16);
    CHECK_CLOSE(normal_below(-5.0), 2.866515718791933e-7, 1e-15);
    CHECK_CLOSE(normal_below(-30.0), 4.909713453698297e-198, 1e-10);  // far in the tail, where the double still holds it
    CHECK(normal_below(-40.0) == 0.0);  // below what a double holds: nothing, and no error
    CHECK_CLOSE(normal_quantile(0.975), 1.959963984540054, 1e-14);
    CHECK_CLOSE(normal_below(normal_quantile(1e-300)), 1e-300, 1e-306);  // far in the tail, and back
    CHECK_CLOSE(normal_below(normal_quantile(0.5)), 0.5, 1e-16);
}

void test_two_by_a_rule() {
    // two with no mean and a correlation: 1/4 + asin(rho) / 2 pi (Sheppard)
    for (double rho : {0.5, -0.5, 0.9, -0.95, 0.999}) {
        const Orthant found = orthant_probability({0.0, 0.0}, {1.0, rho, rho, 1.0});
        CHECK(found.method == 1 && found.in_doubt == 2);
        against("Sheppard", found.probability, 0.25 + std::asin(rho) / 6.283185307179586, 1e-10);  // the rule, not a closed form: 1e-11 at rho = 0.999
    }
    // independent: the product of their chances, to rounding
    for (std::pair<double, double> means : {std::pair<double, double>(-2.0, 0.5), std::pair<double, double>(3.0, -0.2)}) {
        const Orthant found = orthant_probability({means.first, means.second}, identity(2));
        against("independent", found.probability, normal_below(means.first) * normal_below(means.second), 1e-12);
    }
    // the second all but decided by the first: the rule has to see a step narrower than its panels
    for (double rho : {0.9, 0.99, 0.999, -0.9, -0.99, -0.999}) {
        for (std::pair<double, double> means : {std::pair<double, double>(2.0, -1.5), std::pair<double, double>(-1.5, 2.0), std::pair<double, double>(-0.3, -0.3),
                                                std::pair<double, double>(0.4, 0.5), std::pair<double, double>(-2.0, -0.5), std::pair<double, double>(4.0, -4.0),
                                                std::pair<double, double>(-5.9, 0.1), std::pair<double, double>(0.1, -5.9)}) {
            const Orthant found = orthant_probability({means.first, means.second}, {1.0, rho, rho, 1.0});
            const double exact = two_by_trapezoid(means.first, means.second, rho);
            if (exact > 1e-290) against("a narrow step", found.probability, exact, 1e-9);
        }
    }
    // at random, by a rule of thumb for what is exact: anything within 1e-9 is had (the rule of the library is not what is looked at here
    // -- it is: every case is one the trapezoid rule settles)
    Rng rng(11u, 2u);
    for (int trial = 0; trial < 16; ++trial) {
        const double m0 = rng.normal(), m1 = rng.normal(), rho = 0.9995 * std::tanh(1.5 * rng.normal());
        const Orthant found = orthant_probability({m0, m1}, {1.0, rho, rho, 1.0});
        const double exact = two_by_trapezoid(m0, m1, rho);
        if (exact > 1e-290) against("at random", found.probability, exact, 1e-8);  // both to a few 1e-9: the reference by its step, the rule by its panels
    }
}

void test_closed_forms() {
    Orthant found = orthant_probability({}, {});
    CHECK(found.probability == 1.0 && found.in_doubt == 0 && found.method == 0);
    // one variable: the distribution below its mean
    for (double m : {2.0, 0.0, -1.0, -3.5}) {
        found = orthant_probability({m}, {1.0});
        CHECK_CLOSE(found.probability, normal_below(m), 1e-15);
        CHECK(found.in_doubt == 1 && found.method == 0);
    }
    // one that cannot be negative (as far as the doubt goes): nothing to do
    found = orthant_probability({12.0}, {1.0});
    CHECK(found.probability == 1.0 && found.in_doubt == 0);
    // independent variables: the product of their chances, however many are gone through
    const std::vector<double> mean = {-0.5, 0.3, 1.0, -2.0, 0.1, -0.7, 0.9};
    for (size_t n : {size_t(2), size_t(3), size_t(4), size_t(5), size_t(6), size_t(7)}) {
        double product = 1.0;
        for (size_t i = 0; i < n; ++i) product *= normal_below(mean[i]);
        found = orthant_probability(std::vector<double>(mean.begin(), mean.begin() + long(n)), identity(n));
        CHECK(found.method == (n == 2 ? 1u : 2u) && found.in_doubt == n);  // two by a rule; more by a Halton sequence, exact on a constant
        against("independent", found.probability, product, 1e-12);
    }
    // a correlation that is not one of independent directions: an error, not a number
    bool refused = false;
    try {
        orthant_probability({0.0, 0.0}, {1.0, 1.2, 1.2, 1.0});
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
}

/// Two variables within a box -- 0 or more and below `u0`, `u1` (infinitely far: no upper limit) -- by the trapezoid rule over the first of them.
double two_in_a_box_by_trapezoid(double m0, double m1, double rho, double u0, double u1) {
    const double s = std::sqrt(1.0 - rho * rho);
    const auto integrand = [&](double z) {
        const double x = m0 + z;  // the first variable
        const double upper = (u1 - m1 - rho * z) / s, lower = (0.0 - m1 - rho * z) / s;  // the second given the first: the limits of its own number
        return density * std::exp(-0.5 * z * z) * (normal_below(upper) - normal_below(lower));
    };
    const double a = -m0, b = std::min(u0 - m0, 14.0);
    if (!(b > a)) return 0.0;
    const double moving = std::fabs(rho) / s;
    const double narrowest = 1.0 / std::max(1.0, moving * std::max(1.0, std::fabs((m1 + rho * a) / s)));
    const double far = b - a;
    long count = long(std::ceil(far / (narrowest / 64.0) / 2.0));
    const auto sum = [&](long steps) {
        const double h = far / double(steps);
        double total = 0.5 * (integrand(a) + integrand(b));
        for (long i = 1; i < steps; ++i) total += integrand(a + double(i) * h);
        return total * h;
    };
    return (4.0 * sum(2 * count) - sum(count)) / 3.0;
}

/// A correlation of n variables where only the first two are correlated, with the correlation `rho`: the rest are independent of them and of each other.
std::vector<double> a_pair(size_t n, double rho) {
    std::vector<double> c = identity(n);
    c[1] = rho;
    c[n] = rho;
    return c;
}

void test_within_a_box() {
    // one: the distribution between two limits, in a closed form
    const Orthant one = box_probability({0.5}, {1.0}, {2.0});
    CHECK(one.method == 0 && one.in_doubt == 1);
    against("one in a box", one.probability, normal_below(2.0 - 0.5) - normal_below(-0.5), 1e-15);  // between 0 and 2 for a variable of mean 0.5
    // one that is all but surely below its upper limit: the upper limit changes nothing
    const Orthant far = box_probability({0.5}, {1.0}, {40.0});
    CHECK(far.probability == normal_below(0.5) && far.in_doubt == 1);
    // two: against the trapezoid rule
    const double cases[][5] = {{2.0, 2.0, 0.5, 3.0, 3.0}, {0.5, 0.3, -0.9, 1.0, 0.8}, {-0.3, 0.4, 0.99, 0.2, 5.0}, {1.0, -1.0, -0.999, 0.3, 0.3},
                               {-2.0, 3.0, 0.95, 4.0, 4.0}, {0.0, 0.0, 0.0, 3.0, INFINITY}, {5.0, -5.0, 0.9, 6.0, 1.0}};
    for (const double (&c)[5] : cases) {
        const Orthant found = box_probability({c[0], c[1]}, {1.0, c[2], c[2], 1.0}, {c[3], c[4]});
        const double exact = two_in_a_box_by_trapezoid(c[0], c[1], c[2], c[3], c[4]);
        CHECK(found.method == 1);
        if (exact > 1e-250) against("two in a box", found.probability, exact, 1e-8);
    }
    // several, independent: the product of their chances, however many are gone through
    const std::vector<double> mean = {-0.5, 0.3, 1.0, -2.0, 0.1, -0.7, 0.9}, upper = {1.0, 0.4, 3.0, 1.0, 2.0, 0.5, 1.5};
    for (size_t n : {size_t(3), size_t(4), size_t(6), size_t(7)}) {
        double product = 1.0;
        for (size_t i = 0; i < n; ++i) product *= normal_below(upper[i] - mean[i]) - normal_below(-mean[i]);
        const Orthant found = box_probability(std::vector<double>(mean.begin(), mean.begin() + long(n)), identity(n), std::vector<double>(upper.begin(), upper.begin() + long(n)));
        CHECK(found.method == 2);
        against("independent in a box", found.probability, product, 1e-12);
    }
    // the upper end of the box out of reach is as good as none
    const Orthant same = box_probability({-0.5, 0.3, 1.0}, identity(3), {1.0, 40.0, 1e9});
    against("in a box, the top far away", same.probability, (normal_below(1.5) - normal_below(0.5)) * normal_below(0.3) * normal_below(1.0), 1e-12);
    CHECK(box_probability({}, {}, {}).probability == 1.0);
    bool refused = false;
    try {
        box_probability({0.0}, {1.0}, {1.0, 2.0});
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
}

void test_a_pair_and_independent_ones() {
    // known exactly: the pair by the trapezoid rule, the others from the distribution below their means
    Rng rng(3u, 5u);
    for (double rho : {0.5, -0.5, 0.95, -0.95, 0.999, -0.999}) {
        for (size_t n : {size_t(3), size_t(4), size_t(5), size_t(7)}) {
            std::vector<double> mean(n);
            for (double& m : mean) m = rng.normal();
            std::vector<double> correlation = a_pair(n, rho);
            const Orthant found = orthant_probability(mean, correlation);
            CHECK(found.method == 2 && found.in_doubt == n);
            double exact = two_by_trapezoid(mean[0], mean[1], rho);
            for (size_t i = 2; i < n; ++i) exact *= normal_below(mean[i]);
            if (exact > 1e-200) against("a pair and independent ones", found.probability, exact, 3e-4);
        }
    }
    // two pairs, and one apart: known exactly the same way (the pairs as they come: the Halton sequence has to deal with the order by the means)
    for (double rho : {0.9, -0.99}) {
        std::vector<double> mean(5), correlation = identity(5);
        for (double& m : mean) m = rng.normal();
        correlation[1] = correlation[5] = rho;
        correlation[2 * 5 + 3] = correlation[3 * 5 + 2] = -rho;
        const Orthant found = orthant_probability(mean, correlation);
        CHECK(found.method == 2);
        const double exact = two_by_trapezoid(mean[0], mean[1], rho) * two_by_trapezoid(mean[2], mean[3], -rho) * normal_below(mean[4]);
        against("two pairs", found.probability, exact, 3e-4);
    }
}

void test_equicorrelated_against_random_numbers() {
    // (three or more with no mean have no such simple formula: the reference is a count of random numbers)
    Rng rng(5u, 9u);
    for (double rho : {-0.3, 0.1, 0.3, 0.6, 0.9}) {
        std::vector<double> correlation(9, rho);
        for (size_t i = 0; i < 3; ++i) correlation[i * 3 + i] = 1.0;
        const Orthant found = orthant_probability({0.0, 0.0, 0.0}, correlation);
        CHECK(found.method == 2 && found.in_doubt == 3);
        const double counted = count_with_random_numbers(rng, {0.0, 0.0, 0.0}, correlation, 400000);
        const double sigma = std::sqrt(std::max(1e-12, counted * (1.0 - counted)) / 400000.0);
        CHECK(std::fabs(found.probability - counted) <= 5.0 * sigma + 1e-3 * counted);
    }
}

void test_against_random_numbers() {
    Rng rng(77u, 3u);
    for (size_t n : {size_t(2), size_t(3), size_t(4), size_t(5), size_t(6), size_t(7), size_t(9)}) {
        for (int trial = 0; trial < 3; ++trial) {
            std::vector<double> mean(n), correlation = random_correlation(rng, n);
            for (double& m : mean) m = 0.6 * rng.normal() - 0.2;
            const Orthant found = orthant_probability(mean, correlation);
            CHECK(found.method == (n == 2 ? 1u : 2u) && found.in_doubt == n);  // a rule with two, a Halton sequence with more
            const double counted = count_with_random_numbers(rng, mean, correlation, 400000);
            const double sigma = std::sqrt(std::max(1e-12, counted * (1.0 - counted)) / 400000.0);
            if (!(std::fabs(found.probability - counted) <= 4.0 * sigma + 1e-3)) {
                char message[256];
                std::snprintf(message, sizeof message, "n = %zu: found %.9g, counted %.9g (%.1f sigma)", n, found.probability, counted,
                              std::fabs(found.probability - counted) / sigma);
                check::fail(__FILE__, __LINE__, message);
            }
            // the other way round -- all of them 0 or less -- is another problem, and it stands against counts too
            std::vector<double> negated(n);
            for (size_t i = 0; i < n; ++i) negated[i] = -mean[i];
            const Orthant mirrored = orthant_probability(negated, correlation);
            const double counted_back = count_with_random_numbers(rng, negated, correlation, 400000);
            const double sigma_back = std::sqrt(std::max(1e-12, counted_back * (1.0 - counted_back)) / 400000.0);
            if (!(std::fabs(mirrored.probability - counted_back) <= 4.0 * sigma_back + 1e-3)) {
                char message[256];
                std::snprintf(message, sizeof message, "n = %zu, the other way round: found %.9g, counted %.9g (%.1f sigma)", n, mirrored.probability, counted_back,
                              std::fabs(mirrored.probability - counted_back) / sigma_back);
                check::fail(__FILE__, __LINE__, message);
            }
        }
    }
}

void test_many_in_doubt() {
    // eight independent variables, all in doubt of being positive: a Halton sequence over seven of them
    const std::vector<double> mean(8, -0.2);
    const Orthant found = orthant_probability(mean, identity(8));
    CHECK(found.method == 2 && found.in_doubt == 8);
    const double product = std::pow(normal_below(-0.2), 8.0);
    against("eight", found.probability, product, 1e-12);
    // a variable that is all but surely positive is left out, and the result is as good as with it in
    const std::vector<double> mixed = {-0.4, 9.0, 0.5, -1.3};
    const Orthant left_out = orthant_probability(mixed, identity(4));
    CHECK(left_out.in_doubt == 3);
    const double product_of_three = normal_below(-0.4) * normal_below(0.5) * normal_below(-1.3);
    against("one left out", left_out.probability, product_of_three, 3e-4);
    // the doubt is a choice: with more of it, more are left out
    const Orthant coarser = orthant_probability(mixed, identity(4), 1e-2);
    CHECK(coarser.in_doubt == 3);  // 0.5 is within it: the chance of being negative is 0.31
    against("independent, a coarser doubt", coarser.probability, product_of_three, 1e-12);
}

}  // namespace

void run_tests() {
    test_the_distribution_below();
    test_two_by_a_rule();
    test_closed_forms();
    test_within_a_box();
    test_a_pair_and_independent_ones();
    test_equicorrelated_against_random_numbers();
    test_against_random_numbers();
    test_many_in_doubt();
    std::printf("test_gaussian: all checks done\n");
}

TEST_MAIN()
