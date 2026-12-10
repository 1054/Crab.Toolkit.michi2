// The coefficients of a fit integrated out: the integral of exp(-chi2(a)/2)
// over their flat prior, with the least squares made by hand -- against
// closed forms in one direction, and against integrals made on a grid in
// two and three.

#include "check.hpp"

#include "michi2/enumerate.hpp"
#include "michi2/gaussian.hpp"
#include "michi2/mcmc.hpp"
#include "michi2/model.hpp"
#include "michi2/nested.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace michi2;

namespace {

const std::vector<double> grid = {1.0, 2.0, 3.0, 4.0};

/// A library from its rows (as the test of the model makes them).
Library made(const std::vector<double>& x, const std::vector<std::vector<double>>& templates) {
    Library lib;
    lib.path = "made";
    lib.nchan = long(x.size());
    lib.ntpl = long(templates.size());
    lib.npar = 0;
    lib.x = x;
    for (const auto& row : templates) lib.values.insert(lib.values.end(), row.begin(), row.end());
    finish_library(lib, "made");
    return lib;
}

/// The model at the points, of the coefficients `a`: sum over j of a_j * column j.
double chi2_at(const std::vector<std::vector<double>>& columns, const std::vector<double>& y, const std::vector<double>& sigma,
               const std::vector<double>& a) {
    double chi2 = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
        double model = 0.0;
        for (size_t j = 0; j < columns.size(); ++j) model += a[j] * columns[j][i];
        const double r = (y[i] - model) / sigma[i];
        chi2 += r * r;
    }
    return chi2;
}

/// The integral over [0, prior_max]^n of exp(-chi2(a)/2) da by the trapezoid rule over a grid, on three grids each twice as fine,
/// put together (Romberg) so that what is of the order of the fourth power of the step is gone. The logarithm of it.
double by_grid(const std::vector<std::vector<double>>& columns, const std::vector<double>& y, const std::vector<double>& sigma,
               const std::vector<double>& prior_max, long steps) {
    const size_t n = columns.size();
    const auto on_grid = [&](long count) {
        // the weights of the trapezoid rule: half at the ends of a direction; the integral over the grid of exp(-chi2/2) with chi2 brought near its lowest
        std::vector<double> a(n, 0.0);
        double lowest = INFINITY, sum = 0.0;
        const auto walk = [&](const auto& self, size_t d, double weight) -> void {
            if (d == n) {
                const double chi2 = chi2_at(columns, y, sigma, a);
                lowest = std::min(lowest, chi2);
                sum += weight * std::exp(-0.5 * chi2);
                return;
            }
            for (long k = 0; k <= count; ++k) {
                a[d] = prior_max[d] * double(k) / double(count);
                self(self, d + 1, weight * (k == 0 || k == count ? 0.5 : 1.0));
            }
        };
        walk(walk, 0, 1.0);
        double cell = 1.0;  // the volume of a cell of the grid
        for (size_t d = 0; d < n; ++d) cell *= prior_max[d] / double(count);
        return std::make_pair(std::log(cell) + std::log(sum), lowest);
    };
    const auto first = on_grid(steps), second = on_grid(2 * steps), third = on_grid(4 * steps);
    const double r1 = first.first, r2 = second.first, r3 = third.first;
    // the error of the trapezoid rule is c h^2 + d h^4 + ...: what is of the order of h^2 and of h^4 is taken out (Romberg),
    // the three being within rounding of each other so that it can be done on their logarithms
    const double e21 = std::exp(r1 - r3), e23 = std::exp(r2 - r3);
    double volume = 0.0;
    for (double limit : prior_max) volume += std::log(limit);
    return r3 + std::log((64.0 - 20.0 * e23 + e21) / 45.0) - volume;  // over the volume of the prior, as marginal_of has it
}

/// The Gaussian factor of one direction -- ln of (the error * sqrt(2 pi) * the chance that the coefficient is within [0, prior_max]) / prior_max --,
/// for a column the others are orthogonal to (so that its own least squares is its joint one).
double gaussian_of(const std::vector<double>& column, const std::vector<double>& y, const std::vector<double>& sigma, double prior_max) {
    double square = 0.0, dot = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
        square += column[i] * column[i] / (sigma[i] * sigma[i]);
        dot += column[i] * y[i] / (sigma[i] * sigma[i]);
    }
    const double at = dot / square, error = 1.0 / std::sqrt(square);
    const double inside = normal_below((prior_max - at) / error) - normal_below(-at / error);
    return std::log(error * 2.5066282746310002 * inside / prior_max);
}

/// One coefficient, in a closed form: its Gaussian over [0, prior_max], over the length of it.
double one_by_hand(const std::vector<double>& column, const std::vector<double>& y, const std::vector<double>& sigma, double prior_max) {
    std::vector<double> only = {0.0};
    double square = 0.0, dot = 0.0;
    for (size_t i = 0; i < y.size(); ++i) {
        square += column[i] * column[i] / (sigma[i] * sigma[i]);
        dot += column[i] * y[i] / (sigma[i] * sigma[i]);
    }
    only[0] = dot / square;
    return -0.5 * chi2_at({column}, y, sigma, only) + gaussian_of(column, y, sigma, prior_max);
}

void against(const char* what, double found, double exact, double tolerance) {
    if (!(std::fabs(found - exact) <= tolerance)) {
        char message[256];
        std::snprintf(message, sizeof message, "%s: found %.12g, exact %.12g (%.3g off, tolerance %g)", what, found, exact, std::fabs(found - exact), tolerance);
        check::fail(__FILE__, __LINE__, message);
    }
}

const std::vector<std::vector<double>> rising = {{1.0, 2.0, 3.0, 4.0}};
const std::vector<std::vector<double>> nearly_a_pair = {{1.0, 2.0, 3.0, 4.0}, {1.5, 2.3, 3.1, 4.2}};
const std::vector<std::vector<double>> three = {{1.0, 2.0, 3.0, 4.0}, {1.5, 2.3, 3.1, 4.2}, {4.0, 1.0, 0.5, 0.2}};

std::vector<const double*> pointers(const std::vector<std::vector<double>>& columns) {
    std::vector<const double*> out;
    for (const std::vector<double>& column : columns) out.push_back(column.data());
    return out;
}

std::vector<double> errors(size_t count, double sigma) { return std::vector<double>(count, sigma); }

/// Data that have the coefficients `a` of the columns, without noise.
std::vector<double> data(const std::vector<std::vector<double>>& columns, const std::vector<double>& a) {
    std::vector<double> y(columns.front().size(), 0.0);
    for (size_t j = 0; j < columns.size(); ++j) {
        for (size_t i = 0; i < y.size(); ++i) y[i] += a[j] * columns[j][i];
    }
    return y;
}

void test_one_coefficient() {
    const std::vector<double> sigma = errors(4, 0.5);
    // the least squares well inside the prior
    const std::vector<double> y = data(rising, {0.8});
    const Marginal found = marginal_of(pointers(rising), y, sigma, {}, {2.0}, true);
    CHECK(!found.degenerate && found.in_doubt == 0 && found.method == 0);
    against("one coefficient", found.log_weight, one_by_hand(rising[0], y, sigma, 2.0), 1e-12);
    // the bound is the weight when nothing is in doubt
    const Marginal bounded = marginal_of(pointers(rising), y, sigma, {}, {2.0}, false);
    against("the bound", bounded.log_bound, found.log_weight, 1e-12);
    CHECK(bounded.log_weight == -INFINITY);
    // the least squares negative: only the tail of the Gaussian is within the prior
    const std::vector<double> negative = data(rising, {-0.4});
    const Marginal below = marginal_of(pointers(rising), negative, sigma, {}, {2.0}, true);
    CHECK(!below.degenerate && below.in_doubt == 1 && below.method == 0);
    against("negative", below.log_weight, one_by_hand(rising[0], negative, sigma, 2.0), 1e-11);
    CHECK(below.log_bound >= below.log_weight);
    // the prior ending where the Gaussian still is
    const Marginal cut = marginal_of(pointers(rising), y, sigma, {}, {0.9}, true);
    CHECK(cut.in_doubt == 1);  // of the upper end of the prior
    against("cut by the prior", cut.log_weight, one_by_hand(rising[0], y, sigma, 0.9), 1e-12);
    // refused: an upper limit of the prior that is not above 0, an upper limit among the points, another number of limits than of columns
    bool refused = false;
    try {
        marginal_of(pointers(rising), y, sigma, {}, {0.0}, true);
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
    refused = false;
    try {
        marginal_of(pointers(rising), y, sigma, {PointKind::Detection, PointKind::UpperLimit, PointKind::Detection, PointKind::Detection}, {2.0}, true);
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
    refused = false;
    try {
        marginal_of(pointers(rising), y, sigma, {}, {2.0, 2.0}, true);
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
    // a point left out is left out indeed
    Observation obs;
    obs.x = grid;
    obs.y = data(rising, {0.8});
    obs.yerr = errors(4, 0.5);
    obs.kind = {PointKind::Detection, PointKind::Ignored, PointKind::Detection, PointKind::Detection};
    obs.y[1] = 1e9;  // whatever: it does not count
    obs.yerr[1] = NAN;
    const Marginal without = marginal_of(pointers(rising), obs.y, obs.yerr, obs.kind, {2.0}, true);
    const std::vector<double> column = {1.0, 3.0, 4.0}, kept = {0.8, 2.4, 3.2}, kept_sigma = {0.5, 0.5, 0.5};
    against("a point left out", without.log_weight, one_by_hand(column, kept, kept_sigma, 2.0), 1e-12);
}

void test_independent_directions() {
    // two directions the data tell apart: the product of the two, each in its closed form
    const std::vector<std::vector<double>> apart = {{1.0, 2.0, 3.0, 4.0}, {-3.0, 4.0, 1.0, -2.0}};  // at right angles
    const std::vector<double> sigma = errors(4, 0.5), y = data(apart, {0.7, -0.2});
    const Marginal found = marginal_of(pointers(apart), y, sigma, {}, {1.5, 2.5}, true);
    CHECK(!found.degenerate && found.in_doubt == 1 && found.method == 0);
    const LinearSolution joint = solve_ls(pointers(apart), y, sigma);
    const double exact = -0.5 * joint.chi2 + gaussian_of(apart[0], y, sigma, 1.5) + gaussian_of(apart[1], y, sigma, 2.5);
    against("independent directions", found.log_weight, exact, 1e-10);
}

void test_by_a_grid() {
    const std::vector<double> sigma = errors(4, 0.5);
    // two nearly proportional columns: the least squares of one of them negative
    for (const std::vector<double>& a : {std::vector<double>{0.8, 0.0}, std::vector<double>{0.0, 0.8}, std::vector<double>{0.4, 0.5}, std::vector<double>{0.3, 0.0}}) {
        for (const std::vector<double>& prior : {std::vector<double>{2.0, 2.0}, std::vector<double>{0.6, 1.0}}) {
            const std::vector<double> y = data(nearly_a_pair, a);
            const Marginal found = marginal_of(pointers(nearly_a_pair), y, sigma, {}, prior, true);
            CHECK(!found.degenerate && found.method == 1);
            const double exact = by_grid(nearly_a_pair, y, sigma, prior, 60);
            against("two, on a grid", found.log_weight, exact, 3e-6);
            const Marginal bounded = marginal_of(pointers(nearly_a_pair), y, sigma, {}, prior, false);
            CHECK(bounded.log_bound >= found.log_weight - 1e-12);
        }
    }
    // three, one of them nearly the first: on a grid too (coarser: it is a cube)
    for (const std::vector<double>& a : {std::vector<double>{0.5, 0.2, 0.6}, std::vector<double>{0.7, -0.3, 0.0}}) {
        for (const std::vector<double>& prior : {std::vector<double>{1.5, 1.5, 1.5}, std::vector<double>{0.8, 1.5, 1.5}}) {
            const std::vector<double> y = data(three, a);
            const Marginal found = marginal_of(pointers(three), y, sigma, {}, prior, true);
            CHECK(!found.degenerate && found.method == 2);
            const double exact = by_grid(three, y, sigma, prior, 40);
            against("three, on a grid", found.log_weight, exact, 3e-4);
        }
    }
}

void test_degenerate() {
    const std::vector<double> sigma = errors(4, 0.5);
    const std::vector<std::vector<double>> proportional = {{1.0, 2.0, 3.0, 4.0}, {2.0, 4.0, 6.0, 8.0}};
    const Marginal pair = marginal_of(pointers(proportional), data(proportional, {0.3, 0.2}), sigma, {}, {1.0, 1.0}, true);
    CHECK(pair.degenerate && pair.log_weight == -INFINITY);
    const std::vector<std::vector<double>> zero = {{1.0, 2.0, 3.0, 4.0}, {0.0, 0.0, 0.0, 0.0}};
    const Marginal nothing = marginal_of(pointers(zero), data(zero, {0.3}), sigma, {}, {1.0, 1.0}, true);
    CHECK(nothing.degenerate);
}

/// The library of the model, from the columns.
Library library_of(const std::vector<std::vector<double>>& columns) { return made(grid, columns); }

void test_the_model() {
    const std::vector<double> sigma = errors(4, 0.5);
    const std::vector<Library> libraries = {library_of(nearly_a_pair), library_of({{4.0, 1.0, 0.5, 0.2}, {1.0, 0.0, 1.0, 0.0}})};
    Observation obs;
    obs.x = grid;
    obs.y = data({nearly_a_pair[0], std::vector<double>{4.0, 1.0, 0.5, 0.2}}, {0.6, 0.3});
    obs.yerr = sigma;
    // refused: another number of prior limits than of libraries, one that is not above 0, an upper limit among the points
    bool refused = false;
    try {
        const Model model(libraries, obs, 1.0, {}, {}, {1.0});
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
    refused = false;
    try {
        const Model model(libraries, obs, 1.0, {}, {}, {1.0, -1.0});
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
    refused = false;
    {
        Observation limited = obs;
        limited.kind = {PointKind::Detection, PointKind::Detection, PointKind::UpperLimit, PointKind::Detection};
        try {
            const Model model(libraries, limited, 1.0, {}, {}, {1.0, 1.0});
        } catch (const Error&) {
            refused = true;
        }
    }
    CHECK(refused);

    const Model profile(libraries, obs, 1.0, {}, {});
    CHECK(!profile.marginal() && profile.prior_max().empty());
    const Model model(libraries, obs, 1.0, {}, {}, {1.5, 2.0});
    CHECK(model.marginal() && model.prior_max().size() == 2);
    const Evaluator evaluator(model);
    std::vector<long> searched = {1, 0};
    State state;
    CHECK(evaluator.evaluate(searched, state) == Outcome::Fitted);
    CHECK(state.integrated && !state.degenerate && state.indices == std::vector<long>({1, 0}));
    // the profile is had as without the integration
    const Evaluator plain(profile);
    State there;
    plain.evaluate(searched, there);
    CHECK(state.profile_chi2 == there.chi2 && state.a == there.a);
    // the weight is the integral of the columns of that combination
    const std::vector<std::vector<double>> columns = {nearly_a_pair[1], std::vector<double>{4.0, 1.0, 0.5, 0.2}};
    const Marginal had = marginal_of(pointers(columns), obs.y, sigma, {}, {1.5, 2.0}, true);
    against("the weight by the model", -0.5 * state.chi2, had.log_weight, 1e-12);
    // a bound first: cheap, and it bounds
    State bound;
    CHECK(evaluator.evaluate(searched, bound, false) == Outcome::Fitted);
    CHECK(!bound.integrated && bound.profile_chi2 == state.profile_chi2 && bound.chi2 <= state.chi2);
    CHECK(evaluator.integration().bounded == 1);
    // what the evaluator says it did
    CHECK(evaluator.integration().fitted == 2 && evaluator.integration().integrated == 1);
    // the prior made longer: every weight is larger by its length, to the factor
    const Model wider(libraries, obs, 1.0, {}, {}, {3.0, 5.0});
    const Evaluator on_wider(wider);
    State scaled;
    on_wider.evaluate(searched, scaled);
    against("a longer prior", 0.5 * (scaled.chi2 - state.chi2), std::log(2.0 * 2.5), 1e-12);  // worth more: the prior is wider
}

void test_a_tie() {
    // LIB2 is twice LIB1: one free coefficient, over the folded column
    const std::vector<double> sigma = errors(4, 0.5);
    const std::vector<Library> libraries = {library_of(rising), library_of({{0.5, 1.0, 1.5, 2.0}})};
    Observation obs;
    obs.x = grid;
    obs.y = data({{2.0, 4.0, 6.0, 8.0}}, {0.5});
    obs.yerr = sigma;
    const std::vector<std::string> tie = {"LIB2_NORM := 2 * LIB1_NORM"};
    const Model model(libraries, obs, 1.0, {}, tie, {2.0, 1.0});  // the limit of the tied coefficient is not used
    CHECK(model.marginal());
    const Evaluator evaluator(model);
    State state;
    const std::vector<long> searched = {0, 0};  // a template each
    CHECK(evaluator.evaluate(searched, state) == Outcome::Fitted);
    CHECK(state.integrated && state.a[1] == 2.0 * state.a[0]);
    const std::vector<double> folded = {2.0, 4.0, 6.0, 8.0};
    against("a tie", -0.5 * state.chi2, one_by_hand(folded, obs.y, sigma, 2.0), 1e-12);
    // a tie that is not linear: an error, as for the fit
    bool refused = false;
    try {
        const Model curved(libraries, obs, 1.0, {}, {"LIB2_NORM := LIB1_NORM * LIB1_NORM"}, {2.0, 1.0});
        const Evaluator of_curved(curved);
        State there;
        of_curved.evaluate(searched, there);
    } catch (const Error&) {
        refused = true;
    }
    CHECK(refused);
}

void test_remembered() {
    const std::vector<double> sigma = errors(4, 0.5);
    const std::vector<Library> libraries = {library_of(nearly_a_pair), library_of({{4.0, 1.0, 0.5, 0.2}, {1.0, 0.0, 1.0, 0.0}})};
    Observation obs;
    obs.x = grid;
    obs.y = data({nearly_a_pair[1], std::vector<double>{1.0, 0.0, 1.0, 0.0}}, {0.5, 0.4});
    obs.yerr = sigma;
    const Model model(libraries, obs, 1.0, {}, {}, {1.0, 1.0});
    const Evaluator chain(model, true);
    std::vector<long> searched = {0, 1};
    State first, again;
    CHECK(chain.evaluate(searched, first) == Outcome::Fitted);
    CHECK(chain.evaluate(searched, again) == Outcome::Fitted);
    CHECK(again.chi2 == first.chi2 && again.a == first.a && again.integrated);
    CHECK(chain.integration().integrated == 1 && chain.integration().fitted == 1);  // had once: the second time from the memory
    State bounded;
    chain.evaluate(searched, bounded, false);
    CHECK(!bounded.integrated && chain.integration().bounded == 1 && chain.integration().fitted == 2);
    // in a model of the profile a bound is the weight itself
    const Model profile(libraries, obs, 1.0, {}, {});
    const Evaluator plain(profile, true);
    State same;
    plain.evaluate(searched, same, false);
    CHECK(same.integrated && same.chi2 == first.profile_chi2 && plain.integration().bounded == 0);
}

/// The toy of the solvers: LIB1 has two nearly proportional templates, LIB2 two different ones; the data are what LIB2's second
/// template makes (so that the combinations with its first one cannot fit: with errors of 0.05 they are far below the others), with
/// the coefficients integrated out over a prior of 1.5 and 2.
struct Toy {
    std::vector<Library> libraries = {library_of(nearly_a_pair), library_of({{4.0, 1.0, 0.5, 0.2}, {1.0, 0.0, 1.0, 0.0}})};
    Observation obs;
    Model model;
    Toy() : obs(observed()), model(libraries, obs, 1.0, {}, {}, {1.5, 2.0}) {}
    static Observation observed() {
        Observation obs;
        obs.x = grid;
        obs.y = data({{1.0, 0.0, 1.0, 0.0}}, {1.2});
        obs.yerr = errors(4, 0.05);
        obs.y[0] += 0.05;
        obs.y[2] -= 0.05;
        return obs;
    }
};

/// The weights of every combination by marginal_of on the columns of the combination, with the profile chi2 next to them.
std::vector<std::pair<double, double>> weights_by_hand(const Toy& toy) {
    const std::vector<std::vector<double>> first = {nearly_a_pair[0], nearly_a_pair[1]},
                                         second = {{4.0, 1.0, 0.5, 0.2}, {1.0, 0.0, 1.0, 0.0}};
    std::vector<std::pair<double, double>> out;
    for (size_t a = 0; a < 2; ++a) {
        for (size_t b = 0; b < 2; ++b) {
            const std::vector<std::vector<double>> columns = {first[a], second[b]};
            std::vector<const double*> p = pointers(columns);
            const LinearSolution profile = solve_nnls(p, toy.obs.y, toy.obs.yerr, toy.obs.kind);
            out.emplace_back(marginal_of(p, toy.obs.y, toy.obs.yerr, {}, {1.5, 2.0}, true).log_weight, profile.chi2);
        }
    }
    return out;
}

void test_enumeration_with_the_coefficients_integrated_out() {
    const Toy toy;
    const std::vector<std::pair<double, double>> by_hand = weights_by_hand(toy);
    double top = -INFINITY, sum = 0.0;
    for (const auto& w : by_hand) top = std::max(top, w.first);
    for (const auto& w : by_hand) sum += std::exp(w.first - top);
    const double log_sum = top + std::log(sum);
    const Enumeration found = enumerate(toy.model, 3, 50, 7u, 10, 1ull << 20, true);
    CHECK(found.fitted == 4 && found.total == 4 && found.minima_searched);
    CHECK(found.coefficients.integrated == 2 && found.not_integrated == 2 && found.coefficients.bounded == 4 && found.coefficients.degenerate == 0);
    against("the sum of the weights", found.log_sum, log_sum, 1e-12);
    against("the evidence", found.log_sum - std::log(double(found.fitted)), log_sum - std::log(4.0), 1e-12);
    // the combinations that cannot fit are below the floor: not integrated out, and worth nothing to rounding
    CHECK(found.not_integrated == 2);
    double kept = 0.0;
    for (const State& state : found.states) {
        const size_t number = size_t(state.indices[0]) * 2 + size_t(state.indices[1]);
        if (state.integrated) {
            kept += std::exp(-0.5 * state.chi2 - top);
            against("a combination's weight", -0.5 * state.chi2, by_hand[number].first, 1e-12);
        } else {
            CHECK(state.chi2 >= found.floor);  // its bound does not reach the floor: the bound of the weight, which is not the profile's
        }
        CHECK(state.profile_chi2 == by_hand[number].second);  // the profile is had either way
    }
    against("what is left out", std::log(kept), std::log(sum), 1e-12);
    // the lowest chi2 the weights are of, and the profile's: the latter as the profile gives it
    const Model profile_toy(toy.libraries, toy.obs, 1.0, {}, {});
    const Enumeration profile = enumerate(profile_toy, 2, 0, 1u, 0);
    CHECK(found.lowest_profile_at == profile.lowest_at);
    CHECK(found.best.indices == std::vector<long>({0, 1}) || found.best.indices == std::vector<long>({1, 1}));
    CHECK(found.best.chi2 == -2.0 * std::max(by_hand[1].first, by_hand[3].first));
    CHECK(found.information >= 0.0);
    // the same to the last bit with another number of threads
    const Enumeration again = enumerate(toy.model, 1, 50, 7u, 10, 1ull << 20, true);
    CHECK(again.log_sum == found.log_sum && again.best.chi2 == found.best.chi2 && again.floor == found.floor);
    CHECK(again.log_sum_at[0][1] == found.log_sum_at[0][1] && again.states.size() == found.states.size());
    CHECK(again.sample.size() == 50 && !again.minima.empty());
    // the bounds on their own, and a floor given
    const Bounds bounds = bound_weights(toy.model, 2);
    CHECK(bounds.fitted == 4 && bounds.seconds >= 0.0);
    CHECK(bounds.above(found.floor) == 2);  // the two that can fit
    // the floor given: the same as when it is found
    const Enumeration same = enumerate(toy.model, 2, 50, 7u, 10, 1ull << 20, true, found.floor);
    CHECK(same.log_sum == found.log_sum && same.not_integrated == 2 && same.best.chi2 == found.best.chi2);
    // a floor nothing can reach: nothing integrated out, the profiles all the same
    const Enumeration none = enumerate(toy.model, 2, 0, 1u, 0, 0, false, -INFINITY);
    CHECK(none.not_integrated == 4 && none.log_sum == -INFINITY && none.lowest_profile_at == profile.lowest_at && none.sample.empty());
}

void test_the_chains_and_the_nested_sampling() {
    const Toy toy;
    const Enumeration exact = enumerate(toy.model, 2, 0, 1u, 0);
    // the chains: how often they are at a template, against the posterior
    McmcOptions options;
    options.seed = 3u;
    options.burn_in = 500;
    options.draws = 6000;
    options.chains = 4;
    const Mcmc chains = run_mcmc(toy.model, options, 2);
    CHECK(chains.coefficients.integrated > 0 && chains.coefficients.bounded > 0);
    std::vector<double> at(2, 0.0);
    size_t count = 0;
    for (const Chain& chain : chains.chains) {
        for (const State& state : chain.states) {
            at[size_t(state.indices[1])] += 1.0;
            ++count;
            CHECK(state.integrated);  // the chain is never at a combination of a bound only
        }
    }
    against("the chains at the second template", at[1] / double(count), std::exp(exact.log_sum_at[1][1] - exact.log_sum), 0.03);
    CHECK(chains.best.indices == exact.best.indices && chains.best.chi2 == exact.best.chi2);
    // the evidence, within what the runs say of it
    NestedOptions nested;
    nested.seed = 5u;
    nested.live = 200;
    nested.runs = 4;
    nested.samples = 2000;
    const Nested found = run_nested(toy.model, nested, 2);
    CHECK(found.coefficients.integrated > 0);
    const double log_z = exact.log_sum - std::log(double(exact.fitted));
    CHECK(std::fabs(found.log_z - log_z) <= 5.0 * found.log_z_error + 0.05);
    CHECK(found.best.indices == exact.best.indices && found.best.chi2 == exact.best.chi2);
    CHECK(found.sample.size() == 2000);

    // Data that the second template of LIB2 can only fit with a negative coefficient, known to next to no error: the combinations
    // that have it are worth exactly nothing. They are allowed all the same, and they count in the prior: the evidence is over the
    // four combinations. (Left out of it, it came out 0.3 high on another model, 30 of whose 120 combinations were worth nothing.)
    Observation sharp;
    sharp.x = grid;
    sharp.y = {0.0, -0.3, 1.05, -0.06};  // 1.2 of LIB2's second template less 0.3 of its first
    sharp.yerr = errors(4, 0.002);
    const Model exact_model(toy.libraries, sharp, 1.0, {}, {}, {1.5, 2.0});
    const Evaluator sharp_evaluator(exact_model);
    State sharp_state;
    std::vector<long> searched = {0, 0};
    CHECK(sharp_evaluator.evaluate(searched, sharp_state) == Outcome::Fitted && sharp_state.integrated && sharp_state.chi2 == INFINITY);
    const Enumeration four = enumerate(exact_model, 2, 0, 1u, 0);
    CHECK(four.fitted == 4 && std::isfinite(four.log_sum));
    nested.live = 400;
    nested.samples = 1000;
    const Nested nothing = run_nested(exact_model, nested, 2);
    const double log_z_of_four = four.log_sum - std::log(4.0);
    CHECK(std::fabs(nothing.log_z - log_z_of_four) <= 5.0 * nothing.log_z_error + 0.02);
    CHECK(nothing.log_allowed == 0.0 && nothing.information >= 0.0);

    // A model in which every combination is worth exactly nothing: fitted all the same, and nothing to draw or to say
    Observation none;
    none.x = grid;
    none.y = data({{0.0, 1.0, 0.0, 1.0}}, {1.2});
    none.yerr = errors(4, 0.002);
    const Model empty(toy.libraries, none, 1.0, {}, {}, {1.5, 2.0});
    const Enumeration all = enumerate(empty, 2, 10, 1u, 10, 1ull << 20, true);
    CHECK(all.fitted == 4 && all.log_sum == -INFINITY && all.sample.empty() && all.minima.empty() && all.not_integrated == 4);
    CHECK(all.states.size() == 4 && all.best_at == 0);
    const Nested nothing_at_all = run_nested(empty, nested, 2);
    CHECK(nothing_at_all.log_z == -INFINITY && nothing_at_all.sample.empty() && nothing_at_all.best.indices.empty());
}

}  // namespace

void run_tests() {
    test_one_coefficient();
    test_independent_directions();
    test_by_a_grid();
    test_degenerate();
    test_the_model();
    test_a_tie();
    test_remembered();
    test_enumeration_with_the_coefficients_integrated_out();
    test_the_chains_and_the_nested_sampling();
    std::printf("test_marginal: all checks done\n");
}

TEST_MAIN()
