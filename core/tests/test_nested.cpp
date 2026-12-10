// Nested sampling on the templates: the evidence, the information and the
// draws against the exact enumeration; two modes apart; the same to the bit
// whatever the threads; what the constraints allow; when a run is stopped
// early; what is refused.

#include "check.hpp"

#include "michi2/enumerate.hpp"

#include "michi2/nested.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace michi2;

namespace {

typedef unsigned long long Number;

/// A library from its rows (see test_model.cpp), without parameters, or with
/// one -- the number of its template -- when `numbered`.
Library made(const std::vector<double>& x, const std::vector<std::vector<double>>& templates, bool numbered = false) {
    Library lib;
    lib.path = "made";
    lib.nchan = long(x.size());
    lib.ntpl = long(templates.size());
    lib.npar = numbered ? 1 : 0;
    lib.x = x;
    for (const auto& row : templates) lib.values.insert(lib.values.end(), row.begin(), row.end());
    if (numbered) {
        for (long number = 0; number < lib.ntpl; ++number) lib.params.push_back(double(number));
        lib.param_text.assign(size_t(lib.ntpl), "");
        lib.par_name.push_back("P1");
        lib.npar_values = {lib.ntpl};
    }
    finish_library(lib, "made");
    return lib;
}

/// Three libraries of smooth shapes -- exponentials that fall more slowly,
/// bumps that move, power laws -- and data made of one template of each: 120
/// combinations, a posterior that spreads over a good many of them.
Model smooth() {
    std::vector<double> x(8);
    for (size_t i = 0; i < 8; ++i) x[i] = double(i + 1);
    std::vector<std::vector<double>> falling, bumps, powers;
    for (size_t t = 0; t < 6; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::exp(-xi / (2.0 + 2.0 * double(t))));
        falling.push_back(row);
    }
    for (size_t t = 0; t < 5; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::exp(-((xi - 1.0 - double(t)) * (xi - 1.0 - double(t))) / 4.0));
        bumps.push_back(row);
    }
    for (size_t t = 0; t < 4; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::pow(xi, double(t) - 1.5));
        powers.push_back(row);
    }
    Observation obs;
    obs.x = x;
    for (size_t i = 0; i < 8; ++i) {
        obs.y.push_back(1.2 * falling[2][i] + 0.8 * bumps[1][i] + 0.5 * powers[2][i] + 0.03 * std::sin(x[i]));
        obs.yerr.push_back(0.05);
    }
    return Model({made(x, falling), made(x, bumps), made(x, powers)}, obs, 1.0, {}, {});
}

Observation mixture() {
    Observation obs;
    obs.x = {1.0, 2.0, 3.0, 4.0};
    obs.y = {3.5, 4.5, 5.52, 6.53};
    obs.yerr.assign(4, 0.1);
    return obs;
}

/// Two libraries of 30 templates, each on the points of one half of the
/// observation, with the number of the template as a parameter; the data are
/// 10 at four points. Only (5, 25) and (25, 5) fit all four (chi2 200), and
/// they are not next to each other: two modes of the same weight, 100 apart
/// from everything else on the way between them (see test_mcmc.cpp).
Model two_modes() {
    std::vector<double> x(60);
    for (size_t i = 0; i < 60; ++i) x[i] = double(i);
    std::vector<std::vector<double>> first, second;
    for (size_t t = 0; t < 30; ++t) {
        std::vector<double> row(60, 0.0);
        row[t] = 1.0;
        first.push_back(row);
        row.assign(60, 0.0);
        row[30 + t] = 1.0;
        second.push_back(row);
    }
    Observation obs;
    obs.x = x;
    obs.y.assign(60, 0.0);
    obs.y[5] = obs.y[25] = obs.y[35] = obs.y[55] = 10.0;
    obs.yerr.assign(60, 1.0);
    const std::vector<std::string> constraints = {"(LIB1_PAR1 == 5) * (LIB2_PAR1 == 5) == 0", "(LIB1_PAR1 == 25) * (LIB2_PAR1 == 25) == 0"};
    return Model({made(x, first, true), made(x, second, true)}, obs, 1.0, {}, constraints);
}

/// Three libraries of 40, 30 and 20 templates of smooth shapes on 12 points,
/// and data made of one template of each: 24,000 combinations.
Model big() {
    const size_t n = 12;
    std::vector<double> x(n);
    for (size_t i = 0; i < n; ++i) x[i] = 0.5 + 0.5 * double(i);
    std::vector<std::vector<double>> first, second, third;
    for (size_t t = 0; t < 40; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::exp(-xi / (1.0 + 0.2 * double(t))));
        first.push_back(row);
    }
    for (size_t t = 0; t < 30; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::exp(-((xi - 0.5 - 0.2 * double(t)) * (xi - 0.5 - 0.2 * double(t))) / 0.08));
        second.push_back(row);
    }
    for (size_t t = 0; t < 20; ++t) {
        std::vector<double> row;
        for (double xi : x) row.push_back(std::pow(xi, 0.5 * double(t) - 4.0));
        third.push_back(row);
    }
    Observation obs;
    obs.x = x;
    for (size_t i = 0; i < n; ++i) {
        obs.y.push_back(0.7 * first[13][i] + 1.1 * second[7][i] + 0.4 * third[9][i] + 0.02 * std::sin(3.0 * x[i]));
        obs.yerr.push_back(0.03);
    }
    return Model({made(x, first), made(x, second), made(x, third)}, obs, 1.0, {}, {});
}

/// What the exact enumeration says, with the information worked out from every combination.
struct Exact {
    Enumeration enumeration;
    double log_z = 0.0, information = 0.0;
    std::vector<std::vector<double>> posterior;  // [library][template]
};

Exact exact_of(const Model& model) {
    Exact out;
    out.enumeration = enumerate(model, 2, 0, 1, 0);
    out.log_z = out.enumeration.log_sum - std::log(double(out.enumeration.fitted));
    const Evaluator evaluator(model);
    State state;
    std::vector<long> searched;
    const double top = -0.5 * out.enumeration.best.chi2;
    double sum = 0.0, moment = 0.0;
    for (Number number = 0; number < model.count(); ++number) {
        model.decode(number, searched);
        if (evaluator.evaluate(searched, state) != Outcome::Fitted) continue;
        const double term = std::exp(-0.5 * state.chi2 - top);
        sum += term;
        moment += term * (-0.5 * state.chi2);
    }
    out.information = moment / sum - (top + std::log(sum)) + std::log(double(out.enumeration.fitted));
    for (size_t j = 0; j < model.nlib(); ++j) {
        std::vector<double> posterior;
        for (size_t t = 0; t < size_t(model.libraries()[j].ntpl); ++t) posterior.push_back(std::exp(out.enumeration.log_sum_at[j][t] - out.enumeration.log_sum));
        out.posterior.push_back(posterior);
    }
    return out;
}

/// The evidence within `sigma` errors of the exact one, and the posterior of every template within `spread`.
void check_against(const Model& model, const Nested& found, const Exact& exact, double sigma, double spread, size_t draws) {
    CHECK(found.sample.size() == draws);
    CHECK(std::fabs(found.log_z - exact.log_z) <= sigma * found.log_z_error);
    CHECK(found.log_z_runs.size() == 4);
    CHECK(found.log_z_error > 0.0 && found.log_z_error < 0.5);
    CHECK(std::fabs(found.information - exact.information) < 0.5);
    CHECK(found.stopped);
    CHECK(found.best.chi2 == exact.enumeration.best.chi2);
    for (size_t j = 0; j < model.nlib(); ++j) {
        std::vector<double> count(size_t(model.libraries()[j].ntpl), 0.0);
        for (const State& state : found.sample) ++count[size_t(state.indices[j])];
        for (size_t t = 0; t < count.size(); ++t) CHECK_CLOSE(count[t] / double(draws), exact.posterior[j][t], spread);
    }
}

void test_against_the_enumeration() {
    const Model model = smooth();
    const Exact exact = exact_of(model);
    CHECK(exact.enumeration.fitted == 120);
    CHECK(std::fabs(exact.log_z - (-3.959637)) < 1e-5);
    CHECK(std::fabs(exact.information - 3.176625) < 1e-5);
    NestedOptions options;
    options.seed = 11u;
    options.live = 1000;
    options.runs = 4;
    options.samples = 10000;
    const Nested found = run_nested(model, options, 2);
    check_against(model, found, exact, 4.0, 0.08, 10000);
    // every run of the four on its own is near the exact evidence too
    for (double log_z : found.log_z_runs) CHECK(std::fabs(log_z - exact.log_z) < 0.4);
    CHECK(found.evaluations <= 4 * 120);
    CHECK(found.iterations > 4 * 20);

    // more combinations: 24,000
    const Model many = big();
    const Exact truth = exact_of(many);
    CHECK(truth.enumeration.fitted == 24000);
    const Nested got = run_nested(many, options, 2);
    check_against(many, got, truth, 4.0, 0.08, 10000);
}

void test_two_modes() {
    const Model model = two_modes();
    const Exact exact = exact_of(model);
    CHECK(exact.enumeration.total == 900 && exact.enumeration.fitted == 898);
    CHECK(std::fabs(exact.posterior[0][5] - 0.5) < 1e-9);  // as much in one mode as in the other
    NestedOptions options;
    options.seed = 5u;
    options.live = 1000;
    options.runs = 4;
    options.samples = 10000;
    const Nested found = run_nested(model, options, 2);
    CHECK(found.stopped && found.log_z_error > 0.0 && found.log_z_error < 1.0);
    CHECK(std::fabs(found.log_z - exact.log_z) <= 4.0 * found.log_z_error);
    // both modes are found; which holds more is what the runs cannot say well
    size_t first = 0;
    for (const State& state : found.sample) {
        CHECK(state.indices == std::vector<long>({5, 25}) || state.indices == std::vector<long>({25, 5}));
        first += state.indices[0] == 5 ? 1 : 0;
    }
    CHECK(first > 1000 && first < 9000);
    // the share of the combinations that the constraints allow: 898 of 900
    CHECK(std::fabs(found.log_allowed - std::log(898.0 / 900.0)) <= 4.0 * found.log_allowed_error + 1e-9);
    CHECK(found.log_allowed_error > 0.0 && found.log_allowed_error < 0.05);
    // without constraints there is nothing to estimate
    const Model plain = smooth();
    CHECK(run_nested(plain, options, 1).log_allowed == 0.0);
}

void test_the_same_whatever_the_threads() {
    const Model model = big();
    NestedOptions options;
    options.seed = 3u;
    options.live = 200;
    options.runs = 5;
    options.samples = 300;
    const Nested one = run_nested(model, options, 1);
    const Nested many = run_nested(model, options, 4);
    CHECK(one.log_z == many.log_z && one.log_z_error == many.log_z_error && one.information == many.information);
    CHECK(one.log_z_runs == many.log_z_runs);
    CHECK(one.iterations == many.iterations && one.evaluations == many.evaluations);
    CHECK(one.sample.size() == 300 && one.sample.size() == many.sample.size());
    for (size_t i = 0; i < one.sample.size(); ++i) CHECK(one.sample[i].indices == many.sample[i].indices);
    // the draws are shared out among the runs: the odd ones to the earlier runs
    CHECK(one.sample.size() == 5 * 60);
    options.samples = 302;
    CHECK(run_nested(model, options, 1).sample.size() == 302);
    // no thread at all is one thread; another seed, another run
    options.samples = 300;
    CHECK(run_nested(model, options, 0).log_z == one.log_z);
    options.seed = 4u;
    CHECK(run_nested(model, options, 1).log_z != one.log_z);
}

void test_stopped_early() {
    const Model model = big();
    const Exact exact = exact_of(model);
    NestedOptions options;
    options.seed = 7u;
    options.live = 500;
    options.runs = 1;
    options.samples = 0;
    const Nested whole = run_nested(model, options, 1);
    CHECK(whole.stopped && whole.iterations > 100);
    // a run stopped at 0.5 leaves out at most about half of what was left: it ends sooner
    options.tolerance = 0.5;
    const Nested early = run_nested(model, options, 1);
    CHECK(early.stopped);
    CHECK(early.iterations < whole.iterations);
    CHECK(early.log_z <= whole.log_z + 1e-12);
    CHECK(early.log_z > exact.log_z - 1.0);
    // a run that is cut short says so
    options.tolerance = 0.0;
    options.max_iterations = 5;
    const Nested cut = run_nested(model, options, 1);
    CHECK(!cut.stopped && cut.iterations == 5);
    CHECK(cut.log_z > -INFINITY);
}

void test_limits_and_a_template_that_cannot_be_fitted() {
    // the third point of the data is an upper limit and the fourth is left out; the second template
    // of the second library has a value that is not a number
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0};
    const std::vector<std::vector<double>> rows = {{4.0, 3.0, 2.0, 1.0}, {NAN, 1.0, 1.0, 0.0}};
    Observation obs = mixture();
    obs.kind = {PointKind::Detection, PointKind::Detection, PointKind::UpperLimit, PointKind::Ignored};
    obs.y[2] = 1.0;
    obs.yerr[2] = 0.2;
    const Model model({made(x, {{1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0, 4.0}, {0.0, 1.0, 0.0, 1.0}}), made(x, rows)}, obs, 1.0, {}, {});
    const Enumeration exact = enumerate(model, 1, 0, 1, 0);
    CHECK(exact.total == 6 && exact.fitted == 3 && exact.failed == 3);
    NestedOptions options;
    options.seed = 2u;
    options.live = 100;
    options.runs = 4;
    options.samples = 2000;
    const Nested found = run_nested(model, options, 2);
    CHECK(found.stopped);
    CHECK(std::fabs(found.log_z - (exact.log_sum - std::log(double(exact.fitted)))) <= 5.0 * found.log_z_error);
    for (const State& state : found.sample) CHECK(state.indices[1] == 0);
}

void test_refused() {
    const Model model = smooth();
    NestedOptions options;
    options.live = 1;
    CHECK_THROWS(run_nested(model, options, 1));
    options = NestedOptions();
    options.runs = 0;
    CHECK_THROWS(run_nested(model, options, 1));
    options = NestedOptions();
    options.samples = -1;
    CHECK_THROWS(run_nested(model, options, 1));
    options = NestedOptions();
    options.steps = 0;
    CHECK_THROWS(run_nested(model, options, 1));
    options = NestedOptions();
    options.tolerance = -1.0;
    CHECK_THROWS(run_nested(model, options, 1));
    // nothing is allowed: the live points cannot be had
    const std::vector<std::string> impossible = {"LIB1_PAR1 GT 1"};
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0};
    const std::vector<std::vector<double>> rows = {{1.0, 1.0, 1.0, 1.0}, {2.0, 2.0, 2.0, 2.0}};
    Library lib = made(x, rows);
    lib.npar = 1;
    lib.params = {0.0, 0.0};
    lib.param_text.assign(2, "");
    lib.par_name.push_back("P1");
    lib.npar_values = {2};
    finish_library(lib, "made");
    const Observation obs = mixture();
    const Model none({lib, made(x, rows)}, obs, 1.0, {}, impossible);
    const Enumeration exact = enumerate(none, 1, 0, 1, 0);
    CHECK(exact.fitted == 0);
    // the draws from the prior never meet an allowed combination: said, not waited out
    options = NestedOptions();
    options.live = 10;
    CHECK_THROWS(run_nested(none, options, 1));
}

}  // namespace

void run_tests() {
    test_against_the_enumeration();
    test_two_modes();
    test_the_same_whatever_the_threads();
    test_stopped_early();
    test_limits_and_a_template_that_cannot_be_fitted();
    test_refused();
    std::printf("test_nested: all checks done\n");
}

TEST_MAIN()
