// What is fitted as the solvers see it: the model and the evaluation of one
// template combination -- the values of the templates at the points of the
// observation, the combinations that are searched, what the constraints make
// of a combination, and the fit -- against the least squares made by hand.

#include "check.hpp"

#include "michi2/model.hpp"

#include <cmath>
#include <string>
#include <thread>
#include <vector>

using namespace michi2;

namespace {

/// A library from its rows: the coordinate of the grid, the value of every
/// template on it, and the parameters of every template. The first parameter
/// is the one that varies.
Library made(const std::vector<double>& x, const std::vector<std::vector<double>>& templates,
             const std::vector<std::vector<double>>& parameters = {}) {
    Library lib;
    lib.path = "made";
    lib.nchan = long(x.size());
    lib.ntpl = long(templates.size());
    lib.npar = int(parameters.empty() ? 0 : parameters.front().size());
    lib.x = x;
    for (const auto& row : templates) lib.values.insert(lib.values.end(), row.begin(), row.end());
    for (const auto& row : parameters) lib.params.insert(lib.params.end(), row.begin(), row.end());
    lib.param_text.assign(size_t(lib.ntpl) * size_t(lib.npar), "");
    for (int k = 0; k < lib.npar; ++k) lib.par_name.push_back("P" + std::to_string(k + 1));
    if (lib.npar > 0) {
        lib.npar_values.assign(size_t(lib.npar), 1);
        lib.npar_values[0] = lib.ntpl;
    }
    finish_library(lib, "made");
    return lib;
}

const std::vector<double> grid = {1.0, 2.0, 3.0, 4.0};

/// LIB1: a flat template, a rising one and one that alternates; P1 is 1, 2, 3.
Library first() {
    return made(grid, {{1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0, 4.0}, {0.0, 1.0, 0.0, 1.0}}, {{1.0}, {2.0}, {3.0}});
}

/// LIB2: a falling template and one that alternates the other way.
Library second() { return made(grid, {{4.0, 3.0, 2.0, 1.0}, {1.0, 0.0, 1.0, 0.0}}); }

Observation observed(const std::vector<double>& y, double sigma = 0.1) {
    Observation obs;
    obs.x = grid;
    obs.y = y;
    obs.yerr.assign(y.size(), sigma);
    return obs;
}

/// 1.5 of the rising template of LIB1 and `second_coefficient` of the falling one of LIB2.
Observation mixture(double second_coefficient, double sigma = 0.1) {
    std::vector<double> y(4);
    for (size_t i = 0; i < 4; ++i) {
        y[i] = 1.5 * first().row(1)[i] + second_coefficient * second().row(0)[i] + 0.01 * double(i);
    }
    return observed(y, sigma);
}

/// The least squares by hand: the columns with make_channels and channel_value, as eval made them.
LinearSolution by_hand(const std::vector<Library>& libraries, const Observation& obs, double xnorm, const std::vector<long>& indices) {
    std::vector<const double*> columns;
    std::vector<std::vector<double>> storage(libraries.size(), std::vector<double>(obs.x.size()));
    for (size_t j = 0; j < libraries.size(); ++j) {
        const std::vector<Channel> channels = make_channels(libraries[j], obs, xnorm);
        for (size_t k = 0; k < obs.x.size(); ++k) storage[j][k] = channel_value(channels[k], libraries[j].row(indices[j]));
        columns.push_back(storage[j].data());
    }
    return solve_nnls(columns, obs.y, obs.yerr, obs.kind);
}

bool same_state(const State& a, const State& b) {
    return a.indices == b.indices && a.a == b.a && a.chi2 == b.chi2;
}

void test_without_constraints() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture(0.5);
    const Model model(libraries, obs, 1.0, {}, {});
    CHECK(model.nlib() == 2);
    CHECK(model.npoints() == 4);
    CHECK(model.searched() == std::vector<size_t>({0, 1}));
    CHECK(model.widths() == std::vector<size_t>({3, 2}));
    CHECK(model.combinations() == 6.0L);
    const Evaluator evaluator(model);
    CHECK(evaluator.constraints() == nullptr);

    // every combination fitted: the best is the one the data were made of
    State best, state;
    double best_chi2 = 1e300;
    for (long i = 0; i < 3; ++i) {
        for (long j = 0; j < 2; ++j) {
            CHECK(evaluator.evaluate({i, j}, state) == Outcome::Fitted);
            CHECK(state.indices == std::vector<long>({i, j}));
            const LinearSolution hand = by_hand(libraries, obs, 1.0, {i, j});
            CHECK(state.a == hand.a);
            CHECK(state.chi2 == hand.chi2);
            if (state.chi2 < best_chi2) {
                best_chi2 = state.chi2;
                best = state;
            }
        }
    }
    CHECK(best.indices == std::vector<long>({1, 0}));
    // the data have a slope of 0.01 a point added, so the coefficients are not 1.5 and 0.5 to the last digit
    CHECK_CLOSE(best.a[0], 1.5, 0.02);
    CHECK_CLOSE(best.a[1], 0.5, 0.02);
    CHECK(best_chi2 < 0.1);
    // the columns are what the fit sees by hand
    std::vector<const double*> columns;
    model.columns({2, 1}, columns);
    const std::vector<Channel> channels1 = make_channels(libraries[0], obs, 1.0), channels2 = make_channels(libraries[1], obs, 1.0);
    for (size_t k = 0; k < 4; ++k) {
        CHECK(columns[0][k] == channel_value(channels1[k], libraries[0].row(2)));
        CHECK(columns[1][k] == channel_value(channels2[k], libraries[1].row(1)));
    }
    // a combination needs one index per library; one out of range is an error
    std::vector<const double*> seven;
    CHECK_THROWS(model.columns({0, 2}, seven));
    CHECK_THROWS(model.columns({0}, seven));
    CHECK_THROWS(evaluator.evaluate({0, 2}, state));
    CHECK_THROWS(evaluator.evaluate({0}, state));
}

void test_between_the_points_and_stretched() {
    // the points of the observation are between those of the grid, and in
    // another frame: the model maps them as make_channels does
    const std::vector<Library> libraries = {first(), second()};
    Observation obs = mixture(0.5);
    const double xnorm = 0.5;  // z = 1: an observed 3 is a library 1.5
    obs.x = {3.0, 5.0, 7.0};
    obs.y = {2.0, 3.0, 4.0};
    obs.yerr = {0.5, 0.2, 0.3};
    const Model model(libraries, obs, xnorm, {}, {});
    const Evaluator evaluator(model);
    State state;
    for (long i = 0; i < 3; ++i) {
        for (long j = 0; j < 2; ++j) {
            CHECK(evaluator.evaluate({i, j}, state) == Outcome::Fitted);
            const LinearSolution hand = by_hand(libraries, obs, xnorm, {i, j});
            CHECK(state.a == hand.a);
            CHECK(state.chi2 == hand.chi2);
        }
    }
}

void test_index_assignment() {
    const std::vector<Library> libraries = {first(), second()};
    Observation obs = mixture(0.5);
    // the template of LIB2 follows LIB1
    Model model(libraries, obs, 1.0, {}, {"LIB2_INDEX := LIB1_INDEX - 1"});
    CHECK(model.searched() == std::vector<size_t>({0}));
    CHECK(model.widths() == std::vector<size_t>({3}));
    CHECK(model.combinations() == 3.0L);
    CHECK(model.constraints() == std::vector<std::string>({"LIB2_INDEX := LIB1_INDEX - 1"}));
    const Evaluator evaluator(model);
    CHECK(evaluator.constraints() != nullptr);
    State state;
    CHECK(evaluator.evaluate({0}, state) == Outcome::Outside);  // LIB2 has no template -1
    CHECK(evaluator.evaluate({1}, state) == Outcome::Fitted);
    CHECK(state.indices == std::vector<long>({1, 0}));
    CHECK(state.a == by_hand(libraries, obs, 1.0, {1, 0}).a);
    CHECK(evaluator.evaluate({2}, state) == Outcome::Fitted);
    CHECK(state.indices == std::vector<long>({2, 1}));
    CHECK(state.a == by_hand(libraries, obs, 1.0, {2, 1}).a);

    // a fraction is cut towards zero, as v05 does
    Model cut(libraries, obs, 1.0, {}, {"LIB2_INDEX := LIB1_INDEX / 2"});
    const Evaluator cutter(cut);
    CHECK(cutter.evaluate({1}, state) == Outcome::Fitted);
    CHECK(state.indices == std::vector<long>({1, 0}));
    CHECK(cutter.evaluate({2}, state) == Outcome::Fitted);
    CHECK(state.indices == std::vector<long>({2, 1}));

    // admitted() is for a combination given in full: it has to agree with the assignment
    ConstraintSet own = cut.own_constraints();
    CHECK(cut.admitted({2, 1}, own));
    CHECK(cut.admitted({1, 0}, own));  // 0.5 is template 0
    CHECK(!cut.admitted({2, 0}, own));
    State fitted;
    CHECK(cut.fit({2, 1}, &own, fitted));
    CHECK(fitted.indices == std::vector<long>({2, 1}));
    CHECK(fitted.a == by_hand(libraries, obs, 1.0, {2, 1}).a);
}

void test_conditions() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture(0.5);
    // P1 of LIB1 above 1.5: its first template is out
    Model model(libraries, obs, 1.0, {}, {"LIB1_PAR1 GT 1.5", "LIB2_INDEX GE 0"});
    CHECK(model.searched() == std::vector<size_t>({0, 1}));  // a condition fixes nothing
    const Evaluator evaluator(model);
    State state;
    CHECK(evaluator.evaluate({0, 0}, state) == Outcome::Rejected);
    CHECK(evaluator.evaluate({1, 1}, state) == Outcome::Fitted);
    CHECK(state.indices == std::vector<long>({1, 1}));
    CHECK(evaluator.evaluate({2, 0}, state) == Outcome::Fitted);
    ConstraintSet own = model.own_constraints();
    CHECK(!model.admitted({0, 1}, own));
    CHECK(model.admitted({1, 1}, own));

    // a condition on a coefficient is looked at once the fit is made
    Model on_norm(libraries, obs, 1.0, {}, {"LIB2_NORM GT 1.0"});
    const Evaluator after_fit(on_norm);
    CHECK(after_fit.evaluate({1, 0}, state) == Outcome::Rejected);  // the best LIB2 is 0.5
    Model more(libraries, mixture(1.5), 1.0, {}, {"LIB2_NORM GT 1.0"});
    const Evaluator after_more(more);
    CHECK(after_more.evaluate({1, 0}, state) == Outcome::Fitted);
    CHECK_CLOSE(state.a[1], 1.5, 0.02);
    CHECK(after_more.evaluate({0, 1}, state) == Outcome::Rejected);
    // admitted() does not look at it: there are no coefficients yet
    ConstraintSet own_more = more.own_constraints();
    CHECK(more.admitted({0, 1}, own_more));
    CHECK(!more.fit({0, 1}, &own_more, state));
    CHECK(more.fit({1, 0}, &own_more, state));
}

void test_tied_coefficient() {
    const std::vector<Library> libraries = {first(), second()};
    // the data: 1.5 of the rising template and 3.0 of the falling one
    Observation obs = mixture(3.0);
    const Model model(libraries, obs, 1.0, {}, {"LIB2_NORM := 2 * LIB1_NORM"});
    CHECK(model.searched() == std::vector<size_t>({0, 1}));  // a tie fixes no index
    const Evaluator evaluator(model);
    State state, best;
    double best_chi2 = 1e300;
    for (long i = 0; i < 3; ++i) {
        for (long j = 0; j < 2; ++j) {
            CHECK(evaluator.evaluate({i, j}, state) == Outcome::Fitted);
            // the tied coefficient is what the constraint says of the free one
            CHECK_CLOSE(state.a[1], 2.0 * state.a[0], 1e-12 * std::fabs(state.a[0]) + 1e-300);
            if (state.chi2 < best_chi2) {
                best_chi2 = state.chi2;
                best = state;
            }
        }
    }
    CHECK(best.indices == std::vector<long>({1, 0}));
    CHECK_CLOSE(best.a[0], 1.5, 0.02);
    CHECK_CLOSE(best.a[1], 3.0, 0.04);
    // with a parameter in the tie: the factor is 10^P1 of the LIB1 template
    Model scaled(libraries, obs, 1.0, {}, {"LIB2_NORM := LIB1_NORM * 10^(LIB1_PAR1 - 2)"});
    const Evaluator scaler(scaled);
    CHECK(scaler.evaluate({1, 0}, state) == Outcome::Fitted);
    CHECK_CLOSE(state.a[1], state.a[0], 1e-12 * std::fabs(state.a[0]) + 1e-300);
    CHECK(scaler.evaluate({2, 0}, state) == Outcome::Fitted);
    CHECK_CLOSE(state.a[1], 10.0 * state.a[0], 1e-12 * std::fabs(state.a[0]) + 1e-300);
    // a tie that is not linear cannot be fitted this way
    Model square(libraries, obs, 1.0, {}, {"LIB2_NORM := LIB1_NORM^2"});
    const Evaluator squarer(square);
    CHECK_THROWS(squarer.evaluate({1, 0}, state));
}

void test_limits_and_ignored_points() {
    const std::vector<Library> libraries = {first(), second()};
    Observation obs = mixture(0.5);
    obs.kind = {PointKind::Detection, PointKind::Detection, PointKind::UpperLimit, PointKind::Ignored};
    // the fourth point, 6.5 in the data, is left out; the third is now a limit of 1
    obs.y[2] = 1.0;
    obs.yerr = {0.1, 0.1, 0.2, 0.1};
    const Model model(libraries, obs, 1.0, {}, {});
    const Evaluator evaluator(model);
    State state;
    CHECK(evaluator.evaluate({1, 0}, state) == Outcome::Fitted);
    const LinearSolution hand = by_hand(libraries, obs, 1.0, {1, 0});
    CHECK(state.a == hand.a);
    CHECK(state.chi2 == hand.chi2);
    CHECK(state.chi2 > 100.0);  // the limit is violated: the model would be near 5.5 there
    // with the same points as detections -- the third at its measured 5.52 --
    // the best combination is still that one, and the fit is a good one
    Observation plain = mixture(0.5);
    plain.yerr = {0.1, 0.1, 0.2, 0.1};
    const Model model_plain(libraries, plain, 1.0, {}, {});
    const Evaluator plain_evaluator(model_plain);
    State plain_state;
    CHECK(plain_evaluator.evaluate({1, 0}, plain_state) == Outcome::Fitted);
    CHECK(plain_state.chi2 < 1.0);
}

void test_threads() {
    // three libraries of twelve templates: every combination fitted by eight
    // threads with an evaluator of their own, and by one thread
    std::vector<Library> libraries;
    std::vector<std::vector<double>> templates;
    std::vector<std::vector<double>> parameters;
    for (long t = 0; t < 12; ++t) {
        std::vector<double> row(4);
        for (size_t i = 0; i < 4; ++i) row[i] = 0.3 + 0.07 * double(t) + 0.02 * double(i) * double(t % 3);
        templates.push_back(row);
        parameters.push_back({0.1 * double(t)});
    }
    for (long j = 0; j < 3; ++j) libraries.push_back(made(grid, templates, parameters));
    Observation obs;
    obs.x = grid;
    obs.y = {2.0, 3.0, 2.5, 3.5};
    obs.yerr = {0.3, 0.2, 0.4, 0.3};
    const std::vector<std::string> constraints = {"LIB2_INDEX := LIB3_INDEX + 1", "LIB1_PAR1 LT 1.05", "LIB3_NORM LE 5"};
    const Model model(libraries, obs, 1.0, {}, constraints);
    CHECK(model.searched() == std::vector<size_t>({0, 2}));
    CHECK(model.combinations() == 144.0L);
    std::vector<State> alone(size_t(model.combinations())), together(size_t(model.combinations()));
    std::vector<Outcome> outcome_alone(size_t(model.combinations())), outcome_together(size_t(model.combinations()));
    {
        const Evaluator evaluator(model);
        State state;
        for (long i = 0; i < 12; ++i) {
            for (long k = 0; k < 12; ++k) {
                outcome_alone[size_t(i * 12 + k)] = evaluator.evaluate({i, k}, state);
                alone[size_t(i * 12 + k)] = state;
            }
        }
    }
    {
        const Evaluator evaluators[8] = {Evaluator(model), Evaluator(model), Evaluator(model), Evaluator(model),
                                         Evaluator(model), Evaluator(model), Evaluator(model), Evaluator(model)};
        std::vector<std::thread> threads;
        for (size_t worker = 0; worker < 8; ++worker) {
            threads.emplace_back([&, worker] {
                State state;
                // every thread goes through all of it in another order
                for (long step = 0; step < 144; ++step) {
                    const size_t slot = size_t((step * 37 + long(worker) * 11) % 144);
                    outcome_together[slot] = evaluators[worker].evaluate({long(slot / 12), long(slot % 12)}, state);
                    together[slot] = state;
                }
            });
        }
        for (std::thread& thread : threads) thread.join();
    }
    int fitted = 0, outside = 0, rejected = 0;
    for (size_t slot = 0; slot < alone.size(); ++slot) {
        CHECK(outcome_alone[slot] == outcome_together[slot]);
        if (outcome_alone[slot] == Outcome::Fitted) {
            // the state is what the fit made; for any other outcome it is not looked at
            CHECK(same_state(alone[slot], together[slot]));
            ++fitted;
            // the conditions hold
            CHECK(long(slot / 12) < 11);  // LIB1_PAR1 < 1.05: template 11, with 1.1, is out
            CHECK(alone[slot].a[2] <= 5.0 + 1e-12);
        } else if (outcome_alone[slot] == Outcome::Outside) {
            ++outside;
        } else {
            ++rejected;
        }
    }
    // LIB3_INDEX + 1 is 1 to 12: with the last template of LIB3 the index of LIB2 is one past its last
    CHECK(outside == 12);
    for (long i = 0; i < 12; ++i) CHECK(outcome_alone[size_t(i * 12 + 11)] == Outcome::Outside);
    CHECK(rejected > 0);
    CHECK(fitted > 0);
}

void test_refused() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture(0.5);
    std::vector<Library> none;
    CHECK_THROWS(Model(none, obs, 1.0, {}, {}));
    // a point without an error
    Observation bad = obs;
    bad.yerr.pop_back();
    CHECK_THROWS(Model(libraries, bad, 1.0, {}, {}));
    bad = obs;
    bad.x.pop_back();
    CHECK_THROWS(Model(libraries, bad, 1.0, {}, {}));
    // every template fixed: nothing to search
    CHECK_THROWS(Model(libraries, obs, 1.0, {}, {"LIB2_INDEX := LIB1_INDEX - 1", "LIB1_INDEX := 1"}));
    CHECK_THROWS(Model(libraries, obs, 1.0, {}, {"LIB7_INDEX := 1"}));
}

}  // namespace

void run_tests() {
    test_without_constraints();
    test_between_the_points_and_stretched();
    test_index_assignment();
    test_conditions();
    test_tied_coefficient();
    test_limits_and_ignored_points();
    test_threads();
    test_refused();
    std::printf("test_model: all checks done\n");
}

TEST_MAIN()
