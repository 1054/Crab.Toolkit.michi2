// The exact enumeration: every combination of the searched libraries, and
// what is summed from them -- against the sums made here combination by
// combination; the same to the bit whatever the threads; the local minima,
// with plateaus; the draws from the posterior; what is left out when the
// combinations are too many to keep.

#include "check.hpp"

#include "michi2/enumerate.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace michi2;

namespace {

typedef unsigned long long Number;

/// A library from its rows (see test_model.cpp).
Library made(const std::vector<double>& x, const std::vector<std::vector<double>>& templates,
             const std::vector<std::vector<double>>& parameters = std::vector<std::vector<double>>()) {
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

Library first() {
    return made(grid, {{1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0, 4.0}, {0.0, 1.0, 0.0, 1.0}}, {{1.0}, {2.0}, {3.0}});
}

Library second() { return made(grid, {{4.0, 3.0, 2.0, 1.0}, {1.0, 0.0, 1.0, 0.0}}); }

Observation mixture() {
    Observation obs;
    obs.x = grid;
    obs.y = {3.5, 4.5, 5.52, 6.53};  // 1.5 of the rising template of LIB1 and 0.5 of the falling one of LIB2
    obs.yerr.assign(4, 0.1);
    return obs;
}

/// The combinations one by one, as the evaluator gives them.
struct Plain {
    std::vector<char> fitted;                // whether the combination of number n is fitted
    std::vector<double> log_weight;          // then -chi2/2
    std::vector<std::vector<long>> indices;  // the templates of every library (of the last fitted combination before, else)
};

Plain by_hand(const Model& model) {
    Plain plain;
    const Evaluator evaluator(model);
    State state;
    const Number n = model.count();
    for (Number number = 0; number < n; ++number) {
        std::vector<long> searched;
        model.decode(number, searched);
        const bool fitted = evaluator.evaluate(searched, state) == Outcome::Fitted;
        plain.fitted.push_back(char(fitted));
        plain.log_weight.push_back(fitted ? -0.5 * state.chi2 : -INFINITY);
        plain.indices.push_back(state.indices);
    }
    return plain;
}

/// The logarithm of the sum of terms given by their logarithms, in order.
long double log_of_sum(const std::vector<long double>& logs) {
    long double peak = -INFINITY;
    for (long double value : logs) peak = std::max(peak, value);
    if (peak == -INFINITY) return peak;
    long double sum = 0.0L;
    for (long double value : logs) sum += std::exp(value - peak);
    return peak + std::log(sum);
}

bool same(const std::vector<double>& a, const std::vector<double>& b) { return a == b; }

bool same(const State& a, const State& b) { return a.indices == b.indices && a.a == b.a && a.chi2 == b.chi2; }

/// Two enumerations that are the same to the last bit.
bool same(const Enumeration& a, const Enumeration& b) {
    if (a.total != b.total || a.fitted != b.fitted || a.outside != b.outside || a.rejected != b.rejected || a.failed != b.failed) return false;
    if (a.log_sum != b.log_sum || !same(a.best, b.best) || a.best_at != b.best_at) return false;
    if (a.log_sum_at.size() != b.log_sum_at.size()) return false;
    for (size_t j = 0; j < a.log_sum_at.size(); ++j) {
        if (!same(a.log_sum_at[j], b.log_sum_at[j]) || !same(a.lowest_at[j], b.lowest_at[j])) return false;
        if (a.tables[j].size() != b.tables[j].size()) return false;
        for (size_t k = 0; k < a.tables[j].size(); ++k) {
            if (!same(a.tables[j][k].log_sum, b.tables[j][k].log_sum) || !same(a.tables[j][k].lowest, b.tables[j][k].lowest)) return false;
        }
    }
    if (a.minima.size() != b.minima.size() || a.minima_plateau != b.minima_plateau || a.minima_total != b.minima_total) return false;
    for (size_t i = 0; i < a.minima.size(); ++i) {
        if (!same(a.minima[i], b.minima[i])) return false;
    }
    if (a.sample.size() != b.sample.size()) return false;
    for (size_t i = 0; i < a.sample.size(); ++i) {
        if (!same(a.sample[i], b.sample[i])) return false;
    }
    return a.minima_searched == b.minima_searched;
}

/// Close, to `tolerance` relative -- to 1 at the least, so that a sum near 0 is not held to less than the rounding.
bool near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance * std::max(1.0, std::max(std::fabs(a), std::fabs(b))); }

/// The summaries against the sums made here, combination by combination.
void check_against_by_hand(const Model& model, const Enumeration& found, const Plain& plain) {
    CHECK(found.total == plain.fitted.size());
    std::vector<long double> all;
    double lowest = INFINITY;
    Number lowest_at = 0;
    unsigned long long fitted = 0;
    for (size_t number = 0; number < plain.fitted.size(); ++number) {
        if (!plain.fitted[number]) continue;
        ++fitted;
        all.push_back(plain.log_weight[number]);
        const double chi2 = -2.0 * plain.log_weight[number];
        if (chi2 < lowest) {
            lowest = chi2;
            lowest_at = Number(number);
        }
    }
    CHECK(found.fitted == fitted);
    CHECK(found.outside + found.rejected + found.failed + found.fitted == found.total);
    // the logarithm of a sum of a few terms: right to the rounding of the sum
    CHECK(near(found.log_sum, double(log_of_sum(all)), 1e-13));
    // the information: the mean of the logarithm of the likelihood over the posterior, less the logarithm of the evidence
    {
        long double total = log_of_sum(all), moment = 0.0L, peak = -INFINITY;
        for (long double value : all) peak = std::max(peak, value);
        for (long double value : all) moment += std::exp(value - peak) * value;
        const long double evidence = total - std::log(static_cast<long double>(fitted));
        CHECK(near(found.information, double(moment / std::exp(total - peak) - evidence), 1e-12));
        CHECK(found.information >= 0.0);
    }
    CHECK(found.best.chi2 == lowest);
    CHECK(found.best_at == lowest_at);
    CHECK(found.best.indices == plain.indices[size_t(lowest_at)]);
    for (size_t j = 0; j < model.nlib(); ++j) {
        const size_t templates = size_t(model.libraries()[j].ntpl);
        CHECK(found.log_sum_at[j].size() == templates);
        for (size_t t = 0; t < templates; ++t) {
            std::vector<long double> here;
            double low = INFINITY;
            for (size_t number = 0; number < plain.fitted.size(); ++number) {
                if (!plain.fitted[number] || plain.indices[number][j] != long(t)) continue;
                here.push_back(plain.log_weight[number]);
                low = std::min(low, -2.0 * plain.log_weight[number]);
            }
            if (!here.empty()) {
                CHECK(near(found.log_sum_at[j][t], double(log_of_sum(here)), 1e-13));
                CHECK(found.lowest_at[j][t] == low);
            } else {
                CHECK(found.log_sum_at[j][t] == -INFINITY);
                CHECK(found.lowest_at[j][t] == INFINITY);
            }
        }
        // the posterior of the templates of a library adds up to 1
        double posterior = 0.0;
        for (size_t t = 0; t < templates; ++t) posterior += std::exp(found.log_sum_at[j][t] - found.log_sum);
        CHECK(std::fabs(posterior - 1.0) < 1e-12);
        // every parameter: the sum over its values is the whole, and the lowest chi2 of a value is the lowest of its templates
        for (size_t k = 0; k < model.parameters(j).size(); ++k) {
            const Parameter& parameter = model.parameters(j)[k];
            CHECK(found.tables[j][k].log_sum.size() == parameter.value.size());
            double over_values = 0.0;
            for (size_t v = 0; v < parameter.value.size(); ++v) {
                over_values += std::exp(found.tables[j][k].log_sum[v] - found.log_sum);
                double low = INFINITY;
                for (size_t t = 0; t < templates; ++t) {
                    if (parameter.slot[t] == long(v)) low = std::min(low, found.lowest_at[j][t]);
                }
                CHECK(found.tables[j][k].lowest[v] == low);
            }
            CHECK(std::fabs(over_values - 1.0) < 1e-12);
        }
    }
}

void test_against_by_hand() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    const Model model(libraries, obs, 1.0, {}, {});
    const Plain plain = by_hand(model);
    CHECK(plain.fitted.size() == 6);
    const Enumeration found = enumerate(model, 1, 0, 1, 0);
    check_against_by_hand(model, found, plain);
    CHECK(found.fitted == 6);
    CHECK(!found.minima_searched);  // no minimum and no draw was asked for: the chi2 of every combination was not kept
    CHECK(found.minima.empty() && found.sample.empty());
    CHECK(model.parameters(0).size() == 1 && model.parameters(1).empty());
    CHECK(model.parameters(0)[0].value == std::vector<double>({1.0, 2.0, 3.0}));
    CHECK(model.parameters(0)[0].slot == std::vector<long>({0, 1, 2}));
    CHECK(model.parameters(0)[0].name == "P1");
}

void test_numbering() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    const Model model(libraries, obs, 1.0, {}, {});
    CHECK(model.count() == 6);
    CHECK(model.combinations() == 6.0L);
    std::vector<long> searched;
    Number number = 0;
    for (long i = 0; i < 3; ++i) {
        for (long j = 0; j < 2; ++j) {
            CHECK(model.encode({i, j}) == number);
            model.decode(number, searched);
            CHECK(searched == std::vector<long>({i, j}));
            ++number;
        }
    }
    CHECK_THROWS(model.encode({0, 2}));
    CHECK_THROWS(model.encode({3, 0}));
    CHECK_THROWS(model.encode({0}));
    CHECK_THROWS(model.decode(6, searched));
}

void test_constraints() {
    // LIB2 follows LIB1 by one back (so its first template is out with the
    // first template of LIB1), P1 of LIB1 below 2.5, and the coefficient of
    // LIB2 at most 1
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    const std::vector<std::string> constraints = {"LIB2_INDEX := LIB1_INDEX - 1", "LIB1_PAR1 LT 2.5", "LIB2_NORM LE 1"};
    const Model model(libraries, obs, 1.0, {}, constraints);
    CHECK(model.searched() == std::vector<size_t>({0}));
    const Plain plain = by_hand(model);
    const Enumeration found = enumerate(model, 1, 0, 1, 0);
    CHECK(found.total == 3);
    CHECK(found.outside == 1);
    CHECK(found.rejected == 1);
    CHECK(found.fitted == 1);
    CHECK(found.best.indices == std::vector<long>({1, 0}));
    check_against_by_hand(model, found, plain);

    // a condition on a coefficient that nothing satisfies: there is nothing to report
    const std::vector<std::string> impossible = {"LIB2_NORM GT 1e6"};
    const Model none(libraries, obs, 1.0, {}, impossible);
    const Enumeration empty = enumerate(none, 1, 100, 1, 10);
    CHECK(empty.fitted == 0 && empty.rejected == 6);
    CHECK(empty.log_sum == -INFINITY);
    CHECK(empty.sample.empty());
    CHECK(empty.minima.empty());
    CHECK(empty.log_sum_at[0][0] == -INFINITY && empty.lowest_at[0][0] == INFINITY);
}

void test_threads() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    // with nothing, and with constraints of every kind
    const std::vector<std::vector<std::string>> sets = {
        std::vector<std::string>(),
        {"LIB2_INDEX := LIB1_INDEX - 1", "LIB1_PAR1 LT 2.5", "LIB2_NORM LE 1"},
        {"LIB2_NORM := 2 * LIB1_NORM", "LIB1_PAR1 GT 0.5"},
    };
    for (const std::vector<std::string>& constraints : sets) {
        const Model model(libraries, obs, 1.0, {}, constraints);
        const Enumeration one = enumerate(model, 1, 200, 7, 10);
        for (size_t threads : {size_t(2), size_t(3), size_t(5), size_t(8)}) {
            const Enumeration many = enumerate(model, threads, 200, 7, 10);
            CHECK(same(one, many));
        }
        CHECK(one.sample.size() == 200);
        CHECK(!one.minima.empty());
    }
    // no thread at all is one thread
    const Model model(libraries, obs, 1.0, {}, {});
    CHECK(same(enumerate(model, 1, 50, 3, 5), enumerate(model, 0, 50, 3, 5)));
}

/// A library of eight templates, each a point of its own at one of the eight
/// points of the observation, and data such that the chi2 of template t is
/// `wanted[t]`: one component there, its coefficient is the datum at its own
/// point, and the chi2 is what the other seven points are, the sum of their
/// squares less the square of the point of its own. So the square of a datum
/// is the sum of them all less `wanted[t]`, and the sum of the squares is the
/// sum of `wanted` over 7 (it has to be at least the largest of `wanted`, for
/// the squares to be positive).
Model landscape(const std::vector<double>& wanted) {
    std::vector<std::vector<double>> templates;
    std::vector<double> y, x;
    double sum = 0.0;
    for (double chi2 : wanted) sum += chi2;
    const double total = sum / 7.0;
    for (size_t t = 0; t < wanted.size(); ++t) {
        std::vector<double> row(wanted.size(), 0.0);
        row[t] = 1.0;
        templates.push_back(row);
        y.push_back(std::sqrt(total - wanted[t]));
        x.push_back(double(t + 1));
    }
    const Library lib = made(x, templates, std::vector<std::vector<double>>(wanted.size(), {0.0}));
    Observation obs;
    obs.x = x;
    obs.y = y;
    obs.yerr.assign(y.size(), 1.0);
    return Model({lib}, obs, 1.0, {}, {});
}

// valleys at templates 1 (36) and 5 (37); template 4 (37.5) is on the flank of the second
const std::vector<double> TWO_VALLEYS = {40.0, 36.0, 38.0, 44.0, 37.5, 37.0, 39.0, 43.0};

void test_local_minima() {
    // two valleys
    const Model two = landscape(TWO_VALLEYS);
    Enumeration found = enumerate(two, 1, 0, 1, 50);
    CHECK(found.fitted == 8);
    CHECK(found.minima_total == 2);
    CHECK(found.minima.size() == 2);
    CHECK(found.minima[0].indices == std::vector<long>({1}));
    CHECK(found.minima[1].indices == std::vector<long>({5}));
    CHECK(std::fabs(found.minima[0].chi2 - TWO_VALLEYS[1]) < 1e-12);
    CHECK(std::fabs(found.minima[1].chi2 - TWO_VALLEYS[5]) < 1e-12);
    CHECK(found.minima_plateau == std::vector<unsigned long long>({1, 1}));
    CHECK(found.best_at == 1);
    for (size_t t = 0; t < 8; ++t) {
        CHECK(std::fabs(found.lowest_at[0][t] - TWO_VALLEYS[t]) < 1e-12);
        CHECK(std::fabs(found.log_sum_at[0][t] - (-0.5 * TWO_VALLEYS[t])) < 1e-12);
    }
    // at most as many as asked for, and how many there are all the same
    const Enumeration few = enumerate(two, 1, 0, 1, 1);
    CHECK(few.minima.size() == 1 && few.minima_total == 2);
    // none asked for
    const Enumeration none = enumerate(two, 3, 100, 1, 0);
    CHECK(none.minima.empty() && none.minima_total == 0);
    CHECK(none.sample.size() == 100);

    // plateaus: templates the data cannot tell apart are said once, with how many they are
    const Model flat = landscape({40.0, 36.0, 36.0, 38.0, 44.0, 37.0, 37.0, 43.0});
    found = enumerate(flat, 1, 0, 1, 50);
    CHECK(found.minima_total == 2);
    CHECK(found.minima.size() == 2);
    CHECK(found.minima[0].indices == std::vector<long>({1}));  // the first of the plateau
    CHECK(found.minima[1].indices == std::vector<long>({5}));
    CHECK(found.minima_plateau == std::vector<unsigned long long>({2, 2}));

    // the ends count too: a minimum at the first template has the one neighbour
    const Model edge = landscape({36.0, 39.0, 40.0, 41.0, 42.0, 43.0, 44.0, 45.0});
    found = enumerate(edge, 2, 0, 1, 50);
    CHECK(found.minima_total == 1);
    CHECK(found.minima[0].indices == std::vector<long>({0}));
}

void test_sample() {
    const Model model = landscape(TWO_VALLEYS);
    const size_t draws = 80000;
    const Enumeration found = enumerate(model, 4, draws, 3, 0);
    CHECK(found.sample.size() == draws);
    std::vector<double> posterior(8, 0.0);
    double sum = 0.0;
    for (double chi2 : TWO_VALLEYS) sum += std::exp(-0.5 * chi2);
    for (size_t t = 0; t < 8; ++t) posterior[t] = std::exp(-0.5 * TWO_VALLEYS[t]) / sum;
    std::vector<long> count(8, 0);
    for (const State& state : found.sample) {
        CHECK(state.indices.size() == 1);
        CHECK(state.a.size() == 1);
        ++count[size_t(state.indices[0])];
        // a draw has the fit of its combination
        CHECK(std::fabs(state.chi2 - TWO_VALLEYS[size_t(state.indices[0])]) < 1e-12);
    }
    for (size_t t = 0; t < 8; ++t) CHECK(std::fabs(double(count[t]) / double(draws) - posterior[t]) < 0.004);
    // the same seed gives the same draws, whatever the threads
    const Enumeration again = enumerate(model, 1, draws, 3, 0);
    CHECK(same(found, again));
}

void test_too_many_to_keep() {
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    const Model model(libraries, obs, 1.0, {}, {});
    const Enumeration kept = enumerate(model, 2, 100, 5, 10);
    CHECK(kept.minima_searched && !kept.minima.empty() && kept.sample.size() == 100);
    // six combinations, and room for three: the chi2 of every one is not kept then
    const Enumeration not_kept = enumerate(model, 2, 100, 5, 10, 3);
    CHECK(!not_kept.minima_searched);
    CHECK(not_kept.minima.empty() && not_kept.sample.empty());
    CHECK(not_kept.total == kept.total && not_kept.fitted == kept.fitted);
    CHECK(not_kept.log_sum == kept.log_sum);
    CHECK(same(not_kept.best, kept.best) && not_kept.best_at == kept.best_at);
    for (size_t j = 0; j < 2; ++j) {
        CHECK(not_kept.log_sum_at[j] == kept.log_sum_at[j] && not_kept.lowest_at[j] == kept.lowest_at[j]);
    }
}

void test_a_template_that_cannot_be_fitted() {
    // the second template of LIB2 has a value that is not a number: its chi2
    // is not one either. It is counted, and it weighs nothing.
    const std::vector<std::vector<double>> rows = {{4.0, 3.0, 2.0, 1.0}, {NAN, 1.0, 1.0, 0.0}};
    const std::vector<Library> libraries = {first(), made(grid, rows)};
    const Observation obs = mixture();
    const Model model(libraries, obs, 1.0, {}, {});
    const Evaluator evaluator(model);
    State state;
    CHECK(evaluator.evaluate({0, 1}, state) == Outcome::Failed);
    CHECK(evaluator.evaluate({0, 0}, state) == Outcome::Fitted);
    const Enumeration found = enumerate(model, 2, 100, 1, 10);
    CHECK(found.total == 6 && found.fitted == 3 && found.failed == 3);
    CHECK(found.rejected == 0 && found.outside == 0);
    CHECK(found.lowest_at[1][1] == INFINITY && found.log_sum_at[1][1] == -INFINITY);
    CHECK(found.sample.size() == 100);
    for (const State& draw : found.sample) CHECK(draw.indices[1] == 0);
    for (const State& minimum : found.minima) CHECK(minimum.indices[1] == 0);
}

void test_refused() {
    // every template fixed by an index assignment: there is nothing to search
    const std::vector<Library> libraries = {first(), second()};
    const Observation obs = mixture();
    const std::vector<std::string> all_fixed = {"LIB2_INDEX := LIB1_INDEX", "LIB1_INDEX := 1"};
    CHECK_THROWS(Model(libraries, obs, 1.0, {}, all_fixed));
}

}  // namespace

void run_tests() {
    test_against_by_hand();
    test_numbering();
    test_constraints();
    test_threads();
    test_local_minima();
    test_sample();
    test_too_many_to_keep();
    test_a_template_that_cannot_be_fitted();
    test_refused();
    std::printf("test_enumerate: all checks done\n");
}

TEST_MAIN()
