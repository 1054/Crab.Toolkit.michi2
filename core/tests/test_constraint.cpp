// Constraints in the syntax of michi2 v05: how they are read, what they do to
// a state, the least squares with tied norms, and the Levenberg-Marquardt fit
// of v05.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

using namespace michi2;

namespace {

/// A library with parameters only, which is all a constraint can look at.
Library with_parameters(const std::vector<std::vector<double>>& parameters) {
    Library lib;
    lib.path = "parameters";
    lib.ntpl = long(parameters.size());
    lib.npar = int(parameters.front().size());
    for (const auto& row : parameters) {
        for (double value : row) lib.params.push_back(value);
    }
    return lib;
}

const char* TIE = "LIB5_NORM = ((LIB3_NORM*(10^LIB3_PAR3))+(LIB4_NORM*(10^LIB4_PAR3)))*40.31970/3750/10^2.4";
const double FACTOR = 40.31970 / 3750 / std::pow(10.0, 2.4);

std::vector<Library> five_libraries() {
    return {with_parameters({{0.3}, {0.1}}),                        // LIB1: one parameter, two templates
            with_parameters({{1.0, 4.0}, {2.0, 4.0}}),                // LIB2
            with_parameters({{1.0, 2.0, 2.0}, {1.0, 2.5, 6.0}}),   // LIB3: PAR3 is 2 or 6
            with_parameters({{7.0, 0.9, 3.0}, {7.0, 0.9, 4.0}}),   // LIB4: PAR3 is 3 or 4
            with_parameters({{0.0}})};                             // LIB5, the tied one
}

/// The text without blanks, for comparisons that do not care about spacing.
std::string squeezed(std::string text) {
    text.erase(std::remove(text.begin(), text.end(), ' '), text.end());
    return text;
}

std::vector<ConstraintSet::Kind> kinds(const ConstraintSet& set) {
    std::vector<ConstraintSet::Kind> out;
    for (const auto& constraint : set.constraints()) out.push_back(constraint.kind);
    return out;
}

void test_parsing() {
    const std::vector<std::string> expressions = {
        "LIB3_INDEX = LIB4_INDEX", TIE, "LIB1_PAR1 GE 0.2", "LIB2 PAR2 LE 5", "lib4 norm eq LIB3 norm * 2"};
    ConstraintSet set = ConstraintSet::parse(expressions, 5, {1, 2, 3, 3, 1});
    using Kind = ConstraintSet::Kind;
    const std::vector<Kind> expected = {Kind::IndexAssign, Kind::NormAssign, Kind::Predicate, Kind::Predicate,
                                        Kind::NormAssign};
    CHECK(kinds(set) == expected);
    CHECK(set.constraints()[0].lib == 2);  // 0-based
    CHECK(set.constraints()[1].lib == 4);
    CHECK(set.constraints()[4].lib == 3);
    CHECK(squeezed(set.constraints()[2].text) == "LIB1_PAR1>=0.2");
    CHECK(squeezed(set.constraints()[3].text) == "LIB2_PAR2<=5");
    CHECK(squeezed(set.constraints()[4].text) == "LIB4_NORM:=LIB3_NORM*2");
    CHECK(squeezed(set.constraints()[0].text) == "LIB3_INDEX:=LIB4_INDEX");
    // conditions compare; they do not assign
    const ConstraintSet compare = ConstraintSet::parse({"LIB1_PAR1 == 1", "LIB1_PAR1 <= 3", "LIB1_PAR1 != 2"}, 1, {1});
    CHECK(kinds(compare) == std::vector<Kind>({Kind::Predicate, Kind::Predicate, Kind::Predicate}));
    CHECK(squeezed(compare.constraints()[0].text) == "LIB1_PAR1==1");
    // refused: an assignment to something else, a library that does not exist, a broken expression
    std::vector<std::string> bad = {"a := 1"};
    CHECK_THROWS(ConstraintSet::parse(bad, 1, {1}));
    bad = {"LIB1_PAR1 := 2"};
    CHECK_THROWS(ConstraintSet::parse(bad, 1, {1}));
    bad = {"LIB7_INDEX = 1"};
    CHECK_THROWS(ConstraintSet::parse(bad, 5, {1, 1, 1, 1, 1}));
    bad = {"LIB1_INDEX = "};
    CHECK_THROWS(ConstraintSet::parse(bad, 1, {1}));
    bad = {"LIB1_PAR9 > 1"};
    CHECK_THROWS(ConstraintSet::parse(bad, 1, {1}));
}

void test_state() {
    ConstraintSet set = ConstraintSet::parse({"LIB3_INDEX = LIB4_INDEX", "LIB1_PAR1 GE 0.2"}, 5, {1, 2, 3, 3, 1});
    const auto libraries = five_libraries();
    CHECK(set_state(set, libraries, {0, 1, 0, 0, 0}));      // LIB3 takes the index of LIB4
    CHECK(set.state().index[2] == 0.0);
    CHECK(set.state().param[2][2] == 2.0);
    CHECK(set.state().param[3][2] == 3.0);
    CHECK(set_state(set, libraries, {0, 0, 1, 1, 0}));      // LIB3 follows LIB4 to template 1
    CHECK(set.state().param[3][2] == 4.0);
    CHECK(set_state(set, libraries, {0, 0, 0, 0, 0}));      // PAR1 of LIB1 template 0 is 0.3 >= 0.2
    CHECK(!set_state(set, libraries, {1, 0, 1, 1, 0}));     // PAR1 of LIB1 template 1 is 0.1
    CHECK(!set_state(set, libraries, {0, 0, 0, 1, 0}));     // contradicts the index assignment
}

void test_norm_assignments() {
    ConstraintSet set = ConstraintSet::parse({TIE}, 5, {1, 2, 3, 3, 1});
    const auto libraries = five_libraries();
    CHECK(set_state(set, libraries, {0, 0, 0, 0, 0}));
    std::vector<double> norm = {1, 1, 2, 3, 99};
    set.apply_norm_assignments(norm);
    CHECK_CLOSE(norm[4], (2 * 100.0 + 3 * 1000.0) * FACTOR, 1e-12);
    CHECK(norm[0] == 1.0 && norm[3] == 3.0);  // the free ones are not touched

    std::vector<std::vector<double>> coefficient;
    std::vector<double> constant;
    CHECK(set.norms_are_linear(coefficient, constant));
    CHECK(constant[4] == 0.0);
    CHECK_CLOSE(coefficient[4][2], 100.0 * FACTOR, 1e-24);
    CHECK_CLOSE(coefficient[4][3], 1000.0 * FACTOR, 1e-24);
    CHECK(coefficient[4][0] == 0.0 && coefficient[4][1] == 0.0 && coefficient[2][3] == 0.0);
    // assignments in a row: the later one sees what the earlier one has set,
    // so LIB2 ends up linear in the free norms too
    ConstraintSet two = ConstraintSet::parse({TIE, "LIB2_NORM = LIB5_NORM + LIB1_NORM"}, 5, {1, 2, 3, 3, 1});
    CHECK(set_state(two, libraries, {0, 0, 0, 0, 0}));
    std::vector<std::vector<double>> c2;
    std::vector<double> k2;
    CHECK(two.norms_are_linear(c2, k2));
    CHECK_CLOSE(c2[1][0], 1.0, 1e-24);
    CHECK_CLOSE(c2[1][2], 100.0 * FACTOR, 1e-24);
    CHECK_CLOSE(c2[1][3], 1000.0 * FACTOR, 1e-24);
    CHECK_CLOSE(c2[1][4], 0.0, 1e-24);
    // a nonlinear tie
    ConstraintSet product = ConstraintSet::parse({"LIB5_NORM = LIB3_NORM * LIB4_NORM"}, 5, {1, 2, 3, 3, 1});
    CHECK(!product.norms_are_linear(c2, k2));
}

void test_least_squares_with_a_tied_norm() {
    ConstraintSet set = ConstraintSet::parse({TIE}, 5, {1, 2, 3, 3, 1});
    const auto libraries = five_libraries();
    CHECK(set_state(set, libraries, {0, 0, 0, 0, 0}));
    const double f1[] = {1, 2, 0, 1, 0, 0}, f2[] = {0, 1, 1, 0, 2, 0}, f3[] = {0, 0, 1, 1, 1, 0};
    const double f4[] = {1, 0, 0, 1, 0, 1}, f5[] = {0, 1, 0, 0, 1, 1};
    const std::vector<const double*> columns = {f1, f2, f3, f4, f5};
    const double a3 = 0.5, a4 = 0.7;
    const double a5 = (a3 * 100.0 + a4 * 1000.0) * FACTOR;
    std::vector<double> y(6, 0.0), sigma(6, 1.0);
    const std::vector<double> wanted = {2.0, 1.0, a3, a4, a5};
    const std::vector<const double*> all = {f1, f2, f3, f4, f5};
    for (size_t i = 0; i < 6; ++i) {
        for (size_t j = 0; j < 5; ++j) y[i] += wanted[j] * all[j][i];
    }
    const LinearSolution exact = solve_nnls(columns, y, sigma, set);
    for (size_t j = 0; j < 5; ++j) CHECK_CLOSE(exact.a[j], wanted[j], 1e-9);
    CHECK_CLOSE(exact.chi2, 0.0, 1e-20);

    // with noise the solution is the constrained least squares: every other
    // choice of the free norms gives a larger chi2 (the tied norm is not free:
    // on its own it does not have to be a minimum, see the legacy fit below)
    y[0] += 0.5;
    y[3] -= 0.25;
    const LinearSolution fitted = solve_nnls(columns, y, sigma, set);
    CHECK(fitted.chi2 > 0.0);
    for (size_t j = 0; j < 4; ++j) {
        for (const double sign : {1.0, -1.0}) {
            std::vector<double> moved = fitted.a;
            moved[j] += sign * 0.01 * std::fabs(fitted.a[j]);  // a coefficient at 0 does not move
            set.apply_norm_assignments(moved);                  // the tied norm follows
            CHECK(chi2_of(columns, moved, y, sigma) > fitted.chi2);
        }
    }
}

void test_legacy_fit() {
    const double f[] = {1, 1};
    // the data would need a negative coefficient: the clamp keeps it at 0
    const LegacySolution negative = solve_legacy_lm({f}, {-1, 1}, {1, 1}, nullptr);
    CHECK(negative.a[0] == 0.0);
    CHECK_CLOSE(negative.chi2, 2.0, 1e-12);
    // and where the coefficient is free to be positive, the fit is the least squares
    const double g[] = {1, 2, 3};
    const LegacySolution free = solve_legacy_lm({g}, {2, 4, 6}, {1, 1, 1}, nullptr);
    CHECK_CLOSE(free.a[0], 2.0, 1e-6);
    CHECK_CLOSE(free.chi2, 0.0, 1e-12);

    // the tie of the wrapper, in a fit: the chi2 is that of the constrained
    // least squares, and the free coefficients are right (no coefficient is
    // clamped here). The tied one takes no part in the fit: it comes back
    // with the value the residual gave it, the value of the tie.
    ConstraintSet set = ConstraintSet::parse({TIE}, 5, {1, 2, 3, 3, 1});
    CHECK(set_state(set, five_libraries(), {0, 0, 0, 0, 0}));
    const double f1[] = {1, 2, 0, 1, 0, 0}, f2[] = {0, 1, 1, 0, 2, 0}, f3[] = {0, 0, 1, 1, 1, 0};
    const double f4[] = {1, 0, 0, 1, 0, 1}, f5[] = {0, 1, 0, 0, 1, 1};
    const std::vector<const double*> columns = {f1, f2, f3, f4, f5};
    std::vector<double> y(6, 0.0), sigma(6, 1.0);
    const std::vector<double> wanted = {2.0, 1.0, 0.5, 0.7, (0.5 * 100.0 + 0.7 * 1000.0) * FACTOR};
    for (size_t i = 0; i < 6; ++i) {
        for (size_t j = 0; j < 5; ++j) y[i] += wanted[j] * columns[j][i];
    }
    y[2] += 0.3;
    const LegacySolution legacy = solve_legacy_lm(columns, y, sigma, &set);
    const LinearSolution exact = solve_nnls(columns, y, sigma, set);
    CHECK(legacy.chi2 >= 0.0);
    CHECK(std::fabs(legacy.chi2 - exact.chi2) <= 1e-9 * exact.chi2);
    for (size_t j = 0; j < 4; ++j) {
        CHECK_CLOSE(legacy.a[j], exact.a[j], 1e-6);
        CHECK(legacy.a[j] >= 0.0);
    }
    CHECK(std::fabs(legacy.a[4] / exact.a[4] - 1.0) <= 1e-6);
    std::vector<double> tied(legacy.a);
    set.apply_norm_assignments(tied);
    CHECK_CLOSE(chi2_of(columns, tied, y, sigma), exact.chi2, 1e-9);
}

}  // namespace

static void run_tests() {
    test_parsing();
    test_state();
    test_norm_assignments();
    test_least_squares_with_a_tied_norm();
    test_legacy_fit();
}

TEST_MAIN()
