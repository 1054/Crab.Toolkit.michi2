// Upper limits and ignored points in the least squares: what a limit costs,
// the point where the chi2 is lowest, against hand-worked answers, against
// trying every set of limits, and by moves from the solution.

#include "check.hpp"

#include "michi2/michi2.hpp"

#include <cmath>
#include <random>
#include <vector>

using namespace michi2;

namespace {

constexpr char DET = char(PointKind::Detection), LIM = char(PointKind::UpperLimit), OFF = char(PointKind::Ignored);

std::vector<PointKind> kinds(std::initializer_list<char> flags) {
    std::vector<PointKind> kind;
    for (char flag : flags) kind.push_back(PointKind(flag));
    return kind;
}

std::vector<const double*> pointers(const std::vector<std::vector<double>>& columns) {
    std::vector<const double*> addresses;
    for (const auto& column : columns) addresses.push_back(column.data());
    return addresses;
}

void test_what_the_points_cost() {
    const std::vector<std::vector<double>> column = {{1.0, 1.0, 1.0, 1.0}};
    const auto columns = pointers(column);
    const std::vector<double> y = {10.0, 5.0, 20.0, 3.0}, sigma = {1.0, 1.0, 1.0, 1.0};
    const std::vector<double> a = {8.0};
    // a detection, a limit the model is above, one it is below, an ignored point
    CHECK(chi2_of(columns, a, y, sigma, kinds({DET, LIM, LIM, OFF})) == 4.0 + 9.0 + 0.0 + 0.0);
    // with no flags every point is a detection
    CHECK(chi2_of(columns, a, y, sigma, {}) == 4.0 + 9.0 + 144.0 + 25.0);
    CHECK(model_of(columns, a, 4) == std::vector<double>({8.0, 8.0, 8.0, 8.0}));
}

void test_one_component() {
    const std::vector<std::vector<double>> column = {{1.0, 1.0}};
    const auto columns = pointers(column);
    const std::vector<double> sigma = {1.0, 1.0};
    // the data say 10 +- 1 and a limit says at most 5 +- 1: the least chi2 is halfway, 2.5^2 twice
    LinearSolution fit = solve_nnls(columns, {10.0, 5.0}, sigma, kinds({DET, LIM}));
    CHECK_CLOSE(fit.a[0], 7.5, 1e-12);
    CHECK_CLOSE(fit.chi2, 12.5, 1e-12);
    // a tight limit holds the model at it
    fit = solve_nnls(columns, {10.0, 5.0}, {1.0, 0.1}, kinds({DET, LIM}));
    CHECK_CLOSE(fit.a[0], 5.0 + 5.0 / 101.0, 1e-12);
    // a limit the data do not reach costs nothing
    fit = solve_nnls(columns, {10.0, 20.0}, sigma, kinds({DET, LIM}));
    CHECK_CLOSE(fit.a[0], 10.0, 1e-12);
    CHECK_CLOSE(fit.chi2, 0.0, 1e-12);
    // only limits: the model sits at the lowest one the non-negativity allows
    fit = solve_nnls(columns, {-3.0, 4.0}, {1.0, 1.0}, kinds({LIM, LIM}));
    CHECK_CLOSE(fit.a[0], 0.0, 1e-12);
    CHECK_CLOSE(fit.chi2, 9.0, 1e-12);
    // an ignored point is not there
    fit = solve_nnls(columns, {10.0, 0.0}, {1.0, 1.0}, kinds({DET, OFF}));
    CHECK_CLOSE(fit.a[0], 10.0, 1e-12);
    CHECK_CLOSE(fit.chi2, 0.0, 1e-12);
    fit = solve_nnls(columns, {10.0, 0.0}, {1.0, 1.0}, kinds({OFF, LIM}));
    CHECK_CLOSE(fit.a[0], 0.0, 1e-12);
    CHECK_CLOSE(fit.chi2, 0.0, 1e-12);
}

void test_two_components() {
    // stars only in the blue, dust only in the red; a limit in the red
    std::vector<std::vector<double>> column = {{2.0, 0.0, 0.0}, {0.0, 1.0, 3.0}};
    const auto columns = pointers(column);
    const std::vector<double> sigma = {1.0, 1.0, 1.0};
    // without the limit the dust is 6: 6 in the middle and 18 in the red
    LinearSolution free = solve_nnls(columns, {4.0, 6.0, 0.0}, sigma, kinds({DET, DET, OFF}));
    CHECK_CLOSE(free.a[0], 2.0, 1e-12);
    CHECK_CLOSE(free.a[1], 6.0, 1e-12);
    // a limit of 9 in the red: the dust goes down to where the middle point pays what the red one gains
    LinearSolution fit = solve_nnls(columns, {4.0, 6.0, 9.0}, sigma, kinds({DET, DET, LIM}));
    // chi2 = (6 - a)^2 + max(0, 3a - 9)^2: lowest where 2(a - 6) + 6(3a - 9) = 0, a = 3.3
    CHECK_CLOSE(fit.a[1], 3.3, 1e-12);
    CHECK_CLOSE(fit.a[0], 2.0, 1e-12);
    CHECK_CLOSE(fit.chi2, 2.7 * 2.7 + 0.9 * 0.9, 1e-12);
    CHECK(fit.chi2 >= free.chi2 - 1e-12);
}

/// The lowest chi2 found by trying every set of limits as paid for: what the
/// solver does when it does not settle, done here again for the comparison.
double by_trying(const std::vector<const double*>& columns, const std::vector<double>& y, const std::vector<double>& sigma,
                 const std::vector<PointKind>& kind) {
    std::vector<size_t> limits, fixed;
    for (size_t i = 0; i < y.size(); ++i) {
        if (kind[i] == PointKind::Ignored) continue;
        (kind[i] == PointKind::UpperLimit ? limits : fixed).push_back(i);
    }
    double best = INFINITY;
    for (size_t mask = 0; mask < (size_t(1) << limits.size()); ++mask) {
        std::vector<size_t> rows = fixed;
        for (size_t k = 0; k < limits.size(); ++k) {
            if (mask & (size_t(1) << k)) rows.push_back(limits[k]);
        }
        const size_t n = columns.size(), m = rows.size();
        std::vector<std::vector<double>> part(n, std::vector<double>(m));
        std::vector<double> part_y(m), part_sigma(m);
        for (size_t j = 0; j < n; ++j) {
            for (size_t k = 0; k < m; ++k) part[j][k] = columns[j][rows[k]] / sigma[rows[k]];
        }
        for (size_t k = 0; k < m; ++k) part_y[k] = y[rows[k]] / sigma[rows[k]];
        // the ordinary least squares over the rows, and 0 where it is negative
        LinearSolution trial = solve_ls(pointers(part), part_y, std::vector<double>(m, 1.0));
        for (double& a : trial.a) a = std::max(0.0, a);
        const double chi2 = chi2_of(columns, trial.a, y, sigma, kind);
        best = std::min(best, chi2);
    }
    return best;
}

/// Whether no move away from the solution lowers the chi2: the solution plus
/// `step` on every coefficient (the ones at 0 only upwards), and minus.
bool no_better_move(const std::vector<const double*>& columns, const LinearSolution& fit, const std::vector<double>& y,
                    const std::vector<double>& sigma, const std::vector<PointKind>& kind, double step) {
    const double chi2 = chi2_of(columns, fit.a, y, sigma, kind);
    std::vector<double> a = fit.a;
    for (size_t j = 0; j < a.size(); ++j) {
        for (const int sign : {1, -1}) {
            if (sign < 0 && a[j] == 0.0) continue;
            a[j] = fit.a[j] + sign * step;
            if (chi2_of(columns, a, y, sigma, kind) < chi2 - 1e-12 * (1.0 + std::fabs(chi2))) return false;
            a[j] = fit.a[j];
        }
    }
    return true;
}

/// A random problem: `n` components on `m` points, each a detection, a limit
/// or ignored, made from a true model and noise. Returns its chi2 as
/// compared below through the checks.
void check_random_problem(std::mt19937& random, size_t n, size_t m, double& worst) {
    std::vector<std::vector<double>> column(n, std::vector<double>(m));
    std::vector<double> truth(n);
    for (size_t j = 0; j < n; ++j) {
        truth[j] = 0.2 + 3.0 * (double(random() % 1000) / 1000.0);
        const double scale = std::pow(10.0, int(random() % 7) - 3);
        for (size_t i = 0; i < m; ++i) column[j][i] = scale * double(random() % 1000) / 1000.0;
    }
    std::vector<double> y(m), sigma(m);
    std::vector<PointKind> kind(m);
    for (size_t i = 0; i < m; ++i) {
        double model = 0.0;
        for (size_t j = 0; j < n; ++j) model += truth[j] * column[j][i];
        const double noise = (0.1 + 2.0 * double(random() % 100) / 100.0) * std::max(model, 1e-3);
        sigma[i] = noise;
        const size_t what = random() % 10;
        kind[i] = what < 6 ? PointKind::Detection : what < 9 ? PointKind::UpperLimit : PointKind::Ignored;
        // a limit here and there above what the truth gives, more often below
        y[i] = kind[i] == PointKind::UpperLimit ? model * (0.2 + 1.6 * double(random() % 100) / 100.0)
                                                 : model + noise * (double(int(random() % 2001)) / 1000.0 - 1.0);
    }
    const auto columns = pointers(column);
    const LinearSolution fit = solve_nnls(columns, y, sigma, kind);
    size_t limits = 0;
    for (PointKind k : kind) limits += k == PointKind::UpperLimit ? 1 : 0;
    if (limits <= 12) {
        // against trying every set of limits: the solver does no worse
        const double tried = by_trying(columns, y, sigma, kind);
        worst = std::max(worst, (fit.chi2 - tried) / (1.0 + std::fabs(tried)));
        CHECK(fit.chi2 <= tried + 1e-9 * (1.0 + std::fabs(tried)));
    }
    for (double value : fit.a) CHECK(value >= 0.0);
    CHECK_CLOSE(chi2_of(columns, fit.a, y, sigma, kind), fit.chi2, 1e-9 * (1.0 + std::fabs(fit.chi2)));
    // and against moves from where it stopped: the problem is convex, so
    // where no move lowers the chi2 is where it is lowest
    double largest = 1.0;
    for (double value : fit.a) largest = std::max(largest, value);
    bool lowered = false;
    for (const double step : {1e-3, 1e-5, 1e-7}) lowered = lowered || !no_better_move(columns, fit, y, sigma, kind, step * largest);
    CHECK(!lowered);
}

void test_random_problems() {
    std::mt19937 random(20261210u);
    double worst = 0.0;  // the most the solver is above trying every set of limits, relative
    for (int problem = 0; problem < 3000; ++problem) check_random_problem(random, 1 + random() % 4, 4 + random() % 24, worst);
    CHECK(worst <= 1e-9);
    // more limits than can be tried one by one: the solver has to settle by itself, and does
    int problems = 0;
    for (int problem = 0; problem < 300; ++problem) {
        const size_t m = 20 + random() % 20;
        std::vector<std::vector<double>> column(2, std::vector<double>(m));
        std::vector<double> y(m), sigma(m);
        std::vector<PointKind> kind(m, PointKind::UpperLimit);
        for (size_t i = 0; i < m; ++i) {
            column[0][i] = double(random() % 1000) / 1000.0;
            column[1][i] = 0.5 * double(random() % 1000) / 1000.0;
            sigma[i] = 0.1 + double(random() % 100) / 100.0;
            y[i] = 2.0 * column[0][i] + column[1][i] + 0.5 * (double(int(random() % 2001)) / 1000.0 - 1.0);
        }
        kind[0] = PointKind::Detection;
        y[0] = 10.0 * column[0][0];
        sigma[0] = 0.01;
        bool threw = false;
        try {
            const LinearSolution fit = solve_nnls(pointers(column), y, sigma, kind);
            CHECK_CLOSE(chi2_of(pointers(column), fit.a, y, sigma, kind), fit.chi2, 1e-9 * (1.0 + std::fabs(fit.chi2)));
        } catch (const Error&) {
            threw = true;
        }
        CHECK(!threw);
        ++problems;
    }
    CHECK(problems == 300);
}

}  // namespace

static void run_tests() {
    test_what_the_points_cost();
    test_one_component();
    test_two_components();
    test_random_problems();
}

TEST_MAIN()
