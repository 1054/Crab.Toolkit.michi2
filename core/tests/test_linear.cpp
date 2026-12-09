// Least squares with non-negative coefficients: exact cases, proportional and
// dependent columns, and the optimality conditions on random problems.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <cmath>
#include <random>
#include <vector>

using namespace michi2;

namespace {

void test_single_column() {
    const double f[] = {1, 2, 3};
    const std::vector<double> y = {2, 4, 6}, sigma = {1, 1, 1};
    const LinearSolution solution = solve_nnls({f}, y, sigma);
    CHECK(solution.a.size() == 1);
    CHECK_CLOSE(solution.a[0], 2.0, 1e-12);
    CHECK_CLOSE(solution.chi2, 0.0, 1e-24);
    const std::vector<double> sigma2 = {1, 2};
    const double ones[] = {1, 1};
    CHECK_CLOSE(solve_nnls({ones}, {2, 0}, sigma2).a[0], 1.6, 1e-12);  // weighted mean
    CHECK_CLOSE(solve_nnls({ones}, {2, 0}, sigma2).chi2, 0.8, 1e-12);
}

void test_two_columns_and_the_constraint() {
    const double f1[] = {1, 2, 3}, f2[] = {3, 2, 1};
    const std::vector<double> y = {4.5, 7, 9.5}, sigma = {1, 1, 1};  // 3 f1 + 0.5 f2
    const LinearSolution free = solve_nnls({f1, f2}, y, sigma);
    CHECK_CLOSE(free.a[0], 3.0, 1e-12);
    CHECK_CLOSE(free.a[1], 0.5, 1e-12);
    CHECK_CLOSE(free.chi2, 0.0, 1e-24);
    CHECK_CLOSE(solve_ls({f1, f2}, y, sigma).a[0], 3.0, 1e-12);

    const double g1[] = {1, 1}, g2[] = {1, 0};  // y = -1 + 2 g1 - 3 g2 without the constraint
    const LinearSolution tied = solve_nnls({g1, g2}, {-1, 2}, {1, 1});
    CHECK_CLOSE(tied.a[0], 0.5, 1e-12);
    CHECK_CLOSE(tied.a[1], 0.0, 1e-12);
    CHECK_CLOSE(tied.chi2, 4.5, 1e-12);
    const LinearSolution unconstrained = solve_ls({g1, g2}, {-1, 2}, {1, 1});
    CHECK_CLOSE(unconstrained.a[0], 2.0, 1e-12);
    CHECK_CLOSE(unconstrained.a[1], -3.0, 1e-12);
}

void test_proportional_columns() {
    std::vector<double> f1 = {1, 2, 3, 4}, f2;
    for (double v : f1) f2.push_back(v * (1.0 + 1e-14));
    std::vector<double> y;
    for (double v : f1) y.push_back(5.0 * v);
    const LinearSolution solution = solve_nnls({f1.data(), f2.data()}, y, {1, 1, 1, 1});
    CHECK(std::isfinite(solution.chi2) && solution.chi2 >= 0.0);
    CHECK_CLOSE(solution.chi2, 0.0, 1e-20);
    CHECK(solution.a[0] + solution.a[1] == solution.a[0] + solution.a[1]);  // finite
    CHECK(solution.a[0] >= 0.0 && solution.a[1] >= 0.0);
    CHECK_CLOSE(solution.a[0] + solution.a[1], 5.0, 1e-6);
    // the same with a zero column
    const double zero[] = {0, 0, 0, 0};
    const LinearSolution with_zero = solve_nnls({f1.data(), zero}, y, {1, 1, 1, 1});
    CHECK_CLOSE(with_zero.a[0], 5.0, 1e-12);
    CHECK(with_zero.a[1] == 0.0);
}

// A least-squares solution with a >= 0 is right when the gradient along a used
// column is 0 and along an unused one is not positive (the Kuhn-Tucker
// conditions). Checked on random problems, some with dependent columns.
void test_random_problems_satisfy_the_optimality_conditions() {
    std::mt19937 engine(20261210);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    int checked = 0;
    for (int trial = 0; trial < 400; ++trial) {
        const size_t m = 4 + size_t(trial % 7), n = 1 + size_t(trial % 6);
        std::vector<std::vector<double>> data(n, std::vector<double>(m));
        for (size_t j = 0; j < n; ++j) {
            for (size_t i = 0; i < m; ++i) data[j][i] = uniform(engine);
            if (j > 0 && trial % 4 == 0) {  // (nearly) proportional to the previous column
                const double ratio = uniform(engine) > 0.0 ? 1.0 + uniform(engine) * 1e-9 : -1.0;
                for (size_t i = 0; i < m; ++i) data[j][i] = data[j - 1][i] * ratio;
            } else if (j > 1 && trial % 4 == 1) {  // a combination with mixed signs
                for (size_t i = 0; i < m; ++i) data[j][i] = data[j - 1][i] - 2.0 * data[j - 2][i];
            }
        }
        std::vector<double> y(m), sigma(m);
        for (size_t i = 0; i < m; ++i) {
            y[i] = uniform(engine);
            sigma[i] = 1.5 + uniform(engine);
        }
        std::vector<const double*> columns;
        for (size_t j = 0; j < n; ++j) columns.push_back(data[j].data());
        const LinearSolution solution = solve_nnls(columns, y, sigma);
        if (solution.chi2 < 1e-20) continue;  // an exact fit has no conditions left to check
        ++checked;
        double scale = 0.0;
        for (size_t i = 0; i < m; ++i) {
            double model = 0.0;
            for (size_t j = 0; j < n; ++j) model += solution.a[j] * data[j][i];
            scale += y[i] * y[i] / (sigma[i] * sigma[i]);
            const double r = (y[i] - model) / sigma[i];
            CHECK(std::isfinite(r));
            for (size_t j = 0; j < n; ++j) data[j][i] = data[j][i] / sigma[i] * r;  // (now) column * residual
        }
        // gradient_j = sum_i column_j[i] * residual[i]
        for (size_t j = 0; j < n; ++j) {
            double gradient = 0.0;
            for (size_t i = 0; i < m; ++i) gradient += data[j][i];
            const double tolerance = 1e-8 * scale;
            if (solution.a[j] > 0.0) {
                CHECK(std::fabs(gradient) <= tolerance);
            } else {
                CHECK(gradient <= tolerance);
            }
            CHECK(solution.a[j] >= 0.0);
        }
    }
    CHECK(checked > 300);
}

void test_columns_of_very_different_sizes() {
    // A stellar template next to a dust template: values 1e-20 against 1e5.
    const std::vector<double> dust = {1e5, 2e5, 3e5, 4e5}, star = {1e-20, 2e-20, 4e-20, 8e-20};
    const double a_dust = 1.25, a_star = 2e20;
    std::vector<double> y, sigma;
    for (size_t i = 0; i < 4; ++i) {
        y.push_back(a_dust * dust[i] + a_star * star[i]);  // an exact fit exists
        sigma.push_back(1.0);
    }
    const LinearSolution solution = solve_nnls({dust.data(), star.data()}, y, sigma);
    CHECK_CLOSE(solution.a[0], a_dust, 1e-12);
    CHECK_CLOSE(solution.a[1] / a_star, 1.0, 1e-9);
    CHECK_CLOSE(solution.chi2, 0.0, 1e-12);
    // with noise of 1 at the second point. In units of 1e5 for the data, 1 for
    // the dust and 1 for a_star * star the columns are D = (1,2,3,4) and
    // S = (1,2,4,8), and the normal equations [[30,49],[49,85]] d = (2,2) give
    // d = (72,-38)/149: the star template is 97 % parallel to the dust one, so
    // a noise of 1 moves the star coefficient by 38/149 star units, 13 % of
    // its 2 (scipy.optimize.nnls stops earlier on this problem and returns a
    // worse chi2 of 0.737).
    y[1] += 1.0;
    const LinearSolution noisy = solve_nnls({dust.data(), star.data()}, y, sigma);
    CHECK_CLOSE(noisy.a[0], a_dust + 72.0 / 149.0 * 1e-5, 1e-12);
    CHECK_CLOSE(noisy.a[1] / a_star, 1.0 - 19.0 / 149.0, 1e-9);
    CHECK_CLOSE(noisy.chi2, 1.0 - 68.0 / 149.0, 1e-9);
    // and when only the small column is needed, the large one stays at 0
    std::vector<double> y2;
    for (size_t i = 0; i < 4; ++i) y2.push_back(a_star * star[i]);
    const LinearSolution only_star = solve_nnls({dust.data(), star.data()}, y2, sigma);
    CHECK(only_star.a[0] == 0.0);
    CHECK_CLOSE(only_star.a[1] / a_star, 1.0, 1e-9);
}

void test_dependent_columns_are_not_lost() {
    // The second column is the opposite of the first: the data need it, and it
    // must not be dropped for being "dependent" on the first.
    const double c1[] = {1, 2}, c2[] = {-1, -2};
    const LinearSolution opposite = solve_nnls({c1, c2}, {-3, -6}, {1, 1});
    CHECK(opposite.a[0] == 0.0);
    CHECK_CLOSE(opposite.a[1], 3.0, 1e-12);
    CHECK_CLOSE(opposite.chi2, 0.0, 1e-24);
    // c3 = c1 - 2 c2 with non-negative entries is exactly representable by itself only.
    const double d1[] = {4, 6}, d2[] = {1, 2}, d3[] = {2, 2};
    const LinearSolution mixed = solve_nnls({d1, d2, d3}, {2, 2}, {1, 1});
    CHECK_CLOSE(mixed.chi2, 0.0, 1e-20);
    CHECK_CLOSE(mixed.a[0] - 2.0 * mixed.a[1] + mixed.a[2], 1.0, 1e-9);
}


}  // namespace

static void run_tests() {
    test_single_column();
    test_two_columns_and_the_constraint();
    test_proportional_columns();
    test_dependent_columns_are_not_lost();
    test_columns_of_very_different_sizes();
    test_random_problems_satisfy_the_optimality_conditions();
}

TEST_MAIN()
