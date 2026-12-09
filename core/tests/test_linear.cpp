// Least squares with non-negative coefficients: exact cases, proportional and
// dependent columns, columns of very different sizes, the optimality
// conditions on random problems, and the problems on which the solver once
// went wrong.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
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

// ---------------------------------------------------------------------------
// Random problems
// ---------------------------------------------------------------------------

/// Numbers in [0, 1) from a fixed sequence that every standard library gives
/// the same (the distributions of <random> do not promise that).
struct Sequence {
    std::mt19937 engine;
    explicit Sequence(uint32_t seed) : engine(seed) {}
    double uniform() { return double(engine() >> 5) * 0x1.0p-27; }
    unsigned integer(unsigned n) { return unsigned(engine() % std::uint64_t(n)); }
    double signed_uniform() { return 2.0 * uniform() - 1.0; }
    double power_of_ten(double low, double width) { return std::pow(10.0, low + width * uniform()); }
};

struct Problem {
    std::vector<std::vector<double>> column;  // n columns of length m
    std::vector<double> y, sigma;
};

/// `Realistic`: what a fit sees -- components that differ in size by up to
/// six orders of magnitude, errors by up to two, some components almost
/// proportional to another or a combination of others.
/// `Adversarial`: the same with columns 24 orders of magnitude apart, errors
/// six, exact opposites and columns that are proportional to another within
/// 1e-6.
enum class Family { Realistic, Adversarial };

Problem random_problem(Family family, uint32_t seed) {
    const bool hard = family == Family::Adversarial;
    Sequence sequence(seed);
    const size_t m = 3 + sequence.integer(10), n = 1 + sequence.integer(6);
    Problem p;
    p.column.resize(n, std::vector<double>(m));
    for (size_t j = 0; j < n; ++j) {
        const unsigned kind = sequence.integer(hard ? 8 : 6);
        for (size_t i = 0; i < m; ++i) {
            p.column[j][i] = sequence.signed_uniform();
            if (kind == 1 && p.column[j][i] < 0.0) p.column[j][i] = -p.column[j][i];
        }
        // a column derived from another one keeps its size: a small copy of a
        // column next to its opposite has optima made of two huge coefficients
        // that cancel, which no double can hold
        const bool derived = kind == 2 || kind == 3 || kind == 4;
        if (j > 0 && kind == 2) {  // (nearly) proportional to the column before
            const double ratio = hard ? 1.0 + std::pow(10.0, -6.0 + 3.0 * sequence.uniform()) * sequence.signed_uniform()
                                      : 1.0 + std::pow(10.0, -5.0 + 3.0 * sequence.uniform()) * sequence.signed_uniform();
            for (size_t i = 0; i < m; ++i) p.column[j][i] = p.column[j - 1][i] * ratio;
        } else if (j > 0 && kind == 3) {  // the opposite
            for (size_t i = 0; i < m; ++i) p.column[j][i] = -p.column[j - 1][i];
        } else if (j > 1 && kind == 4) {  // a combination with mixed signs
            const double a = double(sequence.integer(5)) - 2.0, b = double(sequence.integer(5)) - 2.0;
            for (size_t i = 0; i < m; ++i) p.column[j][i] = a * p.column[j - 1][i] + b * p.column[j - 2][i];
        }
        if (!derived && (kind == 5 || sequence.integer(4) == 0)) {  // of another size, sometimes
            const double scale = hard ? sequence.power_of_ten(-12.0, 24.0) : sequence.power_of_ten(-3.0, 6.0);
            for (size_t i = 0; i < m; ++i) p.column[j][i] *= scale;
        }
        if (hard && kind == 6) std::fill(p.column[j].begin(), p.column[j].end(), 0.0);
    }
    p.y.resize(m);
    p.sigma.resize(m);
    for (size_t i = 0; i < m; ++i) {
        p.y[i] = 2.0 * sequence.signed_uniform();
        p.sigma[i] = hard ? sequence.power_of_ten(-3.0, 6.0) : sequence.power_of_ten(-1.0, 2.0);
    }
    return p;
}

/// The smallest chi2 over all the subsets of columns, each fitted without the
/// constraint and kept when its coefficients are positive. The unconstrained
/// solve is the reference.
double best_subset(const Problem& p) {
    const size_t n = p.column.size();
    std::vector<const double*> columns;
    for (const std::vector<double>& c : p.column) columns.push_back(c.data());
    double best = INFINITY;
    for (unsigned mask = 1; mask < (1u << n); ++mask) {
        std::vector<const double*> subset;
        std::vector<size_t> which;
        for (size_t j = 0; j < n; ++j) {
            if (mask & (1u << j)) {
                subset.push_back(columns[j]);
                which.push_back(j);
            }
        }
        const LinearSolution fitted = solve_ls(subset, p.y, p.sigma);
        bool positive = true;
        for (double value : fitted.a) positive = positive && value > 0.0;
        if (!positive) continue;
        std::vector<double> a(n, 0.0);
        for (size_t k = 0; k < which.size(); ++k) a[which[k]] = fitted.a[k];
        best = std::min(best, chi2_of(columns, a, p.y, p.sigma));
    }
    return best;
}

/// What a solve has to achieve on a random problem.
void check_problem(const Problem& p, Family family, uint32_t seed) {
    const size_t n = p.column.size(), m = p.y.size();
    std::vector<const double*> columns;
    for (const std::vector<double>& c : p.column) columns.push_back(c.data());
    const LinearSolution solution = solve_nnls(columns, p.y, p.sigma);
    bool finite = true;
    for (double value : solution.a) finite = finite && std::isfinite(value) && value >= 0.0;
    CHECK(finite);
    CHECK(std::isfinite(solution.chi2) && solution.chi2 >= 0.0);
    if (!finite || !std::isfinite(solution.chi2)) return;

    // the residuals, the scale of the data and of the terms of the model, the
    // length of every column
    std::vector<double> r(m), length(n, 0.0);
    double data_scale = 0.0, model_scale = 0.0, chi2 = 0.0;
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i < m; ++i) {
            length[j] += p.column[j][i] * p.column[j][i] / (p.sigma[i] * p.sigma[i]);
            model_scale += std::fabs(solution.a[j] * p.column[j][i]) / p.sigma[i];
        }
    }
    for (size_t i = 0; i < m; ++i) {
        double model = 0.0;
        for (size_t j = 0; j < n; ++j) model += solution.a[j] * p.column[j][i];
        r[i] = (p.y[i] - model) / p.sigma[i];
        chi2 += r[i] * r[i];
        data_scale += p.y[i] * p.y[i] / (p.sigma[i] * p.sigma[i]);
    }
    const double scale = std::sqrt(data_scale) + model_scale;
    CHECK(std::fabs(chi2 - solution.chi2) <= 1e-9 * std::max(chi2, 1e-300) + 1e-24 * scale * scale);

    // the optimum: as good as the best subset, within what the rounding of a
    // residual of 1e-10 (realistic) or 1e-7 (adversarial) of the scale allows,
    // and within the error of the reference itself: with two huge coefficients
    // that cancel (which the adversarial family has) even the exact chi2 is
    // only known to 1e-4 there
    const double best = best_subset(p);
    const double allowed = family == Family::Realistic ? 1e-9 : 1e-3;
    const double power = family == Family::Realistic ? 20.0 : 14.0;
    if (solution.chi2 > best * (1.0 + allowed) + std::pow(10.0, -power) * scale * scale) {
        std::fprintf(stderr, "family %d seed %u: chi2 %.17g, best %.17g, scale %.17g\n", int(family), seed, solution.chi2, best, scale);
        CHECK(false);
    }

    // the optimality conditions: a used column is orthogonal to the residuals,
    // an unused one would only raise chi2 -- within the rounding noise, which
    // is of the order of machine epsilon times the length of the column and
    // the scale above (the residual is a difference of numbers of that size).
    const double tolerance = family == Family::Realistic ? 1e-10 : 1e-9;
    for (size_t j = 0; j < n; ++j) {
        double gradient = 0.0;
        for (size_t i = 0; i < m; ++i) gradient += p.column[j][i] / p.sigma[i] * r[i];
        const double noise = tolerance * std::sqrt(length[j]) * scale;
        if (solution.a[j] > 0.0 ? !(std::fabs(gradient) <= noise) : !(gradient <= noise)) {
            std::fprintf(stderr, "family %d seed %u: column %zu, a %.17g, gradient %.17g, noise %.17g\n", int(family), seed, j, solution.a[j], gradient, noise);
            CHECK(false);
        }
    }
}

void test_random_problems() {
    for (uint32_t seed = 0; seed < 10000; ++seed) {
        check_problem(random_problem(Family::Realistic, 1000003u * seed + 7u), Family::Realistic, 1000003u * seed + 7u);
    }
    for (uint32_t seed = 0; seed < 10000; ++seed) {
        check_problem(random_problem(Family::Adversarial, 1000003u * seed + 500u), Family::Adversarial, 1000003u * seed + 500u);
    }
}

// ---------------------------------------------------------------------------
// The problems on which the solver once went wrong (random problems, kept)
// ---------------------------------------------------------------------------

LinearSolution fit(std::vector<std::vector<double>> column, std::vector<double> y, std::vector<double> sigma) {
    std::vector<const double*> columns;
    for (std::vector<double>& c : column) columns.push_back(c.data());
    return solve_nnls(columns, y, sigma);
}

void test_a_worthless_least_squares_does_not_lose_the_solution() {
    // The optimum is a3 = 0.5695 with a4 = 1.9e-20 (chi2 6.1e-6). At it the
    // slope along column 0 is 3e-12: rounding noise, but it took the column in,
    // the least squares over {0, 2, 4} was worthless, and the step meant to
    // keep the solution feasible wiped it (chi2 8.7e5, and again and again).
    const LinearSolution solution = fit(
        {{-0.80856244266033173, 0.50171169638633728, -0.66133290529251099, -0.4388422966003418},
         {0.91527064144611359, -0.30223158001899719, -0.46609970927238464, -0.46183794736862183},
         {1.6171248853206635, -1.0034233927726746, 1.322665810585022, 0.87768459320068359},
         {1.6171248850700091, -1.0034233926171439, 1.3226658103800089, 0.87768459306464242},
         {4.4233311712741851e+19, -4.5785644650459292e+19, -9.5140828192234045e+19, -7.2445346415042879e+19},
         {0, -0, 0, 0}},
        {-0.74905899167060852, -1.451189398765564, -1.0747049599885941, -0.8673812597990036},
        {100000, 0.001, 1.0000000000000001e-05, 10});
    CHECK_CLOSE(solution.chi2, 6.096974788e-06, 1e-12);
    // columns 2 and 3 are the same to 1.5e-10: which of them carries the
    // coefficient is a matter of rounding
    CHECK_CLOSE(solution.a[2] + solution.a[3], 0.56953, 1e-5);
    CHECK(solution.a[0] == 0.0 && solution.a[1] == 0.0 && solution.a[5] == 0.0);
}

void test_a_slope_within_the_noise_does_not_take_a_column_in() {
    // The optimum (chi2 1.7e-8 exactly, 4e-8 to the solver) has two huge
    // coefficients that cancel, so the terms of the model are 1e11 where the
    // data are 1e3: the slopes computed there carry a noise of 1e-5. A
    // threshold relative to the residual took that noise for a gain.
    const LinearSolution solution = fit(
        {{0.44737902283668518, -0.5693998783826828, -0.76872138679027557, -0.62558335065841675, 0.47155611217021942, 0.78718593716621399},
         {0.44737902301563681, -0.56939987861044272, -0.76872138709776416, -0.62558335090865014, 0.47155611235884187, 0.78718593748108834},
         {0.44737902316550882, -0.56939987880119169, -0.76872138735528583, -0.62558335111822061, 0.47155611251681318, 0.78718593774479562},
         {62.682637572288513, -16.738900542259216, 39.503684639930725, -10.217280685901642, -14.36731219291687, 3.0365228652954102},
         {-0.45213346183300018, 0.82071565091609955, -0.83442807197570801, -0.33620442450046539, 0.56058448553085327, -0.87770672142505646},
         {7.2269578278064719e-08, 6.2488587200641626e-08, 4.9499976634979247e-08, -8.5884021222591391e-08, 5.8994923532009124e-08, -3.4324976801872251e-08},
         {0.90426685139642204, -1.6414313643207863, 1.6688560944514395, 0.67240893488495201, -1.1211690300566302, 1.7554134771750898}},
        {-0.29180325567722321, -1.9590040445327759, -0.37156789004802704, -0.60119648277759552, -0.21994447708129883, -0.98918907344341278},
        {0.001, 10000, 10000, 10000, 0.0001, 100000});
    CHECK(solution.chi2 <= 4.0e-8);  // was 2.2e5
    CHECK(solution.a[4] > 0.0 && solution.a[6] > 0.0);
}

void test_a_column_that_reaches_zero_is_released() {
    // Columns 1 and 2 are exact opposites. The one that is first in the order
    // was in use and had to go: the step towards the least squares solution
    // left 8.7e-17 of it instead of 0, it stayed in use, and being in use it
    // kept its opposite out for good (chi2 88 instead of 1.4e-3).
    const LinearSolution first = fit(
        {{-0.73334404826164246, 0.38982993364334106, 0.68118293583393097, -0.30606681108474731, 0.5208469033241272},
         {0.34618060290813446, 0.98848393559455872, 0.19163738191127777, 0.48306521773338318, 0.8247748464345932},
         {-0.34618060290813446, -0.98848393559455872, -0.19163738191127777, -0.48306521773338318, -0.8247748464345932},
         {0.51730692386627197, 0.79886423051357269, 0.53347682952880859, 0.54392027854919434, 0.25438386201858521},
         {-80590982735.157013, -12396270036.697388, -12949769198.894501, -32158160209.655762, -54849237203.598022},
         {0.10704906284809113, 0.51783628761768341, -0.65508207678794861, 0.98383675515651703, -0.81074444949626923}},
        {-0.32709993422031403, -1.7681376338005066, -1.8637508004903793, -0.094133481383323669, -1.6568353176116943},
        {0.001, 10000, 0.01, 100, 0.10000000000000001});
    CHECK_CLOSE(first.chi2, 0.001394123417, 1e-11);  // the exact optimum, to the digits it has
    CHECK_CLOSE(first.a[1], 2.305718543, 1e-8);
    CHECK_CLOSE(first.a[5], 3.160564212, 1e-8);
    CHECK(first.a[2] == 0.0);
    // the same with the two the other way round: an exact fit (chi2 0)
    const LinearSolution second = fit(
        {{-0.091451972723007202, -0.07969038188457489, -0.12806819379329681},
         {0.091451972723007202, 0.07969038188457489, 0.12806819379329681},
         {-0.20808811485767365, 0.25137306749820709, -0.53947111964225769},
         {-616836771.36898041, -764968708.15753937, -366544231.77242279},
         {0.72705213725566864, -0.21856842935085297, 0.050059303641319275}},
        {-1.7497611343860626, -1.6370441913604736, -0.028433322906494141}, {0.001, 1.0000000000000001e-05, 0.01});
    CHECK(second.chi2 < 1e-14);
    CHECK_CLOSE(second.a[1], 31.30692871, 1e-6);
    CHECK(second.a[0] == 0.0);
}

void test_a_column_is_judged_by_what_is_its_own() {
    // Three points and an exact fit by a third column (column 4, or column 3:
    // both fits are exact, chi2 0). With columns 0 and 1 in use the slope of
    // column 4 along itself is 5e-11 -- noise -- because column 4 is almost in
    // the span of the others; the slope along what is its own, the part
    // orthogonal to them, is 1.4e-4. Judged by the first the solver stopped at
    // chi2 1.9e-8.
    const LinearSolution solution = fit(
        {{-915.02216458320618, -632.84669816493988, 352.6628166437149},
         {-0.1564096212387085, -0.31614592671394348, -0.36024743318557739},
         {0.16288360953330994, 0.79985572397708893, 0.0097072124481201172},
         {0.16935759782791138, 1.2835655212402345, -0.34083300828933716},
         {0.55575890839099884, 0.51238740980625153, 0.39568708837032318}},
        {-1.4546448141336441, -0.85356298089027405, -1.8972928673028946}, {0.001, 10000, 0.001});
    CHECK(solution.chi2 < 1e-13);
}

}  // namespace

static void run_tests() {
    test_single_column();
    test_two_columns_and_the_constraint();
    test_proportional_columns();
    test_dependent_columns_are_not_lost();
    test_columns_of_very_different_sizes();
    test_a_worthless_least_squares_does_not_lose_the_solution();
    test_a_slope_within_the_noise_does_not_take_a_column_in();
    test_a_column_that_reaches_zero_is_released();
    test_a_column_is_judged_by_what_is_its_own();
    test_random_problems();
}

TEST_MAIN()
