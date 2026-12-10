// Whether chains have converged: the quantile of the normal distribution, the
// split-Rhat and the effective sample size of chains that are independent,
// that drag, that drift, that sit each on a value of their own, and that say
// nothing at all.

#include "check.hpp"

#include "michi2/diagnostics.hpp"

#include "michi2/random.hpp"

#include <cmath>
#include <vector>

using namespace michi2;

namespace {

std::vector<std::vector<double>> independent(Rng& rng, size_t chains, size_t length) {
    std::vector<std::vector<double>> out;
    for (size_t c = 0; c < chains; ++c) {
        std::vector<double> chain;
        for (size_t i = 0; i < length; ++i) chain.push_back(rng.normal());
        out.push_back(chain);
    }
    return out;
}

void test_quantile() {
    CHECK_CLOSE(normal_quantile(0.5), 0.0, 1e-15);
    CHECK_CLOSE(normal_quantile(0.975), 1.959963984540054, 1e-14);
    CHECK_CLOSE(normal_quantile(0.025), -1.959963984540054, 1e-14);
    CHECK_CLOSE(normal_quantile(0.8413447460685429), 1.0, 1e-14);
    CHECK_CLOSE(normal_quantile(0.001), -3.090232306167813, 1e-13);
    CHECK_CLOSE(normal_quantile(0.999), 3.090232306167813, 1e-13);
    CHECK(normal_quantile(0.0) == -INFINITY);
    CHECK(normal_quantile(1.0) == INFINITY);
    // the inverse of the distribution, to the rounding, on both tails
    for (int i = 1; i < 1000; ++i) {
        const double p = double(i) / 1000.0;
        const double x = normal_quantile(p);
        // to the rounding of the distribution function, which is an error of a unit in the last place of a number near 1
        CHECK_CLOSE(0.5 * std::erfc(-x * 0.70710678118654752440), p, 3e-16 + 1e-15 * std::min(p, 1.0 - p));
    }
    for (int i = 1; i < 20; ++i) {
        const double p = std::pow(10.0, -double(i));
        const double x = normal_quantile(p);
        CHECK_CLOSE(0.5 * std::erfc(-x * 0.70710678118654752440), p, 1e-12 * p);
    }
}

void test_independent_chains() {
    Rng rng(5u, 1u);
    const std::vector<std::vector<double>> chains = independent(rng, 4, 2000);
    const Convergence found = converge(chains);
    CHECK(!found.constant);
    CHECK(std::fabs(found.mean) < 0.1);
    CHECK(std::fabs(found.sd - 1.0) < 0.1);
    CHECK(found.rhat < 1.01);
    CHECK(found.rhat > 0.9);
    // as good as independent points -- not better than a chain of them could look
    CHECK(found.ess > 4000.0);
    CHECK(found.ess <= 8000.0 * std::log10(8000.0) + 1.0);
    CHECK(found.ess_tail > 1000.0);
    CHECK(effective_size(chains[0]) > 1000.0);
    CHECK(effective_size(chains[0]) <= 2000.0 * std::log10(2000.0) + 1.0);
}

void test_a_chain_elsewhere() {
    Rng rng(6u, 2u);
    std::vector<std::vector<double>> chains = independent(rng, 4, 2000);
    for (double& value : chains[1]) value += 3.0;
    const Convergence found = converge(chains);
    CHECK(found.rhat > 1.2);
    // each chain on a value of its own: they do not agree at all
    const std::vector<std::vector<double>> apart = {std::vector<double>(100, 5.0), std::vector<double>(100, 6.0)};
    const Convergence never = converge(apart);
    CHECK(!never.constant);
    CHECK(never.rhat == INFINITY);
    // nothing varies
    const std::vector<std::vector<double>> same = {std::vector<double>(100, 5.0), std::vector<double>(100, 5.0)};
    const Convergence still = converge(same);
    CHECK(still.constant && still.rhat == 1.0 && still.ess == 200.0 && still.ess_tail == 200.0);
    CHECK(still.mean == 5.0 && still.sd == 0.0);
    CHECK(effective_size(same[0]) == 100.0);
    // too short to say anything
    const std::vector<std::vector<double>> short_chains = {{1.0, 2.0, 3.0}, {1.0, 2.0, 3.0}};
    CHECK(std::isnan(converge(short_chains).rhat));
    CHECK(std::isnan(effective_size(short_chains[0])));
    CHECK(std::isnan(converge({}).rhat));
    // chains of unequal length
    CHECK(std::isnan(converge({{1.0, 2.0, 3.0, 4.0}, {1.0, 2.0, 3.0}}).rhat));
}

void test_a_slow_chain() {
    // an autoregressive chain: correlated over about 1/(1 - rho) points
    Rng rng(7u, 3u);
    const double rho = 0.95;
    const size_t length = 20000;
    std::vector<std::vector<double>> chains;
    for (size_t c = 0; c < 4; ++c) {
        std::vector<double> chain;
        double x = rng.normal();
        for (size_t i = 0; i < length; ++i) {
            x = rho * x + std::sqrt(1.0 - rho * rho) * rng.normal();
            chain.push_back(x);
        }
        chains.push_back(chain);
    }
    const Convergence found = converge(chains);
    CHECK(found.rhat < 1.1);
    // tau = (1 + rho) / (1 - rho) = 39: 80000 / 39 = 2050, within a factor of 1.5
    CHECK(found.ess > 1400.0 && found.ess < 3100.0);
    CHECK(effective_size(chains[0]) > 300.0 && effective_size(chains[0]) < 700.0);
}

void test_a_drifting_chain() {
    // four chains that climb: each half of a chain is elsewhere than the other half
    Rng rng(8u, 4u);
    std::vector<std::vector<double>> chains;
    for (size_t c = 0; c < 4; ++c) {
        std::vector<double> chain;
        for (size_t i = 0; i < 2000; ++i) chain.push_back(rng.normal() + 0.01 * double(i));
        chains.push_back(chain);
    }
    const Convergence found = converge(chains);
    CHECK(found.rhat > 1.5);
}

}  // namespace

void run_tests() {
    test_quantile();
    test_independent_chains();
    test_a_chain_elsewhere();
    test_a_slow_chain();
    test_a_drifting_chain();
    std::printf("test_diagnostics: all checks done\n");
}

TEST_MAIN()
