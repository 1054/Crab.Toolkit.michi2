// Markov chain Monte Carlo on the templates: what the chains give against the
// exact enumeration; the same chains whatever the threads; what the
// constraints keep out; chains stuck in two modes, and the diagnostics that
// say so; the clusters.

#include "check.hpp"

#include "michi2/enumerate.hpp"

#include "michi2/mcmc.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace michi2;

namespace {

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

/// Three libraries of smooth shapes -- exponentials that fall more slowly, bumps
/// that move, power laws -- and data made of one template of each: 120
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

/// Two libraries of 30 templates, the first on the points 0 to 29 of the
/// observation, the second on the points 30 to 59; each template has one
/// parameter, its number. The data are 10 at the points 5, 25, 35 and 55. A
/// combination fits the point of its first index and the point of its second
/// one: the combinations (5, 25) and (25, 5) leave the points 25 and 35, or 5
/// and 55, standing: chi2 200. The corners (5, 5) and (25, 25) would be as
/// good -- and a jump of one index away from the others --; two conditions on
/// the numbers of the templates (their product of two equalities) keep them out. The rest of the rows and
/// columns fit one point (chi2 300), everything else none (400). A chain
/// cannot walk from one of the two to the other: every way between is 100
/// worse; and a jump changes one index, which lands on a corner, or 100 away.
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

const unsigned long long MODE_A = 5 * 30 + 25, MODE_B = 25 * 30 + 5;

bool same(const State& a, const State& b) { return a.indices == b.indices && a.a == b.a && a.chi2 == b.chi2; }

bool same(const Mcmc& a, const Mcmc& b) {
    if (a.chains.size() != b.chains.size() || !same(a.best, b.best) || a.evaluations != b.evaluations) return false;
    if (a.split != b.split || a.converged != b.converged || a.share != b.share) return false;
    for (size_t c = 0; c < a.chains.size(); ++c) {
        const Chain& p = a.chains[c];
        const Chain& q = b.chains[c];
        if (p.states.size() != q.states.size() || p.taken != q.taken || p.step != q.step || p.start != q.start || p.evaluations != q.evaluations) return false;
        if (p.acceptance != q.acceptance || p.not_allowed != q.not_allowed) return false;
        for (size_t i = 0; i < p.states.size(); ++i) {
            if (!same(p.states[i], q.states[i])) return false;
        }
    }
    return a.chi2.rhat == b.chi2.rhat && a.chi2.ess == b.chi2.ess && a.index.size() == b.index.size();
}

void test_against_the_enumeration() {
    const Model model = smooth();
    CHECK(model.count() == 120);
    const Enumeration exact = enumerate(model, 2, 0, 1, 0);
    CHECK(exact.fitted == 120);
    McmcOptions options;
    options.seed = 11u;
    options.chains = 4;
    options.burn_in = 3000;
    options.draws = 20000;
    const Mcmc found = run_mcmc(model, options, 2);
    CHECK(found.chains.size() == 4);
    CHECK(found.evaluations > 0 && found.evaluations <= 4 * (3000 + 20000));
    // the posterior of every template of every library, as the chains have it, against the exact one
    for (size_t j = 0; j < model.nlib(); ++j) {
        const size_t templates = size_t(model.libraries()[j].ntpl);
        std::vector<double> count(templates, 0.0);
        for (const Chain& chain : found.chains) {
            CHECK(chain.states.size() == 20000);
            for (const State& state : chain.states) ++count[size_t(state.indices[j])];
        }
        for (size_t t = 0; t < templates; ++t) {
            const double wanted = std::exp(exact.log_sum_at[j][t] - exact.log_sum);
            CHECK_CLOSE(count[t] / 80000.0, wanted, 0.03);
        }
    }
    // the best combination was seen, and it is the one the enumeration found
    CHECK(same(found.best, exact.best));
    // the chains agree
    CHECK(found.converged);
    CHECK(!found.split);
    CHECK(found.chi2.rhat < 1.01 && found.chi2.ess > 400);
    CHECK(found.clusters.cluster.size() == 1 && found.clusters.cluster[0].best == exact.best_at);
    CHECK(found.clusters.covered >= 0.99);
    for (const Chain& chain : found.chains) {
        CHECK(chain.acceptance > 0.1 && chain.acceptance < 0.7);
        CHECK(chain.step.size() == 3);
        CHECK(chain.taken.size() == 20000);
    }
    // the mean chi2 over the posterior: the chains against the exact sum
    double chi2_mean = 0.0, wanted = 0.0;
    for (const Chain& chain : found.chains) {
        for (const State& state : chain.states) chi2_mean += state.chi2;
    }
    chi2_mean /= 80000.0;
    double sum = 0.0, weight_sum = 0.0;
    const Evaluator evaluator(model);
    State state;
    std::vector<long> searched;
    for (unsigned long long number = 0; number < model.count(); ++number) {
        model.decode(number, searched);
        if (evaluator.evaluate(searched, state) != Outcome::Fitted) continue;
        const double weight = std::exp(-0.5 * (state.chi2 - exact.best.chi2));
        sum += weight * state.chi2;
        weight_sum += weight;
    }
    wanted = sum / weight_sum;
    CHECK(std::fabs(chi2_mean - wanted) < 0.05);
}

void test_the_same_whatever_the_threads() {
    const Model model = smooth();
    McmcOptions options;
    options.seed = 3u;
    options.chains = 5;
    options.burn_in = 400;
    options.draws = 300;
    options.thin = 2;
    const Mcmc one = run_mcmc(model, options, 1);
    CHECK(same(one, run_mcmc(model, options, 3)));
    CHECK(same(one, run_mcmc(model, options, 8)));
    CHECK(same(one, run_mcmc(model, options, 0)));
    // one chain on its own is what it is with the others
    options.chains = 1;
    const Mcmc alone = run_mcmc(model, options, 2);
    CHECK(alone.chains[0].states.size() == 300);
    // another seed: other chains
    options.chains = 5;
    options.seed = 4u;
    CHECK(!same(one, run_mcmc(model, options, 1)));
}

void test_the_constraints() {
    // LIB2 follows LIB1 by one back, P1 of LIB1 below 2.5: one combination is allowed
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0};
    Library lib = made(x, {{1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0, 4.0}, {0.0, 1.0, 0.0, 1.0}});
    lib.npar = 1;
    lib.params = {1.0, 2.0, 3.0};
    lib.param_text.assign(3, "");
    lib.par_name.push_back("P1");
    lib.npar_values = {3};
    finish_library(lib, "made");
    Observation obs;
    obs.x = x;
    obs.y = {3.5, 4.5, 5.52, 6.53};
    obs.yerr.assign(4, 0.1);
    const std::vector<std::string> constraints = {"LIB2_INDEX := LIB1_INDEX - 1", "LIB1_PAR1 LT 2.5"};
    const Model model({lib, made(x, {{4.0, 3.0, 2.0, 1.0}, {1.0, 0.0, 1.0, 0.0}})}, obs, 1.0, {}, constraints);
    McmcOptions options;
    options.seed = 9u;
    options.burn_in = 200;
    options.draws = 500;
    const Mcmc found = run_mcmc(model, options, 2);
    CHECK(model.count() == 3);
    for (const Chain& chain : found.chains) {
        for (const State& state : chain.states) CHECK(state.indices == std::vector<long>({1, 0}));
        CHECK(chain.not_allowed > 0);  // the other two combinations were proposed
    }
    CHECK(found.converged);
    // nothing allowed: the chains cannot start
    const std::vector<std::string> impossible = {"LIB1_PAR1 LT 0.5"};
    const Model none({lib, made(x, {{4.0, 3.0, 2.0, 1.0}, {1.0, 0.0, 1.0, 0.0}})}, obs, 1.0, {}, impossible);
    CHECK_THROWS(run_mcmc(none, options, 1));
}

void test_two_modes() {
    const Model model = two_modes();
    const Enumeration exact = enumerate(model, 1, 0, 1, 0);
    CHECK(exact.total == 900 && exact.fitted == 898 && exact.rejected == 2);  // the two corners are kept out
    CHECK(exact.best_at == MODE_A);
    CHECK(std::fabs(exact.best.chi2 - 200.0) < 1e-9);
    CHECK(std::fabs(exact.lowest_at[0][5] - 200.0) < 1e-9);   // on a row with a datum
    CHECK(std::fabs(exact.lowest_at[0][26] - 300.0) < 1e-9);  // only its columns with a datum help it
    CHECK(std::fabs(exact.log_sum_at[0][5] - exact.log_sum_at[0][25]) < 1e-12);  // as much in one mode as in the other
    CHECK(std::fabs(std::exp(exact.log_sum_at[0][5] - exact.log_sum) - 0.5) < 1e-12);

    // Twelve runs. In most of them the chains end in the two modes, some in
    // one and some in the other: then they do not agree, and the diagnostics say so.
    size_t apart = 0;
    for (uint64_t seed = 1u; seed <= 12u; ++seed) {
        McmcOptions options;
        options.seed = seed;
        options.chains = 4;
        options.burn_in = 2000;
        options.draws = 4000;
        const Mcmc found = run_mcmc(model, options, 3);
        std::vector<double> mean(4, 0.0);
        std::vector<long> at(4, -1);
        for (size_t c = 0; c < 4; ++c) {
            CHECK(found.chains[c].states.size() == 4000);
            for (const State& state : found.chains[c].states) {
                    // a chain that found a mode is at it: nothing else is worth a step
                CHECK(state.indices == std::vector<long>({5, 25}) || state.indices == std::vector<long>({25, 5}));
                at[c] = state.indices[0];
            }
            CHECK(found.chains[c].acceptance < 0.01);
        }
        const bool together = at[0] == at[1] && at[0] == at[2] && at[0] == at[3];
        if (!together) {
            ++apart;
            CHECK(found.split);
            CHECK(!found.converged);
            CHECK(found.index[0].rhat > 1.01);
            CHECK(found.index[1].rhat > 1.01);
            CHECK(found.chi2.rhat < 1.01 || found.chi2.constant);  // the chi2 is 0 in both: it alone would not tell
            CHECK(found.clusters.cluster.size() == 2);
            const unsigned long long first = found.clusters.cluster[0].best, second = found.clusters.cluster[1].best;
            CHECK((first == MODE_A && second == MODE_B) || (first == MODE_B && second == MODE_A));
            for (size_t c = 0; c < 4; ++c) CHECK(found.share[c][0] > 0.99 || found.share[c][1] > 0.99);
        } else {
            CHECK(!found.split);
            CHECK(found.converged);
        }
        CHECK(same(found, run_mcmc(model, options, 1)));
    }
    // four chains, each in either mode: not all four together in most of twelve runs
    CHECK(apart >= 3);
}

void test_clusters() {
    const Model model = two_modes();
    typedef std::pair<unsigned long long, double> Seen;
    // the two modes, and a state next to one of them with less weight
    Clustering found = cluster(model, {Seen(MODE_A, 0.0), Seen(MODE_B, 0.0), Seen(MODE_A + 1, -1.0)});
    CHECK(found.cluster.size() == 2);
    CHECK(found.cluster[0].size == 2 && found.cluster[0].best == MODE_A && found.cluster[0].log_mass > 0.3 && found.cluster[0].log_mass < 0.4);
    CHECK(found.cluster[1].size == 1 && found.cluster[1].best == MODE_B && found.cluster[1].log_mass == 0.0);
    CHECK(found.where.size() == 3 && found.where.at(MODE_A + 1) == 0 && found.where.at(MODE_B) == 1);
    CHECK(std::fabs(found.covered - 1.0) < 1e-12);
    // the cut: states taken by weight until they hold the share asked for
    found = cluster(model, {Seen(MODE_A, 0.0), Seen(MODE_B, -0.01), Seen(MODE_A + 1, -5.0)});
    CHECK(found.where.size() == 2 && found.covered >= 0.99 && found.covered < 1.0);
    found = cluster(model, {Seen(MODE_A, 0.0), Seen(MODE_B, -0.01), Seen(MODE_A + 1, -5.0)}, 0.99999);
    CHECK(found.where.size() == 3 && found.covered == 1.0);
    // the same state twice: once, with its larger weight
    found = cluster(model, {Seen(MODE_A, -3.0), Seen(MODE_A, 0.0)});
    CHECK(found.cluster.size() == 1 && found.cluster[0].size == 1 && found.cluster[0].log_mass == 0.0);
    // next to each other in the numbering is not next to each other: the last template of a row and the first of the next
    found = cluster(model, {Seen(5 * 30 + 29, 0.0), Seen(6 * 30 + 0, 0.0)});
    CHECK(found.cluster.size() == 2);
    // nothing
    CHECK(cluster(model, {}).cluster.empty());
    CHECK(cluster(model, {Seen(MODE_A, -INFINITY)}).cluster.empty());
    CHECK_THROWS(cluster(model, {Seen(MODE_A, 0.0)}, 0.0));
}

void test_refused() {
    const Model model = smooth();
    McmcOptions options;
    options.chains = 0;
    CHECK_THROWS(run_mcmc(model, options, 1));
    options = McmcOptions();
    options.draws = 0;
    CHECK_THROWS(run_mcmc(model, options, 1));
    options = McmcOptions();
    options.jump = 1.0;
    CHECK_THROWS(run_mcmc(model, options, 1));
    options = McmcOptions();
    options.target = 0.0;
    CHECK_THROWS(run_mcmc(model, options, 1));
}

void test_the_starts_of_the_chains() {
    // a chain starts from the combination it is given, and says so; one beyond the combinations of
    // the model, and one the constraints refuse, are said of, not walked over silently
    const Model model = smooth();
    McmcOptions options;
    options.seed = 5u;
    options.chains = 2;
    options.burn_in = 50;
    options.draws = 100;
    options.starts = {3ull, 7ull};
    const Mcmc found = run_mcmc(model, options, 2);
    CHECK(found.chains.size() == 2);
    CHECK(found.chains[0].start == 3);
    CHECK(found.chains[1].start == 7);
    options.starts = {1ull, model.count()};
    CHECK_THROWS(run_mcmc(model, options, 2));
    // of the constrained model of test_the_constraints one combination is allowed, the number 2 of it:
    // starting from a refused one is said of, and the chains are not run
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0};
    Library lib = made(x, {{1.0, 1.0, 1.0, 1.0}, {1.0, 2.0, 3.0, 4.0}, {0.0, 1.0, 0.0, 1.0}});
    lib.npar = 1;
    lib.params = {1.0, 2.0, 3.0};
    lib.param_text.assign(3, "");
    lib.par_name.push_back("P1");
    lib.npar_values = {3};
    finish_library(lib, "made");
    Observation obs;
    obs.x = x;
    obs.y = {3.5, 4.5, 5.52, 6.53};
    obs.yerr.assign(4, 0.1);
    const std::vector<std::string> constraints = {"LIB2_INDEX := LIB1_INDEX - 1", "LIB1_PAR1 LT 2.5"};
    const Model mixed({lib, made(x, {{4.0, 3.0, 2.0, 1.0}, {1.0, 0.0, 1.0, 0.0}})}, obs, 1.0, {}, constraints);
    // the index of LIB2 is assigned, so the combinations are numbered on LIB1 alone: three of them,
    // and the constraints allow the second (LIB1 of PAR1 2, its LIB2 one back)
    CHECK(mixed.count() == 3);
    options.chains = 1;
    options.starts = {0ull};
    CHECK_THROWS(run_mcmc(mixed, options, 1));
    options.starts = {1ull};
    const Mcmc at_one = run_mcmc(mixed, options, 1);
    CHECK(at_one.chains[0].start == 1);
    for (const State& state : at_one.chains[0].states) CHECK(state.indices == std::vector<long>({1, 0}));
}

void test_the_joint_moves_cross_the_slabs() {
    // Of two libraries held equal by LIB1_PAR1 == LIB2_PAR1, a proposal to one library alone is
    // refused by the equality, and a chain is a prisoner of the slab of the values its start has.
    // The joint move proposes the tied libraries together: the chain crosses the slabs, and, of
    // slabs that fit alike, takes about the same number of draws of each.
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0};
    auto of_par = [&](double p1, double tone) {
        Library lib;
        lib.path = "made";
        lib.nchan = 4;
        lib.ntpl = 4;
        lib.npar = 2;   // P1: the parameter the equality ties; P2: one free, that the slabs are more than one template wide of
        lib.x = x;
        const std::vector<std::vector<double>> rows = {
            {3.0 + tone, 1.0 + tone, 3.0 + tone, 1.0 + tone},  // P1 = 3, P2 = 1
            {3.0 + tone, 2.0 + tone, 3.0 + tone, 2.0 + tone},  // P1 = 3, P2 = 2
            {1.0 + tone, 3.0 + tone, 1.0 + tone, 3.0 + tone},  // P1 = 1, P2 = 1
            {1.0 + tone, 4.0 + tone, 1.0 + tone, 4.0 + tone},  // P1 = 1, P2 = 2
        };
        for (const auto& row : rows) lib.values.insert(lib.values.end(), row.begin(), row.end());
        lib.params = {p1, 1.0, p1, 2.0, p1 == 3.0 ? 1.0 : 3.0, 1.0, p1 == 3.0 ? 1.0 : 3.0, 2.0};
        lib.param_text.assign(8, "");   // ntpl * npar
        lib.par_name = {"P1", "P2"};
        lib.npar_values = {2, 2};
        finish_library(lib, "made");
        return lib;
    };
    Observation obs;
    obs.x = x;
    obs.y.assign(4, 2.0);
    obs.yerr.assign(4, 1.0);
    const std::vector<std::string> constraints = {"LIB1_PAR1 == LIB2_PAR1"};
    const Model model({of_par(3.0, 0.0), of_par(1.0, 0.5)}, obs, 1.0, {}, constraints);
    CHECK(model.own_constraints().tied_parameter_pairs().size() == 1);
    McmcOptions options;
    options.seed = 17u;
    options.chains = 1;
    options.burn_in = 500;
    options.draws = 2000;
    options.starts = {0ull};  // the pair (0, 0), of the slab P1 = 3
    options.starts = {2ull};  // the pair (0, 2): P1 = 3 in both libraries
    const Mcmc found = run_mcmc(model, options, 1);
    CHECK(found.chains[0].start == 2);
    std::map<long, long> of_slab;
    for (const State& state : found.chains[0].states) ++of_slab[state.indices[0] < 2 ? 0 : 1];
    CHECK(of_slab.size() == 2);  // the chain crossed the slab it started in
    const double share = double(of_slab[0]) / double(found.chains[0].states.size());
    CHECK(share > 0.2 && share < 0.8);  // the two slabs fit alike: about the same number of draws
}

}  // namespace

void run_tests() {
    test_against_the_enumeration();
    test_the_same_whatever_the_threads();
    test_the_constraints();
    test_two_modes();
    test_clusters();
    test_refused();
    test_the_joint_moves_cross_the_slabs();
    test_the_starts_of_the_chains();
    std::printf("test_mcmc: all checks done\n");
}

TEST_MAIN()
