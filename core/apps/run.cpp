#include "run.hpp"

#include <nlohmann/json.hpp>

#include "legacy_table.hpp"

#include "michi2/enumerate.hpp"

#include "michi2/mcmc.hpp"

#include "michi2/model.hpp"

#include "michi2/nested.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <thread>

namespace michi2 {
namespace app {
namespace {

using nlohmann::json;
using Clock = std::chrono::steady_clock;

// The combinations whose chi2 is kept for the drawing of the posterior and the search of the local minima:
// a float of 4 bytes a combination. Two GiB of them: a space of combinations up to 536 870 912. Over one
// so wide, no posterior is drawn and the tables of the parameters are empty -- the best fit and the
// evidence still are written --, for the array of the chi2 alone would take more than the budget.
constexpr unsigned long long KEPT_FOR_SAMPLES = (2ull * 1024 * 1024 * 1024) / sizeof(float);

double seconds_between(Clock::time_point from, Clock::time_point to) { return std::chrono::duration<double>(to - from).count(); }

[[noreturn]] void usage(const std::string& message = {}) {
    if (!message.empty()) std::cerr << "michi2-core: " << message << '\n';
    std::cerr <<
        "Usage:\n"
        "  michi2-core run --spec FILE [--threads N] [--out DIR] [--progress SECONDS]\n"
        "    Fit by a run specification (JSON): the observation, the libraries,\n"
        "    the constraints, the solver. What is found is written into the\n"
        "    directory of the run: spec.json, bestfit.json, posterior.json,\n"
        "    samples.json and samples.bin, evidence.json, diagnostics.json, and\n"
        "    the table of michi2 v05 when asked for.\n"
        "    --threads and --out are those of the specification, overdone.\n"
        "    --progress SECONDS: how far the solver is, a line on stderr at most every\n"
        "    so many seconds (michi2 fit reads them); 0, the default, says nothing.\n";
    std::exit(2);
}

// ---------------------------------------------------------------------------
// The specification
// ---------------------------------------------------------------------------

/// An object of the specification. What is in it that is not known is
/// refused, and so is what is of another kind than it should be.
class Object {
public:
    Object(const json& value, std::string where) : value_(value), where_(std::move(where)) {
        if (!value.is_object()) fail("is not an object");
    }
    [[noreturn]] void fail(const std::string& what) const { throw Error(where_ + " " + what); }

    /// Nothing in the object but these.
    void only(std::initializer_list<const char*> keys) const {
        for (auto it = value_.begin(); it != value_.end(); ++it) {
            bool known = false;
            for (const char* key : keys) known = known || it.key() == key;
            if (!known) fail("has \"" + it.key() + "\", which is not known");
        }
    }
    bool has(const char* key) const { return value_.contains(key); }

    /// A text; `fallback` null: it has to be there.
    std::string text(const char* key, const char* fallback) const {
        const auto it = value_.find(key);
        if (it == value_.end()) {
            if (fallback == nullptr) fail("has no \"" + std::string(key) + '"');
            return fallback;
        }
        if (!it->is_string()) fail(std::string(key) + " is not a text");
        return it->get<std::string>();
    }
    /// A whole number; `fallback` null: it has to be there.
    long integer(const char* key, const long* fallback) const {
        const auto it = value_.find(key);
        if (it == value_.end()) {
            if (fallback == nullptr) fail("has no \"" + std::string(key) + '"');
            return *fallback;
        }
        if (!it->is_number_integer()) fail(std::string(key) + " is not a whole number");
        return it->get<long>();
    }
    /// A number; `fallback` null: it has to be there.
    double real(const char* key, const double* fallback) const {
        const auto it = value_.find(key);
        if (it == value_.end()) {
            if (fallback == nullptr) fail("has no \"" + std::string(key) + '"');
            return *fallback;
        }
        if (!it->is_number()) fail(std::string(key) + " is not a number");
        return it->get<double>();
    }
    bool flag(const char* key, bool fallback) const {
        const auto it = value_.find(key);
        if (it == value_.end()) return fallback;
        if (!it->is_boolean()) fail(std::string(key) + " is not true or false");
        return it->get<bool>();
    }
    const json& value() const { return value_; }

private:
    const json& value_;
    std::string where_;
};

struct Spec {
    json document;                         // as the file had it
    std::string path;                      // the file
    std::string name = "run";              // run.name
    std::string output_dir;                // run.output_dir; empty: "run_<name>"
    uint64_t seed = 1;                     // run.seed
    long threads = 0;                      // run.threads; 0: every thread there is
    std::string obs_file;                  // observation.file
    std::string filter_file;               // observation.filters
    double stretch = 1.0;                  // observed x -> the frame of the libraries
    bool has_redshift = false;
    double redshift = 0.0;
    struct Component {
        std::string name, library;
    };
    std::vector<Component> components;
    std::vector<std::string> constraints;
    std::string solver = "auto";
    double budget = 60.0;                  // solver.budget_seconds
    bool evidence = false;                 // solver.evidence
    struct {
        long samples = 10000, minima = 50;
        bool keep_states = false;
    } enumerate;
    McmcOptions mcmc;
    NestedOptions nested;
    struct {
        bool marginal = false;            // coefficients.mode: the coefficients are integrated out
        std::vector<double> prior_max;    // coefficients.prior_max: of the coefficient of every component, in their order
    } coefficients;
    bool legacy = false;                   // outputs.legacy_compat
};

Spec read_spec(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw Error("cannot read " + path);
    Spec spec;
    spec.path = path;
    try {
        spec.document = json::parse(stream);
    } catch (const json::exception& error) {
        throw Error(path + " is not JSON: " + error.what());
    }
    Object root(spec.document, path);
    root.only({"michifmt", "version", "run", "observation", "components", "constraints", "coefficients", "solver", "outputs"});
    if (root.text("michifmt", nullptr) != "MICHI2-RUN") root.fail("michifmt is not \"MICHI2-RUN\": this is not a run specification of michi2");
    const long* none = nullptr;
    if (root.integer("version", none) != 1) root.fail("version is not 1: this reads version 1 only");

    if (root.has("run")) {
        Object run(root.value().at("run"), path + ": run");
        run.only({"name", "output_dir", "seed", "threads"});
        spec.name = run.text("name", "run");
        spec.output_dir = run.text("output_dir", "");
        static const long first = 1;
        const long seed = run.integer("seed", &first);
        if (seed < 0 || seed > 4294967295L) run.fail("seed is 0 up to 4294967295");
        spec.seed = uint64_t(seed);
        static const long all_threads = 0;
        spec.threads = run.integer("threads", &all_threads);
        if (spec.threads < 0) run.fail("threads is 0 (every thread there is) or more");
    }

    Object observation(root.value().at("observation"), path + ": observation");
    observation.only({"file", "redshift", "stretch", "filters"});
    spec.obs_file = observation.text("file", nullptr);
    spec.filter_file = observation.text("filters", "");
    spec.has_redshift = observation.has("redshift");
    if (spec.has_redshift) {
        spec.redshift = observation.real("redshift", nullptr);
        if (!(spec.redshift > -1.0)) observation.fail("redshift is above -1");
    }
    static const double from_redshift = -1.0, one = 1.0;
    const double stretch = observation.real("stretch", spec.has_redshift ? &from_redshift : &one);
    spec.stretch = stretch == from_redshift ? 1.0 / (1.0 + spec.redshift) : stretch;
    if (!(spec.stretch > 0.0)) observation.fail("stretch is above 0");

    const json& components = root.value().at("components");
    if (!components.is_array() || components.empty()) root.fail("components is a list of at least one {name, library}");
    for (size_t i = 0; i < components.size(); ++i) {
        Object component(components[i], path + ": component " + std::to_string(i + 1));
        component.only({"name", "library"});
        const std::string number = std::to_string(i + 1);
        Spec::Component read;
        read.name = component.text("name", ("component " + number).c_str());
        read.library = component.text("library", nullptr);
        for (const Spec::Component& had : spec.components) {
            if (had.name == read.name) component.fail("has the name of another one: \"" + read.name + '"');
        }
        spec.components.push_back(read);
    }

    if (root.has("constraints")) {
        const json& constraints = root.value().at("constraints");
        if (!constraints.is_array()) root.fail("constraints is a list of texts");
        for (const json& expression : constraints) {
            if (!expression.is_string()) root.fail("constraints has something that is not a text");
            spec.constraints.push_back(expression.get<std::string>());
        }
    }

    if (root.has("coefficients")) {
        Object coefficients(root.value().at("coefficients"), path + ": coefficients");
        coefficients.only({"non_negative", "mode", "prior_max"});
        if (!coefficients.flag("non_negative", true)) {
            throw Error(path + " coefficients: non_negative false is not made yet -- the coefficients are 0 or more (the physical ones are)");
        }
        const std::string mode = coefficients.text("mode", "profile");
        if (mode == "marginal") {
            // the coefficients are integrated out over a flat prior: its upper limit is needed for every component
            // (of a component whose norm is tied to another it is not used)
            spec.coefficients.marginal = true;
            if (!coefficients.has("prior_max")) coefficients.fail("with the mode marginal it needs prior_max: the upper limit of the flat prior of the coefficient of every component");
            const json& limits = coefficients.value().at("prior_max");
            if (!limits.is_array() || limits.size() != spec.components.size()) {
                coefficients.fail("prior_max is a list of one number for every component, in the order of the components");
            }
            for (size_t i = 0; i < limits.size(); ++i) {
                const json& limit = limits[i];
                if (!limit.is_number() || !(limit.get<double>() > 0.0)) coefficients.fail("prior_max has a number that is not above 0 for component " + spec.components[i].name);
                spec.coefficients.prior_max.push_back(limit.get<double>());
            }
        } else if (mode == "profile") {
            if (coefficients.has("prior_max")) coefficients.fail("prior_max goes with the mode marginal: with the profile there is no prior on the coefficients");
        } else {
            coefficients.fail("the mode \"" + mode + "\" is not one of profile, marginal");
        }
    }

    if (root.has("solver")) {
        Object solver(root.value().at("solver"), path + ": solver");
        solver.only({"type", "budget_seconds", "evidence", "enumerate", "mcmc", "nested"});
        spec.solver = solver.text("type", "auto");
        if (spec.solver != "auto" && spec.solver != "enumerate" && spec.solver != "mcmc" && spec.solver != "nested") {
            solver.fail("type \"" + spec.solver + "\" is not one of auto, enumerate, mcmc, nested");
        }
        static const double sixty = 60.0;
        spec.budget = solver.real("budget_seconds", &sixty);
        if (!(spec.budget > 0.0)) solver.fail("budget_seconds is above 0");
        spec.evidence = solver.flag("evidence", false);
        if (solver.has("enumerate")) {
            Object enumerate(solver.value().at("enumerate"), path + ": solver.enumerate");
            enumerate.only({"samples", "minima", "keep_states"});
            static const long ten_thousand = 10000, fifty = 50;
            spec.enumerate.samples = enumerate.integer("samples", &ten_thousand);
            spec.enumerate.minima = enumerate.integer("minima", &fifty);
            spec.enumerate.keep_states = enumerate.flag("keep_states", false);
            if (spec.enumerate.samples < 0 || spec.enumerate.minima < 0) enumerate.fail("samples and minima are 0 or more");
        }
        if (solver.has("mcmc")) {
            Object mcmc(solver.value().at("mcmc"), path + ": solver.mcmc");
            mcmc.only({"chains", "burn_in", "draws", "thin", "jump", "target", "rhat_max", "ess_min", "start_combinations"});
            McmcOptions& options = spec.mcmc;
            static const long chains = 4, burn_in = 2000, draws = 10000, thin = 1;
            static const double jump = 0.1, target = 0.3, rhat_max = 1.01;
            options.chains = size_t(mcmc.integer("chains", &chains));
            options.burn_in = mcmc.integer("burn_in", &burn_in);
            options.draws = mcmc.integer("draws", &draws);
            options.thin = mcmc.integer("thin", &thin);
            options.jump = mcmc.real("jump", &jump);
            options.target = mcmc.real("target", &target);
            options.rhat_max = mcmc.real("rhat_max", &rhat_max);
            static const double ess_min = 100.0;
            options.ess_min = mcmc.real("ess_min", &ess_min);
            if (options.chains == 0 || options.burn_in < 0 || options.draws < 1 || options.thin < 1) mcmc.fail("chains, draws and thin are 1 or more, and the burn-in 0 or more");
            if (!(options.jump >= 0.0 && options.jump < 1.0)) mcmc.fail("jump is 0 up to less than 1");
            if (!(options.target > 0.0 && options.target < 1.0)) mcmc.fail("target is above 0 and below 1");
            if (!(options.rhat_max > 1.0)) mcmc.fail("rhat_max is above 1");
            if (!(options.ess_min > 0.0)) mcmc.fail("ess_min is above 0");
            if (mcmc.has("start_combinations")) {
                const json& given = mcmc.value().at("start_combinations");
                if (!given.is_array()) mcmc.fail("start_combinations is a list of the numbers of the combinations the chains start from");
                for (const auto& one : given) {
                    if (!one.is_number_unsigned()) mcmc.fail("start_combinations: the number of a combination, 0 or more, not " + one.dump());
                    options.starts.push_back(one.get<unsigned long long>());
                }
                if (options.starts.size() > options.chains) mcmc.fail("start_combinations: no more of them than the chains (" + std::to_string(options.chains) + ")");
            }
        }
        if (solver.has("nested")) {
            Object nested(solver.value().at("nested"), path + ": solver.nested");
            nested.only({"live_points", "runs", "samples", "tolerance", "steps"});
            NestedOptions& options = spec.nested;
            static const long live = 1000, runs = 4, samples = 10000, steps = 2;
            static const double tolerance = 0.0;
            options.live = nested.integer("live_points", &live);
            options.runs = nested.integer("runs", &runs);
            options.samples = nested.integer("samples", &samples);
            options.tolerance = nested.real("tolerance", &tolerance);
            options.steps = nested.integer("steps", &steps);
            if (options.live < 2 || options.runs < 1 || options.samples < 0 || options.steps < 1) nested.fail("live_points are 2 or more, runs and steps 1 or more, samples 0 or more");
            if (!(options.tolerance >= 0.0)) nested.fail("tolerance is 0 or more");
        }
    }

    if (root.has("outputs")) {
        Object outputs(root.value().at("outputs"), path + ": outputs");
        outputs.only({"legacy_compat"});
        spec.legacy = outputs.flag("legacy_compat", false);
    }
    return spec;
}

// ---------------------------------------------------------------------------
// What the solver chose, and what it found
// ---------------------------------------------------------------------------

/// How long a combination takes, and so whether every one of them can be gone through.
struct Probe {
    bool numbered = true;                       // false: there are more than can be numbered
    unsigned long long total = 0;               // the combinations of the searched libraries
    double seconds_a_combination = 0.0;
    double estimated = INFINITY;                // the seconds the enumeration would take, on the threads
};

Probe probe(const Model& model, size_t threads) {
    Probe out;
    try {
        out.total = model.count();
    } catch (const Error&) {
        out.numbered = false;
        return out;
    }
    // combinations spread over the whole range: up to 256 of them
    const size_t probes = size_t(std::min<unsigned long long>(out.total, 256));
    const Evaluator evaluator(model);
    State state;
    std::vector<long> searched;
    const Clock::time_point began = Clock::now();
    for (size_t i = 0; i < probes; ++i) {
        unsigned long long number = static_cast<unsigned long long>((double(i) + 0.5) / double(probes) * double(out.total));
        if (number >= out.total) number = out.total - 1;
        model.decode(number, searched);
        evaluator.evaluate(searched, state, false);  // with the coefficients integrated out: the bound of the weight, which is the cheap part
    }
    out.seconds_a_combination = seconds_between(began, Clock::now()) / double(probes);
    out.estimated = out.seconds_a_combination * double(out.total) / double(threads);
    return out;
}

/// What a solver found, put the same way for all three.
struct Result {
    std::string solver;
    /// Of every component, of every one of its templates: the posterior; the lowest chi2 the weights are of (the lowest chi2 with
    /// a >= 0, or with the coefficients integrated out the least -2 ln of the weight); and the profile's lowest chi2 (the same
    /// as the other one unless the coefficients are integrated out).
    std::vector<std::vector<double>> posterior, lowest, lowest_profile;
    bool marginal = false;                                 // the coefficients are integrated out
    Integration coefficients;                              // what was done about them
    State best;
    unsigned long long best_number = 0;
    std::vector<State> states;         // the draws from the posterior, or every combination that is fitted
    std::vector<double> weight;        // of each: 1 over how many there are, or the posterior
    std::vector<long> chain;           // of each: the chain or the run it came from
    bool has_evidence = false;
    double log_z = NAN, log_z_error = NAN, information = NAN;
    double log_allowed = 0.0, log_allowed_error = 0.0;  // the share of the combinations the constraints allow, as a logarithm
    json detail;                       // what the solver says of itself
};

/// The number of a combination, as the model numbers the combinations of the searched libraries.
unsigned long long number_of(const Model& model, const State& state) {
    std::vector<long> searched(model.searched().size());
    for (size_t k = 0; k < searched.size(); ++k) searched[k] = state.indices[model.searched()[k]];
    return model.encode(searched);
}

Result solve_enumerate(const Model& model, const Spec& spec, size_t threads, double floor = NAN, Progress* progress = nullptr) {
    const Enumeration found = enumerate(model, threads, size_t(spec.enumerate.samples), spec.seed, size_t(spec.enumerate.minima), KEPT_FOR_SAMPLES,
                                        spec.enumerate.keep_states, floor, progress);
    if (found.fitted == 0 || !std::isfinite(found.log_sum)) {  // (with the coefficients integrated out, every combination can be worth nothing)
        throw Error("no combination of the templates is allowed by the constraints, or none is worth anything: nothing to fit");
    }
    Result out;
    out.solver = "enumerate";
    out.marginal = model.marginal();
    out.coefficients = found.coefficients;
    out.posterior.resize(model.nlib());
    out.lowest = found.lowest_at;
    out.lowest_profile = found.lowest_profile_at;
    for (size_t j = 0; j < model.nlib(); ++j) {
        for (size_t t = 0; t < size_t(model.libraries()[j].ntpl); ++t) out.posterior[j].push_back(std::exp(found.log_sum_at[j][t] - found.log_sum));
    }
    out.best = found.best;
    out.best_number = found.best_at;
    if (spec.enumerate.keep_states) {
        out.states = found.states;
        for (const State& state : out.states) {
            // a combination that was not integrated out counts as nothing
            out.weight.push_back(state.integrated ? std::exp(-0.5 * state.chi2 - found.log_sum) : 0.0);
        }
    } else {
        out.states = found.sample;
        out.weight.assign(out.states.size(), out.states.empty() ? 0.0 : 1.0 / double(out.states.size()));
    }
    out.chain.assign(out.states.size(), 0);
    out.has_evidence = true;
    out.log_z = found.log_sum - std::log(double(found.fitted));  // the prior is the same for every combination that is allowed
    out.log_z_error = 0.0;
    out.information = found.information;
    out.log_allowed = found.total == 0 || found.fitted == found.total ? 0.0 : std::log(double(found.fitted) / double(found.total));
    out.detail = {
        {"combinations", found.total}, {"fitted", found.fitted}, {"outside", found.outside}, {"rejected", found.rejected}, {"failed", found.failed},
        {"minima_searched", found.minima_searched}, {"local_minima", found.minima_total},
        {"not_integrated", found.not_integrated}, {"floor", std::isfinite(found.floor) ? json(found.floor) : json(nullptr)},
        {"samples", spec.enumerate.keep_states ? "every combination that is fitted" : "draws of one weight from the posterior, by systematic resampling"},
        {"threads", threads},
    };
    json minima = json::array();
    for (size_t i = 0; i < found.minima.size(); ++i) {
        minima.push_back({{"chi2", found.minima[i].chi2}, {"number", number_of(model, found.minima[i])}, {"plateau", found.minima_plateau[i]},
                          {"indices", found.minima[i].indices}});
    }
    out.detail["minima"] = minima;
    return out;
}

/// What the convergence of a quantity is, for JSON.
json convergence_of(const Convergence& found) {
    return {
        {"rhat", std::isfinite(found.rhat) ? json(found.rhat) : json(nullptr)},  // nothing to say: null
        {"rhat_infinite", std::isinf(found.rhat)},  // every chain on a value of its own: they do not agree at all
        {"ess", std::isfinite(found.ess) ? json(found.ess) : json(nullptr)},
        {"ess_tail", std::isfinite(found.ess_tail) ? json(found.ess_tail) : json(nullptr)},
        {"mean", std::isfinite(found.mean) ? json(found.mean) : json(nullptr)},
        {"sd", std::isfinite(found.sd) ? json(found.sd) : json(nullptr)},
        {"constant", found.constant},
    };
}

Result solve_mcmc(const Model& model, const Spec& spec, size_t threads, Progress* progress = nullptr) {
    McmcOptions options = spec.mcmc;
    options.seed = spec.seed;
    const Mcmc found = run_mcmc(model, options, threads, progress);
    Result out;
    out.solver = "mcmc";
    out.marginal = model.marginal();
    out.coefficients = found.coefficients;
    out.posterior.assign(model.nlib(), std::vector<double>());
    out.lowest.assign(model.nlib(), std::vector<double>());
    out.lowest_profile.assign(model.nlib(), std::vector<double>());
    for (size_t j = 0; j < model.nlib(); ++j) {
        out.posterior[j].assign(size_t(model.libraries()[j].ntpl), 0.0);
        out.lowest[j].assign(size_t(model.libraries()[j].ntpl), INFINITY);
        out.lowest_profile[j].assign(size_t(model.libraries()[j].ntpl), INFINITY);
    }
    bool have_best = false;
    for (size_t c = 0; c < found.chains.size(); ++c) {
        for (const State& state : found.chains[c].states) {
            out.states.push_back(state);
            out.chain.push_back(long(c));
            if (!have_best || state.chi2 < out.best.chi2) {
                out.best = state;
                have_best = true;
            }
            for (size_t j = 0; j < model.nlib(); ++j) {
                const size_t t = size_t(state.indices[j]);
                out.posterior[j][t] += 1.0;
                out.lowest[j][t] = std::min(out.lowest[j][t], state.chi2);
                out.lowest_profile[j][t] = std::min(out.lowest_profile[j][t], state.profile_chi2);
            }
        }
    }
    const double draws = double(out.states.size());
    out.weight.assign(out.states.size(), draws > 0.0 ? 1.0 / draws : 0.0);
    for (std::vector<double>& component : out.posterior) {
        for (double& p : component) p /= draws;
    }
    out.best_number = out.states.empty() ? 0 : number_of(model, out.best);

    json chains = json::array();
    for (const Chain& chain : found.chains) {
        json step = json::array();
        for (double value : chain.step) step.push_back(value);
        chains.push_back({{"start", chain.start}, {"acceptance", chain.acceptance}, {"step", step}, {"evaluations", chain.evaluations},
                          {"not_allowed", chain.not_allowed}, {"kept", chain.states.size()}});
    }
    json index = json::array();
    for (size_t k = 0; k < found.index.size(); ++k) {
        index.push_back({{"component", spec.components[model.searched()[k]].name}, {"what", convergence_of(found.index[k])}});
    }
    json clusters = json::array();
    for (size_t g = 0; g < found.clusters.cluster.size(); ++g) {
        const Cluster& cluster = found.clusters.cluster[g];
        json share = json::array();
        for (const std::vector<double>& by_chain : found.share) share.push_back(by_chain[g]);
        clusters.push_back({{"log_mass", cluster.log_mass},  // the logarithm of the sum of exp(-chi2/2) over the cluster
                            {"mass", std::exp(cluster.log_mass - found.clusters.log_mass)},  // its share of what the chains saw
                            {"size", cluster.size}, {"best", cluster.best}, {"best_log_likelihood", cluster.best_log_weight},
                            {"share_by_chain", share}});
    }
    out.detail = {
        {"evaluations", found.evaluations}, {"chains", chains}, {"chi2", convergence_of(found.chi2)}, {"index", index},
        {"split", found.split}, {"converged", found.converged}, {"rhat_max", spec.mcmc.rhat_max}, {"ess_min", spec.mcmc.ess_min},
        {"clusters", clusters}, {"covered", found.clusters.covered}, {"threads", threads},
    };
    return out;
}

Result solve_nested(const Model& model, const Spec& spec, size_t threads, Progress* progress = nullptr) {
    NestedOptions options = spec.nested;
    options.seed = spec.seed;
    const Nested found = run_nested(model, options, threads, progress);
    if (!std::isfinite(found.log_z)) {  // (with the coefficients integrated out, every combination can be worth nothing)
        throw Error("no combination of the templates is allowed by the constraints, or none is worth anything: nothing to sample");
    }
    Result out;
    out.solver = "nested";
    out.marginal = model.marginal();
    out.coefficients = found.coefficients;
    out.posterior.assign(model.nlib(), std::vector<double>());
    out.lowest.assign(model.nlib(), std::vector<double>());
    out.lowest_profile.assign(model.nlib(), std::vector<double>());
    for (size_t j = 0; j < model.nlib(); ++j) {
        out.posterior[j].assign(size_t(model.libraries()[j].ntpl), 0.0);
        out.lowest[j].assign(size_t(model.libraries()[j].ntpl), INFINITY);
        out.lowest_profile[j].assign(size_t(model.libraries()[j].ntpl), INFINITY);
    }
    out.states = found.sample;
    const double draws = double(out.states.size());
    out.weight.assign(out.states.size(), draws > 0.0 ? 1.0 / draws : 0.0);
    // the draws of the runs, one after the other: the earlier ones got the odd ones
    std::vector<long> wanted(size_t(spec.nested.runs), spec.nested.samples / spec.nested.runs);
    for (long r = 0; r < spec.nested.samples % spec.nested.runs; ++r) ++wanted[size_t(r)];
    size_t at = 0;
    for (long r = 0; r < spec.nested.runs; ++r) {
        for (long i = 0; i < wanted[size_t(r)] && at < out.states.size(); ++i, ++at) out.chain.push_back(r);
    }
    for (const State& state : out.states) {
        for (size_t j = 0; j < model.nlib(); ++j) {
            const size_t t = size_t(state.indices[j]);
            out.posterior[j][t] += 1.0;
            out.lowest[j][t] = std::min(out.lowest[j][t], state.chi2);
            out.lowest_profile[j][t] = std::min(out.lowest_profile[j][t], state.profile_chi2);
        }
    }
    for (std::vector<double>& component : out.posterior) {
        for (double& p : component) p /= draws;
    }
    out.best = found.best;
    out.best_number = out.states.empty() ? 0 : number_of(model, out.best);
    out.has_evidence = true;
    out.log_z = found.log_z;
    out.log_z_error = found.log_z_error;
    out.information = found.information;
    out.log_allowed = found.log_allowed;
    out.log_allowed_error = found.log_allowed_error;
    out.detail = {
        {"evaluations", found.evaluations}, {"iterations", found.iterations}, {"stopped", found.stopped}, {"log_z_runs", found.log_z_runs},
        {"live_points", spec.nested.live}, {"runs", spec.nested.runs}, {"steps", spec.nested.steps}, {"tolerance", spec.nested.tolerance},
        {"threads", threads},
    };
    return out;
}

// ---------------------------------------------------------------------------
// The files
// ---------------------------------------------------------------------------

void write_json(const std::filesystem::path& path, const json& what) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw Error("cannot write " + path.string());
    out << what.dump(2) << '\n';
    out.close();
    if (!out) throw Error("cannot write " + path.string());
}

std::vector<std::string> library_files(const Spec& spec) {
    std::vector<std::string> files;
    for (const Spec::Component& component : spec.components) files.push_back(component.library);
    return files;
}

json component_of(const Model& model, const Spec& spec, size_t j, const State& state) {
    const std::vector<Parameter>& parameters = model.parameters(j);
    json values = json::array();
    for (const Parameter& parameter : parameters) {
        const size_t t = size_t(state.indices[j]);
        json value = {{"name", parameter.name}};
        if (!parameter.unit.empty()) value["unit"] = parameter.unit;
        if (parameter.text) {
            value["text"] = parameter.label[size_t(parameter.slot[t])];
            value["value"] = parameter.value[size_t(parameter.slot[t])];  // what michi2 v05 makes of the text
        } else {
            value["value"] = parameter.value[size_t(parameter.slot[t])];
        }
        values.push_back(value);
    }
    return {{"name", spec.components[j].name}, {"library", spec.components[j].library}, {"index", state.indices[j]},
            {"coefficient", state.a[j]}, {"parameters", values}};
}

json bestfit_of(const Model& model, const Spec& spec, const Result& result) {
    const State& best = result.best;
    const Observation& obs = model.observation();
    std::vector<const double*> columns;
    model.columns(best.indices, columns);
    const std::vector<double> made = model_of(columns, best.a, obs.x.size());
    json components = json::array();
    for (size_t j = 0; j < model.nlib(); ++j) components.push_back(component_of(model, spec, j, best));
    json x = json::array(), y = json::array(), error = json::array(), kind = json::array(), at = json::array(), residual = json::array();
    for (size_t i = 0; i < obs.x.size(); ++i) {
        x.push_back(obs.x[i]);
        y.push_back(obs.y[i]);
        error.push_back(obs.yerr[i]);
        const PointKind what = obs.kind.empty() ? PointKind::Detection : obs.kind[i];
        kind.push_back(what == PointKind::Detection ? "detection" : what == PointKind::UpperLimit ? "upper limit" : "ignored");
        at.push_back(made[i]);
        // (observed - model) / error: for an upper limit, how far below the limit the model is
        residual.push_back((obs.y[i] - made[i]) / obs.yerr[i]);
    }
    json out = {{"chi2", best.profile_chi2}, {"number", result.best_number}, {"solver", result.solver}, {"components", components},
                {"points", {{"x", x}, {"observed", y}, {"error", error}, {"kind", kind}, {"model", at}, {"residual", residual}}}};
    if (result.marginal) {
        // the best combination is the one of the largest weight, which need not be the one of the lowest profile chi2
        out["marginal"] = {{"log_weight", -0.5 * best.chi2},
                           {"in_doubt", best.in_doubt},
                           {"integrated", best.integrated},
                           {"note", "this is the combination of the largest weight, with the coefficients integrated out over the flat prior "
                                    "[0, prior_max]: the integral of exp(-chi2(a)/2) da over it, as its logarithm (less that of the prior's volume). "
                                    "chi2 and the coefficients are the profile's at this combination: the lowest chi2 with the coefficients 0 or more."}};
    }
    return out;
}

/// The quantile `q` of a parameter that has `values` with the probabilities `posterior`: where the
/// probabilities running up cross it, between one value and the next in proportion.
double quantile(const std::vector<double>& values, const std::vector<double>& posterior, double q) {
    double total = 0.0;
    for (double p : posterior) total += p;
    if (!(total > 0.0) || values.empty()) return NAN;
    double running = 0.0;
    for (size_t v = 0; v < values.size(); ++v) {
        const double before = running;
        running += posterior[v];
        if (running >= q * total) {
            if (posterior[v] <= 0.0 || v + 1 == values.size()) return values[v];
            return values[v] + (values[v + 1] - values[v]) * (q * total - before) / posterior[v];
        }
    }
    return values.back();
}

json posterior_of(const Model& model, const Spec& spec, const Result& result) {
    json components = json::array();
    for (size_t j = 0; j < model.nlib(); ++j) {
        const auto said = [](double value) { return std::isfinite(value) ? json(value) : json(nullptr); };
        // Of the combinations that have a template: the profile's lowest chi2 (min_chi2), and the least -2 ln of the weight over
        // the best weight (delta_from_best: what it costs, in chi2, to have the template). Null where there is none.
        json templates = json::array(), lowest = json::array(), delta = json::array();
        for (size_t t = 0; t < result.posterior[j].size(); ++t) {
            templates.push_back(result.posterior[j][t]);
            lowest.push_back(said(result.lowest_profile[j][t]));
            delta.push_back(std::isfinite(result.lowest[j][t]) ? json(result.lowest[j][t] - result.best.chi2) : json(nullptr));
        }
        json parameters = json::array();
        for (const Parameter& parameter : model.parameters(j)) {
            const size_t count = parameter.value.size();
            std::vector<double> over(count, 0.0), low(count, INFINITY), low_profile(count, INFINITY);
            for (size_t t = 0; t < result.posterior[j].size(); ++t) {
                const size_t v = size_t(parameter.slot[t]);
                over[v] += result.posterior[j][t];
                low[v] = std::min(low[v], result.lowest[j][t]);
                low_profile[v] = std::min(low_profile[v], result.lowest_profile[j][t]);
            }
            json values = json::array(), probability = json::array(), minimum = json::array(), from_best = json::array();
            for (size_t v = 0; v < count; ++v) {
                if (parameter.text) {
                    values.push_back(parameter.label[v]);
                } else {
                    values.push_back(parameter.value[v]);
                }
                probability.push_back(over[v]);
                minimum.push_back(said(low_profile[v]));
                from_best.push_back(std::isfinite(low[v]) ? json(low[v] - result.best.chi2) : json(nullptr));
            }
            json what = {{"name", parameter.name}, {"values", values}, {"posterior", probability}, {"min_chi2", minimum},
                         {"delta_from_best", from_best}};
            if (!parameter.unit.empty()) what["unit"] = parameter.unit;
            if (!parameter.text && count > 1) {
                json limits = json::object();
                for (const std::pair<const char*, double> asked : {std::pair<const char*, double>("0.025", 0.025), {"0.16", 0.16}, {"0.5", 0.5},
                                                                      {"0.84", 0.84}, {"0.975", 0.975}}) {
                    const double at = quantile(parameter.value, over, asked.second);
                    limits[asked.first] = std::isfinite(at) ? json(at) : json(nullptr);
                }
                what["quantiles"] = limits;  // of a parameter that is not a text and has more than one value; else nothing
            } else {
                what["quantiles"] = nullptr;
            }
            parameters.push_back(what);
        }
        components.push_back({{"name", spec.components[j].name}, {"templates", result.posterior[j].size()}, {"posterior", templates},
                              {"min_chi2", lowest}, {"delta_from_best", delta}, {"parameters", parameters}});
    }
    return {{"solver", result.solver},
            {"coefficients", result.marginal ? "integrated out over the flat prior [0, prior_max]" : "at their lowest chi2 with 0 or more (the profile)"},
            {"components", components}};
}

/// Four bytes, the least significant first; then eight.
void write_four(std::ostream& out, uint32_t value) {
    for (int shift = 0; shift < 32; shift += 8) out.put(char((value >> shift) & 0xffu));
}
void write_eight(std::ostream& out, uint64_t value) {
    for (int shift = 0; shift < 64; shift += 8) out.put(char((value >> shift) & 0xffu));
}
/// A double as the eight bytes that hold it.
uint64_t bits_of(double value) {
    uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    return bits;
}

/// The draws, and the file that says what they are.
json write_samples(const std::filesystem::path& out, const Model& model, const Result& result) {
    const size_t n = model.nlib();
    const std::filesystem::path file = out / "samples.bin";
    std::ofstream bin(file, std::ios::binary);
    if (!bin) throw Error("cannot write " + file.string());
    for (size_t i = 0; i < result.states.size(); ++i) {
        const State& state = result.states[i];
        for (size_t j = 0; j < n; ++j) write_four(bin, uint32_t(state.indices[j]));
        for (size_t j = 0; j < n; ++j) write_eight(bin, bits_of(state.a[j]));
        write_eight(bin, bits_of(state.chi2));
        write_eight(bin, bits_of(state.profile_chi2));
        write_eight(bin, bits_of(result.weight[i]));
        write_four(bin, uint32_t(result.chain[i]));
    }
    bin.close();
    if (!bin) throw Error("cannot write " + file.string());

    // the weights are all one and the same, or they are not
    bool weighted = false;
    for (size_t i = 1; i < result.weight.size(); ++i) {
        weighted = weighted || std::fabs(result.weight[i] - result.weight[0]) > 1e-12 * std::fabs(result.weight[0]);
    }
    long chains = 0;
    for (long chain : result.chain) chains = std::max(chains, chain + 1);
    std::string count = std::to_string(n);
    const std::string numpy = "np.dtype([('index', '<i4', (" + count + ",)), ('coefficient', '<f8', (" + count +
                              ",)), ('chi2', '<f8'), ('profile_chi2', '<f8'), ('weight', '<f8'), ('chain', '<i4')])";
    return {
        {"file", "samples.bin"},
        {"count", result.states.size()},
        {"solver", result.solver},
        {"format", "little-endian, one record after the other, nothing else in the file"},
        {"record_bytes", 8 * n + 8 * n + 8 + 8 + 8 + 4},
        {"fields",
         {{{"name", "index"}, {"type", "int32"}, {"count", n}, {"what", "the template of every component, from 0"}},
          {{"name", "coefficient"}, {"type", "float64"}, {"count", n}, {"what", "the normalisation coefficient of every component, at the lowest chi2 with 0 or more"}},
          {{"name", "chi2"}, {"type", "float64"}, {"count", 1},
           {"what", result.marginal ? "-2 ln of the weight of the combination: the likelihood with the coefficients integrated out, over the prior's volume"
                                    : "the lowest chi2 with the coefficients 0 or more"}},
          {{"name", "profile_chi2"}, {"type", "float64"}, {"count", 1}, {"what", "the lowest chi2 with the coefficients 0 or more (the same as chi2 unless they are integrated out)"}},
          {{"name", "weight"}, {"type", "float64"}, {"count", 1}, {"what", "the same for every record unless weighted is true; they add up to 1"}},
          {{"name", "chain"}, {"type", "int32"}, {"count", 1}, {"what", "the chain or the run the record came from"}}}},
        {"numpy_dtype", numpy},
        {"weighted", weighted},
        {"chains", chains},
    };
}

/// The table of michi2 v05 and the .info file next to it, from the combinations seen: each once, the lowest chi2 first.
void write_legacy(const std::filesystem::path& out, const Model& model, const Spec& spec, const Result& result) {
    const std::filesystem::path directory = out / "legacy";
    std::filesystem::create_directories(directory);
    std::set<std::vector<long>> seen;
    std::vector<const State*> rows;
    for (const State& state : result.states) {
        if (seen.insert(state.indices).second) rows.push_back(&state);
    }
    std::stable_sort(rows.begin(), rows.end(), [](const State* a, const State* b) { return a->profile_chi2 < b->profile_chi2; });  // the profile's chi2: what the table is of
    const std::filesystem::path file = directory / "fit.out";
    std::ofstream table(file, std::ios::binary);
    if (!table) throw Error("cannot write " + file.string());
    std::ofstream info(file.string() + ".info", std::ios::binary);
    if (!info) throw Error("cannot write " + file.string() + ".info");
    app::write_legacy_info(info, spec.obs_file, library_files(spec), "fit.out", spec.has_redshift, spec.redshift);
    app::write_legacy_header(table, model.libraries());
    for (const State* state : rows) {
        app::write_legacy_row(table, model.libraries(), static_cast<long long>(number_of(model, *state)), state->indices, state->a, state->profile_chi2);
    }
    table.close();
    info.close();
    if (!table || !info) throw Error("cannot write " + file.string());
}

json evidence_of(const Result& result) {
    json out = {{"solver", result.solver}};
    if (!result.has_evidence) {
        out["log_z"] = nullptr;
        out["note"] = "the chains give no evidence: go through every combination (enumerate), or use nested sampling";
        return out;
    }
    out["log_z"] = result.log_z;
    out["log_z_error"] = std::isfinite(result.log_z_error) ? json(result.log_z_error) : json(nullptr);
    out["information"] = std::isfinite(result.information) ? json(result.information) : json(nullptr);
    out["log_allowed"] = result.log_allowed;
    out["log_allowed_error"] = result.log_allowed_error;
    out["note"] = result.marginal
                       ? "the coefficients are integrated out over the flat prior [0, prior_max] (the likelihood of a combination is "
                         "the integral of exp(-chi2(a)/2) da over it, less the prior's volume), and the prior is the same for every combination "
                         "the constraints allow; with the prior over every combination, allowed or not, the evidence is log_z + log_allowed"
                       : "the likelihood is exp(-chi2/2), and the prior is the same for every combination the constraints allow; "
                         "with the prior over every combination, allowed or not, the evidence is log_z + log_allowed";
    if (result.detail.contains("log_z_runs")) out["log_z_runs"] = result.detail.at("log_z_runs");
    return out;
}

/// What was done about the coefficients of the combinations that were fitted.
json coefficients_of(const Spec& spec, const Result& result) {
    json out = {{"mode", result.marginal ? "marginal" : "profile"}};
    if (!result.marginal) return out;
    const Integration& found = result.coefficients;
    out["prior_max"] = spec.coefficients.prior_max;
    out["bounded"] = found.bounded;
    out["integrated"] = found.integrated;
    out["degenerate"] = found.degenerate;
    out["in_doubt"] = {{"0", found.in_doubt[0]}, {"1", found.in_doubt[1]}, {"2", found.in_doubt[2]}, {"3_or_more", found.in_doubt[3]}};
    out["note"] = "every combination comes as a bound of its weight first (bounded: so many evaluations, cheap), and the coefficients of "
                  "those that may matter are integrated out (integrated), by how many of them were within reach of the ends of the prior "
                  "(in_doubt: 0 and 1 a closed form, 2 a rule over one direction, more a Halton sequence); degenerate: the combinations "
                  "whose columns are a combination of each other, where the profile stood";
    return out;
}

json diagnostics_of(const Spec& spec, const Result& result, const json& choice, const json& seconds, size_t threads) {
    json out = {{"solver", result.solver}, {"asked_for", spec.solver}, {"choice", choice}, {"seconds", seconds}, {"threads", threads}, {"seed", spec.seed}};
    for (auto it = result.detail.begin(); it != result.detail.end(); ++it) out[it.key()] = it.value();
    out["coefficients"] = coefficients_of(spec, result);
    return out;
}

/// The specification as the core had it: as it was written, and with every file where it is.
json spec_of(const Spec& spec, const std::filesystem::path& out, size_t threads) {
    const auto where = [](const std::string& file) { return file.empty() ? json(nullptr) : json(std::filesystem::absolute(file).string()); };
    json libraries = json::array();
    for (const std::string& file : library_files(spec)) libraries.push_back(where(file));
    return {
        {"as_given", spec.document},
        {"resolved",
         {{"spec", where(spec.path)}, {"observation", where(spec.obs_file)}, {"filters", where(spec.filter_file)}, {"libraries", libraries},
          {"output_dir", out.string()}, {"threads", threads}}},
    };
}

}  // namespace

int run_command(const std::vector<std::string>& args) {
    std::string spec_file, out_given;
    long threads_given = -1;
    double progress_given = 0.0;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& arg = args[i];
        if (i + 1 >= args.size()) usage("missing value after " + arg);
        if (arg == "--spec") {
            spec_file = args[++i];
        } else if (arg == "--out") {
            out_given = args[++i];
        } else if (arg == "--progress") {
            try {
                size_t used = 0;
                progress_given = std::stod(args[++i], &used);
                if (used != args[i].size() || !(progress_given >= 0.0)) throw std::invalid_argument("");
            } catch (const std::exception&) {
                usage("--progress needs a number of seconds from 0 up");
            }
        } else if (arg == "--threads") {
            threads_given = 0;
            try {
                size_t used = 0;
                threads_given = std::stol(args[++i], &used);
                if (used != args[i].size() || threads_given < 0) throw std::invalid_argument("");
            } catch (const std::exception&) {
                usage("--threads needs a number from 0 up");
            }
        } else {
            usage("not an option of run: " + arg);
        }
    }
    if (spec_file.empty()) usage();

    const Clock::time_point began = Clock::now();
    const Spec had = read_spec(spec_file);
    Spec spec = had;
    if (!out_given.empty()) spec.output_dir = out_given;
    const std::filesystem::path out =
        std::filesystem::absolute(spec.output_dir.empty() ? "run_" + spec.name : spec.output_dir);
    const size_t threads =
        threads_given >= 0 ? size_t(threads_given) : spec.threads > 0 ? size_t(spec.threads) : size_t(std::max(1u, std::thread::hardware_concurrency()));
    spec.threads = long(threads);
    std::error_code failure;
    std::filesystem::create_directories(out, failure);
    if (failure && !std::filesystem::is_directory(out)) throw Error("cannot make the directory " + out.string() + ": " + failure.message());
    // what the core had, written first: it is there whatever comes of the fit
    write_json(out / "spec.json", spec_of(spec, out, threads));

    LoadedModel loaded = read_model(spec.obs_file, library_files(spec), spec.stretch, spec.filter_file, spec.constraints, spec.coefficients.prior_max);
    const Model& model = *loaded.model;
    // two constraints that assign one index or norm would leave the last only -- a tie lost without a word. v05 goes on; refused here
    if (model.has_constraints()) {
        const ConstraintSet constraints = model.own_constraints();
        const std::vector<ConstraintSet::Constraint>& parsed = constraints.constraints();
        const std::vector<std::string>& given = model.constraints();
        for (const std::pair<size_t, size_t>& pair : assigned_twice(constraints)) {
            const std::string what = parsed[pair.second].kind == ConstraintSet::Kind::IndexAssign ? "INDEX" : "NORM";
            throw Error("constraint \"" + given[pair.second] + "\" assigns LIB" + std::to_string(parsed[pair.second].lib + 1) + "_" + what +
                        ", which constraint \"" + given[pair.first] + "\" assigns too: the second would replace the first. "
                        "Assign a component in one constraint only (to fix one that is tied: a_INDEX = b_INDEX, then b_INDEX EQ 22).");
        }
    }
    const Clock::time_point loaded_at = Clock::now();

    // which solver: the one asked for, or by what the enumeration would cost
    std::string type = spec.solver;
    json choice = {{"asked_for", spec.solver}};
    double floor = NAN;  // for the enumeration with the coefficients integrated out: combinations below it are not integrated out
    if (type == "auto") {
        const Probe cost = probe(model, threads);
        bool affordable = cost.numbered && cost.estimated <= spec.budget;
        double estimated = cost.estimated;  // what the enumeration would take
        type = affordable ? "enumerate" : spec.evidence ? "nested" : "mcmc";
        choice["seconds_a_combination"] = cost.seconds_a_combination;
        choice["combinations"] = cost.numbered ? json(cost.total) : json(nullptr);
        choice["budget_seconds"] = spec.budget;
        choice["evidence"] = spec.evidence;
        if (model.marginal() && affordable) {
            // With the coefficients integrated out the cheap part is the bounds of every combination; what it costs on top to
            // integrate the ones that may matter is had from them: the bounds are gone through once here.
            const Bounds bounds = bound_weights(model, threads);
            Evaluator evaluator(model);
            State state;
            std::vector<long> searched;
            double had = NAN;
            model.decode(bounds.highest_at, searched);
            if (evaluator.evaluate(searched, state) == Outcome::Fitted) {
                floor = state.chi2 + 60.0;  // no combination is worth less than this one by e^60 or more, and anything
                had = state.chi2;
            }
            unsigned long long by[4] = {0, 0, 0, 0};
            bounds.above(floor, by);
            // what integrating a combination out takes, by how many of its coefficients are within reach of the ends of its prior:
            // nothing, nothing (a closed form), 20 microseconds (the rule over two), 10 milliseconds (the Halton sequence). A rule of thumb.
            static const double seconds_each[4] = {0.0, 0.0, 2e-5, 1e-2};
            double integrating = 0.0;
            json to_integrate = json::array(), assumed = json::array();
            for (size_t k = 0; k < 4; ++k) {
                integrating += seconds_each[k] * double(by[k]);
                to_integrate.push_back(by[k]);
                assumed.push_back(seconds_each[k]);
            }
            estimated = 2.0 * cost.estimated + integrating;  // the bounds once more in the enumeration, then the integrating
            choice["bounds"] = {{"seconds", bounds.seconds},
                                {"fitted", bounds.fitted},
                                {"degenerate", bounds.degenerate},
                                {"best_bound_chi2", std::isfinite(bounds.highest) ? json(bounds.highest) : json(nullptr)},
                                {"weight_chi2_of_it", std::isfinite(had) ? json(had) : json(nullptr)},
                                {"floor", std::isfinite(floor) ? json(floor) : json(nullptr)},
                                {"to_integrate", to_integrate},
                                {"assumed_seconds_a_combination", assumed},
                                {"integrating_seconds", integrating}};
            if (!(estimated <= spec.budget)) type = spec.evidence ? "nested" : "mcmc";
            affordable = estimated <= spec.budget;
        }
        choice["estimated_seconds"] = std::isfinite(estimated) ? json(estimated) : json(nullptr);
        choice["affordable"] = affordable;
    }
    choice["chosen"] = type;
    // The old plotting scripts make their tables of every row they are given:
    // with the exact enumeration, every combination that can be kept is.
    if (spec.legacy && type == "enumerate" && !spec.enumerate.keep_states) {
        try {
            if (model.count() <= 2000000ull) spec.enumerate.keep_states = true;
        } catch (const Error&) {  // more combinations than can be numbered: those drawn are what there is
        }
    }
    const Clock::time_point chosen_at = Clock::now();

    Result result;
    michi2::Progress progress(type, progress_given);  // said on stderr while the solver runs; nothing else depends on it
    if (type == "enumerate") {
        result = solve_enumerate(model, spec, threads, floor, &progress);
    } else if (type == "mcmc") {
        result = solve_mcmc(model, spec, threads, &progress);
    } else {
        result = solve_nested(model, spec, threads, &progress);
    }
    const Clock::time_point solved_at = Clock::now();

    write_json(out / "bestfit.json", bestfit_of(model, spec, result));
    write_json(out / "posterior.json", posterior_of(model, spec, result));
    write_json(out / "samples.json", write_samples(out, model, result));
    write_json(out / "evidence.json", evidence_of(result));
    if (spec.legacy) write_legacy(out, model, spec, result);
    const Clock::time_point written_at = Clock::now();
    const json seconds = {
        {"load", seconds_between(began, loaded_at)},
        {"choose", seconds_between(loaded_at, chosen_at)},
        {"solve", seconds_between(chosen_at, solved_at)},
        {"write", seconds_between(solved_at, written_at)},
        {"all", seconds_between(began, written_at)},
    };
    write_json(out / "diagnostics.json", diagnostics_of(spec, result, choice, seconds, threads));

    // a line for whoever waits: what was done, and the best there is
    std::cout << "michi2-core run: " << result.solver << " on " << threads << " thread(s), " << seconds["solve"] << " s; chi2 " << result.best.profile_chi2
              << " at";
    for (long index : result.best.indices) std::cout << ' ' << index;
    if (result.marginal) std::cout << " (weight " << -0.5 * result.best.chi2 << " as its logarithm, the coefficients integrated out)";
    std::cout << "; written to " << out.string() << '\n';
    return 0;
}

}  // namespace app
}  // namespace michi2
