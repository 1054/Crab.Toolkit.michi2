// michi2-core: the command-line program of the core.
//
//   michi2-core eval --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]
//                   [--filter FILE] [--constraint EXPR ...] [--solver nnls|lm]
//                   --states FILE [--out FILE] [--matrix FILE]
//   michi2-core legacy --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]
//                      [--filter FILE] [--constraint EXPR ...] [--sampling S]
//                      [--seed N] [--walkers W] [--threads N] --out FILE
//
// eval evaluates template combinations: for every row of the states file (one
// 0-based template index per library) it prints the indices, the chi-square
// and the normalisation coefficients, with 17 significant digits. With
// --matrix it also writes, for every state, the parameters of the templates
// and their values at the channels of the observation: what the least squares
// sees, for checks of it by other programs.
//
// legacy is the search of michi2 v05 and its fit, writing the table v05 wrote
// (--out) and the .info file next to it.

#include "michi2/michi2.hpp"
#include "michi2/turns.hpp"

#include <condition_variable>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <sstream>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

using namespace michi2;

namespace {

[[noreturn]] void usage(const std::string& message = {}) {
    if (!message.empty()) std::cerr << "michi2-core: " << message << '\n';
    std::cerr <<
        "Usage:\n"
        "  michi2-core eval --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]\n"
        "                  [--filter FILE] [--constraint EXPR ...] [--solver nnls|lm]\n"
        "                  --states FILE [--out FILE] [--matrix FILE]\n"
        "    Evaluate template combinations: for every row of the states file\n"
        "    (one 0-based template index per library, '#' starts a comment) print\n"
        "    the indices, the chi-square and the coefficients.\n"
        "    --constraint: a constraint in the syntax of michi2 v05 (repeatable).\n"
        "    --solver: nnls (the default) solves the least squares with a >= 0 and\n"
        "        gives tied coefficients the value of their constraint; lm is the\n"
        "        Levenberg-Marquardt fit of v05.\n"
        "    --matrix: also write the values of the templates at the channels, for\n"
        "        every state: a line '# state <row> <indices>', a line '# params'\n"
        "        with the parameters of the templates, then one line per channel\n"
        "        with the value of every library.\n"
        "    --filter: the list of filter curves of michi2 v05, one row per point\n"
        "        of the observation (its second column the file of the curve, none\n"
        "        where a point has none): the points are then synthetic photometry.\n"
        "        A list with another number of rows than the observation has\n"
        "        points is an error.\n"
        "\n"
        "  michi2-core legacy --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]\n"
        "                      [--filter FILE] [--constraint EXPR ...] [--sampling S]\n"
        "                      [--seed N] [--walkers W] [--threads N] --out FILE\n"
        "    The search of michi2 v05 and its fit (see eval, --solver lm): as many\n"
        "    trials as -sampling asks for, plus the one v05 always adds, out of all\n"
        "    the template combinations that pass the constraints. Writes the\n"
        "    table v05 wrote and the .info file next to it. --sampling is a\n"
        "    number of trials from 1 up and a fraction of the combinations below\n"
        "    (0.8 by default). The draws of the search come from a seeded\n"
        "    generator, so that a run can be repeated; v05 never seeded its own.\n"
        "    In a constraint expression the variable z is 1/(1+redshift), as in\n"
        "    v05.\n"
        "    --walkers: the search is made by this many walkers of their own, each\n"
        "        with its draws derived from the seed, taking turns (0, 1, ..., 0,\n"
        "        1, ...) on the pool so that no combination is taken twice; the rows\n"
        "        of the table are the trials in the order the walkers took them (1\n"
        "        by default, which is the single thread of v05). --threads: how\n"
        "        many threads fit the trials; it changes the time taken, not one\n"
        "        number of the output.\n";
    std::exit(2);
}

/// The options of a command, each with the values given to it.
using Options = std::map<std::string, std::vector<std::string>>;

Options parse_options(const std::vector<std::string>& args) {
    Options options;
    for (size_t i = 0; i < args.size(); ++i) {
        if (args[i].compare(0, 2, "--") != 0) usage("not an option: " + args[i]);
        if (i + 1 >= args.size()) usage("missing value after " + args[i]);
        options[args[i]].push_back(args[++i]);
    }
    return options;
}

/// The one value of an option, or `fallback` when it is not given.
std::string one(const Options& options, const std::string& name, const std::string& fallback = {}) {
    const auto found = options.find(name);
    if (found == options.end()) return fallback;
    if (found->second.size() != 1) usage(name + " is given more than once");
    return found->second.front();
}

std::vector<std::string> many(const Options& options, const std::string& name) {
    const auto found = options.find(name);
    return found == options.end() ? std::vector<std::string>() : found->second;
}

double number(const std::string& text, const std::string& what) {
    try {
        size_t used = 0;
        const double value = std::stod(text, &used);
        if (used == text.size()) return value;
    } catch (const std::exception&) {
    }
    usage(what + " needs a number, not \"" + text + "\"");
}

/// What both commands read: the observation, the libraries with their channels,
/// the constraints.
struct Problem {
    std::string obs_file;
    std::vector<std::string> lib_files;
    Observation obs;
    bool has_redshift = false;
    double redshift = 0.0;
    std::vector<Library> libraries;
    std::vector<std::vector<Channel>> channels;
    std::vector<std::unique_ptr<FilterCurve>> curves;  // keeps the filter curves in being
    std::vector<const FilterCurve*> filters;           // of every point of the observation; 0 where there is none
    std::vector<std::string> expressions;              // the constraints as given, for the threads that fit
    std::vector<size_t> npar;                          // parameters per library, for the same
    std::unique_ptr<ConstraintSet> constraints;
};

Problem read_problem(const Options& options) {
    Problem problem;
    problem.obs_file = one(options, "--obs");
    problem.lib_files = many(options, "--lib");
    if (problem.obs_file.empty() || problem.lib_files.empty()) usage();
    const std::string redshift = one(options, "--redshift");
    if (!redshift.empty()) {
        problem.redshift = number(redshift, "--redshift");
        problem.has_redshift = true;
    }
    const std::vector<std::string> expressions = many(options, "--constraint");
    const std::string filter_file = one(options, "--filter");

    problem.obs = read_observation(problem.obs_file);
    if (!filter_file.empty()) {
        const std::vector<std::string> files = read_filter_list(filter_file, problem.obs.x.size());
        problem.filters.assign(files.size(), nullptr);
        for (size_t k = 0; k < files.size(); ++k) {
            if (files[k].empty()) continue;
            problem.curves.push_back(std::make_unique<FilterCurve>(read_filter_curve(files[k])));
            problem.filters[k] = problem.curves.back().get();
        }
    }
    // v05 stretches the library to the observed frame by this factor, and the
    // constraint expressions see it as their variable z.
    const double stretch = problem.has_redshift ? 1.0 / (1.0 + problem.redshift) : 1.0;
    problem.expressions = expressions;
    for (const std::string& file : problem.lib_files) {
        problem.libraries.push_back(read_library(file));
        problem.npar.push_back(size_t(problem.libraries.back().npar));
        problem.channels.push_back(make_channels(problem.libraries.back(), problem.obs, stretch, problem.filters));
    }
    if (!expressions.empty()) {
        problem.constraints = std::make_unique<ConstraintSet>(ConstraintSet::parse(expressions, problem.libraries.size(), problem.npar));
        problem.constraints->state().z = stretch;
    }
    return problem;
}

/// The templates of a combination at the channels: what the fit sees.
void columns_of(const Problem& problem, const std::vector<long>& indices, std::vector<double>& storage,
                std::vector<const double*>& columns) {
    const size_t n = problem.libraries.size(), m = problem.obs.x.size();
    storage.resize(n * m);
    columns.resize(n);
    for (size_t j = 0; j < n; ++j) {
        const double* y = problem.libraries[j].row(indices[j]);
        for (size_t k = 0; k < m; ++k) storage[j * m + k] = channel_value(problem.channels[j][k], y);
        columns[j] = storage.data() + j * m;
    }
}

std::vector<std::string> split(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) tokens.push_back(token);
    return tokens;
}

int eval(const std::vector<std::string>& args) {
    const Options options = parse_options(args);
    const Problem problem = read_problem(options);
    const std::string states_file = one(options, "--states");
    if (states_file.empty()) usage();
    const std::string out_file = one(options, "--out"), matrix_file = one(options, "--matrix");
    const std::string solver = one(options, "--solver", "nnls");
    if (solver != "nnls" && solver != "lm") usage("--solver must be nnls or lm");
    const size_t n = problem.libraries.size(), m = problem.obs.x.size();

    std::ifstream states(states_file, std::ios::binary);
    if (!states) throw Error("cannot read " + states_file);
    std::ofstream out;
    if (!out_file.empty()) {
        out.open(out_file, std::ios::binary);
        if (!out) throw Error("cannot write " + out_file);
    }
    std::ostream& sink = out_file.empty() ? std::cout : out;
    sink << std::setprecision(17);
    std::ofstream matrix;
    if (!matrix_file.empty()) {
        matrix.open(matrix_file, std::ios::binary);
        if (!matrix) throw Error("cannot write " + matrix_file);
        matrix << std::setprecision(17);
    }
    sink << "#";
    for (size_t j = 0; j < n; ++j) sink << " i" << j + 1;
    sink << " chi2";
    for (size_t j = 0; j < n; ++j) sink << " a" << j + 1;
    sink << '\n';

    std::vector<double> storage;
    std::vector<const double*> columns;
    std::string line;
    long rows = 0;
    while (std::getline(states, line)) {
        const std::vector<std::string> tokens = split(line);
        if (tokens.empty() || tokens[0][0] == '#') continue;
        if (tokens.size() != n) throw Error(states_file + ": a row needs one index per library (" + std::to_string(n) + ")");
        std::vector<long> indices(n);
        for (size_t j = 0; j < n; ++j) {
            try {
                indices[j] = std::stol(tokens[j]);
            } catch (const std::exception&) {
                throw Error(states_file + ": not a template index: " + tokens[j]);
            }
            if (indices[j] < 0 || indices[j] >= problem.libraries[j].ntpl) {
                throw Error(states_file + ": template index out of range: " + tokens[j]);
            }
        }
        columns_of(problem, indices, storage, columns);
        if (problem.constraints && !set_state(*problem.constraints, problem.libraries, indices)) {
            throw Error(states_file + ": the row contradicts a constraint: " + line);
        }
        if (matrix.is_open()) {
            matrix << "# state " << rows;
            for (long index : indices) matrix << ' ' << index;
            matrix << '\n';
            matrix << "# params";
            for (size_t j = 0; j < n; ++j) {
                for (int k = 0; k < problem.libraries[j].npar; ++k) matrix << ' ' << problem.libraries[j].par(indices[j])[k];
            }
            matrix << '\n';
            for (size_t i = 0; i < m; ++i) {
                for (size_t j = 0; j < n; ++j) matrix << (j ? " " : "") << columns[j][i];
                matrix << '\n';
            }
        }
        std::vector<double> a;
        double chi2 = 0.0;
        if (solver == "lm") {
            const LegacySolution solution = solve_legacy_lm(columns, problem.obs.y, problem.obs.yerr, problem.constraints.get());
            a = solution.a;
            chi2 = solution.chi2;
        } else {
            const LinearSolution solution = problem.constraints ? solve_nnls(columns, problem.obs.y, problem.obs.yerr, *problem.constraints)
                                                                : solve_nnls(columns, problem.obs.y, problem.obs.yerr);
            a = solution.a;
            chi2 = solution.chi2;
        }
        for (const std::string& token : tokens) sink << ' ' << token;
        sink << ' ' << chi2;
        for (double value : a) sink << ' ' << value;
        sink << '\n';
        ++rows;
    }
    if (rows == 0) throw Error(states_file + ": no rows");
    return 0;
}

/// A fixed set of threads running what is given to them, in order.
class Workers {
public:
    explicit Workers(size_t count) {
        for (size_t i = 0; i < count; ++i) {
            threads_.emplace_back([this] {
                for (;;) {
                    std::function<void()> job;
                    {
                        std::unique_lock<std::mutex> lock(mutex_);
                        ready_.wait(lock, [this] { return stopping_ || !jobs_.empty(); });
                        if (jobs_.empty()) return;
                        job = std::move(jobs_.front());
                        jobs_.pop();
                    }
                    job();
                }
            });
        }
    }
    ~Workers() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stopping_ = true;
        }
        ready_.notify_all();
        for (std::thread& thread : threads_) thread.join();
    }
    template <typename Job>
    std::future<std::invoke_result_t<Job>> submit(Job job) {
        std::packaged_task<std::invoke_result_t<Job>()> task(std::move(job));
        std::future<std::invoke_result_t<Job>> result = task.get_future();
        {
            std::lock_guard<std::mutex> lock(mutex_);
            jobs_.emplace([task = std::make_shared<std::packaged_task<std::invoke_result_t<Job>()>>(std::move(task))] { (*task)(); });
        }
        ready_.notify_one();
        return result;
    }

private:
    std::vector<std::thread> threads_;
    std::queue<std::function<void()>> jobs_;
    std::mutex mutex_;
    std::condition_variable ready_;
    bool stopping_ = false;
};

/// The constraints as the thread that asks has them: a ConstraintSet is not
/// for sharing, so every thread that fits compiles its own.
ConstraintSet* constraints_of(const Problem& problem) {
    thread_local const Problem* owner = nullptr;
    thread_local std::unique_ptr<ConstraintSet> mine;
    if (owner != &problem) {
        owner = &problem;
        mine = problem.expressions.empty() ? nullptr : std::make_unique<ConstraintSet>(ConstraintSet::parse(problem.expressions, problem.npar.size(), problem.npar));
        if (mine) mine->state().z = problem.constraints->state().z;
    }
    return mine.get();
}

/// One trial: the combination and what the fit of v05 makes of it.
struct Trial {
    long long id = 0;
    std::vector<long> indices;
    LegacySolution solution;
};

/// Fit a combination on the thread calling (the trial without its solution).
Trial fit(const Problem& problem, Trial trial) {
    std::vector<double> storage;
    std::vector<const double*> columns;
    columns_of(problem, trial.indices, storage, columns);
    ConstraintSet* constraints = constraints_of(problem);
    if (constraints) {
        // The pool has seen to the conditions of v05 on indices and
        // parameters. A condition on a norm is not v05's to check anywhere,
        // so it is not checked here either.
        set_state(*constraints, problem.libraries, trial.indices);
        if (!constraints->satisfied(true)) throw Error("the search took a combination that fails a constraint");
    }
    trial.solution = solve_legacy_lm(columns, problem.obs.y, problem.obs.yerr, constraints);
    return trial;
}

int legacy(const std::vector<std::string>& args) {
    const Options options = parse_options(args);
    const Problem problem = read_problem(options);
    const std::string out_file = one(options, "--out");
    if (out_file.empty()) usage();
    const double sampling = number(one(options, "--sampling", "0.8"), "--sampling");
    const uint32_t seed = uint32_t(std::stoul(one(options, "--seed", "1")));
    const size_t walkers = size_t(std::stoul(one(options, "--walkers", "1"))), threads = size_t(std::stoul(one(options, "--threads", "1")));
    if (walkers == 0 || threads == 0) usage("--walkers and --threads need a number from 1 up");
    const size_t n = problem.libraries.size();

    // The walkers: the first makes the pool, the others share it. Each draws
    // from a generator of its own; the first has the seed itself, so that one
    // walker is the search of v05 on one thread.
    std::vector<std::unique_ptr<SeededRandom>> draws;
    std::vector<std::unique_ptr<LegacySearch>> search;
    for (size_t walker = 0; walker < walkers; ++walker) {
        draws.push_back(std::make_unique<SeededRandom>(uint32_t(seed + 0x9E3779B9u * uint32_t(walker))));
        search.push_back(walker == 0 ? std::make_unique<LegacySearch>(problem.libraries, problem.constraints.get(), *draws.back())
                                     : std::make_unique<LegacySearch>(*search.front(), *draws.back()));
    }
    // v05 always runs one trial more than -sampling asks for
    const long trials = LegacySearch::loops(sampling, search.front()->size()) + 1;

    std::ofstream out(out_file, std::ios::binary);
    if (!out) throw Error("cannot write " + out_file);
    std::ofstream info(out_file + ".info", std::ios::binary);
    if (!info) throw Error("cannot write " + out_file + ".info");
    info << "OBS = " << problem.obs_file << '\n';
    info << "NLIB = " << n << '\n';
    for (size_t j = 0; j < n; ++j) info << "LIB" << j + 1 << " = " << problem.lib_files[j] << '\n';
    info << "OUT = " << out_file << '\n';
    if (problem.has_redshift) info << "REDSHIFT = " << std::to_string(problem.redshift) << '\n';

    // the table of v05: the pool id, chi2, then per library the index of the
    // first row of the template and the coefficient, then the parameters
    out << "#" << std::setw(10) << "i0" << std::setw(15) << "chi2";
    for (size_t j = 0; j < n; ++j) out << std::setw(10) << "i" << j + 1 << std::setw(15) << "a" << j + 1;
    for (size_t j = 0; j < n; ++j) {
        for (const std::string& name : problem.libraries[j].par_name) out << std::setw(15) << name;
    }
    out << std::endl << "#" << std::endl;
    const auto write = [&](const Trial& trial) {
        out << std::setw(10 + 1) << trial.id << std::setw(15) << trial.solution.chi2;
        for (size_t j = 0; j < n; ++j) {
            out << std::setw(10) << trial.indices[j] * problem.libraries[j].nchan << std::setw(15) << trial.solution.a[j];
        }
        for (size_t j = 0; j < n; ++j) {
            const double* param = problem.libraries[j].par(trial.indices[j]);
            for (int k = 0; k < problem.libraries[j].npar; ++k) out << std::setw(15) << param[k];
        }
        out << std::endl;
    };

    // The walkers take turns, 0, 1, ..., a walker taking its next combination
    // only once its last trial is fitted (see take_turns): the trials are
    // made in one order whatever the threads do, and the output is the same
    // for any number of them.
    Workers workers(threads);
    const long rows = take_turns<Trial>(
        walkers, trials,
        [&](size_t walker, Trial& trial) { return search[walker]->next(trials, trial.id, trial.indices); },
        [&problem, &workers](Trial trial) { return workers.submit([&problem, trial] { return fit(problem, trial); }); },
        [&](size_t walker, const Trial& trial) { search[walker]->record(trial.solution.chi2); },
        [&](const Trial& trial) { write(trial); });
    if (rows == 0) throw Error("--sampling asks for no trial");
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) usage();
    const std::string command = argv[1];
    const std::vector<std::string> args(argv + 2, argv + argc);
    try {
        if (command == "eval") return eval(args);
        if (command == "legacy") return legacy(args);
        usage("unknown command " + command);
    } catch (const std::exception& error) {
        std::cerr << "michi2-core: " << error.what() << '\n';
        return 1;
    }
}
