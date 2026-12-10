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
//
//   michi2-core info --lib PATH
//   michi2-core lib convert --in FILE --out FILE [--precision float64|float32]
//   michi2-core lib check --lib PATH
//
// A library is read in any format the core knows (the ASCII format of v05,
// FITS, HDF5: the file says which), wherever --lib is taken. info says what
// one is; lib convert writes one in another format; lib check looks for
// what is wrong with one.

#include "michi2/michi2.hpp"
#include "michi2/turns.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <filesystem>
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
        "        number of the output.\n"
        "\n"
        "  michi2-core info --lib PATH\n"
        "    What the library is: its format, size, how long it took to read, its\n"
        "    channels, its parameters and their grid, the header it came with.\n"
        "\n"
        "  michi2-core lib convert --in FILE --out FILE [--precision float64|float32]\n"
        "    A library written in the format the end of --out asks for: .fits or\n"
        "    .fits.gz, .h5 or .hdf5, anything else the ASCII format of michi2 v05.\n"
        "    --precision is for the FITS and the HDF5 format: float64 (the\n"
        "    default) keeps every number to the last bit, float32 takes half the\n"
        "    room and is within 6e-8 of every value (what is below 1.2e-38 in\n"
        "    magnitude becomes 0; what is above 3.4e38 is refused). The file\n"
        "    written is read\n"
        "    back and compared before anything is said of it.\n"
        "\n"
        "  michi2-core lib check --lib PATH\n"
        "    Whether the library can be read, and what is wrong with it: NaN and\n"
        "    the like, a channel coordinate with a value twice, parameters that do\n"
        "    not follow their grid, a header that does not describe the data; rows\n"
        "    of one width, for the ASCII format. Ends with 1 when something is.\n";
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

// ---------------------------------------------------------------------------
// info and lib

/// The size of a file as text.
std::string size_text(uintmax_t bytes) {
    char text[48];
    if (bytes < 10000u) std::snprintf(text, sizeof text, "%llu bytes", static_cast<unsigned long long>(bytes));
    else if (bytes < 10000000u) std::snprintf(text, sizeof text, "%.0f kB", bytes / 1024.0);
    else std::snprintf(text, sizeof text, "%.1f MB", bytes / 1048576.0);
    return text;
}

/// The column `col` of a library: its name and, in brackets, its unit.
std::string column_text(const Library& lib, size_t col) {
    const std::string name = col < lib.column_name.size() ? lib.column_name[col] : std::string();
    const std::string unit = col < lib.column_unit.size() && lib.column_unit[col] != "---" ? lib.column_unit[col] : std::string();
    return (name.empty() ? "-" : name) + (unit.empty() ? "" : unit.front() == '[' ? " " + unit : " [" + unit + "]");
}

/// Whether the values climb all the way (1), fall all the way (-1), or do neither (0).
int direction(const std::vector<double>& values) {
    bool up = false, down = false;
    for (size_t i = 1; i < values.size(); ++i) {
        if (values[i - 1] < values[i]) up = true;
        if (values[i] < values[i - 1]) down = true;
    }
    return up == down ? 0 : (up ? 1 : -1);
}

/// The parameters of a library, one a line.
void print_parameters(const Library& lib, const char* indent) {
    for (int n = 0; n < lib.npar; ++n) {
        std::cout << indent << "parameter " << (n + 1) << ": " << lib.par_name[size_t(n)];
        if (!lib.par_unit[size_t(n)].empty() && lib.par_unit[size_t(n)] != "---") std::cout << " [" << lib.par_unit[size_t(n)] << "]";
        bool text = false;
        for (long t = 0; t < lib.ntpl && !text; ++t) text = !lib.text(t, n).empty();
        if (text) {
            // a parameter that is text: what the texts are
            std::vector<std::string> words;
            for (long t = 0; t < lib.ntpl; ++t) {
                if (std::find(words.begin(), words.end(), lib.text(t, n)) == words.end()) words.push_back(lib.text(t, n));
            }
            std::cout << ": text, " << words.size() << " of them:";
            for (size_t i = 0; i < words.size() && i < 6; ++i) std::cout << ' ' << words[i];
            if (words.size() > 6) std::cout << " ...";
        } else if (lib.npar_values[size_t(n)] > 1) {
            const std::vector<double>& grid = lib.par_values[size_t(n)];
            std::cout << ": " << grid.size() << " values on the grid, " << grid.front() << " to " << grid.back();
            if (direction(grid) == 0) std::cout << " (neither climbing nor falling)";
        } else {
            double smallest = NAN, largest = NAN;
            for (long t = 0; t < lib.ntpl; ++t) {
                const double value = lib.par(t)[n];
                if (std::isnan(value)) continue;
                smallest = std::isnan(smallest) ? value : std::min(smallest, value);
                largest = std::isnan(largest) ? value : std::max(largest, value);
            }
            if (std::isnan(smallest)) std::cout << ": NaN in every template";
            else std::cout << ": from " << smallest << " to " << largest << " over the templates (not on the grid)";
        }
        std::cout << '\n';
    }
}

int info(const std::vector<std::string>& args) {
    const Options options = parse_options(args);
    const std::string file = one(options, "--lib");
    if (file.empty()) usage();
    const auto started = std::chrono::steady_clock::now();
    const Library lib = read_library(file);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    std::ostringstream time;
    time << std::fixed << std::setprecision(3) << seconds;
    std::cout << file << ": " << library_format(file) << ", " << lib.ntpl << " templates x " << lib.nchan << " channels, " << lib.npar << " parameters, "
              << size_text(std::filesystem::file_size(file)) << ", read in " << time.str() << " s\n";
    bool climbing = true, falling = true;
    for (size_t i = 1; i < lib.x.size(); ++i) {
        climbing = climbing && lib.x[i - 1] < lib.x[i];
        falling = falling && lib.x[i] < lib.x[i - 1];
    }
    std::cout << "  channel: " << column_text(lib, 0) << ": " << lib.nchan << " values, " << lib.xmin << " to " << lib.xmax
              << (climbing || falling ? "" : " (not in order: the core puts them in order itself)") << '\n';
    if (lib.column_name.size() > 1 && !lib.column_name[1].empty()) std::cout << "  value:   " << column_text(lib, 1) << '\n';
    print_parameters(lib, "  ");
    if (lib.npar > 0) std::cout << "  (the first parameter varies fastest, the last slowest)\n";
    if (!lib.header_lines.empty()) {
        std::cout << "  header:\n";
        for (const std::string& line : lib.header_lines) std::cout << "    " << line << '\n';
    }
    return 0;
}

/// What differs between a library and the same read back, the first thing
/// found: "" when nothing does. To the bit with float64; with float32 within
/// 6e-8 (relative), and the number float32 makes of it where it is too small
/// for that (below 1.2e-38), 0 as a rule.
std::string difference(const Library& written, const Library& read, Precision precision) {
    const auto same = [precision](double a, double b) {
        if (std::isnan(a) || std::isnan(b)) return std::isnan(a) && std::isnan(b);
        return a == b || (precision == Precision::Float32 && (std::fabs(b - a) <= 6e-8 * std::fabs(a) || float(a) == float(b)));
    };
    const auto first_difference = [&](const std::vector<double>& a, const std::vector<double>& b, const char* what) -> std::string {
        if (a.size() != b.size()) return std::string(what) + " are not as many";
        for (size_t i = 0; i < a.size(); ++i) {
            if (!same(a[i], b[i])) {
                return std::string(what) + " number " + std::to_string(i) + ": " + std::to_string(a[i]) + " written, " + std::to_string(b[i]) + " read";
            }
        }
        return {};
    };
    if (written.ntpl != read.ntpl || written.nchan != read.nchan || written.npar != read.npar) return "the shape of the library";
    std::string differs = first_difference(written.x, read.x, "the channel coordinate's");
    if (differs.empty()) differs = first_difference(written.values, read.values, "the values of the templates'");
    if (differs.empty()) differs = first_difference(written.params, read.params, "the parameters'");
    if (differs.empty() && written.param_text != read.param_text) differs = "the texts of the parameters";
    if (differs.empty() && written.par_name != read.par_name) differs = "the names of the parameters";
    if (differs.empty() && written.header_lines != read.header_lines) differs = "the header";
    return differs;
}

int lib_convert(const Options& options) {
    const std::string in = one(options, "--in"), out = one(options, "--out");
    if (in.empty() || out.empty()) usage();
    Precision precision = Precision::Float64;
    const std::string given = one(options, "--precision");
    if (given == "float32") {
        precision = Precision::Float32;
    } else if (!given.empty() && given != "float64") {
        usage("--precision is float64 or float32, not \"" + given + "\"");
    }
    const Library lib = read_library(in);
    write_library(lib, out, precision);
    // what was written is read back before anything is said of it
    const Library back = read_library(out);
    const std::string differs = difference(lib, back, precision);
    if (!differs.empty()) {
        std::remove(out.c_str());
        throw Error(out + ": read back, it is not what was written: " + differs);
    }
    const uintmax_t before = std::filesystem::file_size(in), after = std::filesystem::file_size(out);
    std::cout << in << " (" << library_format(in) << ", " << size_text(before) << ") -> " << out << " (" << library_format(out) << ", " << size_text(after) << ", "
              << std::fixed << std::setprecision(1) << (100.0 * double(after) / double(before)) << "% of the size): " << lib.ntpl << " templates x " << lib.nchan
              << " channels, " << lib.npar << " parameters; read back, it is the same library\n";
    return 0;
}

/// For a file in the ASCII format: whether its rows have the numbers the
/// header names, and are of one width, which michi2 v05 relies on when it
/// reads the data by its place in the file.
template <typename Report>
void check_ascii_rows(const std::string& file, const Library& lib, const Report& problem) {
    long columns = 2;
    for (const auto& pair : lib.header) {
        if (pair.first.compare(0, 4, "CVAR") == 0 || pair.first.compare(0, 4, "CPAR") == 0) columns = std::max(columns, std::atol(pair.second.c_str()));
    }
    std::ifstream stream(file, std::ios::binary);
    std::string line;
    long row = 0, other_count = 0, first_other = 0, uneven = 0;
    size_t width = 0;
    while (std::getline(stream, line)) {
        const std::string text = line.substr(0, line.find('\r'));
        if (text.find_first_not_of(" \t") == std::string::npos || text[0] == '#') continue;
        ++row;
        if (long(split(text).size()) != columns) {
            ++other_count;
            if (first_other == 0) first_other = row;
        }
        if (width == 0) width = text.size();
        else if (text.size() != width) ++uneven;
    }
    if (other_count > 0) {
        problem(std::to_string(other_count) + " rows of " + std::to_string(row) + " do not have the " + std::to_string(columns) +
                " numbers their header names; the first is row " + std::to_string(first_other));
    }
    if (uneven > 0) problem(std::to_string(uneven) + " rows of " + std::to_string(row) + " are not of the width of the first row, " + std::to_string(width) + " bytes");
}

int lib_check(const Options& options) {
    const std::string file = one(options, "--lib");
    if (file.empty()) usage();
    int problems = 0;
    const auto problem = [&](const std::string& what) {
        std::cout << "PROBLEM: " << what << '\n';
        ++problems;
    };
    const auto note = [&](const std::string& what) { std::cout << "note:    " << what << '\n'; };
    Library lib;
    try {
        lib = read_library(file);
    } catch (const std::exception& error) {
        std::cout << file << ": cannot be read: " << error.what() << '\n';
        return 1;
    }
    const std::string format = library_format(file);
    std::cout << file << ": " << format << ", " << lib.ntpl << " templates x " << lib.nchan << " channels, " << lib.npar << " parameters, "
              << size_text(std::filesystem::file_size(file)) << ": read\n";

    // ---- NaN and the like
    const auto count = [](const std::vector<double>& numbers, bool (*is)(double)) {
        size_t found = 0;
        for (double value : numbers) found += is(value) ? 1 : 0;
        return found;
    };
    const size_t nan_x = count(lib.x, [](double value) { return bool(std::isnan(value)); });
    const size_t nan_values = count(lib.values, [](double value) { return bool(std::isnan(value)); });
    const size_t infinite_values = count(lib.values, [](double value) { return bool(std::isinf(value)); });
    if (nan_x > 0) problem("the channel coordinate has NaN in it, " + std::to_string(nan_x) + " of " + std::to_string(lib.nchan) + " values");
    if (nan_values > 0) problem("the templates have NaN in them, " + std::to_string(nan_values) + " of " + std::to_string(lib.values.size()) + " values");
    if (infinite_values > 0) {
        problem("the templates have infinite values in them, " + std::to_string(infinite_values) + " of " + std::to_string(lib.values.size()));
    }
    for (int n = 0; n < lib.npar; ++n) {
        size_t not_finite = 0;
        for (long t = 0; t < lib.ntpl; ++t) not_finite += lib.text(t, n).empty() && !std::isfinite(lib.par(t)[n]) ? 1 : 0;
        if (not_finite > 0) {
            problem("parameter " + std::to_string(n + 1) + " (" + lib.par_name[size_t(n)] + ") is not a finite number in " + std::to_string(not_finite) + " templates");
        }
    }

    // ---- the channels
    std::vector<double> sorted = lib.x;
    std::sort(sorted.begin(), sorted.end());
    size_t twice = 0;
    for (size_t i = 1; i < sorted.size(); ++i) twice += sorted[i] == sorted[i - 1] ? 1 : 0;
    if (twice > 0) problem("the channel coordinate has a value more than once, " + std::to_string(twice) + " times over");
    if (direction(lib.x) == 0) note("the channel coordinate neither climbs nor falls");

    // ---- the parameters and their grid
    for (int n = 0; n < lib.npar; ++n) {
        const std::string who = "parameter " + std::to_string(n + 1) + " (" + lib.par_name[size_t(n)] + ")";
        if (lib.npar_values[size_t(n)] > 1) {
            size_t off = 0;
            for (long t = 0; t < lib.ntpl; ++t) off += !(lib.par(t)[n] == lib.par_values[size_t(n)][size_t(lib.subindex(t, n))]) ? 1 : 0;
            if (off > 0) problem(who + " is not at the value of its grid in " + std::to_string(off) + " templates");
            if (direction(lib.par_values[size_t(n)]) == 0) note("the grid of " + who + " neither climbs nor falls");
        }
        if (lib.par_unit[size_t(n)].empty()) note(who + " has no unit");
    }
    for (const std::string& what : header_problems(lib)) problem("its header says " + what + ", which is not what the library is");
    if (format == "ascii") check_ascii_rows(file, lib, problem);

    std::cout << (problems > 0 ? std::to_string(problems) + " problem(s)\n" : std::string("nothing wrong found\n"));
    return problems > 0 ? 1 : 0;
}

int lib(const std::vector<std::string>& args) {
    if (args.empty()) usage();
    const std::string verb = args[0];
    const Options options = parse_options({args.begin() + 1, args.end()});
    if (verb == "convert") return lib_convert(options);
    if (verb == "check") return lib_check(options);
    usage("not a thing to do with a library: " + verb);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) usage();
    const std::string command = argv[1];
    const std::vector<std::string> args(argv + 2, argv + argc);
    try {
        if (command == "eval") return eval(args);
        if (command == "legacy") return legacy(args);
        if (command == "info") return info(args);
        if (command == "lib") return lib(args);
        usage("unknown command " + command);
    } catch (const std::exception& error) {
        std::cerr << "michi2-core: " << error.what() << '\n';
        return 1;
    }
}
