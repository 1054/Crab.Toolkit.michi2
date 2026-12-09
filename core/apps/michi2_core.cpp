// michi2-core: the command-line program of the core.
//
//   michi2-core eval --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]
//                   [--constraint EXPR ...] [--solver nnls|lm] --states FILE
//                   [--out FILE] [--matrix FILE]
//
// evaluates template combinations: for every row of the states file (one
// 0-based template index per library) it prints the indices, the chi-square
// and the normalisation coefficients, with 17 significant digits. With
// --matrix it also writes, for every state, the parameters of the templates
// and their values at the channels of the observation: what the least squares
// sees, for checks of it by other programs.

#include "michi2/michi2.hpp"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace michi2;

namespace {

[[noreturn]] void usage(const std::string& message = {}) {
    if (!message.empty()) std::cerr << "michi2-core: " << message << '\n';
    std::cerr <<
        "Usage:\n"
        "  michi2-core eval --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]\n"
        "                  [--constraint EXPR ...] [--solver nnls|lm] --states FILE [--out FILE]\n"
        "                  [--matrix FILE]\n"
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
        "        with the value of every library.\n";
    std::exit(2);
}

std::vector<std::string> split(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) tokens.push_back(token);
    return tokens;
}

int eval(const std::vector<std::string>& args) {
    std::string obs_file, states_file, out_file, matrix_file, solver = "nnls";
    double redshift = 0.0;
    bool has_redshift = false;
    std::vector<std::string> lib_files, expressions;
    for (size_t i = 0; i < args.size(); ++i) {
        const std::string& option = args[i];
        const auto value = [&]() -> std::string {
            if (i + 1 >= args.size()) usage("missing value after " + option);
            return args[++i];
        };
        if (option == "--obs") obs_file = value();
        else if (option == "--lib") lib_files.push_back(value());
        else if (option == "--states") states_file = value();
        else if (option == "--out") out_file = value();
        else if (option == "--matrix") matrix_file = value();
        else if (option == "--constraint") expressions.push_back(value());
        else if (option == "--solver") solver = value();
        else if (option == "--redshift") {
            try {
                redshift = std::stod(value());
            } catch (const std::exception&) {
                usage("--redshift needs a number");
            }
            has_redshift = true;
        } else usage("unknown option " + option);
    }
    if (obs_file.empty() || lib_files.empty() || states_file.empty()) usage();
    if (solver != "nnls" && solver != "lm") usage("--solver must be nnls or lm");

    const Observation obs = read_observation(obs_file);
    const double xnorm = has_redshift ? 1.0 / (1.0 + redshift) : 1.0;
    std::vector<Library> libraries;
    std::vector<std::vector<Channel>> channels;
    std::vector<size_t> npar;
    for (const std::string& file : lib_files) {
        libraries.push_back(read_library(file));
        npar.push_back(size_t(libraries.back().npar));
        channels.push_back(make_channels(libraries.back(), obs, xnorm));
    }
    const size_t n = libraries.size(), m = obs.x.size();
    std::unique_ptr<ConstraintSet> constraints;
    if (!expressions.empty()) {
        constraints = std::make_unique<ConstraintSet>(ConstraintSet::parse(expressions, n, npar));
        constraints->state().z = redshift;
    }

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

    std::vector<double> storage(n * m);
    std::vector<const double*> columns(n);
    std::string line;
    long rows = 0;
    while (std::getline(states, line)) {
        const auto tokens = split(line);
        if (tokens.empty() || tokens[0][0] == '#') continue;
        if (tokens.size() != n) throw Error(states_file + ": a row needs one index per library (" + std::to_string(n) + ")");
        std::vector<long> indices(n);
        for (size_t j = 0; j < n; ++j) {
            try {
                indices[j] = std::stol(tokens[j]);
            } catch (const std::exception&) {
                throw Error(states_file + ": not a template index: " + tokens[j]);
            }
            if (indices[j] < 0 || indices[j] >= libraries[j].ntpl) {
                throw Error(states_file + ": template index out of range: " + tokens[j]);
            }
            const double* y = libraries[j].row(indices[j]);
            for (size_t k = 0; k < m; ++k) storage[j * m + k] = channel_value(channels[j][k], y);
            columns[j] = storage.data() + j * m;
        }
        if (constraints && !set_state(*constraints, libraries, indices)) {
            throw Error(states_file + ": the row contradicts a constraint: " + line);
        }
        if (matrix.is_open()) {
            matrix << "# state " << rows;
            for (long index : indices) matrix << ' ' << index;
            matrix << '\n';
            matrix << "# params";
            for (size_t j = 0; j < n; ++j) {
                for (int k = 0; k < libraries[j].npar; ++k) matrix << ' ' << libraries[j].par(indices[j])[k];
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
            const LegacySolution solution = solve_legacy_lm(columns, obs.y, obs.yerr, constraints.get());
            a = solution.a;
            chi2 = solution.chi2;
        } else {
            const LinearSolution solution = constraints ? solve_nnls(columns, obs.y, obs.yerr, *constraints)
                                                        : solve_nnls(columns, obs.y, obs.yerr);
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

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) usage();
    const std::string command = argv[1];
    const std::vector<std::string> args(argv + 2, argv + argc);
    try {
        if (command == "eval") return eval(args);
        usage("unknown command " + command);
    } catch (const std::exception& error) {
        std::cerr << "michi2-core: " << error.what() << '\n';
        return 1;
    }
}
