// michi2-core: the command-line program of the core.
//
//   michi2-core eval --obs FILE --lib FILE [--lib FILE ...] [--redshift Z]
//                   --states FILE [--out FILE]
//
// evaluates template combinations: for every row of the states file (one
// 0-based template index per library) it prints the indices, the chi-square
// and the normalisation coefficients.

#include "michi2/michi2.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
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
        "                  --states FILE [--out FILE]\n"
        "    Evaluate template combinations: for every row of the states file\n"
        "    (one 0-based template index per library, '#' starts a comment) print\n"
        "    the indices, the chi-square and the coefficients.\n";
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
    std::string obs_file, states_file, out_file;
    double redshift = 0.0;
    bool has_redshift = false;
    std::vector<std::string> lib_files;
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

    const Observation obs = read_observation(obs_file);
    const double xnorm = has_redshift ? 1.0 / (1.0 + redshift) : 1.0;
    std::vector<Library> libraries;
    std::vector<std::vector<Channel>> channels;
    for (const std::string& file : lib_files) {
        libraries.push_back(read_library(file));
        channels.push_back(make_channels(libraries.back(), obs, xnorm));
    }
    const size_t n = libraries.size(), m = obs.x.size();

    std::ifstream states(states_file, std::ios::binary);
    if (!states) throw Error("cannot read " + states_file);
    std::ofstream out;
    if (!out_file.empty()) {
        out.open(out_file, std::ios::binary);
        if (!out) throw Error("cannot write " + out_file);
    }
    std::ostream& sink = out_file.empty() ? std::cout : out;
    sink << std::setprecision(17);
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
        for (size_t j = 0; j < n; ++j) {
            long index;
            try {
                index = std::stol(tokens[j]);
            } catch (const std::exception&) {
                throw Error(states_file + ": not a template index: " + tokens[j]);
            }
            if (index < 0 || index >= libraries[j].ntpl) {
                throw Error(states_file + ": template index out of range: " + tokens[j]);
            }
            const double* y = libraries[j].row(index);
            for (size_t k = 0; k < m; ++k) storage[j * m + k] = channel_value(channels[j][k], y);
            columns[j] = storage.data() + j * m;
        }
        const LinearSolution solution = solve_nnls(columns, obs.y, obs.yerr);
        for (const std::string& token : tokens) sink << ' ' << token;
        sink << ' ' << solution.chi2;
        for (double a : solution.a) sink << ' ' << a;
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
