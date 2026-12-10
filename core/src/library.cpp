#include "michi2/michi2.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <sstream>

namespace michi2 {

long Library::stride(int k) const {
    long step = 1;
    for (int m = 0; m < k; ++m) step *= npar_values[m];
    return step;
}

namespace {

std::string trim(const std::string& text) {
    const char* blanks = " \t\r\n";
    size_t first = text.find_first_not_of(blanks);
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(blanks) - first + 1);
}

std::vector<std::string> split(const std::string& line) {
    std::istringstream stream(line);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) tokens.push_back(token);
    return tokens;
}

/// A token that is not a number gives 0, as in michi2 v05.
double number(const std::string& token) { return std::strtod(token.c_str(), nullptr); }

long integer(const std::string& text) {
    try {
        return std::stol(text);
    } catch (const std::exception&) {
        throw Error("not an integer: \"" + text + "\"");
    }
}

/// The lines of a text file that hold data: not empty and not starting with a '#'.
template <typename Take>
void for_each_data_row(std::istream& stream, const Take& take) {
    std::string line;
    while (std::getline(stream, line)) {
        const std::string text = trim(line);
        if (text.empty() || text[0] == '#') continue;
        take(text, line);
    }
}

}  // namespace

Library read_library(std::istream& stream, const std::string& name) {
    if (!stream) throw Error("cannot read " + name);
    Library lib;
    lib.path = name;

    // ---- the header: the leading '#' lines
    std::vector<std::vector<std::string>> header_lines;  // the words of each line that has some
    std::string line;
    bool reached_data = false;
    while (std::getline(stream, line)) {
        if (!line.empty() && line[0] != '#') {
            reached_data = true;
            break;
        }
        if (line.empty()) continue;
        // every "KEY = value" pair of the line, up to the next '#'
        std::string text = line.substr(1);
        size_t begin = 0;
        while (begin < text.size()) {
            size_t stop = text.find('#', begin);
            std::string piece = trim(text.substr(begin, stop == std::string::npos ? std::string::npos : stop - begin));
            size_t equal = piece.find('=');
            if (equal != std::string::npos) {
                const std::string key = trim(piece.substr(0, equal));
                if (!key.empty()) lib.header[key] = trim(piece.substr(equal + 1));
            }
            if (stop == std::string::npos) break;
            begin = stop + 1;
        }
        auto words = split(text);
        if (!words.empty()) header_lines.push_back(std::move(words));
    }

    const auto value = [&lib](const std::string& key) -> const std::string* {
        auto found = lib.header.find(key);
        return found == lib.header.end() ? nullptr : &found->second;
    };
    const auto need = [&](const std::string& key) -> long {
        const std::string* text = value(key);
        if (text == nullptr) throw Error(name + ": the header has no " + key);
        try {
            return integer(*text);
        } catch (const Error& error) {
            throw Error(name + ": " + key + " is " + error.what());
        }
    };
    lib.nchan = need("NVAR1");
    lib.ntpl = need("NVAR2");
    if (lib.nchan < 1 || lib.ntpl < 1) throw Error(name + ": NVAR1 and NVAR2 must be positive");
    const long cvar1 = value("CVAR1") ? integer(*value("CVAR1")) : 1;
    const long cvar2 = value("CVAR2") ? integer(*value("CVAR2")) : 2;
    lib.npar = int(value("NPAR") ? integer(*value("NPAR")) : 0);
    if (lib.npar < 0 || lib.npar > 1000) throw Error(name + ": NPAR is out of range");
    std::vector<long> cpar(lib.npar);
    for (int n = 0; n < lib.npar; ++n) {
        const std::string index = std::to_string(n + 1);
        cpar[n] = need("CPAR" + index);
        lib.npar_values.push_back(value("NPAR" + index) ? integer(*value("NPAR" + index)) : 1);
        lib.par_name.push_back(value("TPAR" + index) ? *value("TPAR" + index) : "PAR" + index);
    }

    // ---- the data: NVAR2 blocks of NVAR1 rows
    long columns = std::max(cvar1, cvar2);
    for (long col : cpar) columns = std::max(columns, col);
    lib.x.assign(lib.nchan, 0.0);
    lib.values.assign(lib.ntpl * lib.nchan, 0.0);
    lib.params.assign(lib.ntpl * size_t(lib.npar), 0.0);
    long rows = 0;
    const long wanted = lib.ntpl * lib.nchan;
    const auto take = [&](const std::string& text) {
        auto tokens = split(text);
        const auto at = [&](long col) {
            return col >= 1 && size_t(col) <= tokens.size() ? number(tokens[size_t(col) - 1]) : 0.0;
        };
        if (rows < lib.nchan) lib.x[size_t(rows)] = at(cvar1);
        lib.values[size_t(rows)] = at(cvar2);
        if (lib.npar > 0 && rows % lib.nchan == 0) {
            for (int n = 0; n < lib.npar; ++n) lib.params[size_t(rows / lib.nchan) * lib.npar + n] = at(cpar[n]);
        }
        ++rows;
    };
    if (reached_data) take(trim(line));
    for_each_data_row(stream, [&](const std::string& text, const std::string&) {
        if (rows < wanted) take(text);
    });
    if (rows < wanted) {
        throw Error(name + ": expected " + std::to_string(wanted) + " data rows (NVAR2 * NVAR1), found " + std::to_string(rows));
    }

    // ---- the grid and the parameter values
    lib.xmin = *std::min_element(lib.x.begin(), lib.x.end());
    lib.xmax = *std::max_element(lib.x.begin(), lib.x.end());
    lib.order.resize(lib.x.size());
    for (long i = 0; i < lib.nchan; ++i) lib.order[size_t(i)] = i;
    std::stable_sort(lib.order.begin(), lib.order.end(),
                     [&](long a, long b) { return lib.x[size_t(a)] < lib.x[size_t(b)]; });
    long product = 1;
    for (long count : lib.npar_values) {
        if (count < 1) throw Error(name + ": NPARn must be positive");
        product *= count;
    }
    if (lib.npar > 0 && product != lib.ntpl) {
        throw Error(name + ": the product of NPARn is " + std::to_string(product) + " but NVAR2 is " + std::to_string(lib.ntpl));
    }
    lib.par_values.resize(lib.npar);
    for (int n = 0; n < lib.npar; ++n) {
        for (long j = 0; j < lib.npar_values[n]; ++j) {
            lib.par_values[n].push_back(lib.params[size_t(j) * lib.stride(n) * lib.npar + n]);
        }
    }

    // ---- column names and units: the last two header lines
    if (header_lines.size() >= 2) {
        lib.column_name = header_lines[header_lines.size() - 2];
        lib.column_unit = header_lines.back();
    }
    lib.par_unit.resize(lib.npar);
    for (int n = 0; n < lib.npar; ++n) {
        if (size_t(cpar[n]) <= lib.column_unit.size()) lib.par_unit[n] = lib.column_unit[size_t(cpar[n]) - 1];
    }
    return lib;
}

Library read_library(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    return read_library(stream, path);
}

Observation read_observation(std::istream& stream, const std::string& name) {
    if (!stream) throw Error("cannot read " + name);
    Observation obs;
    for_each_data_row(stream, [&](const std::string& text, const std::string&) {
        auto tokens = split(text);
        if (tokens.size() < 3) throw Error(name + ": a row needs three numbers (x, y, error): \"" + text + "\"");
        obs.x.push_back(number(tokens[0]));
        obs.y.push_back(number(tokens[1]));
        obs.yerr.push_back(number(tokens[2]));
    });
    if (obs.x.empty()) throw Error(name + ": no data rows");
    return obs;
}

Observation read_observation(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    return read_observation(stream, path);
}

FilterCurve read_filter_curve(std::istream& stream, const std::string& name) {
    if (!stream) throw Error("cannot read " + name);
    FilterCurve curve;
    for_each_data_row(stream, [&](const std::string& text, const std::string&) {
        auto tokens = split(text);
        if (tokens.size() >= 2) {
            curve.x.push_back(number(tokens[0]));
            curve.y.push_back(number(tokens[1]));
        }
    });
    if (curve.x.size() < 2) throw Error(name + ": a filter curve needs at least two rows of two numbers");
    return curve;
}

FilterCurve read_filter_curve(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    return read_filter_curve(stream, path);
}

std::vector<std::string> read_filter_list(std::istream& stream, const std::string& name, size_t points) {
    if (!stream) throw Error("cannot read " + name);
    const size_t slash = name.find_last_of("/\\");
    const std::string directory = slash == std::string::npos ? std::string() : name.substr(0, slash + 1);
    std::vector<std::string> files;
    for_each_data_row(stream, [&](const std::string& text, const std::string&) {
        const auto tokens = split(text);
        if (tokens.size() < 2) throw Error(name + ": a row needs a wavelength and a filter curve file: \"" + text + "\"");
        std::string file = tokens[1];
        if (file.size() >= 2 && file.front() == '"' && file.back() == '"') file = file.substr(1, file.size() - 2);
        std::string word = file;
        std::transform(word.begin(), word.end(), word.begin(), [](unsigned char c) { return char(std::tolower(c)); });
        if (word == "none" || word == "null") file.clear();
        else if (file.front() != '/') file = directory + file;
        files.push_back(file);
    });
    if (files.size() != points) {
        throw Error(name + ": " + std::to_string(files.size()) + " rows for " + std::to_string(points) +
                    " points of the observation. Every point needs its row, with none where it has no filter. "
                    "michi2_v05 would fit on without the filters; here it is an error.");
    }
    return files;
}

std::vector<std::string> read_filter_list(const std::string& path, size_t points) {
    std::ifstream stream(path, std::ios::binary);
    return read_filter_list(stream, path, points);
}

}  // namespace michi2
