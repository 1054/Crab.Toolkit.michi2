#include "michi2/michi2.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

namespace michi2 {

long Library::stride(int k) const {
    long step = 1;
    for (int m = 0; m < k; ++m) step *= npar_values[m];
    return step;
}

/// The text without blanks at either end.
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

namespace {

/// A token that is not a number gives 0, as in michi2 v05.
double number(const std::string& token) { return std::strtod(token.c_str(), nullptr); }

/// Whether a token is a number through and through.
bool is_number(const std::string& token) {
    if (token.empty()) return false;
    char* end = nullptr;
    std::strtod(token.c_str(), &end);
    return end == token.c_str() + token.size();
}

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

/// The "KEY = value" pairs of header lines, as michi2 v05 reads them: in
/// every piece between two '#'.
std::map<std::string, std::string> header_pairs(const std::vector<std::string>& lines) {
    std::map<std::string, std::string> pairs;
    for (const std::string& line : lines) {
        size_t begin = 0;
        while (begin < line.size()) {
            const size_t stop = line.find('#', begin);
            const std::string piece = trim(line.substr(begin, stop == std::string::npos ? std::string::npos : stop - begin));
            const size_t equal = piece.find('=');
            if (equal != std::string::npos) {
                const std::string key = trim(piece.substr(0, equal));
                if (!key.empty()) pairs[key] = trim(piece.substr(equal + 1));
            }
            if (stop == std::string::npos) break;
            begin = stop + 1;
        }
    }
    return pairs;
}

namespace {
/// What the pairs of an ASCII header say about the shape of the library: the
/// keys NVAR1, NVAR2, CVAR1, CVAR2, NPAR, CPARn, NPARn and TPARn.
struct AsciiLayout {
    long nchan = 0;   // NVAR1
    long ntpl = 0;    // NVAR2
    long cvar1 = 1;   // the column of the channels, of 1
    long cvar2 = 2;   // the column of the values
    int npar = 0;
    std::vector<long> cpar;         // CPARn: the column of parameter n
    std::vector<long> npar_values;  // NPARn
    std::vector<std::string> par_name;  // TPARn
};

AsciiLayout ascii_layout(const std::map<std::string, std::string>& pairs, const std::string& name) {
    AsciiLayout layout;
    const auto value = [&pairs](const std::string& key) -> const std::string* {
        const auto found = pairs.find(key);
        return found == pairs.end() ? nullptr : &found->second;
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
    const auto count = [&](const std::string& key, long fallback) -> long { return value(key) ? integer(*value(key)) : fallback; };
    layout.nchan = need("NVAR1");
    layout.ntpl = need("NVAR2");
    if (layout.nchan < 1 || layout.ntpl < 1) throw Error(name + ": NVAR1 and NVAR2 must be positive");
    layout.cvar1 = count("CVAR1", 1);
    layout.cvar2 = count("CVAR2", 2);
    layout.npar = int(count("NPAR", 0));
    if (layout.npar < 0 || layout.npar > 1000) throw Error(name + ": NPAR is out of range");
    for (int n = 0; n < layout.npar; ++n) {
        const std::string index = std::to_string(n + 1);
        layout.cpar.push_back(need("CPAR" + index));
        layout.npar_values.push_back(count("NPAR" + index, 1));
        layout.par_name.push_back(value("TPAR" + index) ? *value("TPAR" + index) : "PAR" + index);
    }
    return layout;
}

}  // namespace

/// The words of a line, with the place each one starts at.
std::vector<std::pair<size_t, std::string>> placed_words(const std::string& line) {
    std::vector<std::pair<size_t, std::string>> words;
    size_t at = 0;
    while (at < line.size()) {
        while (at < line.size() && std::isspace(static_cast<unsigned char>(line[at]))) ++at;
        const size_t start = at;
        while (at < line.size() && !std::isspace(static_cast<unsigned char>(line[at]))) ++at;
        if (at > start) words.emplace_back(start, line.substr(start, at - start));
    }
    return words;
}

/// The units of the columns by where they stand under their names: a unit is
/// the unit of the name it is most under, and -- when it is under none, in a
/// gap -- of the name next to it; a name with no unit by it has none. A line
/// of units with a word for every name is taken word by word, wherever the
/// words stand.
std::vector<std::string> units_under(const std::vector<std::pair<size_t, std::string>>& names,
                                     const std::vector<std::pair<size_t, std::string>>& units) {
    std::vector<std::string> out(names.size());
    if (names.empty()) return out;
    if (units.size() == names.size()) {
        for (size_t c = 0; c < names.size(); ++c) out[c] = units[c].second;
        return out;
    }
    for (const auto& unit : units) {
        const size_t unit_end = unit.first + unit.second.size();
        size_t under = 0;             // the name it goes with
        long overlap = 0;             // how much of it is under that name (less than none: in a gap)
        size_t distance = size_t(-1); // and how far that name is
        for (size_t c = 0; c < names.size(); ++c) {
            const size_t name_end = names[c].first + names[c].second.size();
            const long common = long(std::min(unit_end, name_end)) - long(std::max(unit.first, names[c].first));
            const size_t far = unit.first < names[c].first ? names[c].first - unit.first : unit.first - name_end + 1;
            // under a name: the one it is most under; under none: the one that comes nearest, then the nearest
            const bool most = common > 0 && common > overlap;
            const bool nearest = overlap <= 0 && (common > overlap || (common == overlap && far < distance));
            if (c == 0 || most || nearest) {
                under = c;
                overlap = common;
                distance = far;
            }
        }
        if (out[under].empty()) out[under] = unit.second;
    }
    return out;
}

/// The names and the units of the columns as the ASCII format has them: the
/// words of the last two header lines that have any. False when there are
/// not two such lines.
bool column_words(const std::vector<std::string>& lines, std::vector<std::string>& names, std::vector<std::string>& units) {
    std::vector<std::vector<std::pair<size_t, std::string>>> word_lines;
    for (const std::string& line : lines) {
        std::vector<std::pair<size_t, std::string>> words = placed_words(line);
        if (!words.empty()) word_lines.push_back(std::move(words));
    }
    if (word_lines.size() < 2) return false;
    names.clear();
    for (const auto& word : word_lines[word_lines.size() - 2]) names.push_back(word.second);
    const std::vector<std::pair<size_t, std::string>>& placed_units = word_lines.back();
    std::vector<std::string> plain_units;
    for (const auto& word : placed_units) plain_units.push_back(word.second);
    units = plain_units.size() == names.size() ? plain_units : units_under(word_lines[word_lines.size() - 2], placed_units);
    // In the libraries of michi2 v05 the last line of the header but one
    // names the columns and the last gives their units. A library without a
    // line of units ends with the line that names them, after a line that
    // says a key of the header ("CPAR16 = 18"): then the names are in the
    // last line, and there are no units.
    if (names.size() >= 2 && names[0].size() > 2 && names[1] == "=" &&
        (names[0].compare(0, 4, "CVAR") == 0 || names[0].compare(0, 4, "CPAR") == 0 || names[0].compare(0, 4, "NPAR") == 0 || names[0].compare(0, 4, "NVAR") == 0 ||
         names[0].compare(0, 4, "TPAR") == 0 || names[0].compare(0, 4, "TVAR") == 0)) {
        names = plain_units;
        units.clear();
    }
    return true;
}

/// The names and the units of the columns of a library: of the channel, of
/// the values, of every parameter. Those of its header when it has them
/// (the ASCII format keeps them in its last two lines), else the names of
/// the parameters and the column names it was given, and "x" and "y" for the
/// first two when it has none of those either.
void columns_of(const Library& lib, std::vector<std::string>& names, std::vector<std::string>& units) {
    names.assign(2 + size_t(lib.npar), std::string());
    units.assign(2 + size_t(lib.npar), std::string());
    std::vector<std::string> given_names = lib.column_name, given_units = lib.column_unit;
    column_words(lib.header_lines, given_names, given_units);
    for (size_t col = 0; col < names.size(); ++col) {
        if (col < given_names.size()) names[col] = given_names[col];
        if (col < given_units.size()) units[col] = given_units[col];
    }
    if (names[0].empty()) names[0] = "x";
    if (names[1].empty()) names[1] = "y";
    for (int n = 0; n < lib.npar; ++n) {
        const size_t col = size_t(n) + 2;
        // "---" is no unit; where there is none, the parameter's own, when it has one
        if (units[col] == "---") units[col].clear();
        if (units[col].empty() && lib.par_unit[size_t(n)] != "---") units[col] = lib.par_unit[size_t(n)];
        if (names[col].empty()) names[col] = lib.par_name[size_t(n)].empty() ? "PAR" + std::to_string(n + 1) : lib.par_name[size_t(n)];
    }
}

void give_columns(Library& library, const std::vector<std::string>& names, const std::vector<std::string>& units) {
    if (!column_words(library.header_lines, library.column_name, library.column_unit)) {
        library.column_name = names;
        library.column_unit = units;
        for (std::string& unit : library.column_unit) {
            if (unit == "---") unit.clear();
        }
    }
    library.header = header_pairs(library.header_lines);
}

std::vector<std::string> header_problems(const Library& lib) {
    std::vector<std::string> problems;
    if (lib.header_lines.empty()) return problems;
    const AsciiLayout layout = ascii_layout(header_pairs(lib.header_lines), "its header");
    const auto says = [&](bool wrong, const std::string& what) {
        if (wrong) problems.push_back(what);
    };
    says(layout.nchan != lib.nchan, "NVAR1 = " + std::to_string(layout.nchan) + " for " + std::to_string(lib.nchan) + " channels");
    says(layout.ntpl != lib.ntpl, "NVAR2 = " + std::to_string(layout.ntpl) + " for " + std::to_string(lib.ntpl) + " templates");
    says(layout.npar != lib.npar, "NPAR = " + std::to_string(layout.npar) + " for " + std::to_string(lib.npar) + " parameters");
    says(layout.cvar1 != 1 || layout.cvar2 != 2, "that the channels and the values are in columns other than the first two");
    for (int n = 0; layout.npar > 0 && n < std::min(layout.npar, lib.npar); ++n) {
        const std::string index = std::to_string(n + 1);
        says(layout.cpar[size_t(n)] != n + 3, "CPAR" + index + " = " + std::to_string(layout.cpar[size_t(n)]) + " for a parameter in column " + std::to_string(n + 3));
        says(layout.npar_values[size_t(n)] != lib.npar_values[size_t(n)],
             "NPAR" + index + " = " + std::to_string(layout.npar_values[size_t(n)]) + " for a parameter with " + std::to_string(lib.npar_values[size_t(n)]) + " values");
        says(layout.par_name[size_t(n)] != lib.par_name[size_t(n)], "TPAR" + index + " = " + layout.par_name[size_t(n)] + " for a parameter called " + lib.par_name[size_t(n)]);
    }
    return problems;
}

std::string library_format(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) return {};
    char head[10] = {};
    stream.read(head, sizeof head);
    const std::string begin(head, size_t(stream.gcount()));
    const bool gzip = begin.size() >= 2 && head[0] == '\x1f' && head[1] == '\x8b';
    if (begin.compare(0, 9, "SIMPLE  =") == 0) return "fits";
    if (gzip) return "fits.gz";
    if (begin.compare(0, 8, "\x89HDF\r\n\x1a\n") == 0) return "hdf5";
    return "ascii";
}

/// The first number of the channels or of the values of the templates that
/// is above what float32 holds (3.4e38 in magnitude). 0 when there is none.
/// What is below 1.2e-38 becomes 0 in float32, which the compact format
/// allows: float32 keeps no precision there, and nothing is lost that a fit
/// can see.
double first_above_float32(const Library& lib) {
    for (const std::vector<double>* numbers : {&lib.x, &lib.values}) {
        for (double value : *numbers) {
            if (std::isfinite(value) && std::fabs(value) > 3.4028235e38) return value;
        }
    }
    return 0.0;
}

/// A unit as the ASCII format has it, made plain for the other formats: the
/// brackets off ("[um]" is "um"), and "---", which says there is none, "".
std::string plain_unit(const std::string& unit) {
    if (unit == "---") return {};
    if (unit.size() > 2 && unit.front() == '[' && unit.back() == ']') return unit.substr(1, unit.size() - 2);
    return unit;
}

/// Whether every parameter has a name of its own: the FITS and the HDF5
/// formats tell parameters apart by name.
void check_parameter_names(const Library& lib, const std::string& name) {
    for (int n = 0; n < lib.npar; ++n) {
        const std::string& given = lib.par_name[size_t(n)];
        if (given.empty()) throw Error(name + ": parameter " + std::to_string(n + 1) + " has no name: the FITS and the HDF5 formats tell parameters apart by name");
        for (int m = 0; m < n; ++m) {
            if (lib.par_name[size_t(m)] == given) {
                throw Error(name + ": parameter " + std::to_string(n + 1) + " is called " + given + ", like parameter " + std::to_string(m + 1) +
                            ": the FITS and the HDF5 formats tell parameters apart by name");
            }
        }
    }
}

/// Whether the sizes of a library agree with each other.
void check_sizes(const Library& lib, const std::string& name) {
    if (lib.nchan < 1 || lib.ntpl < 1 || lib.npar < 0) throw Error(name + ": a library needs channels, templates and no negative number of parameters");
    if (lib.x.size() != size_t(lib.nchan) || lib.values.size() != size_t(lib.ntpl) * size_t(lib.nchan) ||
        lib.params.size() != size_t(lib.ntpl) * size_t(lib.npar) ||
        (!lib.param_text.empty() && lib.param_text.size() != lib.params.size()) || lib.par_name.size() != size_t(lib.npar) ||
        lib.npar_values.size() != size_t(lib.npar)) {
        throw Error(name + ": the sizes of the library do not agree with each other");
    }
    // the parameters of every row: all of them, or none
    const size_t rows = size_t(lib.ntpl) * size_t(lib.nchan);
    const char* disagree = ": the parameters of the rows of the library do not agree with its sizes";
    if (lib.has_rows()) {
        if (lib.npar < 1 || lib.row_params.size() != rows * size_t(lib.npar) || lib.row_text.size() != size_t(lib.npar)) throw Error(name + disagree);
    } else if (!lib.row_text.empty()) {
        throw Error(name + ": the texts of the rows of a library that has no parameters for every row");
    }
    for (const std::vector<std::string>& texts : lib.row_text) {
        if (!texts.empty() && texts.size() != rows) throw Error(name + disagree);
    }
}

/// For every parameter of a library that has its parameters for every row:
/// whether it is not the same on every row of a template.
std::vector<bool> row_parameters(const Library& lib) {
    std::vector<bool> varies(size_t(lib.npar), false);
    if (!lib.has_rows()) return varies;
    for (int n = 0; n < lib.npar; ++n) {
        for (long t = 0; t < lib.ntpl && !varies[size_t(n)]; ++t) {
            for (long i = 1; i < lib.nchan; ++i) {
                if (lib.text_on_rows(n)) varies[size_t(n)] = lib.word(t, i, n) != lib.word(t, 0, n);
                else varies[size_t(n)] = !(lib.row_par(t, i)[n] == lib.row_par(t, 0)[n] || (std::isnan(lib.row_par(t, i)[n]) && std::isnan(lib.row_par(t, 0)[n])));
                if (varies[size_t(n)]) break;
            }
        }
    }
    return varies;
}

/// What every reader works out once it has the numbers: the order of the
/// grid and its range, the values on the grid of the parameters, and the
/// checks that the sizes agree and that the grid multiplies up to the
/// templates. A library made by hand gets them the same way. In a library
/// that has its parameters for every row, the parameters of a template are
/// made those of its first row.
void finish_library(Library& lib, const std::string& name) {
    check_sizes(lib, name);
    if (lib.has_rows()) {
        lib.params.assign(size_t(lib.ntpl) * size_t(lib.npar), 0.0);
        lib.param_text.assign(size_t(lib.ntpl) * size_t(lib.npar), std::string());
        for (long t = 0; t < lib.ntpl; ++t) {
            for (int n = 0; n < lib.npar; ++n) {
                lib.params[size_t(t) * size_t(lib.npar) + size_t(n)] = lib.row_par(t, 0)[n];
                if (lib.text_on_rows(n)) lib.param_text[size_t(t) * size_t(lib.npar) + size_t(n)] = lib.row_text[size_t(n)][size_t(t) * size_t(lib.nchan)];
            }
        }
    }
    // the grid, which need not be sorted
    lib.xmin = *std::min_element(lib.x.begin(), lib.x.end());
    lib.xmax = *std::max_element(lib.x.begin(), lib.x.end());
    lib.order.resize(lib.x.size());
    for (long i = 0; i < lib.nchan; ++i) lib.order[size_t(i)] = i;
    std::stable_sort(lib.order.begin(), lib.order.end(), [&](long a, long b) { return lib.x[size_t(a)] < lib.x[size_t(b)]; });
    // the values on the grid of the parameters: the first parameter varies fastest
    long product = 1;
    for (long values : lib.npar_values) {
        if (values < 1) throw Error(name + ": NPARn must be positive");
        product *= values;
    }
    if (lib.npar > 0 && product != lib.ntpl) {
        throw Error(name + ": the product of NPARn is " + std::to_string(product) + " but NVAR2 is " + std::to_string(lib.ntpl));
    }
    lib.par_unit.resize(size_t(lib.npar), std::string());  // a unit for every parameter, none where none was given
    lib.par_values.resize(size_t(lib.npar));
    for (int n = 0; n < lib.npar; ++n) {
        for (long j = 0; j < lib.npar_values[size_t(n)]; ++j) {
            lib.par_values[size_t(n)].push_back(lib.params[size_t(j) * size_t(lib.stride(n)) * size_t(lib.npar) + size_t(n)]);
        }
    }
}

Library read_ascii_library(std::istream& stream, const std::string& name) {
    if (!stream) throw Error("cannot read " + name);
    Library lib;
    lib.path = name;

    // ---- the header: the leading '#' lines, kept as they are
    std::string line;
    bool reached_data = false;
    while (std::getline(stream, line)) {
        if (!line.empty() && line[0] != '#') {
            reached_data = true;
            break;
        }
        if (line.empty()) continue;
        lib.header_lines.push_back(trim(line.substr(1)));
    }
    lib.header = header_pairs(lib.header_lines);
    const AsciiLayout layout = ascii_layout(lib.header, name);
    lib.nchan = layout.nchan;
    lib.ntpl = layout.ntpl;
    lib.npar = layout.npar;
    lib.par_name = layout.par_name;
    lib.npar_values = layout.npar_values;

    // ---- the data: NVAR2 blocks of NVAR1 rows
    long columns = std::max(layout.cvar1, layout.cvar2);
    for (long col : layout.cpar) columns = std::max(columns, col);
    lib.x.assign(lib.nchan, 0.0);
    lib.values.assign(lib.ntpl * lib.nchan, 0.0);
    std::vector<std::string> cells(size_t(lib.ntpl) * size_t(lib.npar));  // the parameters of the first row of every template, as written
    std::vector<char> varies(size_t(lib.npar), 0);  // a parameter that is not the same on every row of a template
    long rows = 0;
    const long wanted = lib.ntpl * lib.nchan;
    const auto take = [&](const std::string& text) {
        auto tokens = split(text);
        if (long(tokens.size()) < columns) tokens.resize(size_t(columns));
        if (rows < lib.nchan) lib.x[size_t(rows)] = number(tokens[size_t(layout.cvar1) - 1]);
        lib.values[size_t(rows)] = number(tokens[size_t(layout.cvar2) - 1]);
        if (lib.npar > 0) {
            const long t = rows / lib.nchan;
            for (int n = 0; n < lib.npar; ++n) {
                const std::string& token = tokens[size_t(layout.cpar[size_t(n)]) - 1];
                if (rows % lib.nchan == 0) cells[size_t(t) * size_t(lib.npar) + size_t(n)] = token;
                else if (token != cells[size_t(t) * size_t(lib.npar) + size_t(n)]) varies[size_t(n)] = 1;
            }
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

    // ---- the parameters: a number as michi2 v05 takes it (0 for a text), and the
    // text itself when the parameter is not numbers throughout
    lib.params.assign(cells.size(), 0.0);
    lib.param_text.assign(cells.size(), std::string());
    for (int n = 0; n < lib.npar; ++n) {
        bool text = false;
        for (long t = 0; t < lib.ntpl; ++t) text = text || !is_number(cells[size_t(t) * size_t(lib.npar) + size_t(n)]);
        for (long t = 0; t < lib.ntpl; ++t) {
            const std::string& cell = cells[size_t(t) * size_t(lib.npar) + size_t(n)];
            lib.params[size_t(t) * size_t(lib.npar) + size_t(n)] = number(cell);
            if (text) lib.param_text[size_t(t) * size_t(lib.npar) + size_t(n)] = cell;
        }
    }

    // ---- the parameters that are not the same on every row of a template are
    // kept for every row: a second pass over the file collects them. A library
    // whose parameters are the same on every row (as a rule) is read once.
    if (std::find(varies.begin(), varies.end(), 1) != varies.end()) {
        stream.clear();
        if (!stream.seekg(0)) throw Error(name + ": cannot be read a second time, for the parameters of its rows");
        std::vector<std::vector<std::string>> tokens_of(size_t(lib.npar));
        long found = 0;
        for_each_data_row(stream, [&](const std::string& text, const std::string&) {
            if (found >= wanted) return;
            auto tokens = split(text);
            if (long(tokens.size()) < columns) tokens.resize(size_t(columns));
            for (int n = 0; n < lib.npar; ++n) {
                if (varies[size_t(n)]) tokens_of[size_t(n)].push_back(tokens[size_t(layout.cpar[size_t(n)]) - 1]);
            }
            ++found;
        });
        if (found < wanted) {
            throw Error(name + ": expected " + std::to_string(wanted) + " data rows (NVAR2 * NVAR1), the second time found " + std::to_string(found));
        }
        lib.row_params.assign(size_t(wanted) * size_t(lib.npar), 0.0);
        lib.row_text.assign(size_t(lib.npar), {});
        for (int n = 0; n < lib.npar; ++n) {
            if (!varies[size_t(n)]) {
                // the same on every row of a template: what the first row has
                for (long r = 0; r < wanted; ++r) lib.row_params[size_t(r) * size_t(lib.npar) + size_t(n)] = lib.params[size_t(r / lib.nchan) * size_t(lib.npar) + size_t(n)];
                continue;
            }
            bool text = false;
            for (const std::string& token : tokens_of[size_t(n)]) text = text || !is_number(token);
            for (long r = 0; r < wanted; ++r) lib.row_params[size_t(r) * size_t(lib.npar) + size_t(n)] = number(tokens_of[size_t(n)][size_t(r)]);
            if (text) lib.row_text[size_t(n)] = std::move(tokens_of[size_t(n)]);
        }
    }

    // ---- column names and units: the last two lines of the header that have words.
    // A unit "---" is no unit.
    column_words(lib.header_lines, lib.column_name, lib.column_unit);
    lib.par_unit.assign(size_t(lib.npar), std::string());
    for (int n = 0; n < lib.npar; ++n) {
        lib.par_unit[size_t(n)] = plain_unit(size_t(layout.cpar[size_t(n)]) <= lib.column_unit.size() ? lib.column_unit[size_t(layout.cpar[size_t(n)]) - 1] : std::string());
    }
    finish_library(lib, name);
    return lib;
}

namespace {

/// The header of an ASCII library that says what this library is: for a
/// library that has no header of its own.
std::vector<std::string> made_header(const Library& lib) {
    std::vector<std::string> names, units;
    columns_of(lib, names, units);
    for (const std::string& name : names) {
        if (name.find_first_of(" \t#=") != std::string::npos) {
            throw Error("a column of the library is called \"" + name + "\": the name of a column has blanks, a '#', an '=' or nothing in it");
        }
    }
    for (const std::string& unit : units) {
        if (unit.find_first_of(" \t#=[]") != std::string::npos) {
            throw Error("a column of the library has the unit \"" + unit + "\": the unit of a column has blanks, brackets or nothing in it");
        }
    }
    std::vector<std::string> lines;
    const auto described = [&](size_t col) { return names[col] + (units[col].empty() ? "" : " [" + units[col] + "]"); };
    lines.push_back("NVAR = 2");
    lines.push_back("TVAR1 = " + described(0));
    lines.push_back("TVAR2 = " + described(1));
    lines.push_back("CVAR1 = 1");
    lines.push_back("CVAR2 = 2");
    lines.push_back("NVAR1 = " + std::to_string(lib.nchan));
    lines.push_back("NVAR2 = " + std::to_string(lib.ntpl));
    lines.push_back("NPAR = " + std::to_string(lib.npar));
    for (int n = 0; n < lib.npar; ++n) {
        const std::string index = std::to_string(n + 1);
        lines.push_back("TPAR" + index + " = " + lib.par_name[size_t(n)]);
        lines.push_back("CPAR" + index + " = " + std::to_string(n + 3));
        lines.push_back("NPAR" + index + " = " + std::to_string(lib.npar_values[size_t(n)]));
    }
    lines.push_back("");
    // the names of the columns, and under them their units ("---" where a column has none)
    std::string name_line, unit_line;
    for (size_t col = 0; col < names.size(); ++col) {
        const std::string unit = units[col].empty() ? std::string("---") : units[col];
        const size_t width = std::max(names[col].size(), unit.size());
        name_line += names[col] + std::string(width - names[col].size() + 2, ' ');
        unit_line += unit + std::string(width - unit.size() + 2, ' ');
    }
    lines.push_back(trim(name_line));
    lines.push_back(trim(unit_line));
    return lines;
}

/// How a column of numbers is written in the ASCII format: with `digits`
/// digits after the point (all of one width), or as the whole numbers they are.
struct NumberFormat {
    int digits = 16;
    int width = 24;
};

/// Whole numbers are written as they are (101001000, not 1.010010e+08); any
/// other column with as few digits as give every number of it back to the
/// last bit -- 7 significant digits as a rule, which is what the libraries of
/// michi2 v05 have; more for a column that needs them.
NumberFormat format_of(const std::vector<double>& numbers) {
    NumberFormat format;
    bool whole = !numbers.empty();
    for (double value : numbers) whole = whole && std::isfinite(value) && std::fabs(value) < 9.007199254740992e15 && value == std::floor(value);
    char text[64];
    if (whole) {
        format.digits = -1;
        int size = 0;
        for (double value : numbers) size = std::max(size, std::snprintf(text, sizeof text, "%.0f", value));
        format.width = size + 2;
        return format;
    }
    for (const int tried : {6, 9, 15, 16}) {
        bool same = true;
        int size = 0;
        for (double value : numbers) {
            size = std::max(size, std::snprintf(text, sizeof text, "%.*e", tried, value));
            const double back = std::strtod(text, nullptr);
            same = same && (back == value || (std::isnan(back) && std::isnan(value)));
        }
        if (same) {
            format.digits = tried;
            format.width = size + 2;
            break;
        }
    }
    return format;
}

bool ends_with(const std::string& text, const std::string& ending) {
    if (text.size() < ending.size()) return false;
    for (size_t i = 0; i < ending.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(text[text.size() - ending.size() + i])) != ending[i]) return false;
    }
    return true;
}

}  // namespace

void write_ascii_library(const Library& lib, std::ostream& stream, const std::string& name) {
    if (!stream) throw Error("cannot write " + name);
    check_sizes(lib, name);
    const std::vector<std::string> lines = lib.header_lines.empty() ? made_header(lib) : lib.header_lines;

    // The header is written as it is, so it has to describe the library as it is
    if (!lib.header_lines.empty()) {
        const std::vector<std::string> problems = header_problems(lib);
        if (!problems.empty()) {
            throw Error(name + ": its header says " + problems.front() + ", which is not what the library is. A library is written as ASCII with its header as it is, so the two have to agree");
        }
    }

    // ---- the numbers: a format of its own for every column -- whole numbers
    // as they are, any other with as few digits as give every number of it
    // back to the last bit -- and of one width in their column, so that the
    // rows are of one width, which michi2 v05 relies on.
    std::vector<NumberFormat> format(size_t(2 + lib.npar));
    format[0] = format_of(lib.x);
    format[1] = format_of(lib.values);
    std::vector<char> text(size_t(lib.npar), 0);
    std::vector<int> text_width(size_t(lib.npar), 0);
    std::vector<double> column;
    for (int n = 0; n < lib.npar; ++n) {
        // what a row of the ASCII format is cut at: a blank; looked at on every row that has its own text
        const auto look = [&](long t, long i) {
            const std::string& word = lib.word(t, i, n);
            if (word.find_first_of(" \t#") != std::string::npos) {
                throw Error(name + ": parameter " + std::to_string(n + 1) + " of template " + std::to_string(t) + (i > 0 ? " on row " + std::to_string(i) : std::string()) +
                            " is the text \"" + word + "\", with a blank or a '#' in it: the ASCII format cannot hold that");
            }
            if (!word.empty()) {
                text[size_t(n)] = 1;
                text_width[size_t(n)] = std::max(text_width[size_t(n)], int(word.size()) + 2);
            }
        };
        if (lib.text_on_rows(n)) {
            for (long t = 0; t < lib.ntpl; ++t) {
                for (long i = 0; i < lib.nchan; ++i) look(t, i);
            }
        } else {
            for (long t = 0; t < lib.ntpl; ++t) look(t, 0);
        }
        if (!text[size_t(n)]) {
            column.clear();
            if (lib.has_rows()) {
                // the numbers of every row: their format gives all of them back
                column.reserve(size_t(lib.ntpl) * size_t(lib.nchan));
                for (long t = 0; t < lib.ntpl; ++t) {
                    for (long i = 0; i < lib.nchan; ++i) column.push_back(lib.row_par(t, i)[n]);
                }
            } else {
                for (long t = 0; t < lib.ntpl; ++t) column.push_back(lib.par(t)[n]);
            }
            format[size_t(n) + 2] = format_of(column);
        }
    }

    // a '#' and a blank before every line: michi2 v05 reads no header line that has not the blank
    for (const std::string& line : lines) stream << "# " << line << '\n';
    std::string row;
    char cell[64];
    const auto put = [&](double value, const NumberFormat& how) {
        const int written = how.digits < 0 ? std::snprintf(cell, sizeof cell, "%*.0f", how.width, value)
                                           : std::snprintf(cell, sizeof cell, "%*.*e", how.width, how.digits, value);
        row.append(cell, size_t(written));
    };
    for (long t = 0; t < lib.ntpl; ++t) {
        for (long i = 0; i < lib.nchan; ++i) {
            row.clear();
            put(lib.x[size_t(i)], format[0]);
            put(lib.row(t)[i], format[1]);
            for (int n = 0; n < lib.npar; ++n) {
                if (text[size_t(n)]) {
                    const std::string& word = lib.word(t, i, n);
                    row += ' ';
                    row += word;
                    row.append(size_t(text_width[size_t(n)]) - 1 - word.size(), ' ');
                } else {
                    put(lib.has_rows() ? lib.row_par(t, i)[n] : lib.par(t)[n], format[size_t(n) + 2]);
                }
            }
            row += '\n';
            stream << row;
        }
    }
    if (!stream) throw Error("cannot write " + name);
}

Library read_library(const std::string& path) {
    // the first bytes of the file say what it is (library_format): "SIMPLE  ="
    // a FITS file, the two bytes of gzip a gzipped one (the core knows no other
    // gzipped format), the signature of HDF5, else the ASCII format
    const std::string format = library_format(path);
    if (format.empty()) throw Error("cannot read " + path);
    if (format == "fits" || format == "fits.gz") return read_fits_library(path);
    if (format == "hdf5") return read_hdf5_library(path);
    std::ifstream stream(path, std::ios::binary);
    return read_ascii_library(stream, path);
}

void write_library(const Library& library, const std::string& path, Precision precision) {
    if (ends_with(path, ".fits") || ends_with(path, ".fits.gz")) {
        write_fits_library(library, path, precision);
    } else if (ends_with(path, ".h5") || ends_with(path, ".hdf5")) {
        write_hdf5_library(library, path, precision);
    } else {
        std::ofstream stream(path, std::ios::binary);
        write_ascii_library(library, stream, path);
    }
}

namespace {

std::string lowered(std::string text) {
    for (char& c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return text;
}

/// What a flag says a point is; throws on a word that says nothing.
PointKind point_kind(const std::string& word, const std::string& name) {
    const std::string flag = lowered(word);
    if (flag == "d" || flag == "det" || flag == "detection") return PointKind::Detection;
    if (flag == "u" || flag == "upper" || flag == "lim" || flag == "limit" || flag == "<") return PointKind::UpperLimit;
    if (flag == "i" || flag == "ignore" || flag == "ignored" || flag == "ign" || flag == "?") return PointKind::Ignored;
    throw Error(name + ": not a flag for a point (d, u or i): \"" + word + "\"");
}

}  // namespace

Observation read_observation(std::istream& stream, const std::string& name) {
    if (!stream) throw Error("cannot read " + name);
    Observation obs;
    long flag_column = 0;  // 0: no column says what a point is
    std::string line;
    // the header: the leading '#' lines, one of which may name the flag column
    while (std::getline(stream, line)) {
        const std::string text = trim(line);
        if (text.empty()) continue;
        if (text[0] != '#') break;
        auto words = split(text.substr(1));
        if (words.size() >= 3 && lowered(words[0]) == "flag" && lowered(words[1]) == "column") {
            try {
                flag_column = integer(words[2]);
            } catch (const Error& error) {
                throw Error(name + ": \"" + text + "\": " + error.what());
            }
            if (flag_column < 4) throw Error(name + ": \"" + text + "\": the flag column comes after x, y and the error");
        }
    }
    const auto take = [&](const std::string& text) {
        auto tokens = split(text);
        if (tokens.size() < 3) throw Error(name + ": a row needs three numbers (x, y, error): \"" + text + "\"");
        obs.x.push_back(number(tokens[0]));
        PointKind kind = PointKind::Detection;
        // "<limit": an upper limit, wherever the flags are
        if (tokens[1][0] == '<') {
            kind = PointKind::UpperLimit;
            tokens[1].erase(0, 1);
        }
        obs.y.push_back(number(tokens[1]));
        obs.yerr.push_back(number(tokens[2]));
        if (flag_column > 0) {
            if (size_t(flag_column) > tokens.size()) throw Error(name + ": a row has nothing in the flag column: \"" + text + "\"");
            const PointKind said = point_kind(tokens[size_t(flag_column) - 1], name);
            if (kind == PointKind::UpperLimit && said == PointKind::Detection) throw Error(name + ": a point written as <limit is not a detection: \"" + text + "\"");
            if (said != PointKind::Detection) kind = said;
        }
        obs.kind.push_back(kind);
    };
    if (!line.empty() && line[0] != '#') take(trim(line));
    for_each_data_row(stream, [&](const std::string& text, const std::string&) { take(text); });
    if (obs.x.empty()) throw Error(name + ": no data rows");
    // a point that counts needs an error; an ignored one is not looked at
    for (size_t i = 0; i < obs.kind.size(); ++i) {
        if (obs.kind[i] != PointKind::Ignored && !(obs.yerr[i] > 0.0)) throw Error(name + ": every error must be positive, row " + std::to_string(i + 1));
    }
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
    // Rows of one wavelength -- a curve printed to few decimals has them -- are one row, the mean of their transmissions; the
    // spline needs its wavelengths strictly increasing.
    FilterCurve merged;
    std::vector<double> count;
    for (size_t i = 0; i < curve.x.size(); ++i) {
        if (!merged.x.empty() && curve.x[i] < merged.x.back()) {
            throw Error(name + ": the wavelengths of a filter curve must not decrease (data row " + std::to_string(i + 1) + ")");
        }
        if (!merged.x.empty() && curve.x[i] == merged.x.back()) {
            count.back() += 1.0;
            merged.y.back() += (curve.y[i] - merged.y.back()) / count.back();
        } else {
            merged.x.push_back(curve.x[i]);
            merged.y.push_back(curve.y[i]);
            count.push_back(1.0);
        }
    }
    if (merged.x.size() < 2) throw Error(name + ": a filter curve needs at least two rows of two numbers");
    return merged;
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
