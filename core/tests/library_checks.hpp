// For the tests of the formats of a library: a library with everything a
// format has to carry, and the check that a library read back is the one
// that was written. Include after check.hpp.

#pragma once

#include "michi2/michi2.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <sstream>
#include <string>
#include <vector>

namespace library_checks {

using michi2::Library;

/// An ASCII library with everything a format has to carry but the parameters of every row (`lines_text`): a channel
/// coordinate that is not sorted, a grid of parameters with a text parameter
/// on it, a parameter that is not on the grid, NaN, a negative zero, the
/// smallest normal number, a number that needs all the 17 digits, header
/// lines with several pairs on one line and a line of text, and a unit "---"
/// (none) among the units. Two templates of five channels.
inline const char* toy_text() {
    return
        "# 2026-12-10 12:00:00\n"
        "# NVAR = 2 # Variable X Y\n"
        "# TVAR1 = nu # a frequency, say\n"
        "# NVAR1 = 5 # NVAR2 = 2 # NPAR = 3\n"
        "# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5\n"
        "# TPAR1 = T_{kin} # TPAR2 = Name_{species} # TPAR3 = flag\n"
        "# NPAR1 = 2 # NPAR2 = 1 # NPAR3 = 1\n"
        "#\n"
        "# what the numbers mean, in a line of text\n"
        "# nu        flux       T_kin      name       flag\n"
        "# GHz       Jy         K          ---\n"
        "  3.000000e+01   1.0000000000000002e-01    1.5    CO     1.250e-01\n"
        "  1.000000e+01   0.000000e+00               1.5    CO     1.250e-01\n"
        "  2.000000e+01  -0.000000e+00               1.5    CO     1.250e-01\n"
        "  5.000000e+01   2.2250738585072014e-308   1.5    CO     1.250e-01\n"
        "  4.000000e+01              nan            1.5    CO     1.250e-01\n"
        "  3.000000e+01  -1.500000e+00               2.5    CI              nan\n"
        "  1.000000e+01   2.500000e+300              2.5    CI              nan\n"
        "  2.000000e+01   1.000000e-300              2.5    CI              nan\n"
        "  5.000000e+01   0.000000e+00               2.5    CI              nan\n"
        "  4.000000e+01   6.024000e+23               2.5    CI              nan\n";
}

/// The toy library, read from its ASCII text.
inline Library toy() {
    std::istringstream stream(toy_text());
    return michi2::read_ascii_library(stream, "toy");
}

/// An ASCII library of line ladders with parameters that are not the same on every row of a template: the name of
/// the species, the optical depth (NaN once) and the J of the line, on three lines -- a row a line -- of two templates.
inline const char* lines_text() {
    return
        "# 2026-12-13 09:00:00\n"
        "# NVAR = 2\n"
        "# TVAR1 = X_species\n"
        "# TVAR2 = S_species\n"
        "# NVAR1 = 3 # NVAR2 = 2 # NPAR = 4\n"
        "# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5 # CPAR4 = 6\n"
        "# TPAR1 = T_{kin} # TPAR2 = Name_{species} # TPAR3 = tau # TPAR4 = J\n"
        "# NPAR1 = 2 # NPAR2 = 1 # NPAR3 = 1 # NPAR4 = 1\n"
        "#\n"
        "# X_species  S_species  T_Kin  Name_species  tau  J\n"
        "  101001000  1.000e+00  10.0  CO  2.500e-01  1\n"
        "  101002001  5.000e-01  10.0  CO  1.250e-01  2\n"
        "  102001000  2.500e-01  10.0  CI  nan         1\n"
        "  101001000  2.000e+00  20.0  CO  5.000e-01  1\n"
        "  101002001  1.000e+00  20.0  CO  2.500e-01  2\n"
        "  102001000  5.000e-01  20.0  CI  1.000e-03  1\n";
}

/// The library of lines, read from its ASCII text.
inline Library lines() {
    std::istringstream stream(lines_text());
    return michi2::read_ascii_library(stream, "lines");
}

inline bool same(const std::string& a, const std::string& b) { return a == b; }

inline bool same(double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); }

template <typename T>
bool same(const std::vector<T>& a, const std::vector<T>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (!same(a[i], b[i])) return false;
    }
    return true;
}

/// Whether two libraries are the same one, to the bit, except for where they
/// came from. With `float32` the values need only be within 6e-8 (relative)
/// of the other's -- or the number float32 makes of them where they are too
/// small for that --, NaN for NaN and zero for zero. A line for every field
/// that differs.
inline bool same_library(const Library& a, const Library& b, bool float32 = false) {
    int differences = 0;
    const auto field = [&](const char* name, bool equal) {
        if (!equal) {
            std::fprintf(stderr, "  %s differs\n", name);
            ++differences;
        }
    };
    field("nchan", a.nchan == b.nchan);
    field("ntpl", a.ntpl == b.ntpl);
    field("npar", a.npar == b.npar);
    field("x", same(a.x, b.x));
    field("order", same(a.order, b.order));
    field("xmin", a.xmin == b.xmin);
    field("xmax", a.xmax == b.xmax);
    field("params", same(a.params, b.params));
    field("param_text", same(a.param_text, b.param_text));
    field("par_name", same(a.par_name, b.par_name));
    field("par_unit", same(a.par_unit, b.par_unit));
    field("npar_values", same(a.npar_values, b.npar_values));
    field("par_values", a.par_values.size() == b.par_values.size() && std::equal(a.par_values.begin(), a.par_values.end(), b.par_values.begin(), same<double>));
    field("column_name", same(a.column_name, b.column_name));
    field("column_unit", same(a.column_unit, b.column_unit));
    field("header", a.header == b.header);
    field("header_lines", same(a.header_lines, b.header_lines));
    if (!float32) {
        field("values", same(a.values, b.values));
    } else {
        bool close = a.values.size() == b.values.size();
        for (size_t i = 0; close && i < a.values.size(); ++i) {
            const double x = a.values[i], y = b.values[i];
            // within 6e-8, or the number float32 makes of it where it is too small for that (0 as a rule)
            close = (std::isnan(x) && std::isnan(y)) || (std::signbit(x) == std::signbit(y) && std::fabs(y - x) <= 6e-8 * std::fabs(x)) ||
                    (float(x) == float(y));
        }
        field("values within 6e-8", close);
    }
    // the parameters of every row: a library that has them has at least one parameter that is not the same on every row
    // of a template; any other library has its template's parameters on every row
    {
        bool same_rows = true;
        if (a.has_rows() != b.has_rows()) {
            const Library& with = a.has_rows() ? a : b;
            const std::vector<bool> on_rows = michi2::row_parameters(with);
            for (bool varies : on_rows) same_rows = same_rows && !varies;
        } else if (a.has_rows()) {
            same_rows = same(a.row_params, b.row_params);
        }
        for (int n = 0; n < a.npar && same_rows; ++n) {
            const bool on_a = a.text_on_rows(n), on_b = b.text_on_rows(n);
            if (on_a && on_b) same_rows = same(a.row_text[size_t(n)], b.row_text[size_t(n)]);
            else if (on_a || on_b) {
                const Library& with = on_a ? a : b;
                const Library& without = on_a ? b : a;
                for (long t = 0; t < with.ntpl && same_rows; ++t) {
                    for (long i = 0; i < with.nchan; ++i) {
                        if (with.word(t, i, n) != without.word(t, i, n)) {
                            same_rows = false;
                            break;
                        }
                    }
                }
            }
        }
        field("the parameters of the rows", same_rows);
    }
    return differences == 0;
}

/// A path to write a file of the test to, in the directory of temporary
/// files; a file of that name is removed first.
inline std::string scratch(const std::string& name) {
    const std::filesystem::path path = std::filesystem::temp_directory_path() / ("michi2_test_" + name);
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
    return path.string();
}

inline void remove(const std::string& path) {
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
}

}  // namespace library_checks
