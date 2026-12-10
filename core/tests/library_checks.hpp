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

/// An ASCII library with everything a format has to carry: a channel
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
