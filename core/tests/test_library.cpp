// The ASCII format of a library: reading it (header, data, the parameter
// grid, the files that must be refused) and writing it.

#include "michi2/michi2.hpp"

#include "check.hpp"
#include "library_checks.hpp"

#include <sstream>
#include <string>
#include <vector>

using namespace michi2;

namespace {

// Two values of PAR1, which varies fastest, and three of PAR2: six templates
// of four grid points. The third parameter is a word, which v05 reads as 0.
const char* HEADER =
    "# NVAR = 2\n"
    "# TVAR1 = x # TVAR2 = y\n"
    "# NVAR1 = 4 # NVAR2 = 6 # NPAR = 3\n"
    "# NPAR1 = 2 # NPAR2 = 3 # NPAR3 = 1\n"
    "# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5\n"
    "# TPAR1 = first # TPAR2 = second # TPAR3 = name\n"
    "#\n"
    "# x   y   first  second name\n"
    "# um  mJy none   none   none\n";

std::string library_text() {
    std::string text = HEADER;
    long t = 0;
    for (int second = 0; second < 3; ++second) {
        for (int first = 0; first < 2; ++first, ++t) {
            for (int i = 0; i < 4; ++i) {
                text += std::to_string(i + 1) + " " + std::to_string(10 * t + i) + " " + std::to_string(first) +
                        " " + std::to_string(second) + (t % 2 == 0 ? " A\n" : " B\n");
            }
        }
    }
    return text;
}

Library parse(const std::string& text) {
    std::istringstream stream(text);
    return read_ascii_library(stream, "memory");
}

void test_header_data_and_parameters() {
    const Library lib = parse(library_text());
    CHECK(lib.nchan == 4);
    CHECK(lib.ntpl == 6);
    CHECK(lib.npar == 3);
    CHECK(lib.header.at("NVAR1") == "4");
    CHECK(lib.header.at("TPAR3") == "name");
    CHECK(lib.xmin == 1.0);
    CHECK(lib.xmax == 4.0);
    for (long i = 0; i < 4; ++i) CHECK(lib.x[size_t(i)] == double(i + 1));
    for (long t = 0; t < 6; ++t) {
        for (long i = 0; i < 4; ++i) CHECK(lib.row(t)[i] == double(10 * t + i));
        CHECK(lib.par(t)[0] == double(t % 2));
        CHECK(lib.par(t)[1] == double(t / 2));
        CHECK(lib.par(t)[2] == 0.0);
        CHECK(lib.subindex(t, 0) == t % 2);
        CHECK(lib.subindex(t, 1) == t / 2);
        CHECK(lib.subindex(t, 2) == 0);
    }
    CHECK(lib.stride(0) == 1);
    CHECK(lib.stride(1) == 2);
    CHECK(lib.stride(2) == 6);
    CHECK(lib.npar_values == std::vector<long>({2, 3, 1}));
    CHECK(lib.par_values[0] == std::vector<double>({0.0, 1.0}));
    CHECK(lib.par_values[1] == std::vector<double>({0.0, 1.0, 2.0}));
    CHECK(lib.par_values[2] == std::vector<double>({0.0}));
    CHECK(lib.par_name == std::vector<std::string>({"first", "second", "name"}));
    CHECK(lib.par_unit == std::vector<std::string>({"none", "none", "none"}));
    CHECK(lib.column_name == std::vector<std::string>({"x", "y", "first", "second", "name"}));
}

void test_bad_files_are_refused() {
    // the parameter counts do not multiply up to NVAR2
    std::string bad = library_text();
    bad.replace(bad.find("# NPAR1 = 2"), 11, "# NPAR1 = 4");
    CHECK_THROWS(parse(bad));
    // a missing NVAR1
    bad = library_text();
    bad.erase(bad.find("# NVAR1 = 4"), std::string("# NVAR1 = 4").size());
    CHECK_THROWS(parse(bad));
    // too few data rows
    bad = library_text();
    bad.resize(bad.size() - 40);
    CHECK_THROWS(parse(bad));
}

void test_one_template_grid() {
    // A grid that is increasing, one template: no parameter grid to check.
    const std::string text =
        "# NVAR1 = 3 # NVAR2 = 1 # NPAR = 1\n# NPAR1 = 1 # CPAR1 = 3\n# x y p\n# a b c\n"
        "1 10 7\n2 20 7\n3 30 7\n";
    const Library lib = parse(text);
    CHECK(lib.ntpl == 1);
    CHECK(lib.par_values[0] == std::vector<double>({7.0}));
    CHECK(lib.row(0)[2] == 30.0);
}

// ---- the other formats of a library start from the ASCII one

/// The library as the core writes it in the ASCII format.
std::string written(const Library& library) {
    std::ostringstream stream;
    write_ascii_library(library, stream, "written");
    return stream.str();
}

/// The lines of the data rows of a text in the ASCII format.
std::vector<std::string> data_rows(const std::string& text) {
    std::istringstream stream(text);
    std::string line;
    std::vector<std::string> rows;
    while (std::getline(stream, line)) {
        if (!line.empty() && line[0] != '#') rows.push_back(line);
    }
    return rows;
}

/// The digits after the point of the numbers of a column of the data rows
/// (0: the channels, 1: the values, 2 and up: the parameters); -1 when they
/// are written as the whole numbers they are.
int digits_of(const Library& library, size_t column) {
    std::istringstream row(data_rows(written(library)).front());
    std::string token;
    for (size_t i = 0; i <= column; ++i) row >> token;
    const size_t e = token.find('e');
    return e == std::string::npos ? -1 : int(e) - 2;
}

void test_the_toy_library() {
    // what the readers of the other formats start from
    const Library lib = library_checks::toy();
    CHECK(lib.header_lines.size() == 11);
    CHECK(lib.header.size() == 14);  // every "KEY = value", several on a line
    CHECK(lib.header.at("NVAR2") == "2" && lib.header.at("TPAR3") == "flag");
    CHECK(lib.x[0] == 30.0 && lib.order[0] == 1);
    CHECK(lib.values[0] == 0.1 + 1e-17 && lib.values[3] == 2.2250738585072014e-308 && std::signbit(lib.values[2]));
    CHECK(lib.params[2] == 0.125);
    CHECK(lib.text(0, 0).empty() && lib.text(0, 1) == "CO" && lib.text(1, 1) == "CI" && lib.text(1, 2).empty());
    CHECK(lib.par_name == std::vector<std::string>({"T_{kin}", "Name_{species}", "flag"}));
    CHECK(lib.par_unit == std::vector<std::string>({"K", "", ""}));  // "---" is no unit
    CHECK(lib.column_name == std::vector<std::string>({"nu", "flux", "T_kin", "name", "flag"}));
    CHECK(lib.column_unit == std::vector<std::string>({"GHz", "Jy", "K", "---"}));
}

void test_writing_the_ascii_format() {
    const Library lib = library_checks::toy();
    const std::string text = written(lib);
    // read back: the same to the bit, header and all
    std::istringstream stream(text);
    CHECK(library_checks::same_library(read_ascii_library(stream, "written"), lib));
    // the header as it was, a '#' before every line
    for (const std::string& line : lib.header_lines) CHECK(text.find("# " + line + "\n") != std::string::npos);
    // the rows of one width, which michi2 v05 relies on
    std::vector<size_t> widths;
    for (const std::string& row : data_rows(text)) widths.push_back(row.size());
    CHECK(widths.size() == 10);
    for (size_t width : widths) CHECK(width == widths[0]);
    // as few digits as give every number back to the last bit, and as many as the hardest needs; whole numbers as they are
    CHECK(digits_of(lib, 1) == 16);  // numbers that need all the 17 significant digits
    Library easy = lib;
    easy.values[0] = 0.5;
    easy.values[3] = 0.5;
    CHECK(digits_of(easy, 1) == 6);  // 7 significant digits, as the libraries of v05
    easy.values[0] = 123456789.0;
    CHECK(digits_of(easy, 1) == 9);  // 10 for a number of 8 or 9 significant digits
    easy.values[0] = 0.1 + 1e-11;
    CHECK(digits_of(easy, 1) == 15);
    CHECK(digits_of(lib, 0) == -1);  // the channels are whole numbers: no exponent
    const std::string first = data_rows(written(lib)).front();
    CHECK(first.find("30") != std::string::npos && first.find("e-") != std::string::npos);  // and the values still with an exponent
}

void test_a_library_without_a_header() {
    // made by hand, no header of its own: written as ASCII it gets a header
    // that says what it is, and reads the same
    Library lib = library_checks::toy();
    lib.header_lines.clear();
    lib.header.clear();
    lib.column_name.clear();
    lib.column_unit.clear();
    const std::string text = written(lib);
    const Library back = parse(text);
    lib.header_lines = back.header_lines;
    lib.header = back.header;
    lib.column_name = back.column_name;
    lib.column_unit = back.column_unit;
    CHECK(library_checks::same_library(back, lib));
    CHECK(back.header.at("NVAR1") == "5" && back.header.at("NVAR2") == "2" && back.header.at("NPAR") == "3");
    CHECK(back.header.at("TPAR2") == "Name_{species}" && back.header.at("CPAR3") == "5" && back.header.at("NPAR1") == "2");
    CHECK(back.column_name == std::vector<std::string>({"x", "y", "T_{kin}", "Name_{species}", "flag"}));
    CHECK(back.par_unit == std::vector<std::string>({"K", "", ""}));  // the units the library had for its parameters
    CHECK(back.header.at("TVAR1") == "x");
    // a unit goes in brackets, and "---" in the line of the units where there is none
    Library units = lib;
    units.header_lines.clear();
    units.column_name = {"nu", "flux"};
    units.column_unit = {"GHz", "Jy"};
    const Library with_units = parse(written(units));
    CHECK(with_units.header.at("TVAR1") == "nu [GHz]" && with_units.header.at("TVAR2") == "flux [Jy]");
    CHECK(with_units.par_unit == std::vector<std::string>({"K", "", ""}));
}

void test_a_header_that_does_not_fit_is_refused() {
    // the header is written as it is, so it has to describe the library as it is
    const auto with = [](std::string from, std::string to) {
        Library lib = library_checks::toy();
        for (std::string& line : lib.header_lines) {
            const size_t at = line.find(from);
            if (at != std::string::npos) line.replace(at, from.size(), to);
        }
        return lib;
    };
    CHECK_THROWS(written(with("NVAR2 = 2", "NVAR2 = 7")));
    CHECK_THROWS(written(with("NVAR1 = 5", "NVAR1 = 4")));
    CHECK_THROWS(written(with("NPAR = 3", "NPAR = 2")));
    CHECK_THROWS(written(with("TPAR3 = flag", "TPAR3 = other")));
    CHECK_THROWS(written(with("CPAR3 = 5", "CPAR3 = 4")));
    CHECK_THROWS(written(with("NPAR1 = 2", "NPAR1 = 1")));
    // what a row of the format cannot hold: a text with a blank in it
    Library blank = library_checks::toy();
    blank.param_text[4] = "C I";
    CHECK_THROWS(written(blank));
    // the sizes of the library do not agree
    Library sizes = library_checks::toy();
    sizes.x.pop_back();
    CHECK_THROWS(written(sizes));
}

}  // namespace

static void run_tests() {
    test_header_data_and_parameters();
    test_bad_files_are_refused();
    test_one_template_grid();
    test_the_toy_library();
    test_writing_the_ascii_format();
    test_a_library_without_a_header();
    test_a_header_that_does_not_fit_is_refused();
}

TEST_MAIN()
