// Reading an ASCII library in the format of michi2 v05: header, data, the
// parameter grid, and the files that must be refused.

#include "michi2/michi2.hpp"

#include "check.hpp"

#include <sstream>
#include <string>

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
    return read_library(stream, "memory");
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

}  // namespace

static void run_tests() {
    test_header_data_and_parameters();
    test_bad_files_are_refused();
    test_one_template_grid();
}

TEST_MAIN()
