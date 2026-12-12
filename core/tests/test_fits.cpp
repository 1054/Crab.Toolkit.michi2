// A library in the FITS format: written and read back by the core, to the bit
// in float64 and within 6e-8 in float32; gzipped; known by what the file
// starts with; and what is refused.

#include "check.hpp"
#include "library_checks.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#if MICHI2_HAVE_FITS
#include <fitsio.h>
#endif

using namespace michi2;
using namespace library_checks;

namespace {

std::string read_all(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>());
}

#if MICHI2_HAVE_FITS

/// A FITS file that is not a library of michi2: an image and nothing else.
std::string plain_fits(const std::string& path) {
    fitsfile* made = nullptr;
    int status = 0;
    CHECK(fits_create_file(&made, path.c_str(), &status) == 0);
    long axes = 1;
    fits_create_img(made, DOUBLE_IMG, 1, &axes, &status);
    double value = 1.0;
    ffpprd(made, 0, 1, 1, &value, &status);
    fits_close_file(made, &status);
    CHECK(status == 0);
    return path;
}

/// The file with one of the 80 characters of one of its cards written over:
/// to make a file that says something else, without asking CFITSIO to edit a
/// file (the one this was written with does not write the change out).
std::string with_card(const std::string& path, const std::string& key, const std::string& card) {
    std::string text = read_all(path);
    // the card starts at a multiple of 80, with the keyword and "=" or a blank after it
    size_t at = std::string::npos;
    for (size_t start = 0; start + 80 <= text.size(); start += 80) {
        if (text.compare(start, key.size(), key) == 0 && (text[start + key.size()] == '=' || text[start + key.size()] == ' ')) {
            at = start;
            break;
        }
    }
    CHECK(at != std::string::npos);
    text.replace(at, 80, card.substr(0, 80));
    std::ofstream out(path, std::ios::binary);
    out << text;
    return path;
}

/// A library of many templates of many channels, all within the range of float32.
Library many() {
    Library lib;
    lib.path = "many";
    lib.nchan = 1221;
    lib.ntpl = 600;
    for (long t = 0; t < lib.ntpl; ++t) {
        for (long i = 0; i < lib.nchan; ++i) lib.values.push_back((1.0 + 0.01 * double(i)) * std::pow(1.1, double(t % 50)));
    }
    for (long i = 0; i < lib.nchan; ++i) lib.x.push_back(0.1 + 0.01 * double(i));
    michi2::finish_library(lib, "many");
    return lib;
}

void test_written_and_read_back() {
    const Library lib = toy();
    const std::string path = scratch("toy.fits");
    write_library(lib, path);
    CHECK(read_all(path).compare(0, 10, "SIMPLE  = ") == 0);
    const Library back = read_library(path);
    CHECK(same_library(back, lib));
    CHECK(back.path == path);
    // written again: the same file to the bit
    const std::string first = read_all(path);
    write_library(lib, path);
    CHECK(read_all(path) == first);
    // an existing file is replaced, whatever it was
    { std::ofstream other(path, std::ios::binary); other << "not a FITS file at all"; }
    write_library(lib, path);
    CHECK(read_all(path) == first);
    remove(path);
}

void test_float32() {
    // a number above what float32 holds: not written, and no file left
    Library huge = many();
    huge.values[7] = 1e39;
    CHECK_THROWS(write_library(huge, scratch("huge_f32.fits"), Precision::Float32));
    CHECK(!std::filesystem::exists(scratch("huge_f32.fits")));
    // a number far below what float32 keeps with its precision: 0 there, and that is allowed
    const std::string small = scratch("small_f32.fits");
    Library tiny = many();
    tiny.values[7] = 1e-300;
    tiny.column_name = {"x", "y"};
    tiny.column_unit = {"", ""};
    write_library(tiny, small, Precision::Float32);
    const Library small_back = read_library(small);
    CHECK(same_library(small_back, tiny, true));
    CHECK(small_back.values[7] == 0.0);
    remove(small);
    Library lib = many();
    lib.column_name = {"x", "y"};
    lib.column_unit = {"", ""};
    const std::string whole = scratch("many_f64.fits"), compact = scratch("many_f32.fits");
    write_library(lib, whole);
    write_library(lib, compact, Precision::Float32);
    CHECK(same_library(read_library(compact), lib, true));
    // half the room
    CHECK(read_all(compact).size() < read_all(whole).size() * 3 / 5);
    // and not float64: some value is not what it was
    bool differs = false;
    const Library back = read_library(compact);
    for (size_t i = 0; i < lib.values.size(); ++i) differs = differs || back.values[i] != lib.values[i];
    CHECK(differs);
    // no library of 0 templates or channels
    remove(whole);
    remove(compact);
}

void test_gzipped() {
    const Library lib = toy();
    const std::string path = scratch("toy.fits.gz");
    write_library(lib, path);
    CHECK(read_all(path).compare(0, 2, "\x1f\x8b") == 0);
    CHECK(same_library(read_library(path), lib));
    // read_library knows the file by what it starts with, not by its name
    const std::string other = scratch("toy.gzipped");
    std::filesystem::copy_file(path, other, std::filesystem::copy_options::overwrite_existing);
    CHECK(same_library(read_library(other), lib));
    remove(path);
    remove(other);
}

void test_never_ascii() {
    // a library that was not read from an ASCII file: no header lines, and a
    // text with blanks in it, which the ASCII format cannot hold
    Library lib = toy();
    lib.header_lines.clear();
    lib.header.clear();
    lib.column_name.clear();
    lib.column_unit.clear();
    lib.param_text[4] = "C I";
    const std::string path = scratch("never_ascii.fits");
    write_library(lib, path);
    const Library back = read_library(path);
    // its columns: "x" and "y", and the names of its parameters with their units
    lib.column_name = {"x", "y", "T_{kin}", "Name_{species}", "flag"};
    lib.column_unit = {"", "", "K", "", ""};
    CHECK(same_library(back, lib));
    CHECK(back.header_lines.empty() && back.header.empty());
    CHECK(back.text(1, 1) == "C I");
    // not as ASCII: the text has a blank, and no file is left behind
    CHECK_THROWS(write_library(lib, scratch("never_ascii.SED")));
    CHECK(!std::filesystem::exists(scratch("never_ascii.SED")));
    remove(path);
}

void test_refused() {
    // a FITS file that is not a library of michi2
    const std::string plain = scratch("plain.fits");
    plain_fits(plain);
    CHECK_THROWS(read_library(plain));
    // a library with an extension more: a conversion would lose it. Made by
    // putting the extension of another file after it.
    const std::string extra = scratch("extra.fits"), more = scratch("more.fits");
    write_library(toy(), extra);
    {
        fitsfile* made = nullptr;
        int status = 0;
        fits_create_file(&made, more.c_str(), &status);
        long axes = 0;
        fits_create_img(made, BYTE_IMG, 0, &axes, &status);  // an empty primary array
        axes = 2;
        fits_create_img(made, DOUBLE_IMG, 1, &axes, &status);
        fits_write_key_str(made, "EXTNAME", "LINES", "", &status);
        fits_close_file(made, &status);
        CHECK(status == 0);
        const std::string tail = read_all(more);
        std::ofstream out(extra, std::ios::binary | std::ios::app);
        out << tail.substr(2880);
    }
    CHECK_THROWS(read_library(extra));
    // written in another version of the format
    const std::string other = scratch("other_version.fits");
    write_library(toy(), other);
    with_card(other, "MICHIVER", "MICHIVER=                    2 / version of the format");
    CHECK_THROWS(read_library(other));
    // the keywords do not describe the data: NCHAN says 4
    const std::string wrong = scratch("wrong_nchan.fits");
    write_library(toy(), wrong);
    with_card(wrong, "NCHAN", "NCHAN   =                    4 / number of channels");
    CHECK_THROWS(read_library(wrong));
    // there is no file
    CHECK_THROWS(read_library(scratch("no_such_file.fits")));
    for (const std::string& path : {plain, extra, more, other, wrong}) remove(path);
}

void test_the_parameters_of_every_row() {
    const Library lib = lines();
    const std::string path = scratch("lines.fits");
    write_library(lib, path);
    // version 2 of the format: after PARAMS comes ROWS, with the parameters that are not the same on every row of a template
    fitsfile* fits = nullptr;
    int status = 0;
    CHECK(fits_open_file(&fits, path.c_str(), READONLY, &status) == 0);
    int version = 0, nrowpar = 0, count = 0, type = 0, columns = 0, kind = 0;
    char comment[FLEN_COMMENT] = {};
    char name[FLEN_VALUE] = {};
    fits_read_key(fits, TINT, "MICHIVER", &version, comment, &status);
    fits_read_key(fits, TINT, "NROWPAR", &nrowpar, comment, &status);
    fits_get_num_hdus(fits, &count, &status);
    fits_movabs_hdu(fits, 4, &type, &status);
    fits_read_key_str(fits, "EXTNAME", name, comment, &status);
    fits_read_key_str(fits, "TTYPE1", name, comment, &status);
    const std::string first_column = name;
    fits_read_key_str(fits, "TTYPE2", name, comment, &status);
    const std::string second_column = name;
    long rows = 0, repeat = 0, width = 0;
    fits_get_num_rows(fits, &rows, &status);
    fits_get_num_cols(fits, &columns, &status);
    fits_get_coltype(fits, 1, &kind, &repeat, &width, &status);
    const int kind_of_the_names = kind;
    const long width_of_the_names = width;
    fits_close_file(fits, &status);
    CHECK(status == 0);
    CHECK(version == 2 && nrowpar == 3 && count == 6);
    CHECK(rows == 6 && columns == 3 && kind_of_the_names == TSTRING && width_of_the_names == 2);
    CHECK(first_column == "Name_{species}" && second_column == "tau");
    CHECK(same_library(read_library(path), lib));
    // gzipped too; and compact, where the parameters are kept whole as ever
    const std::string zipped = scratch("lines.fits.gz"), compact = scratch("lines32.fits");
    write_library(lib, zipped);
    write_library(lib, compact, Precision::Float32);
    CHECK(same_library(read_library(zipped), lib));
    CHECK(same_library(read_library(compact), lib, true));
    // a file of version 2 that says it is of version 1: refused, for it has NROWPAR
    const std::string lied = scratch("lines_lied.fits");
    write_library(lib, lied);
    with_card(lied, "MICHIVER", "MICHIVER=                    1 / version of the format");
    CHECK_THROWS(read_library(lied));
    for (const std::string& file : {path, zipped, compact, lied}) remove(file);
}

void test_ascii_by_the_file() {
    // read_library reads the ASCII format too, and tells it by the file
    const Library lib = toy();
    const std::string path = scratch("toy.SED");
    write_library(lib, path);
    CHECK(read_all(path)[0] == '#');
    CHECK(same_library(read_library(path), lib));
    remove(path);
}

#endif  // MICHI2_HAVE_FITS

}  // namespace

static void run_tests() {
#if MICHI2_HAVE_FITS
    test_written_and_read_back();
    test_float32();
    test_gzipped();
    test_never_ascii();
    test_refused();
    test_ascii_by_the_file();
    test_the_parameters_of_every_row();
#else
    if (!have_fits()) std::printf("SKIPPED: the core was built without CFITSIO\n");
#endif
}

TEST_MAIN()
