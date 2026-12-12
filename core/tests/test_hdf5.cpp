// A library in the HDF5 format: written and read back by the core, to the bit
// in float64 and within 6e-8 in float32; a number CFITSIO loses kept; known by
// what the file starts with; and what is refused.

#include "check.hpp"
#include "library_checks.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

#if MICHI2_HAVE_HDF5
#include <hdf5.h>
#endif

using namespace michi2;
using namespace library_checks;

namespace {

std::string read_all(const std::string& path) {
    std::ifstream stream(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>());
}

#if MICHI2_HAVE_HDF5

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
    lib.column_name = {"x", "y"};
    lib.column_unit = {"", ""};
    finish_library(lib, "many");
    return lib;
}

void test_written_and_read_back() {
    const Library lib = toy();
    const std::string path = scratch("toy.h5");
    write_library(lib, path);
    CHECK(read_all(path).compare(0, 8, "\x89HDF\r\n\x1a\n") == 0);
    const Library back = read_library(path);
    CHECK(same_library(back, lib));
    CHECK(back.path == path);
    // written again: the same file to the bit
    const std::string first = read_all(path);
    write_library(lib, path);
    CHECK(read_all(path) == first);
    // an existing file is replaced, whatever it was
    { std::ofstream other(path, std::ios::binary); other << "not an HDF5 file at all"; }
    write_library(lib, path);
    CHECK(read_all(path) == first);
    // .hdf5 too
    const std::string other = scratch("toy.hdf5");
    write_library(lib, other);
    CHECK(same_library(read_library(other), lib));
    remove(path);
    remove(other);
}

void test_what_fits_loses() {
    // the smallest number there is: kept here, where the FITS format cannot vouch for it
    Library lib = toy();
    lib.values[3] = 4.9406564584124654e-324;
    const std::string path = scratch("subnormal.h5");
    write_library(lib, path);
    const Library back = read_library(path);
    CHECK(back.values[3] == 4.9406564584124654e-324);
    CHECK(same_library(back, lib));
    remove(path);
}

void test_float32() {
    // a number far below what float32 keeps with its precision: 0 there, and that is allowed
    const std::string small = scratch("small_f32.h5");
    Library tiny = many();
    tiny.values[7] = 1e-300;
    write_library(tiny, small, Precision::Float32);
    const Library small_back = read_library(small);
    CHECK(same_library(small_back, tiny, true));
    CHECK(small_back.values[7] == 0.0);
    remove(small);
    const Library lib = many();
    const std::string whole = scratch("many_f64.h5"), compact = scratch("many_f32.h5");
    write_library(lib, whole);
    write_library(lib, compact, Precision::Float32);
    CHECK(same_library(read_library(compact), lib, true));
    // half the room
    CHECK(read_all(compact).size() < read_all(whole).size() * 3 / 5);
    remove(whole);
    remove(compact);
}

void test_never_ascii() {
    // a library that was not read from an ASCII file: no header lines, and a
    // text with blanks in it
    Library lib = toy();
    lib.header_lines.clear();
    lib.header.clear();
    lib.column_name.clear();
    lib.column_unit.clear();
    lib.param_text[4] = "C I";
    const std::string path = scratch("never_ascii.h5");
    write_library(lib, path);
    const Library back = read_library(path);
    lib.column_name = {"x", "y", "T_{kin}", "Name_{species}", "flag"};
    lib.column_unit = {"", "", "K", "", ""};
    CHECK(same_library(back, lib));
    CHECK(back.header_lines.empty() && back.text(1, 1) == "C I");
    remove(path);
}

/// Make an HDF5 file if there is none, and do what `edit` says to it.
template <typename Edit>
void edit(const std::string& path, const Edit& edit) {
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
    hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
    if (file < 0) file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    CHECK(file >= 0);
    edit(file);
    CHECK(H5Fclose(file) >= 0);
}

void test_the_parameters_of_every_row() {
    const Library lib = lines();
    const std::string path = scratch("lines.h5");
    write_library(lib, path);
    // version 2 of the format: /rows is a table of the parameters that are not the same on every row of a template,
    // a row of it a channel of a template
    hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    CHECK(file >= 0);
    int64_t version = 0, nrowpar = 0;
    hid_t attr = H5Aopen(file, "michiver", H5P_DEFAULT);
    herr_t status = H5Aread(attr, H5T_NATIVE_LLONG, &version);
    status = herr_t(status | H5Aclose(attr));
    attr = H5Aopen(file, "nrowpar", H5P_DEFAULT);
    status = herr_t(status | H5Aread(attr, H5T_NATIVE_LLONG, &nrowpar));
    status = herr_t(status | H5Aclose(attr));
    hid_t data = H5Dopen2(file, "rows", H5P_DEFAULT);
    hid_t type = H5Dget_type(data);
    hsize_t shape[2] = {};
    hid_t space_of_rows = H5Dget_space(data);
    const int dimensions = H5Sget_simple_extent_ndims(space_of_rows);
    status = herr_t(status | H5Sget_simple_extent_dims(space_of_rows, shape, nullptr));
    const int members = int(H5Tget_nmembers(type));
    char* member = H5Tget_member_name(type, 1);
    const std::string second = member ? member : "";
    status = herr_t(status | H5Sclose(space_of_rows));
    status = herr_t(status | H5Tclose(type));
    status = herr_t(status | H5Dclose(data));
    status = herr_t(status | H5Fclose(file));
    H5free_memory(member);
    CHECK(status >= 0);
    CHECK(version == 2 && nrowpar == 3);
    CHECK(dimensions == 2 && shape[0] == 2 && shape[1] == 3 && members == 3);
    CHECK(second == "tau");
    CHECK(same_library(read_library(path), lib));
    // compact: the parameters are kept whole as ever
    const std::string compact = scratch("lines32.h5");
    write_library(lib, compact, Precision::Float32);
    CHECK(same_library(read_library(compact), lib, true));
    // a file of version 2 that says it is of version 1: refused, for it has nrowpar
    const std::string lied = scratch("lines_lied.h5");
    write_library(lib, lied);
    {
        hid_t file = H5Fopen(lied.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
        hid_t attr = H5Aopen(file, "michiver", H5P_DEFAULT);
        const int64_t one = 1;
        H5Awrite(attr, H5T_NATIVE_LLONG, &one);
        H5Aclose(attr);
        H5Fclose(file);
    }
    CHECK_THROWS(read_library(lied));
    remove(path);
    remove(compact);
    remove(lied);
}

void test_refused() {
    // an HDF5 file that is not a library of michi2: a dataset and nothing else
    const std::string plain = scratch("plain.h5");
    edit(plain, [](hid_t file) {
        const hsize_t count = 1;
        const hid_t space = H5Screate_simple(1, &count, nullptr);
        const double value = 1.0;
        const hid_t data = H5Dcreate2(file, "something", H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        H5Dwrite(data, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value);
        H5Dclose(data);
        H5Sclose(space);
    });
    CHECK_THROWS(read_library(plain));
    // a library with something more in it: a conversion would lose it
    const std::string extra = scratch("extra.h5");
    write_library(toy(), extra);
    edit(extra, [](hid_t file) {
        const hsize_t count = 1;
        const hid_t space = H5Screate_simple(1, &count, nullptr);
        const hid_t data = H5Dcreate2(file, "lines", H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        H5Dclose(data);
        H5Sclose(space);
    });
    CHECK_THROWS(read_library(extra));
    // written in another version of the format
    const std::string other = scratch("other_version.h5");
    write_library(toy(), other);
    edit(other, [](hid_t file) {
        const hid_t attr = H5Aopen(file, "michiver", H5P_DEFAULT);
        int64_t version = 2;
        H5Awrite(attr, H5T_NATIVE_LLONG, &version);
        H5Aclose(attr);
    });
    CHECK_THROWS(read_library(other));
    // the attributes do not describe the data: nchan says 4
    const std::string wrong = scratch("wrong_nchan.h5");
    write_library(toy(), wrong);
    edit(wrong, [](hid_t file) {
        const hid_t attr = H5Aopen(file, "nchan", H5P_DEFAULT);
        int64_t nchan = 4;
        H5Awrite(attr, H5T_NATIVE_LLONG, &nchan);
        H5Aclose(attr);
    });
    CHECK_THROWS(read_library(wrong));
    // a text of varying length, which the format does not have
    const std::string varying = scratch("varying.h5");
    write_library(toy(), varying);
    edit(varying, [](hid_t file) {
        CHECK(H5Ldelete(file, "params", H5P_DEFAULT) >= 0);
        const hsize_t count = 2;
        const hid_t space = H5Screate_simple(1, &count, nullptr);
        hid_t text = H5Tcopy(H5T_C_S1);
        H5Tset_size(text, H5T_VARIABLE);
        const hid_t compound = H5Tcreate(H5T_COMPOUND, 3 * sizeof(char*));
        H5Tinsert(compound, "T_{kin}", 0, text);
        H5Tinsert(compound, "Name_{species}", sizeof(char*), text);
        H5Tinsert(compound, "flag", 2 * sizeof(char*), text);
        const char* words[6] = {"1.5", "CO", "0.125", "2.5", "CI", "nan"};
        const hid_t data = H5Dcreate2(file, "params", compound, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        H5Dwrite(data, compound, H5S_ALL, H5S_ALL, H5P_DEFAULT, words);
        H5Dclose(data);
        H5Sclose(space);
        H5Tclose(compound);
        H5Tclose(text);
    });
    CHECK_THROWS(read_library(varying));
    // there is no file
    CHECK_THROWS(read_library(scratch("no_such_file.h5")));
    for (const std::string& path : {plain, extra, other, wrong, varying}) remove(path);
}

#endif  // MICHI2_HAVE_HDF5

}  // namespace

static void run_tests() {
#if MICHI2_HAVE_HDF5
    test_written_and_read_back();
    test_what_fits_loses();
    test_float32();
    test_never_ascii();
    test_refused();
    test_the_parameters_of_every_row();
#else
    if (!have_hdf5()) std::printf("SKIPPED: the core was built without HDF5\n");
#endif
}

TEST_MAIN()
