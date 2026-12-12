// A library in the FITS format (the layout is in docs/library_format.md),
// read and written with CFITSIO. Built without CFITSIO the core does neither
// and says so.

#include "formats.hpp"

#if MICHI2_HAVE_FITS
#include <fitsio.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace michi2 {

bool have_fits() {
#if MICHI2_HAVE_FITS
    return true;
#else
    return false;
#endif
}

#if MICHI2_HAVE_FITS

namespace {

/// A FITS file, open for as long as this lives unless it is closed before.
class OpenFits {
public:
    OpenFits(const std::string& path, bool writing) : path_(path) {
        int status = 0;
        // "!": a file that is there is replaced
        const int failed = writing ? fits_create_file(&file_, ("!" + path).c_str(), &status)
                                   : fits_open_file(&file_, path.c_str(), READONLY, &status);
        if (failed) throw Error(path_ + ": " + errors(status));
    }
    ~OpenFits() {
        if (file_) {
            int status = 0;
            fits_close_file(file_, &status);
        }
    }
    OpenFits(const OpenFits&) = delete;
    OpenFits& operator=(const OpenFits&) = delete;

    fitsfile* handle() const { return file_; }

    /// Written out and closed. Throws when that fails.
    void close() {
        fitsfile* file = file_;
        file_ = nullptr;
        int status = 0;
        if (fits_close_file(file, &status) != 0) throw Error(path_ + ": " + errors(status));
    }

    /// What CFITSIO says of a failed call, taken off its stack of errors.
    static std::string errors(int status) {
        std::string text;
        char line[FLEN_ERRMSG] = {};
        while (status != 0 && fits_read_errmsg(line) != 0 && line[0] != '\0') {
            if (!text.empty()) text += "; ";
            text += line;
        }
        return text.empty() ? "CFITSIO status " + std::to_string(status) : text;
    }

private:
    std::string path_;
    fitsfile* file_ = nullptr;
};

// The calls of CFITSIO under names of their own: the long names of the
// library differ between its versions (fits_write_imgdbl,
// fits_write_img_dbl), and its write calls take the array without a const.
int read_doubles(fitsfile* fits, long long first, long long count, double* values, int* status) {
    // anynul is never null: CFITSIO 4.6.3 writes through it when it meets a
    // NaN, and crashes if there is nothing there
    int anynull = 0;
    return ffgpvd(fits, 0, first, count, NAN, values, &anynull, status);
}
int read_floats(fitsfile* fits, long long first, long long count, float* values, int* status) {
    int anynull = 0;
    return ffgpve(fits, 0, first, count, NAN, values, &anynull, status);
}
int write_doubles(fitsfile* fits, long long first, long long count, const double* values, int* status) {
    return ffpprd(fits, 0, first, count, const_cast<double*>(values), status);
}
int write_floats(fitsfile* fits, long long first, long long count, const float* values, int* status) {
    return ffppre(fits, 0, first, count, const_cast<float*>(values), status);
}
int write_strings(fitsfile* fits, int column, long long rows, char** words, int* status) {
    return ffpcls(fits, column, 1, 1, rows, words, status);
}
int write_column(fitsfile* fits, int column, long long rows, const double* values, int* status) {
    return ffpcld(fits, column, 1, 1, rows, const_cast<double*>(values), status);
}

/// A string keyword written -- with fits_write_key_str, not with
/// fits_write_key_longstr: CFITSIO 4.6.3, given a comment longer than a card
/// holds after the value, ends the value with an '&' and carries the rest of
/// the comment over in a CONTINUE card, as if it were the value that was too
/// long. The comments here are short enough, and a value longer than a card
/// holds is refused.
void write_text(fitsfile* fits, const char* name, const std::string& value, const char* comment, int* status) {
    if (value.size() > 68 && *status == 0) throw Error(std::string(name) + " is \"" + value + "\": longer than the 68 characters a FITS keyword holds");
    fits_write_key_str(fits, name, value.c_str(), comment, status);
}

/// Whether the CFITSIO in use gives a subnormal float64 (|x| < 2.2e-308)
/// back as it was. The one this was written with (4.6.3) makes 0 of it. Asked
/// of a file in memory, once.
bool keeps_subnormals() {
    static const bool keeps = [] {
        fitsfile* fits = nullptr;
        int status = 0, type = 0;
        long axes = 1;
        const double smallest = 4.9406564584124654e-324;
        double back = 0.0;
        if (fits_create_file(&fits, "mem://michi2-subnormal", &status) != 0) return false;
        fits_create_img(fits, DOUBLE_IMG, 1, &axes, &status);
        write_doubles(fits, 1, 1, &smallest, &status);
        fits_movabs_hdu(fits, 1, &type, &status);
        read_doubles(fits, 1, 1, &back, &status);
        fits_close_file(fits, &status);
        return status == 0 && back == smallest;
    }();
    return keeps;
}

/// Whether any number of the library is subnormal.
bool has_subnormal(const Library& library) {
    const auto is = [](double value) { return value != 0.0 && std::fabs(value) < 2.2250738585072014e-308; };
    for (double value : library.x) {
        if (is(value)) return true;
    }
    for (double value : library.values) {
        if (is(value)) return true;
    }
    for (double value : library.params) {
        if (is(value)) return true;
    }
    for (double value : library.row_params) {
        if (is(value)) return true;
    }
    return false;
}

/// Throws when one of the calls made with `status` failed.
void check(int status, const std::string& path, const std::string& what) {
    if (status != 0) throw Error(path + ": " + what + ": " + OpenFits::errors(status));
}

/// The value of a string keyword of the current HDU, "" when there is none.
std::string text_keyword(fitsfile* fits, const std::string& name) {
    char* value = nullptr;
    char comment[FLEN_COMMENT] = {};
    int status = 0;
    // the reader of long strings, which reads the short ones too: the short
    // one of CFITSIO 4.6.3 does not survive a value written over several cards
    if (fits_read_key_longstr(fits, name.c_str(), &value, comment, &status) != 0) return {};
    std::string text = value;
    std::free(value);
    return text;
}

/// The value of an integer keyword of the current HDU; throws when there is
/// none or it is not an integer.
long integer_keyword(fitsfile* fits, const std::string& name, const std::string& path) {
    int value = 0;
    char comment[FLEN_COMMENT] = {};
    int status = 0;
    if (fits_read_key(fits, TINT, name.c_str(), &value, comment, &status) != 0) {
        throw Error(path + ": the primary header has no " + name + " that is an integer: " + OpenFits::errors(status));
    }
    return value;
}

/// The strings of a column of the current HDU, one per row (right-trimmed by CFITSIO).
std::vector<std::string> read_strings(fitsfile* fits, int column, long rows, const std::string& path, const std::string& what) {
    int status = 0, type = 0, anynull = 0;
    long repeat = 0, width = 0;
    fits_get_coltype(fits, column, &type, &repeat, &width, &status);
    check(status, path, what);
    if (type != TSTRING) throw Error(path + ": " + what + ": not a column of strings");
    const long length = repeat * width;  // of one string of the column
    std::string padded;
    padded.reserve(size_t(rows) * (size_t(length) + 1));
    std::vector<char*> pointers;
    for (long row = 0; row < rows; ++row) {
        pointers.push_back(&padded[0] + padded.size());
        padded.append(size_t(length) + 1, '\0');
    }
    ffgcvs(fits, column, 1, 1, rows, nullptr, pointers.data(), &anynull, &status);
    check(status, path, what);
    std::vector<std::string> strings;
    strings.reserve(size_t(rows));
    for (char* pointer : pointers) {
        // CFITSIO pads a string with blanks to the width of the column; they are not part of it
        std::string text(pointer);
        const size_t last = text.find_last_not_of(' ');
        strings.push_back(last == std::string::npos ? std::string() : text.substr(0, last + 1));
    }
    return strings;
}

/// A column of strings in a table of `rows` rows that is being made.
std::vector<char*> string_column(const std::vector<std::string>& strings, long width, std::string& padded) {
    padded.clear();
    padded.reserve(strings.size() * (size_t(width) + 2));
    std::vector<char*> pointers;
    for (const std::string& text : strings) {
        pointers.push_back(&padded[0] + padded.size());
        padded += text;
        padded.append(size_t(width) + 2 - text.size(), '\0');
    }
    return pointers;
}

/// To where a row of a table is written: a column of a binary table is made from such strings.
std::vector<char*> c_strings(std::vector<std::string>& strings) {
    std::vector<char*> pointers;
    for (std::string& text : strings) pointers.push_back(&text[0]);
    return pointers;
}

/// The order of the extensions of a library of this version, with `parameters` saying whether it has PARAMS and `rows` whether it has ROWS.
std::vector<std::string> extensions(bool parameters, bool rows) {
    std::vector<std::string> names = {"CHANNELS"};
    if (parameters) names.push_back("PARAMS");
    if (rows) names.push_back("ROWS");
    names.push_back("TEMPLATES");
    names.push_back("HEADER");
    return names;
}

}  // namespace

Library read_fits_library(const std::string& path) {
    OpenFits open(path, false);
    fitsfile* fits = open.handle();
    int status = 0, type = 0, anynull = 0;
    const auto at = [&](const std::string& what) { check(status, path, what); };

    Library lib;
    lib.path = path;
    // ---- what the file is
    const std::string format = text_keyword(fits, "MICHIFMT");
    if (format != "MICHI2-LIB") {
        throw Error(path + ": not a library of michi2: MICHIFMT is " + (format.empty() ? "not there" : "\"" + format + "\""));
    }
    long version = integer_keyword(fits, "MICHIVER", path);
    if (version != 1 && version != 2) throw Error(path + ": written in version " + std::to_string(version) + " of the format; this core reads versions 1 and 2");
    lib.ntpl = integer_keyword(fits, "NTPL", path);
    lib.nchan = integer_keyword(fits, "NCHAN", path);
    lib.npar = int(integer_keyword(fits, "NPAR", path));
    if (lib.nchan < 1 || lib.ntpl < 1 || lib.npar < 0) throw Error(path + ": NTPL and NCHAN must be positive, and NPAR not negative");
    // ---- NROWPAR: how many parameters are not the same on every row of a template (version 2); they are in ROWS
    long nrowpar = 0;
    {
        int value = 0;
        char comment[FLEN_COMMENT] = {};
        if (fits_read_key(fits, TINT, "NROWPAR", &value, comment, &status) == 0) nrowpar = value;
        else if (status == KEY_NO_EXIST) status = 0;  // the key is not there: version 1
        at("cannot read NROWPAR");
    }
    if (nrowpar < 0 || nrowpar > lib.npar) throw Error(path + ": NROWPAR is " + std::to_string(nrowpar) + " for " + std::to_string(lib.npar) + " parameters");
    if ((version == 2) != (nrowpar > 0)) {
        throw Error(path + ": version 2 of the format has the parameters that are not the same on every row of a template (NROWPAR above 0), and version 1 has "
                           "none; this file says version " + std::to_string(version) + " and NROWPAR " + std::to_string(nrowpar));
    }
    const std::string chan_name = text_keyword(fits, "CHANNAME"), chan_unit = text_keyword(fits, "CHANUNIT");
    const std::string val_name = text_keyword(fits, "VALNAME"), val_unit = text_keyword(fits, "VALUNIT");
    lib.npar_values.assign(size_t(lib.npar), 1);
    for (int n = 0; n < lib.npar; ++n) {
        int value = 0;
        char comment[FLEN_COMMENT] = {};
        if (fits_read_key(fits, TINT, ("NPAR" + std::to_string(n + 1)).c_str(), &value, comment, &status) == 0) {
            lib.npar_values[size_t(n)] = value;
        } else if (status == KEY_NO_EXIST) {
            status = 0;  // the key is not there: a parameter with one value
        }
        at("cannot read NPAR" + std::to_string(n + 1));
    }

    // ---- the extensions: the ones this version knows, in their order. Another
    // one would be lost in a conversion, so it is not passed over.
    int count = 0;
    fits_get_num_hdus(fits, &count, &status);
    at("cannot count the extensions");
    const std::vector<std::string> wanted = extensions(lib.npar > 0, nrowpar > 0);
    const bool with_header = count == int(wanted.size()) + 1;
    if (count < int(wanted.size()) || count > int(wanted.size()) + 1) {
        throw Error(path + ": " + std::to_string(count - 1) + " extensions where the format has " + std::to_string(wanted.size() - 1) +
                    " and at most HEADER");
    }
    for (int hdu = 2; hdu <= count; ++hdu) {
        int type = 0;
        fits_movabs_hdu(fits, hdu, &type, &status);
        at("cannot go to extension " + std::to_string(hdu - 1));
        const std::string name = text_keyword(fits, "EXTNAME");
        if (name != wanted[size_t(hdu - 2)]) {
            throw Error(path + ": extension " + std::to_string(hdu - 1) + " is " + (name.empty() ? "not named" : name) + ", where the format has " +
                        wanted[size_t(hdu - 2)] + ": this version of the core does not know it, and a conversion would lose it");
        }
    }

    // ---- CHANNELS
    int bitpix = 0, naxis = 0;
    long axes[2] = {};
    fits_movabs_hdu(fits, 2, &type, &status);
    fits_get_img_param(fits, 2, &bitpix, &naxis, axes, &status);
    at("cannot read the shape of CHANNELS");
    if (naxis != 1 || axes[0] != lib.nchan) throw Error(path + ": CHANNELS is not an image of " + std::to_string(lib.nchan) + " pixels");
    lib.x.assign(size_t(lib.nchan), 0.0);
    read_doubles(fits, 1, lib.nchan, lib.x.data(), &status);
    at("cannot read CHANNELS");

    // ---- PARAMS: a column per parameter, doubles or strings
    lib.params.assign(size_t(lib.ntpl) * size_t(lib.npar), 0.0);
    lib.param_text.assign(size_t(lib.ntpl) * size_t(lib.npar), std::string());
    lib.par_name.assign(size_t(lib.npar), std::string());
    lib.par_unit.assign(size_t(lib.npar), std::string());
    if (lib.npar > 0) {
        long rows = 0;
        int columns = 0;
        fits_movabs_hdu(fits, 3, &type, &status);
        fits_get_num_rows(fits, &rows, &status);
        fits_get_num_cols(fits, &columns, &status);
        at("cannot read the shape of PARAMS");
        if (rows != lib.ntpl || columns != lib.npar) {
            throw Error(path + ": PARAMS has " + std::to_string(rows) + " rows and " + std::to_string(columns) + " columns, for " +
                        std::to_string(lib.ntpl) + " templates and " + std::to_string(lib.npar) + " parameters");
        }
        std::vector<double> column;
        for (int col = 1; col <= columns; ++col) {
            const std::string index = std::to_string(col);
            lib.par_name[size_t(col - 1)] = text_keyword(fits, "TTYPE" + index);
            lib.par_unit[size_t(col - 1)] = text_keyword(fits, "TUNIT" + index);
            if (lib.par_name[size_t(col - 1)].empty()) lib.par_name[size_t(col - 1)] = "PAR" + index;
            int kind = 0;
            long repeat = 0, width = 0;
            fits_get_coltype(fits, col, &kind, &repeat, &width, &status);
            at("cannot read the type of column " + index + " of PARAMS");
            if (kind == TSTRING) {
                // a parameter that is text: what michi2 v05 makes of it is in params, 0 as a rule
                const std::vector<std::string> strings = read_strings(fits, col, rows, path, "cannot read column " + index + " of PARAMS");
                for (long row = 0; row < rows; ++row) {
                    lib.param_text[size_t(row) * size_t(lib.npar) + size_t(col - 1)] = strings[size_t(row)];
                    lib.params[size_t(row) * size_t(lib.npar) + size_t(col - 1)] = std::strtod(strings[size_t(row)].c_str(), nullptr);
                }
            } else {
                column.assign(size_t(rows), 0.0);
                ffgcvd(fits, col, 1, 1, rows, NAN, column.data(), &anynull, &status);
                at("cannot read column " + index + " of PARAMS");
                for (long row = 0; row < rows; ++row) lib.params[size_t(row) * size_t(lib.npar) + size_t(col - 1)] = column[size_t(row)];
            }
        }
    }

    // ---- ROWS (version 2): a row a channel of a template, template after template, and a column per parameter that is not the same on
    // every row of a template -- doubles or strings. Every row has the other parameters from PARAMS.
    if (nrowpar > 0) {
        fits_movabs_hdu(fits, 4, &type, &status);
        long rows = 0;
        int columns = 0;
        fits_get_num_rows(fits, &rows, &status);
        fits_get_num_cols(fits, &columns, &status);
        at("cannot read the shape of ROWS");
        if (rows != lib.ntpl * lib.nchan || columns != nrowpar) {
            throw Error(path + ": ROWS has " + std::to_string(rows) + " rows and " + std::to_string(columns) + " columns, for " + std::to_string(lib.ntpl * lib.nchan) +
                        " rows (NTPL * NCHAN) and NROWPAR " + std::to_string(nrowpar));
        }
        lib.row_params.assign(size_t(rows) * size_t(lib.npar), 0.0);
        for (long r = 0; r < rows; ++r) {
            for (int n = 0; n < lib.npar; ++n) lib.row_params[size_t(r) * size_t(lib.npar) + size_t(n)] = lib.params[size_t(r / lib.nchan) * size_t(lib.npar) + size_t(n)];
        }
        lib.row_text.assign(size_t(lib.npar), {});
        std::vector<double> column;
        for (int col = 1; col <= columns; ++col) {
            const std::string index = std::to_string(col);
            const std::string name = text_keyword(fits, "TTYPE" + index);
            int of = -1;
            for (int n = 0; n < lib.npar && of < 0; ++n) {
                if (lib.par_name[size_t(n)] == name) of = n;
            }
            if (of < 0) throw Error(path + ": column " + index + " of ROWS is " + (name.empty() ? "not named" : name) + ", which is not a parameter of PARAMS");
            int kind = 0;
            long repeat = 0, width = 0;
            fits_get_coltype(fits, col, &kind, &repeat, &width, &status);
            at("cannot read the type of column " + index + " of ROWS");
            if (kind == TSTRING) {
                const std::vector<std::string> strings = read_strings(fits, col, rows, path, "cannot read column " + index + " of ROWS");
                for (long r = 0; r < rows; ++r) lib.row_params[size_t(r) * size_t(lib.npar) + size_t(of)] = std::strtod(strings[size_t(r)].c_str(), nullptr);
                lib.row_text[size_t(of)] = strings;
            } else {
                column.assign(size_t(rows), 0.0);
                ffgcvd(fits, col, 1, 1, rows, NAN, column.data(), &anynull, &status);
                at("cannot read column " + index + " of ROWS");
                for (long r = 0; r < rows; ++r) lib.row_params[size_t(r) * size_t(lib.npar) + size_t(of)] = column[size_t(r)];
            }
        }
    }

    // ---- TEMPLATES: an image of the channels by the templates; float32 when
    // the file is the compact kind. After CHANNELS, PARAMS when there are parameters, and ROWS (version 2).
    const int template_hdu = 2 + int(lib.npar > 0) + int(nrowpar > 0) + 1;
    fits_movabs_hdu(fits, template_hdu, &type, &status);
    fits_get_img_param(fits, 2, &bitpix, &naxis, axes, &status);
    at("cannot read the shape of TEMPLATES");
    if (naxis != 2 || axes[0] != lib.nchan || axes[1] != lib.ntpl) {
        throw Error(path + ": TEMPLATES is not an image of " + std::to_string(lib.nchan) + " pixels by " + std::to_string(lib.ntpl));
    }
    const long long count_values = static_cast<long long>(lib.ntpl) * lib.nchan;
    lib.values.assign(size_t(count_values), 0.0);
    if (bitpix == FLOAT_IMG) {
        std::vector<float> data;
        data.resize(size_t(count_values));
        read_floats(fits, 1, count_values, data.data(), &status);
        at("cannot read TEMPLATES");
        lib.values.assign(data.begin(), data.end());
    } else {
        read_doubles(fits, 1, count_values, lib.values.data(), &status);
        at("cannot read TEMPLATES");
    }

    // ---- HEADER, when there is one
    if (with_header) {
        fits_movabs_hdu(fits, template_hdu + 1, &type, &status);
        long rows = 0;
        fits_get_num_rows(fits, &rows, &status);
        at("cannot read the shape of HEADER");
        lib.header_lines = read_strings(fits, 1, rows, path, "cannot read HEADER");
    }

    std::vector<std::string> names = {chan_name, val_name}, units = {chan_unit, val_unit};
    names.insert(names.end(), lib.par_name.begin(), lib.par_name.end());
    units.insert(units.end(), lib.par_unit.begin(), lib.par_unit.end());
    give_columns(lib, names, units);
    finish_library(lib, path);
    return lib;
}

void write_fits_library(const Library& library, const std::string& path, Precision precision) {
    check_sizes(library, path);
    // a file that would not read back as it was written is not written
    if (precision == Precision::Float64 && !keeps_subnormals() && has_subnormal(library)) {
        throw Error(path + ": the library has a subnormal number (|x| < 2.2e-308), which the CFITSIO of this system reads back as 0; the HDF5 format keeps it");
    }
    if (precision == Precision::Float32) {
        // what is below 1.2e-38 becomes 0 in float32, which the compact format
        // allows; what is above what float32 holds is refused
        const double above = first_above_float32(library);
        if (above != 0.0) {
            char text[40];
            std::snprintf(text, sizeof text, "%.6g", above);
            throw Error(path + ": the library has the number " + text + ", above what float32 holds (3.4e38 in magnitude)");
        }
    }
    check_parameter_names(library, path);
    std::vector<std::string> names, units;
    columns_of(library, names, units);
    for (std::string& unit : units) unit = plain_unit(unit);
    // a file that is not written whole is not left there
    try {
        OpenFits open(path, true);
        fitsfile* fits = open.handle();
        int status = 0;
        const auto at = [&](const std::string& what) { check(status, path, what); };

        // the empty primary array, said to be one before any keyword is
        // written: with a keyword written first, CFITSIO 4.6.3 makes a file
        // it cannot read back
        long axes[2] = {library.nchan, 0};
        fits_create_img(fits, BYTE_IMG, 0, axes, &status);
        at("cannot start the file");

        // ---- what the file is
        // version 2 of the format when the library has parameters that are not the same on every row of a template: they go in ROWS
        const std::vector<bool> on_rows = row_parameters(library);
        int nrowpar = 0;
        for (bool varies : on_rows) nrowpar += varies ? 1 : 0;
        write_text(fits, "MICHIFMT", "MICHI2-LIB", "a library of templates for michi2", &status);
        int number = nrowpar > 0 ? 2 : 1;
        fits_write_key(fits, TINT, "MICHIVER", &number, "version of the format", &status);
        write_text(fits, "PREC", precision == Precision::Float64 ? "float64" : "float32", "what TEMPLATES holds", &status);
        write_text(fits, "CHANNAME", names[0].c_str(), "what the coordinate of a channel is", &status);
        write_text(fits, "CHANUNIT", units[0].c_str(), "its unit", &status);
        write_text(fits, "VALNAME", names[1].c_str(), "what the value of a template is", &status);
        write_text(fits, "VALUNIT", units[1].c_str(), "its unit", &status);
        write_text(fits, "CREATOR", "michi2-core", "the program that wrote this file", &status);
        long count = library.ntpl;
        fits_write_key(fits, TLONG, "NTPL", &count, "number of templates", &status);
        count = library.nchan;
        fits_write_key(fits, TLONG, "NCHAN", &count, "number of channels", &status);
        number = library.npar;
        fits_write_key(fits, TINT, "NPAR", &number, "number of parameters per template", &status);
        for (int n = 0; n < library.npar; ++n) {
            int values = int(library.npar_values[size_t(n)]);
            fits_write_key(fits, TINT, ("NPAR" + std::to_string(n + 1)).c_str(), &values, "values of parameter n; the first varies fastest", &status);
        }
        if (nrowpar > 0) fits_write_key(fits, TINT, "NROWPAR", &nrowpar, "parameters that are not the same on every row of a template; they are in ROWS", &status);
        at("cannot write the primary header");

        // ---- CHANNELS
        fits_create_img(fits, DOUBLE_IMG, 1, axes, &status);
        write_text(fits, "EXTNAME", "CHANNELS", "the coordinate of every channel", &status);
        write_doubles(fits, 1, library.nchan, library.x.data(), &status);
        at("cannot write CHANNELS");

        std::string padded;  // the strings of a column, one after the other, for CFITSIO to take
        // ---- PARAMS
        if (library.npar > 0) {
            std::vector<int> width(size_t(library.npar), 0);  // of a text parameter, 0 of a numeric one
            // the parameters of the first row of every template (in a library that has them for every row, the template's are those)
            for (long t = 0; t < library.ntpl; ++t) {
                for (int n = 0; n < library.npar; ++n) {
                    if (!library.word(t, 0, n).empty()) width[size_t(n)] = std::max(width[size_t(n)], int(library.word(t, 0, n).size()));
                }
            }
            std::vector<std::string> type = library.par_name, form(size_t(library.npar)), unit = library.par_unit;
            for (int n = 0; n < library.npar; ++n) form[size_t(n)] = width[size_t(n)] > 0 ? std::to_string(width[size_t(n)]) + "A" : "D";
            std::vector<char*> types = c_strings(type), forms = c_strings(form), units_of = c_strings(unit);
            fits_create_tbl(fits, BINARY_TBL, library.ntpl, library.npar, types.data(), forms.data(), units_of.data(), "PARAMS", &status);
            std::vector<double> column;
            for (int n = 0; n < library.npar; ++n) {
                if (width[size_t(n)] > 0) {
                    std::vector<std::string> strings;
                    strings.reserve(size_t(library.ntpl));
                    for (long t = 0; t < library.ntpl; ++t) strings.push_back(library.word(t, 0, n));
                    std::vector<char*> words = string_column(strings, width[size_t(n)], padded);
                    write_strings(fits, n + 1, library.ntpl, words.data(), &status);
                } else {
                    column.clear();
                    column.reserve(size_t(library.ntpl));
                    for (long t = 0; t < library.ntpl; ++t) column.push_back(library.par(t)[n]);
                    write_column(fits, n + 1, library.ntpl, column.data(), &status);
                }
            }
            at("cannot write PARAMS");
        }

        // ---- ROWS: the parameters that are not the same on every row of a template, on every row -- a channel of a
        // template --, template after template; a column per parameter, its name and unit as in PARAMS
        if (nrowpar > 0) {
            const long rows = library.ntpl * library.nchan;
            std::vector<int> of;  // the parameter of every column
            std::vector<int> width;  // of a text, 0 of a number
            std::vector<std::string> type, form, unit;
            for (int n = 0; n < library.npar; ++n) {
                if (!on_rows[size_t(n)]) continue;
                of.push_back(n);
                int widest = 0;
                if (library.text_on_rows(n)) {
                    for (long t = 0; t < library.ntpl; ++t) {
                        for (long i = 0; i < library.nchan; ++i) widest = std::max(widest, int(library.word(t, i, n).size()));
                    }
                }
                width.push_back(widest);
                type.push_back(library.par_name[size_t(n)]);
                form.push_back(widest > 0 ? std::to_string(widest) + "A" : "D");
                unit.push_back(library.par_unit[size_t(n)]);
            }
            std::vector<char*> types = c_strings(type), forms = c_strings(form), units_of = c_strings(unit);
            fits_create_tbl(fits, BINARY_TBL, rows, nrowpar, types.data(), forms.data(), units_of.data(), "ROWS", &status);
            std::vector<double> column;
            for (int c = 0; c < nrowpar; ++c) {
                const int n = of[size_t(c)];
                if (width[size_t(c)] > 0) {
                    std::vector<std::string> strings;
                    strings.reserve(size_t(rows));
                    for (long t = 0; t < library.ntpl; ++t) {
                        for (long i = 0; i < library.nchan; ++i) strings.push_back(library.word(t, i, n));
                    }
                    std::vector<char*> words = string_column(strings, width[size_t(c)], padded);
                    write_strings(fits, c + 1, rows, words.data(), &status);
                } else {
                    column.clear();
                    column.reserve(size_t(rows));
                    for (long t = 0; t < library.ntpl; ++t) {
                        for (long i = 0; i < library.nchan; ++i) column.push_back(library.row_par(t, i)[n]);
                    }
                    write_column(fits, c + 1, rows, column.data(), &status);
                }
            }
            at("cannot write ROWS");
        }

        // ---- TEMPLATES
        axes[0] = library.nchan;
        axes[1] = library.ntpl;
        const long long count_values = static_cast<long long>(library.ntpl) * library.nchan;
        if (precision == Precision::Float32) {
            std::vector<float> data;
            data.reserve(library.values.size());
            for (double value : library.values) data.push_back(float(value));
            fits_create_img(fits, FLOAT_IMG, 2, axes, &status);
            write_floats(fits, 1, count_values, data.data(), &status);
        } else {
            fits_create_img(fits, DOUBLE_IMG, 2, axes, &status);
            write_doubles(fits, 1, count_values, library.values.data(), &status);
        }
        write_text(fits, "EXTNAME", "TEMPLATES", "the value of every template at every channel", &status);
        at("cannot write TEMPLATES");

        // ---- HEADER, when there is something to say
        if (!library.header_lines.empty()) {
            long widest = 1;
            for (const std::string& line : library.header_lines) widest = std::max(widest, long(line.size()));
            std::vector<std::string> type = {"LINE"}, form = {std::to_string(widest) + "A"}, unit = {""};
            std::vector<char*> types = c_strings(type), forms = c_strings(form), units_of = c_strings(unit);
            fits_create_tbl(fits, BINARY_TBL, long(library.header_lines.size()), 1, types.data(), forms.data(), units_of.data(), "HEADER", &status);
            std::vector<char*> words = string_column(library.header_lines, widest, padded);
            write_strings(fits, 1, long(library.header_lines.size()), words.data(), &status);
            at("cannot write HEADER");
        }
        open.close();
    } catch (const std::exception&) {
        std::remove(path.c_str());
        throw;
    }
}

#else

Library read_fits_library(const std::string& path) {
    throw Error(path + ": a FITS library, but this build of the core was made without CFITSIO");
}

void write_fits_library(const Library&, const std::string& path, Precision) {
    throw Error(path + ": this build of the core was made without CFITSIO and does not write FITS libraries");
}

#endif

}  // namespace michi2
