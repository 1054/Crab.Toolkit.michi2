// A library in the HDF5 format (the layout is in docs/library_format.md),
// read and written with the HDF5 library through its C interface. Built
// without it the core does neither and says so.

#include "formats.hpp"

#if MICHI2_HAVE_HDF5
#include <hdf5.h>
#endif

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace michi2 {

bool have_hdf5() {
#if MICHI2_HAVE_HDF5
    return true;
#else
    return false;
#endif
}

#if MICHI2_HAVE_HDF5

namespace {

/// HDF5 does not print its errors for as long as this lives: they are thrown,
/// with what was being done.
class Quiet {
public:
    Quiet() {
        H5Eget_auto2(H5E_DEFAULT, &print_, &data_);
        H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
    }
    ~Quiet() { H5Eset_auto2(H5E_DEFAULT, print_, data_); }
    Quiet(const Quiet&) = delete;
    Quiet& operator=(const Quiet&) = delete;

private:
    H5E_auto2_t print_ = nullptr;
    void* data_ = nullptr;
};

/// A handle of HDF5, closed when this goes out of scope.
class Handle {
public:
    Handle(hid_t handle, herr_t (*close)(hid_t), const std::string& path, const std::string& what)
        : handle_(handle), close_(close) {
        if (handle < 0) throw Error(path + ": " + what);
    }
    ~Handle() {
        if (handle_ >= 0) close_(handle_);
    }
    Handle(const Handle&) = delete;
    Handle& operator=(const Handle&) = delete;
    hid_t get() const { return handle_; }

private:
    hid_t handle_;
    herr_t (*close_)(hid_t);
};

void need(herr_t status, const std::string& path, const std::string& what) {
    if (status < 0) throw Error(path + ": " + what);
}

/// The text that ends at the first zero, without the blanks after it (a text
/// of a fixed length is filled with zeros or blanks).
std::string up_to_zero(const char* text, size_t width) {
    std::string clean(text, text + strnlen(text, width));
    const size_t last = clean.find_last_not_of(' ');
    if (last == std::string::npos) clean.clear();
    else clean.resize(last + 1);
    return clean;
}

/// The type of a text of any length: in UTF-8, as h5py writes its texts.
hid_t long_text_type() {
    hid_t type = H5Tcopy(H5T_C_S1);
    if (type >= 0 && (H5Tset_size(type, H5T_VARIABLE) < 0 || H5Tset_cset(type, H5T_CSET_UTF8) < 0)) {
        H5Tclose(type);
        type = -1;
    }
    return type;
}

/// The type of a text of `width` bytes, filled with zeros where it is shorter.
hid_t fixed_text_type(size_t width) {
    hid_t type = H5Tcopy(H5T_C_S1);
    if (type >= 0 && (H5Tset_size(type, width) < 0 || H5Tset_strpad(type, H5T_STR_NULLPAD) < 0)) {
        H5Tclose(type);
        type = -1;
    }
    return type;
}

Handle scalar_space(const std::string& path, const std::string& what) {
    return Handle(H5Screate(H5S_SCALAR), H5Sclose, path, what);
}

void write_text(hid_t file, const char* name, const std::string& value, const std::string& path) {
    Handle type(long_text_type(), H5Tclose, path, "cannot make a type of text");
    Handle space = scalar_space(path, "cannot make a shape of nothing");
    Handle attr(H5Acreate2(file, name, type.get(), space.get(), H5P_DEFAULT, H5P_DEFAULT), H5Aclose, path, std::string("cannot make the attribute ") + name);
    const char* pointer = value.c_str();
    need(H5Awrite(attr.get(), type.get(), &pointer), path, std::string("cannot write the attribute ") + name);
}

void write_number(hid_t file, const char* name, int64_t value, const std::string& path) {
    Handle space = scalar_space(path, "cannot make a shape of nothing");
    Handle attr(H5Acreate2(file, name, H5T_STD_I64LE, space.get(), H5P_DEFAULT, H5P_DEFAULT), H5Aclose, path, std::string("cannot make the attribute ") + name);
    need(H5Awrite(attr.get(), H5T_NATIVE_LLONG, &value), path, std::string("cannot write the attribute ") + name);
}

/// An attribute that is a list: of numbers, or of texts (given as the strings `values`).
void write_list(hid_t file, const char* name, const std::vector<int64_t>& values, const std::string& path) {
    if (values.empty()) return;
    const hsize_t count = hsize_t(values.size());
    Handle space(H5Screate_simple(1, &count, nullptr), H5Sclose, path, "cannot make the shape of a list");
    Handle attr(H5Acreate2(file, name, H5T_STD_I64LE, space.get(), H5P_DEFAULT, H5P_DEFAULT), H5Aclose, path, std::string("cannot make the attribute ") + name);
    need(H5Awrite(attr.get(), H5T_NATIVE_LLONG, values.data()), path, std::string("cannot write the attribute ") + name);
}

void write_list(hid_t file, const char* name, const std::vector<std::string>& values, const std::string& path) {
    if (values.empty()) return;
    std::vector<const char*> pointers;
    for (const std::string& value : values) pointers.push_back(value.c_str());
    const hsize_t count = hsize_t(values.size());
    Handle type(long_text_type(), H5Tclose, path, "cannot make a type of text");
    Handle space(H5Screate_simple(1, &count, nullptr), H5Sclose, path, "cannot make the shape of a list");
    Handle attr(H5Acreate2(file, name, type.get(), space.get(), H5P_DEFAULT, H5P_DEFAULT), H5Aclose, path, std::string("cannot make the attribute ") + name);
    need(H5Awrite(attr.get(), type.get(), pointers.data()), path, std::string("cannot write the attribute ") + name);
}

/// Whether there is an attribute of that name.
bool has_attribute(hid_t file, const char* name, const std::string& path) {
    const htri_t there = H5Aexists(file, name);
    if (there < 0) throw Error(path + ": cannot tell whether there is the attribute " + name);
    return there > 0;
}

hsize_t list_size(hid_t attr, const char* name, const std::string& path) {
    Handle space(H5Aget_space(attr), H5Sclose, path, std::string("cannot read the shape of the attribute ") + name);
    const int dimensions = H5Sget_simple_extent_ndims(space.get());
    if (dimensions < 0 || dimensions > 1) throw Error(path + ": the attribute " + name + " is not a list");
    hsize_t count = 1;
    if (dimensions == 1) {
        if (H5Sget_simple_extent_dims(space.get(), &count, nullptr) < 0) throw Error(path + ": cannot read the shape of the attribute " + name);
    }
    return count;
}

/// The value of an attribute that is a number; `found` says whether there is one.
int64_t read_number(hid_t file, const char* name, bool& found, const std::string& path) {
    found = false;
    if (!has_attribute(file, name, path)) return 0;
    Handle attr(H5Aopen(file, name, H5P_DEFAULT), H5Aclose, path, std::string("cannot open the attribute ") + name);
    int64_t value = 0;
    need(H5Aread(attr.get(), H5T_NATIVE_LLONG, &value), path, std::string("cannot read the attribute ") + name);
    found = true;
    return value;
}

/// The texts of an attribute that is one text or a list of them, as the file
/// has them (of any length or of a fixed one, in any character set). Empty
/// when there is no such attribute.
std::vector<std::string> read_texts(hid_t file, const char* name, const std::string& path) {
    if (!has_attribute(file, name, path)) return {};
    Handle attr(H5Aopen(file, name, H5P_DEFAULT), H5Aclose, path, std::string("cannot open the attribute ") + name);
    Handle type(H5Aget_type(attr.get()), H5Tclose, path, std::string("cannot read the type of the attribute ") + name);
    if (H5Tget_class(type.get()) != H5T_STRING) throw Error(path + ": the attribute " + name + " is not text");
    std::vector<std::string> texts;
    if (H5Tis_variable_str(type.get()) > 0) {
        std::vector<char*> pointers(size_t(list_size(attr.get(), name, path)), nullptr);
        if (!pointers.empty()) need(H5Aread(attr.get(), type.get(), pointers.data()), path, std::string("cannot read the attribute ") + name);
        for (char* pointer : pointers) {
            texts.emplace_back(pointer ? pointer : "");
            H5free_memory(pointer);
        }
    } else {
        const size_t width = H5Tget_size(type.get());
        const size_t count = size_t(list_size(attr.get(), name, path));
        std::string buffer(count * width + 1, '\0');
        if (count > 0) need(H5Aread(attr.get(), type.get(), &buffer[0]), path, std::string("cannot read the attribute ") + name);
        for (size_t i = 0; i < count; ++i) texts.push_back(up_to_zero(buffer.data() + i * width, width));
    }
    return texts;
}

std::string read_text(hid_t file, const char* name, const std::string& path) {
    const std::vector<std::string> texts = read_texts(file, name, path);
    return texts.empty() ? std::string() : texts.front();
}

std::vector<int64_t> read_numbers(hid_t file, const char* name, const std::string& path) {
    if (!has_attribute(file, name, path)) return {};
    Handle attr(H5Aopen(file, name, H5P_DEFAULT), H5Aclose, path, std::string("cannot open the attribute ") + name);
    std::vector<int64_t> values(size_t(list_size(attr.get(), name, path)), 0);
    if (!values.empty()) need(H5Aread(attr.get(), H5T_NATIVE_LLONG, values.data()), path, std::string("cannot read the attribute ") + name);
    return values;
}

/// What the version of HDF5 gives the one who lists the links of a group.
#if defined(H5_USE_18_API) || defined(H5_USE_110_API) || defined(H5_USE_112_API)
using LinkInfo = H5L_info_t;
#else
using LinkInfo = H5L_info2_t;
#endif

/// For H5Literate: the name of a link, added to a list.
herr_t collect_name(hid_t, const char* name, const LinkInfo*, void* names) {
    static_cast<std::vector<std::string>*>(names)->emplace_back(name);
    return 0;
}

/// The names of everything in the root of the file.
std::vector<std::string> everything_in_the_root(hid_t file, const std::string& path) {
    std::vector<std::string> names;
    need(H5Literate(file, H5_INDEX_NAME, H5_ITER_INC, nullptr, collect_name, &names), path, "cannot list what is in the file");
    return names;
}

/// Whether the dataset has these dimensions (the first one varying slowest); throws when it has not.
void check_shape(hid_t data, const std::vector<hsize_t>& sizes, const std::string& path, const std::string& name) {
    Handle space(H5Dget_space(data), H5Sclose, path, "cannot read the shape of " + name);
    const int dimensions = H5Sget_simple_extent_ndims(space.get());
    hsize_t found[4] = {};
    if (dimensions < 0 || dimensions > 4) throw Error(path + ": cannot read the shape of " + name);
    if (dimensions > 0 && H5Sget_simple_extent_dims(space.get(), found, nullptr) < 0) throw Error(path + ": cannot read the shape of " + name);
    bool same = dimensions == int(sizes.size());
    for (size_t i = 0; same && i < sizes.size(); ++i) same = found[i] == sizes[i];
    if (!same) {
        std::string text = "(";
        for (size_t i = 0; i < sizes.size(); ++i) text += (i ? ", " : "") + std::to_string(sizes[i]);
        throw Error(path + ": " + name + " does not have the shape " + text + " that the attributes of the file say");
    }
}

}  // namespace

void write_hdf5_library(const Library& library, const std::string& path, Precision precision) {
    check_sizes(library, path);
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

    // version 2 of the format when the library has parameters that are not the same on every row of a template: they go in /rows
    const std::vector<bool> on_rows = row_parameters(library);
    int nrowpar = 0;
    for (bool varies : on_rows) nrowpar += varies ? 1 : 0;

    Quiet quiet;
    hid_t file = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0) throw Error(path + ": cannot make it an HDF5 file");
    // a file that is not written whole is not left there
    try {
        // ---- what the file is
        write_text(file, "michifmt", "MICHI2-LIB", path);
        write_number(file, "michiver", nrowpar > 0 ? 2 : 1, path);
        if (nrowpar > 0) write_number(file, "nrowpar", nrowpar, path);
        write_number(file, "ntpl", library.ntpl, path);
        write_number(file, "nchan", library.nchan, path);
        write_number(file, "npar", library.npar, path);
        write_text(file, "prec", precision == Precision::Float64 ? "float64" : "float32", path);
        write_text(file, "channame", names[0], path);
        write_text(file, "chanunit", units[0], path);
        write_text(file, "valname", names[1], path);
        write_text(file, "valunit", units[1], path);
        write_text(file, "creator", "michi2-core", path);
        std::vector<int64_t> counts;
        for (long count : library.npar_values) counts.push_back(count);
        write_list(file, "npar_values", counts, path);
        write_list(file, "par_units", library.par_unit, path);

        // ---- the datasets
        {
            const hsize_t count = hsize_t(library.nchan);
            Handle space(H5Screate_simple(1, &count, nullptr), H5Sclose, path, "cannot make the shape of /channels");
            Handle data(H5Dcreate2(file, "channels", H5T_IEEE_F64LE, space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose, path, "cannot make /channels");
            need(H5Dwrite(data.get(), H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, library.x.data()), path, "cannot write /channels");
        }
        if (library.npar > 0) {
            // a row is what one template has for every parameter, one after
            // the other: 8 bytes of a number, or a fixed number of bytes of a text
            std::vector<size_t> width(size_t(library.npar), 0);
            // the parameters of the first row of every template (in a library that has them for every row, the template's are those)
            for (long t = 0; t < library.ntpl; ++t) {
                for (int n = 0; n < library.npar; ++n) {
                    if (!library.word(t, 0, n).empty()) width[size_t(n)] = std::max(width[size_t(n)], library.word(t, 0, n).size());
                }
            }
            size_t offset = 0;  // the size of a row: what all the parameters of a template take
            for (int n = 0; n < library.npar; ++n) offset += width[size_t(n)] > 0 ? width[size_t(n)] : sizeof(double);
            Handle type(H5Tcreate(H5T_COMPOUND, offset), H5Tclose, path, "cannot make the type of /params");
            size_t at = 0;
            for (int n = 0; n < library.npar; ++n) {
                const char* name = library.par_name[size_t(n)].c_str();
                if (width[size_t(n)] > 0) {
                    Handle text(fixed_text_type(width[size_t(n)]), H5Tclose, path, "cannot make a type of text");
                    need(H5Tinsert(type.get(), name, at, text.get()), path, "cannot add a text parameter to the type of /params");
                    at += width[size_t(n)];
                } else {
                    need(H5Tinsert(type.get(), name, at, H5T_IEEE_F64LE), path, "cannot add a parameter to the type of /params");
                    at += sizeof(double);
                }
            }
            std::string rows(size_t(library.ntpl) * offset, '\0');
            for (long t = 0; t < library.ntpl; ++t) {
                char* row = &rows[size_t(t) * offset];
                size_t at = 0;
                for (int n = 0; n < library.npar; ++n) {
                    if (width[size_t(n)] > 0) {
                        std::memcpy(row + at, library.word(t, 0, n).data(), library.word(t, 0, n).size());
                        at += width[size_t(n)];
                    } else {
                        const double value = library.par(t)[n];
                        std::memcpy(row + at, &value, sizeof value);
                        at += sizeof(double);
                    }
                }
            }
            const hsize_t count = hsize_t(library.ntpl);
            Handle space(H5Screate_simple(1, &count, nullptr), H5Sclose, path, "cannot make the shape of /params");
            Handle data(H5Dcreate2(file, "params", type.get(), space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose, path, "cannot make /params");
            need(H5Dwrite(data.get(), type.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, rows.data()), path, "cannot write /params");
        }
        if (nrowpar > 0) {
            // ---- /rows: the parameters that are not the same on every row of a template, on every row -- a channel of a
            // template. An element is what one row has for every such parameter, one after the other: 8 bytes of a number, or a
            // fixed number of bytes of a text.
            std::vector<int> of;  // the parameter of every member
            std::vector<size_t> width;  // of a text, 0 of a number
            for (int n = 0; n < library.npar; ++n) {
                if (!on_rows[size_t(n)]) continue;
                of.push_back(n);
                size_t widest = 0;
                if (library.text_on_rows(n)) {
                    for (long t = 0; t < library.ntpl; ++t) {
                        for (long i = 0; i < library.nchan; ++i) widest = std::max(widest, library.word(t, i, n).size());
                    }
                }
                width.push_back(widest);
            }
            size_t offset = 0;  // the size of an element
            for (size_t w : width) offset += w > 0 ? w : sizeof(double);
            Handle type(H5Tcreate(H5T_COMPOUND, offset), H5Tclose, path, "cannot make the type of /rows");
            size_t at = 0;
            for (size_t m = 0; m < of.size(); ++m) {
                const char* name = library.par_name[size_t(of[m])].c_str();
                if (width[m] > 0) {
                    Handle text(fixed_text_type(width[m]), H5Tclose, path, "cannot make a type of text");
                    need(H5Tinsert(type.get(), name, at, text.get()), path, "cannot add a text parameter to the type of /rows");
                    at += width[m];
                } else {
                    need(H5Tinsert(type.get(), name, at, H5T_IEEE_F64LE), path, "cannot add a parameter to the type of /rows");
                    at += sizeof(double);
                }
            }
            const size_t count = size_t(library.ntpl) * size_t(library.nchan);
            std::string rows(count * offset, '\0');
            for (size_t r = 0; r < count; ++r) {
                const long t = long(r / size_t(library.nchan)), i = long(r % size_t(library.nchan));
                char* row = &rows[r * offset];
                size_t at = 0;
                for (size_t m = 0; m < of.size(); ++m) {
                    if (width[m] > 0) {
                        const std::string& text = library.word(t, i, of[m]);
                        std::memcpy(row + at, text.data(), text.size());
                        at += width[m];
                    } else {
                        const double value = library.row_par(t, i)[of[m]];
                        std::memcpy(row + at, &value, sizeof value);
                        at += sizeof(double);
                    }
                }
            }
            hsize_t shape[2] = {hsize_t(library.ntpl), hsize_t(library.nchan)};
            Handle space(H5Screate_simple(2, shape, nullptr), H5Sclose, path, "cannot make the shape of /rows");
            Handle data(H5Dcreate2(file, "rows", type.get(), space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose, path, "cannot make /rows");
            need(H5Dwrite(data.get(), type.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &rows[0]), path, "cannot write /rows");
        }
        {
            hsize_t shape[2] = {hsize_t(library.ntpl), hsize_t(library.nchan)};
            Handle space(H5Screate_simple(2, shape, nullptr), H5Sclose, path, "cannot make the shape of /templates");
            std::vector<float> smaller;
            if (precision == Precision::Float32) {
                smaller.reserve(library.values.size());
                for (double value : library.values) smaller.push_back(float(value));
            }
            Handle data(H5Dcreate2(file, "templates", precision == Precision::Float32 ? H5T_IEEE_F32LE : H5T_IEEE_F64LE, space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
                        H5Dclose, path, "cannot make /templates");
            need(precision == Precision::Float32 ? H5Dwrite(data.get(), H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, smaller.data())
                                                 : H5Dwrite(data.get(), H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, library.values.data()),
                 path, "cannot write /templates");
        }
        if (!library.header_lines.empty()) {
            size_t widest = 1;
            for (const std::string& line : library.header_lines) widest = std::max(widest, line.size());
            std::string lines;
            lines.reserve(library.header_lines.size() * widest);
            for (const std::string& line : library.header_lines) lines += line + std::string(widest - line.size(), '\0');
            Handle type(fixed_text_type(widest), H5Tclose, path, "cannot make a type of text");
            const hsize_t count = hsize_t(library.header_lines.size());
            Handle space(H5Screate_simple(1, &count, nullptr), H5Sclose, path, "cannot make the shape of /header");
            Handle data(H5Dcreate2(file, "header", type.get(), space.get(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT), H5Dclose, path, "cannot make /header");
            need(H5Dwrite(data.get(), type.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, lines.data()), path, "cannot write /header");
        }
        if (H5Fclose(file) < 0) {
            file = -1;
            throw Error(path + ": cannot write the file out");
        }
    } catch (...) {
        if (file >= 0) H5Fclose(file);
        std::remove(path.c_str());
        throw;
    }
}

Library read_hdf5_library(const std::string& path) {
    Quiet quiet;
    if (H5Fis_hdf5(path.c_str()) <= 0) throw Error(path + ": not an HDF5 file");
    hid_t file = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) throw Error(path + ": cannot open it as an HDF5 file");
    try {
        const std::string format = read_text(file, "michifmt", path);
        if (format != "MICHI2-LIB") {
            throw Error(path + ": not a library of michi2: michifmt is " + (format.empty() ? "not there" : "\"" + format + "\""));
        }
        Library lib;
        lib.path = path;
        bool found = false;
        const int64_t version = read_number(file, "michiver", found, path);
        if (!found || (version != 1 && version != 2)) throw Error(path + ": written in version " + std::to_string(version) + " of the format; this core reads versions 1 and 2");
        lib.ntpl = long(read_number(file, "ntpl", found, path));
        lib.nchan = long(read_number(file, "nchan", found, path));
        lib.npar = int(read_number(file, "npar", found, path));
        if (!found || lib.nchan < 1 || lib.ntpl < 1 || lib.npar < 0) throw Error(path + ": ntpl and nchan must be positive, and npar not negative");
        const std::string chan_name = read_text(file, "channame", path), chan_unit = read_text(file, "chanunit", path);
        const std::string val_name = read_text(file, "valname", path), val_unit = read_text(file, "valunit", path);

        // ---- how many parameters are not the same on every row of a template (version 2): they are in /rows
        const int64_t nrowpar = read_number(file, "nrowpar", found, path);
        if (nrowpar < 0 || nrowpar > lib.npar) throw Error(path + ": the attribute nrowpar is " + std::to_string(nrowpar) + " for npar " + std::to_string(lib.npar));
        if ((version == 2) != (nrowpar > 0)) {
            throw Error(path + ": version 2 of the format has the parameters that are not the same on every row of a template (nrowpar above 0), and version 1 has "
                               "none; this file says version " + std::to_string(version) + " and nrowpar " + std::to_string(nrowpar));
        }

        // ---- only what this version of the format knows: anything else would
        // be lost in a conversion
        std::vector<std::string> wanted = {"channels", "templates", "params", "header"};
        if (nrowpar > 0) wanted.push_back("rows");
        for (const std::string& name : everything_in_the_root(file, path)) {
            if (std::find(wanted.begin(), wanted.end(), name) == wanted.end()) {
                throw Error(path + ": has " + name + " in it, which this version of the core does not know: a conversion would lose it");
            }
        }
        lib.npar_values.assign(size_t(lib.npar), 1);

        // ---- /channels
        {
            Handle data(H5Dopen2(file, "channels", H5P_DEFAULT), H5Dclose, path, "there is no dataset /channels");
            check_shape(data.get(), {hsize_t(lib.nchan)}, path, "/channels");
            lib.x.assign(size_t(lib.nchan), 0.0);
            need(H5Dread(data.get(), H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, lib.x.data()), path, "cannot read /channels");
        }

        // ---- /params: a table with a member per parameter, a number or a text of a fixed length
        lib.params.assign(size_t(lib.ntpl) * size_t(lib.npar), 0.0);
        lib.param_text.assign(size_t(lib.ntpl) * size_t(lib.npar), std::string());
        lib.par_name.assign(size_t(lib.npar), std::string());
        if (lib.npar > 0) {
            Handle data(H5Dopen2(file, "params", H5P_DEFAULT), H5Dclose, path, "there is no dataset /params");
            check_shape(data.get(), {hsize_t(lib.ntpl)}, path, "/params");
            Handle type(H5Dget_type(data.get()), H5Tclose, path, "cannot read the type of /params");
            if (H5Tget_class(type.get()) != H5T_COMPOUND) throw Error(path + ": /params is not a table of parameters");
            const int members = int(H5Tget_nmembers(type.get()));
            if (members != lib.npar) throw Error(path + ": /params has " + std::to_string(members) + " parameters for " + std::to_string(lib.npar));
            std::vector<size_t> width(size_t(members), 0);  // of a text, 0 of a number
            for (int n = 0; n < members; ++n) {
                char* member = H5Tget_member_name(type.get(), unsigned(n));
                if (!member) throw Error(path + ": cannot read the name of parameter " + std::to_string(n + 1));
                lib.par_name[size_t(n)] = member[0] ? member : "PAR" + std::to_string(n + 1);
                H5free_memory(member);
                const H5T_class_t kind = H5Tget_member_class(type.get(), unsigned(n));
                if (kind == H5T_STRING) {
                    Handle member_type(H5Tget_member_type(type.get(), unsigned(n)), H5Tclose, path, "cannot read what a parameter of /params holds");
                    if (H5Tis_variable_str(member_type.get()) > 0) {
                        throw Error(path + ": the parameter " + lib.par_name[size_t(n)] + " is a text of varying length; the format has texts of a fixed length");
                    }
                    width[size_t(n)] = H5Tget_size(member_type.get());
                } else if (kind != H5T_FLOAT && kind != H5T_INTEGER) {
                    throw Error(path + ": the parameter " + lib.par_name[size_t(n)] + " is neither a number nor a text");
                }
            }
            size_t offset = 0;  // the size of a row as it is read: what all the parameters of a template take
            for (int n = 0; n < members; ++n) offset += width[size_t(n)] > 0 ? width[size_t(n)] : sizeof(double);
            Handle memory(H5Tcreate(H5T_COMPOUND, offset), H5Tclose, path, "cannot make the type to read /params with");
            size_t at_type = 0;
            for (int n = 0; n < members; ++n) {
                const char* name = lib.par_name[size_t(n)].c_str();
                if (width[size_t(n)] > 0) {
                    // with the type the file has for it, whatever its character set
                    Handle text(H5Tget_member_type(type.get(), unsigned(n)), H5Tclose, path, "cannot read what a parameter of /params holds");
                    need(H5Tinsert(memory.get(), name, at_type, text.get()), path, "cannot add a text parameter to the type to read /params with");
                    at_type += width[size_t(n)];
                } else {
                    need(H5Tinsert(memory.get(), name, at_type, H5T_NATIVE_DOUBLE), path, "cannot add a parameter to the type to read /params with");
                    at_type += sizeof(double);
                }
            }
            std::string rows(size_t(lib.ntpl) * offset + 1, '\0');
            need(H5Dread(data.get(), memory.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &rows[0]), path, "cannot read /params");
            for (long t = 0; t < lib.ntpl; ++t) {
                const char* row = rows.data() + size_t(t) * offset;
                size_t at = 0;
                for (int n = 0; n < members; ++n) {
                    // the text as it is; what michi2 v05 makes of it is in params
                    if (width[size_t(n)] > 0) {
                        const std::string text = up_to_zero(row + at, width[size_t(n)]);
                        lib.param_text[size_t(t) * size_t(lib.npar) + size_t(n)] = text;
                        lib.params[size_t(t) * size_t(lib.npar) + size_t(n)] = std::strtod(text.c_str(), nullptr);
                        at += width[size_t(n)];
                    } else {
                        double value = 0.0;
                        std::memcpy(&value, row + at, sizeof value);
                        lib.params[size_t(t) * size_t(lib.npar) + size_t(n)] = value;
                        at += sizeof(double);
                    }
                }
            }
            lib.par_unit = read_texts(file, "par_units", path);
            if (lib.par_unit.size() != size_t(lib.npar)) throw Error(path + ": the attribute par_units does not have a unit per parameter");
            const std::vector<int64_t> counts = read_numbers(file, "npar_values", path);
            if (counts.size() != size_t(lib.npar)) throw Error(path + ": the attribute npar_values does not have a number per parameter");
            for (int n = 0; n < lib.npar; ++n) lib.npar_values[size_t(n)] = long(counts[size_t(n)]);
        }

        // ---- /rows (version 2): the parameters that are not the same on every row of a template, on every row -- a channel of
        // a template. A table with a member per such parameter, a number or a text of a fixed length; every row has the other
        // parameters from /params.
        if (nrowpar > 0) {
            Handle data(H5Dopen2(file, "rows", H5P_DEFAULT), H5Dclose, path, "there is no dataset /rows");
            check_shape(data.get(), {hsize_t(lib.ntpl), hsize_t(lib.nchan)}, path, "/rows");
            Handle type(H5Dget_type(data.get()), H5Tclose, path, "cannot read the type of /rows");
            if (H5Tget_class(type.get()) != H5T_COMPOUND) throw Error(path + ": /rows is not a table of parameters");
            const int members = int(H5Tget_nmembers(type.get()));
            if (members != nrowpar) throw Error(path + ": /rows has " + std::to_string(members) + " parameters where nrowpar is " + std::to_string(nrowpar));
            const size_t count = size_t(lib.ntpl) * size_t(lib.nchan);
            lib.row_params.assign(count * size_t(lib.npar), 0.0);
            for (size_t r = 0; r < count; ++r) {
                for (int n = 0; n < lib.npar; ++n) lib.row_params[r * size_t(lib.npar) + size_t(n)] = lib.params[(r / size_t(lib.nchan)) * size_t(lib.npar) + size_t(n)];
            }
            lib.row_text.assign(size_t(lib.npar), {});
            for (int m = 0; m < members; ++m) {
                char* member = H5Tget_member_name(type.get(), unsigned(m));
                if (!member) throw Error(path + ": cannot read the name of parameter " + std::to_string(m + 1) + " of /rows");
                const std::string name = member[0] ? member : std::string();
                H5free_memory(member);
                int of = -1;
                for (int n = 0; n < lib.npar && of < 0; ++n) {
                    if (lib.par_name[size_t(n)] == name) of = n;
                }
                if (of < 0) throw Error(path + ": /rows has the parameter \"" + name + "\", which is not one of /params");
                Handle member_type(H5Tget_member_type(type.get(), unsigned(m)), H5Tclose, path, "cannot read what a parameter of /rows holds");
                const H5T_class_t kind = H5Tget_class(member_type.get());
                if (kind == H5T_STRING) {
                    if (H5Tis_variable_str(member_type.get()) > 0) {
                        throw Error(path + ": the parameter " + name + " of /rows is a text of varying length; the format has texts of a fixed length");
                    }
                    const size_t width = H5Tget_size(member_type.get());
                    // one member read on its own: a type with that member alone, at the start of what is read
                    Handle memory(H5Tcreate(H5T_COMPOUND, width), H5Tclose, path, "cannot make the type to read /rows with");
                    need(H5Tinsert(memory.get(), name.c_str(), 0, member_type.get()), path, "cannot add a text parameter to the type to read /rows with");
                    std::string texts(count * width + 1, '\0');
                    need(H5Dread(data.get(), memory.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &texts[0]), path, "cannot read /rows");
                    std::vector<std::string> words(count);
                    for (size_t r = 0; r < count; ++r) words[r] = up_to_zero(texts.data() + r * width, width);
                    for (size_t r = 0; r < count; ++r) lib.row_params[r * size_t(lib.npar) + size_t(of)] = std::strtod(words[r].c_str(), nullptr);
                    lib.row_text[size_t(of)] = std::move(words);
                } else if (kind == H5T_FLOAT || kind == H5T_INTEGER) {
                    Handle memory(H5Tcreate(H5T_COMPOUND, sizeof(double)), H5Tclose, path, "cannot make the type to read /rows with");
                    need(H5Tinsert(memory.get(), name.c_str(), 0, H5T_NATIVE_DOUBLE), path, "cannot add a parameter to the type to read /rows with");
                    std::vector<double> values(count, 0.0);
                    need(H5Dread(data.get(), memory.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()), path, "cannot read /rows");
                    for (size_t r = 0; r < count; ++r) lib.row_params[r * size_t(lib.npar) + size_t(of)] = values[r];
                } else {
                    throw Error(path + ": the parameter " + name + " of /rows is neither a number nor a text");
                }
            }
        }

        // ---- /templates: a row a template
        {
            Handle data(H5Dopen2(file, "templates", H5P_DEFAULT), H5Dclose, path, "there is no dataset /templates");
            check_shape(data.get(), {hsize_t(lib.ntpl), hsize_t(lib.nchan)}, path, "/templates");
            lib.values.assign(size_t(lib.ntpl) * size_t(lib.nchan), 0.0);
            need(H5Dread(data.get(), H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, lib.values.data()), path, "cannot read /templates");
        }

        // ---- /header, when there is one
        if (H5Oexists_by_name(file, "header", H5P_DEFAULT) > 0) {
            Handle data(H5Dopen2(file, "header", H5P_DEFAULT), H5Dclose, path, "cannot open /header");
            Handle type(H5Dget_type(data.get()), H5Tclose, path, "cannot read the type of /header");
            if (H5Tget_class(type.get()) != H5T_STRING || H5Tis_variable_str(type.get()) > 0) {
                throw Error(path + ": /header is not a list of texts of a fixed length");
            }
            const size_t width = H5Tget_size(type.get());
            Handle space(H5Dget_space(data.get()), H5Sclose, path, "cannot read the shape of /header");
            hsize_t count = 0;
            if (H5Sget_simple_extent_ndims(space.get()) != 1 || H5Sget_simple_extent_dims(space.get(), &count, nullptr) < 0) {
                throw Error(path + ": /header is not a list");
            }
            std::string lines(size_t(count) * width + 1, '\0');
            if (count > 0) need(H5Dread(data.get(), type.get(), H5S_ALL, H5S_ALL, H5P_DEFAULT, &lines[0]), path, "cannot read /header");
            for (hsize_t i = 0; i < count; ++i) lib.header_lines.push_back(up_to_zero(lines.data() + size_t(i) * width, width));
        }
        H5Fclose(file);
        std::vector<std::string> names = {chan_name, val_name}, units = {chan_unit, val_unit};
        names.insert(names.end(), lib.par_name.begin(), lib.par_name.end());
        units.insert(units.end(), lib.par_unit.begin(), lib.par_unit.end());
        give_columns(lib, names, units);
        finish_library(lib, path);
        return lib;
    } catch (...) {
        H5Fclose(file);
        throw;
    }
}

#else

Library read_hdf5_library(const std::string& path) {
    throw Error(path + ": an HDF5 library, but this build of the core was made without HDF5");
}

void write_hdf5_library(const Library&, const std::string& path, Precision) {
    throw Error(path + ": this build of the core was made without HDF5 and does not write HDF5 libraries");
}

#endif

}  // namespace michi2
