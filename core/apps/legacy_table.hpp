// The table of a fit as michi2 v05 wrote it -- what the old plotting scripts
// read --, and the .info file next to it: for `legacy`, which is a run of
// v05 again, and for `run` when the old format is asked for.
#pragma once

#include "michi2/michi2.hpp"

#include <iomanip>
#include <ostream>
#include <string>
#include <vector>

namespace michi2 {
namespace app {

/// The lines before the table: what was fitted.
inline void write_legacy_info(std::ostream& info, const std::string& obs_file, const std::vector<std::string>& lib_files,
                              const std::string& out_file, bool has_redshift, double redshift) {
    info << "OBS = " << obs_file << '\n';
    info << "NLIB = " << lib_files.size() << '\n';
    for (size_t j = 0; j < lib_files.size(); ++j) info << "LIB" << j + 1 << " = " << lib_files[j] << '\n';
    info << "OUT = " << out_file << '\n';
    if (has_redshift) info << "REDSHIFT = " << std::to_string(redshift) << '\n';
}

/// The head of the table: the pool id, chi2, then per library the index of
/// the first row of the template and the coefficient, then the parameters.
inline void write_legacy_header(std::ostream& out, const std::vector<Library>& libraries) {
    out << "#" << std::setw(10) << "i0" << std::setw(15) << "chi2";
    for (size_t j = 0; j < libraries.size(); ++j) out << std::setw(10) << "i" << j + 1 << std::setw(15) << "a" << j + 1;
    for (const Library& lib : libraries) {
        for (const std::string& name : lib.par_name) out << std::setw(15) << name;
    }
    out << std::endl << "#" << std::endl;
}

/// A row of the table: the number of the combination in the first column.
inline void write_legacy_row(std::ostream& out, const std::vector<Library>& libraries, long long id, const std::vector<long>& indices,
                             const std::vector<double>& a, double chi2) {
    out << std::setw(10 + 1) << id << std::setw(15) << chi2;
    for (size_t j = 0; j < libraries.size(); ++j) out << std::setw(10) << indices[j] * libraries[j].nchan << std::setw(15) << a[j];
    for (size_t j = 0; j < libraries.size(); ++j) {
        const double* param = libraries[j].par(indices[j]);
        for (int k = 0; k < libraries[j].npar; ++k) out << std::setw(15) << param[k];
    }
    out << std::endl;
}

}  // namespace app
}  // namespace michi2
