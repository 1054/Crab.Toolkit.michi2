// What the readers and the writers of the library formats share: the header
// lines of the ASCII format and what they say, and the checks of a library.
// Not a header of the library: for the files under core/src.

#pragma once

#include "michi2/michi2.hpp"

namespace michi2 {

/// The text without blanks at either end.
std::string trim(const std::string& text);
/// The words of a line of text.
std::vector<std::string> split(const std::string& line);
/// The "KEY = value" pairs of header lines, as michi2 v05 reads them: in
/// every piece between two '#'.
std::map<std::string, std::string> header_pairs(const std::vector<std::string>& lines);
/// The names and the units of the columns as the ASCII format has them: the
/// words of the last two header lines that have any. False when there are
/// not two such lines.
bool column_words(const std::vector<std::string>& lines, std::vector<std::string>& names, std::vector<std::string>& units);
/// A unit as the ASCII format has it, made plain for the other formats:
/// the brackets off ("[um]" is "um"), and "---", which says there is none, "".
std::string plain_unit(const std::string& unit);
/// The names and the units of the columns of a library: of the channel, of
/// the values, of every parameter.
void columns_of(const Library& library, std::vector<std::string>& names, std::vector<std::string>& units);
/// The names and the units of the columns as the ASCII format works them out
/// from the header of a library: the last two lines that have words. A library
/// without header lines (one in the FITS or the HDF5 format that never was
/// ASCII) takes the `names` and the `units` given, which are those of the
/// keywords of its file. The "KEY = value" pairs go to `header`.
void give_columns(Library& library, const std::vector<std::string>& names, const std::vector<std::string>& units);
/// The first number of the channels or of the values of the templates that
/// is above what float32 holds (3.4e38 in magnitude). 0 when there is none.
double first_above_float32(const Library& library);
/// Whether every parameter has a name of its own: the FITS and the HDF5
/// formats tell parameters apart by name.
void check_parameter_names(const Library& library, const std::string& name);
/// Whether the sizes of a library agree with each other.
void check_sizes(const Library& library, const std::string& name);

}  // namespace michi2
