"""The formats of a library of templates: the ASCII format of michi2 v05, and
the FITS and the HDF5 format (docs/library_format.md).

A library is read with `read_library` whatever its format -- the file says
which it is -- and written with `write_library` in the format the end of the
path asks for. `Library` is what they all give; `convert` goes from any
format to any other and reads back what it wrote; `check` says what is wrong
with a file. The core (michi2-core lib ...) reads and writes the same
formats, and what one writes the other reads.
"""

import math
import os

import numpy as np

from ._ascii import read_ascii, write_ascii
from ._fits import read_fits, write_fits
from ._hdf5 import HAVE_HDF5, read_hdf5, write_hdf5
from ._library import (
    Library,
    header_pairs,
    header_problems,
    ascii_layout,
    numbers_of_texts,
    row_parameters,
)

__all__ = [
    'Library', 'HAVE_HDF5', 'library_format', 'read_library', 'write_library', 'convert', 'check', 'row_parameters', 'numbers_of_texts',
]


def library_format(path):
    """What format a library is in, told by the first bytes of the file:
    'ascii', 'fits', 'fits.gz' or 'hdf5'; '' when there is no such file."""
    try:
        with open(path, 'rb') as stream:
            head = stream.read(10)
    except FileNotFoundError:
        return ''
    if head[:9] == b'SIMPLE  =':
        return 'fits'
    if head[:2] == b'\x1f\x8b':
        return 'fits.gz'
    if head[:8] == b'\x89HDF\r\n\x1a\n':
        return 'hdf5'
    return 'ascii'


def read_library(path):
    """Read a library in any format; the file says which it is."""
    kind = library_format(path)
    if kind in ('fits', 'fits.gz'):
        return read_fits(path)
    if kind == 'hdf5':
        return read_hdf5(path)
    # the bytes that are not UTF-8 come back as they are when the file is written again
    with open(path, encoding='utf-8', errors='surrogateescape', newline='') as stream:
        return read_ascii(stream, str(path))


def write_library(library, path, precision='float64'):
    """Write the library in the format the end of the path asks for: .fits or
    .fits.gz, .h5 or .hdf5, anything else the ASCII format of michi2 v05. An
    existing file is replaced. `precision` is for the FITS and the HDF5
    format: 'float64' keeps every number to the last bit, 'float32' takes
    half the room and is within 6e-8 of every value."""
    name = str(path)
    lower = name.lower()
    if lower.endswith(('.fits', '.fits.gz')):
        write_fits(library, name, precision)
    elif lower.endswith(('.h5', '.hdf5')):
        write_hdf5(library, name, precision)
    else:
        write_ascii(library, name, name)


def _same(a, b, precision):
    if np.isnan(a) or np.isnan(b):
        return bool(np.isnan(a) and np.isnan(b))
    if a == b:
        return True
    if precision != 'float32':
        return False
    # within 6e-8; or the number float32 makes of it where it is too small for that (0 as a rule)
    return abs(b - a) <= 6e-8 * abs(a) or (abs(a) < 1.17549435e-38 and np.float32(a) == np.float32(b))


def difference(written, read, precision='float64'):
    """What differs between a library and the same read back, the first thing
    found; '' when nothing does. To the bit with float64; with float32 within
    6e-8 (relative), and the number float32 makes of it where it is too small
    for that (below 1.2e-38), 0 as a rule."""
    if (written.ntpl, written.nchan, written.npar) != (read.ntpl, read.nchan, read.npar):
        return 'the shape of the library'
    for what, a, b in (('the channel coordinate', written.x, read.x), ('the values of the templates', np.asarray(written.values).ravel(), np.asarray(read.values).ravel()),
                       ('the parameters', np.asarray(written.params).ravel(), np.asarray(read.params).ravel())):
        a, b = np.asarray(a, dtype=float).ravel(), np.asarray(b, dtype=float).ravel()
        if a.size != b.size:
            return what + ' are not as many'
        for i in range(a.size):
            if not _same(a[i], b[i], precision):
                return '%s number %d: %r written, %r read' % (what, i, float(a[i]), float(b[i]))
    # the parameters of every row: both have them, or neither -- a library that has them has a parameter that is not
    # the same on every row of a template; any other has its template's on every row
    if written.has_rows() != read.has_rows():
        keeper = written if written.has_rows() else read
        if any(row_parameters(keeper)):
            return 'the parameters of the rows'
    if written.has_rows() and read.has_rows():
        for what, a, b in (('the parameters of the rows', written.row_params, read.row_params),):
            a, b = np.asarray(a, dtype=float).ravel(), np.asarray(b, dtype=float).ravel()
            if a.size != b.size:
                return what + ' are not as many'
            for i in range(a.size):
                if not _same(a[i], b[i], precision):
                    return '%s number %d: %r written, %r read' % (what, i, float(a[i]), float(b[i]))
    for n in range(written.npar):  # the texts on the rows, where a parameter has its own there
        on_a, on_b = written.text_on_rows(n), read.text_on_rows(n)
        if on_a and on_b:
            if not np.array_equal(written.row_text[n], read.row_text[n]):
                return 'the texts of the parameters on the rows'
        elif on_a or on_b:
            one, other = (written, read) if on_a else (read, written)
            if any(one.word(t, i, n) != other.word(t, i, n) for t in range(one.ntpl) for i in range(one.nchan)):
                return 'the texts of the parameters on the rows'
    for what, a, b in (('the texts of the parameters', written.param_text, read.param_text),
                       ('the names of the parameters', list(written.par_name), list(read.par_name)),
                       ('the header', written.header_lines, read.header_lines)):
        if a != b:
            return what
    return ''


def convert(source, target, precision='float64'):
    """Write the library `source` in the format the end of `target` asks for,
    then read it back and make sure it is the same library. Returns the sizes
    of the two files in bytes."""
    library = read_library(source)
    write_library(library, target, precision)
    differs = difference(library, read_library(target), precision)
    if differs:
        os.remove(target)
        raise ValueError('%s: read back, it is not what was written: %s' % (target, differs))
    return os.path.getsize(source), os.path.getsize(target)


def check(path):
    """What is wrong with a library file, one line each, as `michi2-core lib
    check` tells it: lines starting with "PROBLEM:" and lines starting with
    "note:" for what is not wrong but worth knowing."""
    try:
        library = read_library(path)
    except (ValueError, OSError, RuntimeError) as error:
        return ['PROBLEM: cannot be read: %s' % error]
    found = []

    # NaN and the like
    x, values, params = np.asarray(library.x, dtype=float), np.asarray(library.values, dtype=float), np.asarray(library.params, dtype=float)
    if np.isnan(x).any():
        found.append('PROBLEM: the channel coordinate has NaN in it, %d of %d values' % (int(np.isnan(x).sum()), x.size))
    if np.isnan(values).any():
        found.append('PROBLEM: the templates have NaN in them, %d of %d values' % (int(np.isnan(values).sum()), values.size))
    if np.isinf(values).any():
        found.append('PROBLEM: the templates have infinite values in them, %d of %d' % (int(np.isinf(values).sum()), values.size))
    for n in range(library.npar):
        numeric = [t for t in range(library.ntpl) if not library.param_text[t][n]]
        bad = sum(1 for t in numeric if not math.isfinite(params[t, n]))
        if bad:
            found.append('PROBLEM: parameter %d (%s) is not a finite number in %d templates' % (n + 1, library.par_name[n], bad))
        if library.has_rows() and not library.text_on_rows(n):  # the same of what it is on every row
            column = np.asarray(library.row_params[:, :, n], dtype=float)
            missing = int(np.size(column) - np.isfinite(column).sum())
            if missing:
                found.append('PROBLEM: parameter %d (%s) is not a finite number on %d of %d rows' % (n + 1, library.par_name[n], missing, column.size))

    # the channels
    sorted_x = np.sort(x)
    twice = int((sorted_x[1:] == sorted_x[:-1]).sum())
    if twice:
        found.append('PROBLEM: the channel coordinate has a value more than once, %d times over' % twice)
    if not (np.all(np.diff(x) > 0) or np.all(np.diff(x) < 0)):
        found.append('note:    the channel coordinate neither climbs nor falls')

    # the parameters and their grid
    for n in range(library.npar):
        who = 'parameter %d (%s)' % (n + 1, library.par_name[n])
        if library.npar_values[n] > 1:
            grid = np.asarray(library.par_values[n])
            expected = grid[[library.subindex(t, n) for t in range(library.ntpl)]]
            off = int((params[:, n] != expected).sum())
            if off:
                found.append('PROBLEM: %s is not at the value of its grid in %d templates' % (who, off))
            if not (np.all(np.diff(grid) > 0) or np.all(np.diff(grid) < 0)):
                found.append('note:    the grid of %s neither climbs nor falls' % who)
        if not library.par_unit[n]:
            found.append('note:    %s has no unit' % who)
    for what in header_problems(library):
        found.append('PROBLEM: its header says %s, which is not what the library is' % what)
    if library_format(path) == 'ascii':
        found += _check_ascii_rows(path, library)
    return found


def _check_ascii_rows(path, library):
    """For a file in the ASCII format: whether its rows have the numbers the
    header names, and are of one width, which michi2 v05 relies on when it
    reads the data by its place in the file."""
    pairs = header_pairs(library.header_lines)
    try:
        layout = ascii_layout(pairs, path)
    except ValueError:
        return []
    columns = max([layout['cvar1'], layout['cvar2']] + layout['cpar'])
    rows, widths = [], []
    with open(path, encoding='utf-8', errors='surrogateescape', newline='') as stream:
        for line in stream:
            text = line.rstrip('\r\n')
            if not text.strip(' \t') or text.startswith('#'):
                continue
            rows.append(len(text.split()))
            widths.append(len(text.encode('utf-8', errors='surrogateescape')))
    found = []
    other = [i for i, count in enumerate(rows) if count != columns]
    if other:
        found.append('PROBLEM: %d rows of %d do not have the %d numbers their header names; the first is row %d' % (len(other), len(rows), columns, other[0] + 1))
    uneven = sum(1 for width in widths if width != widths[0])
    if uneven:
        found.append('PROBLEM: %d rows of %d are not of the width of the first row, %d bytes' % (uneven, len(rows), widths[0]))
    return found
