"""The formats of a library (M2): the ASCII format of michi2 v05, FITS and
HDF5, on the Python side and in the core, and each reading what the other
writes. The layout is in docs/library_format.md."""

import os
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

import legacy_commands as L
import table_utils as T
from conftest import missing_format
from michi2 import lib
from michi2.adapters import base
from test_core import assert_printed_equal, evaluate, header_key, run_legacy

# The toy of the tests of the core (core/tests/library_checks.hpp): a channel
# coordinate that is not sorted, a text parameter, a parameter that is not on
# the grid, NaN, a negative zero, the smallest normal number, a number that
# needs all the 17 digits, header lines with several pairs on one line and a
# line of text, and a unit "---" among the units.
TOY = '''# 2026-12-10 12:00:00
# NVAR = 2 # Variable X Y
# TVAR1 = nu # a frequency, say
# NVAR1 = 5 # NVAR2 = 2 # NPAR = 3
# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5
# TPAR1 = T_{kin} # TPAR2 = Name_{species} # TPAR3 = flag
# NPAR1 = 2 # NPAR2 = 1 # NPAR3 = 1
#
# what the numbers mean, in a line of text
# nu        flux       T_kin      name       flag
# GHz       Jy         K          ---
  3.000000e+01   1.0000000000000002e-01    1.5    CO     1.250e-01
  1.000000e+01   0.000000e+00               1.5    CO     1.250e-01
  2.000000e+01  -0.000000e+00               1.5    CO     1.250e-01
  5.000000e+01   2.2250738585072014e-308   1.5    CO     1.250e-01
  4.000000e+01              nan            1.5    CO     1.250e-01
  3.000000e+01  -1.500000e+00               2.5    CI              nan
  1.000000e+01   2.500000e+300              2.5    CI              nan
  2.000000e+01   1.000000e-300              2.5    CI              nan
  5.000000e+01   0.000000e+00               2.5    CI              nan
  4.000000e+01   6.024000e+23               2.5    CI              nan
'''
EVERY_FORMAT = ('toy.SED', 'toy.lvg', 'toy.fits', 'toy.fits.gz', 'toy.h5', 'toy.hdf5')

# The toy of the tests of the core with parameters that are not the same on every row of a template, as in a
# library of line ladders: the name of the species, the optical depth (NaN once) and the J of the line, on three
# lines -- a row a line -- of two templates. The kinetic temperature is the template's.
LINES = '''# 2026-12-13 09:00:00
# NVAR = 2
# TVAR1 = X_species
# TVAR2 = S_species
# NVAR1 = 3 # NVAR2 = 2 # NPAR = 4
# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5 # CPAR4 = 6
# TPAR1 = T_{kin} # TPAR2 = Name_{species} # TPAR3 = tau # TPAR4 = J
# NPAR1 = 2 # NPAR2 = 1 # NPAR3 = 1 # NPAR4 = 1
#
# X_species  S_species  T_Kin  Name_species  tau  J
  101001000  1.000e+00  10.0  CO  2.500e-01  1
  101002001  5.000e-01  10.0  CO  1.250e-01  2
  102001000  2.500e-01  10.0  CI  nan         1
  101001000  2.000e+00  20.0  CO  5.000e-01  1
  101002001  1.000e+00  20.0  CO  2.500e-01  2
  102001000  5.000e-01  20.0  CI  1.000e-03  1
'''
NAMES = ['CO', 'CO', 'CI', 'CO', 'CO', 'CI']  # the species of the six rows


def toy(tmp_path):
    """The toy library, written as the ASCII file it is in the tests of the core."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    source = tmp_path / 'toy.lvg'
    source.write_text(TOY)
    return lib.read_library(source)


def lines(tmp_path):
    """The toy of the lines, read from its ASCII file."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    source = tmp_path / 'lines.lvg'
    source.write_text(LINES)
    return lib.read_library(source)


def _text(value):
    """A string of a FITS or an HDF5 file as text, whatever the library gives it as."""
    return bytes(value).decode() if isinstance(value, (bytes, np.bytes_)) else str(value)


def same(written, back):
    """Two libraries are the same one: nothing of the one differs from the other."""
    assert lib.difference(written, back) == ''


def core_convert(core_build, cwd, source, target, *more):
    """michi2-core lib convert, on files named under `cwd`. The test is skipped
    when the core was built without the format of the target."""
    command = [str(core_build / 'michi2-core'), 'lib', 'convert', '--in', source, '--out', target, *more]
    result = subprocess.run(command, cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if 'was made without' in result.stdout:
        missing_format(result.stdout.strip())
    assert result.returncode == 0, result.stdout
    assert 'read back, it is the same library' in result.stdout
    return result.stdout


def core_check(core_build, path):
    """What michi2-core lib check says of a file."""
    result = subprocess.run([str(core_build / 'michi2-core'), 'lib', 'check', '--lib', str(path)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return result.stdout, result.returncode


def test_the_toy_in_every_format(tmp_path):
    library = toy(tmp_path)
    assert library.par_name == ['T_{kin}', 'Name_{species}', 'flag']
    assert library.par_unit == ['K', '', '']  # "---" is no unit
    assert library.column_name == ['nu', 'flux', 'T_kin', 'name', 'flag']
    assert library.column_unit == ['GHz', 'Jy', 'K', '---', '']  # a unit for every column; the last has none
    assert library.header_lines[7] == '' and library.header['NPAR3'] == '1' and len(library.header) == 14
    assert [row[1] for row in library.param_text] == ['CO', 'CI']
    np.testing.assert_array_equal(library.params[:, 0], [1.5, 2.5])
    assert np.isnan(library.params[1, 2]) and np.signbit(library.values[0, 2])
    assert library.par_values[0].tolist() == [1.5, 2.5] and library.subindex(1, 0) == 1
    for name in EVERY_FORMAT:
        lib.write_library(library, tmp_path / name)
        same(library, lib.read_library(tmp_path / name))
    # the ASCII one has the header of the library again, a '#' before every line
    lines = (tmp_path / 'toy.SED').read_text().splitlines()
    assert [line[2:] for line in lines if line.startswith('# ')] == library.header_lines  # a '#' and a blank before every line, as v05 needs
    assert lib.library_format(tmp_path / 'toy.lvg') == 'ascii'
    assert lib.library_format(tmp_path / 'toy.fits') == 'fits' and lib.library_format(tmp_path / 'toy.fits.gz') == 'fits.gz'
    assert lib.library_format(tmp_path / 'toy.h5') == 'hdf5'
    assert lib.library_format(tmp_path / 'no_such_file') == ''


def test_the_ascii_written_is_what_michi2_v05_needs(tmp_path):
    library = toy(tmp_path)
    lib.write_library(library, tmp_path / 'toy.lvg')
    again = (tmp_path / 'toy.lvg').read_text()
    rows = [line for line in again.splitlines() if not line.startswith('#')]
    assert len(rows) == 10 and len({len(row) for row in rows}) == 1  # of one width: v05 reads the data by its place in the file
    assert rows[0].split() == ['30', '1.0000000000000002e-01', '1.500000e+00', 'CO', '1.250000e-01']  # whole numbers as they are, the rest with as few digits as give them back
    # a library made by hand, with no header of its own, gets one that says what it is
    made = lib.Library()
    made.nchan, made.ntpl, made.npar = 2, 1, 1
    made.x, made.values, made.params = np.array([2.0, 1.0]), np.array([[0.5, 1.5]]), np.array([[3.25]])
    made.par_name, made.par_unit, made.npar_values = ['mass'], ['Msun'], [1]
    made.param_text = [['']]
    made.finish('made')
    lib.write_library(made, tmp_path / 'made.SED')
    back = lib.read_library(tmp_path / 'made.SED')
    assert back.header['TPAR1'] == 'mass' and back.header['TVAR1'] == 'x' and back.header['NPAR1'] == '1'
    assert back.par_unit == ['Msun'] and back.column_name == ['x', 'y', 'mass']
    made.header_lines, made.header, made.column_name, made.column_unit = back.header_lines, back.header, back.column_name, back.column_unit
    same(made, back)
    # the header is written as it is: one that does not describe the library is refused, and no file is left
    wrong = lib.Library()
    for field in ('nchan', 'ntpl', 'npar', 'x', 'values', 'params', 'par_name', 'par_unit', 'npar_values', 'param_text'):
        setattr(wrong, field, getattr(made, field))
    wrong.header_lines = [line.replace('NVAR2 = 1', 'NVAR2 = 7') for line in back.header_lines]
    wrong.finish('wrong')
    with pytest.raises(ValueError, match='its header says'):
        lib.write_library(wrong, tmp_path / 'wrong.SED')
    assert not (tmp_path / 'wrong.SED').exists()
    # a text with a blank in it cannot be in a row of the ASCII format
    spaced = toy(tmp_path)
    spaced.param_text[1][1] = 'C I'
    with pytest.raises(ValueError, match='cannot hold'):
        lib.write_library(spaced, tmp_path / 'spaced.SED')
    # a library with the sizes not agreeing is not written at all
    bad = toy(tmp_path)
    bad.x = bad.x[:-1]
    with pytest.raises(ValueError, match='sizes'):
        lib.write_library(bad, tmp_path / 'bad.fits')


def test_the_parameters_of_every_row(tmp_path):
    """In a library of line ladders a row -- a line -- has parameters of its own. Every format keeps them, and
    the library is the same one in all of them (version 2 of the FITS and the HDF5 format, ROWS)."""
    library = lines(tmp_path)
    assert library.has_rows() and lib.row_parameters(library) == [False, True, True, True]
    assert library.params.tolist() == [[10.0, 0.0, 0.25, 1.0], [20.0, 0.0, 0.5, 1.0]]  # the template's: those of its first row
    assert [row[1] for row in library.param_text] == ['CO', 'CO']
    np.testing.assert_array_equal(library.row_params[:, :2, 2], [[0.25, 0.125], [0.5, 0.25]])
    assert np.isnan(library.row_params[0, 2, 2]) and library.row_params[1, 2, 2] == 1e-3
    assert library.row_params[:, :, 0].tolist() == [[10.0] * 3, [20.0] * 3]  # what is the template's is on every row
    assert library.row_text[1].tolist() == [['CO', 'CO', 'CI'], ['CO', 'CO', 'CI']] and library.row_text[0] is None and library.row_text[2] is None
    assert library.word(0, 2, 1) == 'CI' and library.word(1, 0, 1) == 'CO' and library.word(0, 1, 3) == '' and library.word(0, 0, 1) == 'CO'
    assert library.text_on_rows(1) and not library.text_on_rows(2) and library.is_text(1) and not library.is_text(0)
    # a library whose parameters are the same on every row of every template has none for every row
    plain = toy(tmp_path)
    assert not plain.has_rows() and plain.row_params is None and lib.row_parameters(plain) == [False] * 3
    assert lib.difference(library, plain) == 'the shape of the library' or lib.difference(library, plain)
    for name in EVERY_FORMAT:
        lib.write_library(library, tmp_path / name)
        back = lib.read_library(tmp_path / name)
        same(library, back)
        assert back.has_rows() and lib.row_parameters(back) == [False, True, True, True]
        assert not [line for line in lib.check(tmp_path / name) if line.startswith('PROBLEM') and 'tau) is not a finite number on 1 of 6 rows' not in line]
    # the ASCII one has every row's own, and is of one width as v05 needs
    rows = [line for line in (tmp_path / 'toy.lvg').read_text().splitlines() if not line.startswith('#')]
    assert len(rows) == 6 and len({len(row) for row in rows}) == 1
    assert [row.split()[3] for row in rows] == NAMES and rows[1].split()[4] == '1.250000e-01' and rows[2].split()[4] == 'nan'
    assert [row.split()[2] for row in rows] == ['10'] * 3 + ['20'] * 3
    # compact: the values may give, the parameters of the rows never
    for name in ('compact.fits', 'compact.h5'):
        lib.write_library(library, tmp_path / name, 'float32')
        assert lib.difference(library, lib.read_library(tmp_path / name), 'float32') == ''
        np.testing.assert_array_equal(lib.read_library(tmp_path / name).row_params, library.row_params)
    # a text with a blank in it on a row is not written as ASCII, and no file is left
    spaced = lines(tmp_path)
    spaced.row_text[1][0, 2] = 'C I'
    with pytest.raises(ValueError, match='parameter 2 of template 0 on row 2 is the text "C I"'):
        lib.write_library(spaced, tmp_path / 'spaced.lvg')
    assert not (tmp_path / 'spaced.lvg').exists()
    # the sizes of the rows have to agree with the library's
    for field, value in (('row_params', np.zeros((2, 2, 4))), ('row_text', [None, None, None])):
        broken = lines(tmp_path)
        setattr(broken, field, value)
        with pytest.raises(ValueError, match='parameters of the rows of the library do not agree'):
            lib.write_library(broken, tmp_path / 'broken.h5')
    # a library made by hand with its parameters for every row takes the template's from its first row: params and param_text need not be
    # given
    made = lib.Library()
    made.nchan, made.ntpl, made.npar = 2, 1, 2
    made.x, made.values = np.array([2.0, 1.0]), np.array([[0.5, 1.5]])
    made.row_params = np.array([[[1.0, 0.0], [2.0, 0.0]]])
    made.row_text = [None, np.array([['CI', 'CO']], dtype=object)]
    made.par_name, made.par_unit, made.npar_values = ['tau', 'name'], ['', ''], [1, 1]
    made.finish('made')
    assert made.params.tolist() == [[1.0, 0.0]] and made.param_text == [['', 'CI']] and made.word(0, 1, 1) == 'CO'
    lib.write_library(made, tmp_path / 'made.SED')
    back = lib.read_library(tmp_path / 'made.SED')
    made.header_lines, made.header, made.column_name, made.column_unit = back.header_lines, back.header, back.column_name, back.column_unit
    same(made, back)
    assert back.word(0, 1, 1) == 'CO' and back.row_params[0, 1].tolist() == [2.0, 0.0]
    # a library in FITS or in HDF5 is read once while the file stands: the adapters ask for the same one again and again. Written
    # again, it is read again
    path = tmp_path / 'made.fits'
    lib.write_library(made, path)
    kept = base.library_of(path)
    assert base.library_of(path) is kept and kept.has_rows() and base.read_template(path, base.peek_library(path), 0)[2][:, 0].tolist() == [1.0, 2.0]
    status = path.stat()
    os.utime(path, ns=(status.st_atime_ns, status.st_mtime_ns + 1000000000))
    assert base.library_of(path) is not kept


def test_the_rows_as_the_core_has_them(core_build, tmp_path):
    """The core and Python write the same ROWS, each reads what the other wrote in every format, and a file
    that says another version than it has is refused."""
    library = lines(tmp_path)
    directory = tmp_path / 'both'
    directory.mkdir()
    (directory / 'lines.lvg').write_text(LINES)
    lib.write_library(library, directory / 'python.fits')
    core_convert(core_build, directory, 'lines.lvg', 'core.fits')
    for who in ('python', 'core'):
        with fits.open(directory / (who + '.fits')) as hdu:
            # version 2 of the format: after PARAMS comes ROWS
            assert [element.name for element in hdu] == ['PRIMARY', 'CHANNELS', 'PARAMS', 'ROWS', 'TEMPLATES', 'HEADER']
            assert hdu[0].header['MICHIVER'] == 2 and hdu[0].header['NROWPAR'] == 3
            table = hdu['ROWS']
            assert table.columns.names == ['Name_{species}', 'tau', 'J'] and table.header['TTYPE1'] == 'Name_{species}'
            assert len(table.data) == 6  # a row a line of a template, template after template
            assert [_text(word) for word in table.data['Name_{species}']] == NAMES
            np.testing.assert_array_equal(table.data['J'], [1, 2, 1, 1, 2, 1])
            assert np.isnan(table.data['tau'][2]) and table.data['tau'][5] == 1e-3
            assert [_text(word) for word in hdu['PARAMS'].data['Name_{species}']] == ['CO', 'CO']  # the first line of every template
        same(library, lib.read_library(directory / (who + '.fits')))
    lib.write_library(library, directory / 'python.h5')
    core_convert(core_build, directory, 'lines.lvg', 'core.h5')
    if not lib.HAVE_HDF5:
        missing_format('h5py is not installed')
    import h5py
    for who in ('python', 'core'):
        with h5py.File(directory / (who + '.h5'), 'r') as file:
            assert sorted(file.keys()) == ['channels', 'header', 'params', 'rows', 'templates']
            assert int(file.attrs['michiver']) == 2 and int(file.attrs['nrowpar']) == 3
            assert file['rows'].shape == (2, 3) and file['rows'].dtype.names == ('Name_{species}', 'tau', 'J')
            assert [_text(word) for word in file['rows']['Name_{species}'].ravel()] == NAMES
        same(library, lib.read_library(directory / (who + '.h5')))
    # each reads what the other wrote, through every format
    core_convert(core_build, directory, 'python.h5', 'by_core.fits')
    core_convert(core_build, directory, 'python.fits', 'by_core.h5')
    core_convert(core_build, directory, 'core.fits', 'by_core.lib')
    core_convert(core_build, directory, 'core.h5', 'by_core.fits.gz')
    lib.convert(directory / 'core.h5', directory / 'by_python.fits')
    lib.convert(directory / 'core.fits', directory / 'by_python.lib')
    for name in ('by_core.fits', 'by_core.h5', 'by_core.lib', 'by_core.fits.gz', 'by_python.fits', 'by_python.lib'):
        back = lib.read_library(directory / name)
        same(library, back)
        assert back.has_rows() and lib.row_parameters(back) == [False, True, True, True]
    assert lib.read_library(directory / 'by_core.fits').header_lines == library.header_lines
    # the NaN on a row is a problem to both
    assert 'PROBLEM: parameter 3 (tau) is not a finite number on 1 of 6 rows' in lib.check(directory / 'python.h5')
    stdout, code = core_check(core_build, directory / 'python.fits')
    assert code == 1 and 'PROBLEM: parameter 3 (tau) is not a finite number on 1 of 6 rows' in stdout, stdout
    stdout, code = core_check(core_build, directory / 'by_python.lib')
    assert code == 1 and 'PROBLEM: parameter 3 (tau) is not a finite number on 1 of 6 rows' in stdout and '1 problem(s)' in stdout, stdout
    # a file that says version 1 and has NROWPAR, or version 2 and no ROWS: refused
    for name, version, said in (('python.fits', 1, 'says version 1 and NROWPAR 3'), ('plain.fits', 2, 'says version 2 and NROWPAR 0')):
        lib.write_library(toy(tmp_path), directory / 'plain.fits') if name == 'plain.fits' else None
        with fits.open(directory / name) as hdu:
            hdu[0].header['MICHIVER'] = version
            hdu.writeto(directory / ('lied%d.fits' % version))
        with pytest.raises(ValueError, match=said):
            lib.read_library(directory / ('lied%d.fits' % version))
    with h5py.File(directory / 'python.h5', 'r+') as file:
        file.attrs['michiver'] = np.int64(1)
    with pytest.raises(ValueError, match='says version 1 and nrowpar 3'):
        lib.read_library(directory / 'python.h5')


def test_float32(tmp_path):
    # a number above what float32 holds (the toy has 2.5e300): not written, and no file left
    library = toy(tmp_path)
    for name in ('huge.fits', 'huge.h5'):
        with pytest.raises(ValueError, match='above what float32 holds'):
            lib.write_library(library, tmp_path / name, 'float32')
        assert not (tmp_path / name).exists()
    # a number far below what float32 keeps with its precision: 0 there, and that is allowed
    many = lib.Library()
    many.nchan, many.ntpl, many.npar = 1221, 600, 0
    many.values = (1.0 + 0.01 * np.arange(1221))[None, :] * 1.1 ** (np.arange(600) % 50)[:, None]
    many.x = 0.1 + 0.01 * np.arange(1221)
    many.params, many.param_text = np.zeros((600, 0)), [[] for _ in range(600)]
    many.values[0, 7] = 1e-300
    many.finish('many')
    for whole, compact in (('many.fits', 'many32.fits'), ('many.h5', 'many32.h5')):
        lib.write_library(many, tmp_path / whole, 'float64')
        lib.write_library(many, tmp_path / compact, 'float32')
        back = lib.read_library(tmp_path / compact)
        assert lib.difference(many, back, 'float32') == ''
        assert back.values[0, 7] == 0.0
        assert (tmp_path / compact).stat().st_size < (tmp_path / whole).stat().st_size * 0.6
        assert np.any(back.values != many.values)  # and it is not what float64 gives
        same(many, lib.read_library(tmp_path / whole))
        assert lib.read_library(tmp_path / whole).values[0, 7] == 1e-300


def test_the_core_reads_what_python_writes(core_build, tmp_path):
    library = toy(tmp_path)
    for name in EVERY_FORMAT:
        lib.write_library(library, tmp_path / name)
        core_convert(core_build, tmp_path, name, 'by_core.fits')
        same(library, lib.read_library(tmp_path / 'by_core.fits'))
    # and what Python writes compactly, with a number that is not in the toy
    many = lib.Library()
    many.nchan, many.ntpl, many.npar = 4, 3, 1
    many.values = np.arange(12.0).reshape(3, 4) + 0.5
    many.x = np.array([4.0, 3.0, 2.0, 1.0])
    many.params, many.par_name, many.npar_values, many.param_text = np.array([[0.5], [1.5], [2.5]]), ['a'], [3], [[''] for _ in range(3)]
    many.finish('many')
    for name in ('many.fits', 'many.h5'):
        lib.write_library(many, tmp_path / name, 'float32')
        core_convert(core_build, tmp_path, name, 'by_core.fits')
        assert lib.difference(many, lib.read_library(tmp_path / 'by_core.fits'), 'float32') == ''


def test_python_reads_what_the_core_writes(core_build, tmp_path):
    library = toy(tmp_path)
    for name in EVERY_FORMAT:
        core_convert(core_build, tmp_path, 'toy.lvg', name)
        same(library, lib.read_library(tmp_path / name))
    # a library that never was ASCII: no header, and a text with blanks in it
    bare = lib.Library()
    bare.nchan, bare.ntpl, bare.npar = 2, 1, 2
    bare.x, bare.values = np.array([1.0, 2.0]), np.array([[0.25, 0.75]])
    bare.params, bare.par_name, bare.npar_values = np.array([[1.0, 0.0]]), ['T', 'name'], [1, 1]
    bare.param_text = [['', 'C I']]
    bare.par_unit = ['K', '']
    bare.finish('bare')
    for name in ('bare.fits', 'bare.h5'):
        lib.write_library(bare, tmp_path / name)
        core_convert(core_build, tmp_path, name, 'bare_by_core.fits')
        back = lib.read_library(tmp_path / 'bare_by_core.fits')
        bare.column_name, bare.column_unit = ['x', 'y', 'T', 'name'], ['', '', 'K', '']
        same(bare, back)
    # the smallest number there is: the HDF5 format keeps it
    tiny = toy(tmp_path)
    tiny.values[0, 3] = 4.9406564584124654e-324
    lib.write_library(tiny, tmp_path / 'tiny.h5')
    assert lib.read_library(tmp_path / 'tiny.h5').values[0, 3] == 4.9406564584124654e-324


@pytest.mark.parametrize('writer', ['core', 'python'])
def test_the_layout_as_astropy_and_h5py_see_it(core_build, tmp_path, writer):
    library = toy(tmp_path)
    if writer == 'core':
        core_convert(core_build, tmp_path, 'toy.lvg', 'layout.fits')
        core_convert(core_build, tmp_path, 'toy.lvg', 'layout.h5')
    else:
        lib.write_library(library, tmp_path / 'layout.fits')
        lib.write_library(library, tmp_path / 'layout.h5')
    with fits.open(tmp_path / 'layout.fits') as hdu:
        assert [element.name for element in hdu] == ['PRIMARY', 'CHANNELS', 'PARAMS', 'TEMPLATES', 'HEADER']
        header = hdu[0].header
        assert header['MICHIFMT'] == 'MICHI2-LIB' and header['MICHIVER'] == 1 and header['PREC'] == 'float64'
        assert (header['NTPL'], header['NCHAN'], header['NPAR']) == (2, 5, 3) and (header['NPAR1'], header['NPAR2'], header['NPAR3']) == (2, 1, 1)
        assert (header['CHANNAME'], header['CHANUNIT'], header['VALNAME'], header['VALUNIT']) == ('nu', 'GHz', 'flux', 'Jy')
        np.testing.assert_array_equal(hdu['CHANNELS'].data, library.x)
        np.testing.assert_array_equal(hdu['TEMPLATES'].data, library.values)
        table = hdu['PARAMS']
        assert table.columns.names == ['T_{kin}', 'Name_{species}', 'flag']
        assert [table.header['TTYPE%d' % n] for n in (1, 2, 3)] == ['T_{kin}', 'Name_{species}', 'flag']
        assert (table.header['TUNIT1'], table.header.get('TUNIT2', ''), table.header.get('TUNIT3', '')) == ('K', '', '')
        assert [_text(word) for word in table.data['Name_{species}']] == ['CO', 'CI']
        np.testing.assert_array_equal(table.data['T_{kin}'], [1.5, 2.5])
        assert [_text(line) for line in hdu['HEADER'].data['LINE']] == library.header_lines
    if not lib.HAVE_HDF5:
        missing_format('h5py is not installed')
    import h5py
    with h5py.File(tmp_path / 'layout.h5', 'r') as file:
        assert sorted(file.keys()) == ['channels', 'header', 'params', 'templates']
        attributes = file.attrs
        assert attributes['michifmt'] == 'MICHI2-LIB' and int(attributes['michiver']) == 1 and attributes['prec'] == 'float64'
        assert (int(attributes['ntpl']), int(attributes['nchan']), int(attributes['npar'])) == (2, 5, 3)
        assert list(attributes['npar_values']) == [2, 1, 1]
        assert (attributes['channame'], attributes['chanunit'], attributes['valname'], attributes['valunit']) == ('nu', 'GHz', 'flux', 'Jy')
        np.testing.assert_array_equal(file['channels'][:], library.x)
        np.testing.assert_array_equal(file['templates'][:], library.values)
        assert file['params'].dtype.names == ('T_{kin}', 'Name_{species}', 'flag')
        assert [_text(word) for word in file['params']['Name_{species}']] == ['CO', 'CI']
        assert [_text(line) for line in file['header'][:]] == library.header_lines


def test_check_tells_what_is_wrong(core_build, tmp_path):
    broken = toy(tmp_path)
    broken.values[1, 1] = np.nan
    lib.write_library(broken, tmp_path / 'broken.h5')
    lib.write_library(broken, tmp_path / 'broken.lvg')
    for name in ('broken.h5', 'broken.lvg'):
        found = lib.check(tmp_path / name)
        assert any(line.startswith('PROBLEM:') and 'NaN in them, 2 of 10' in line for line in found), found
        assert any(line.startswith('PROBLEM:') and 'parameter 3 (flag) is not a finite number in 1' in line for line in found), found
    found = lib.check(tmp_path / 'broken.lvg')
    assert any(line == 'note:    the channel coordinate neither climbs nor falls' for line in found), found
    assert any(line == 'note:    parameter 3 (flag) has no unit' for line in found), found
    # the same from the core
    stdout, code = core_check(core_build, tmp_path / 'broken.lvg')
    assert code == 1 and 'PROBLEM: the templates have NaN in them, 2 of 10 values' in stdout, stdout
    # a row of another width than the others, which michi2 v05 would read wrong
    text = TOY.replace('  1.000000e+01   0.000000e+00               1.5    CO     1.250e-01', '  1.000000e+01  0.000000e+00 1.5 CO 1.25e-01 7')
    (tmp_path / 'ragged.lvg').write_text(text)
    found = lib.check(tmp_path / 'ragged.lvg')
    assert any('PROBLEM: 1 rows of 10 do not have the 5 numbers their header names; the first is row 2' == line for line in found), found
    assert any('are not of the width of the first row' in line for line in found), found
    # a file that cannot be read at all
    (tmp_path / 'nothing.fits').write_bytes(b'SIMPLE  = T' + b' ' * 2870)
    assert [line[:21] for line in lib.check(tmp_path / 'nothing.fits')] == ['PROBLEM: cannot be re']


MULTIAGE = 'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED'  # the library of SEDs that has a parameter on every row


@pytest.mark.slow
def test_real_libraries_through_every_format(core_build, lvg_dir, sed_dir):
    """Four real libraries -- the LVG demo, with texts for parameters and
    a channel coordinate that is not sorted; a small SED library; a stellar
    one; a library of SEDs with a parameter that is not the same on every row
    of a template -- through ascii -> fits -> h5 -> ascii in the core and in
    Python, each reading what the other wrote. Slow (a minute of it, the LVG
    demo alone has 5576 templates): once a week, with the schedule; on every
    push the toy of test_the_toy_in_every_format goes through the same."""
    with zipfile.ZipFile(L.REPO / 'data' / 'lib_SED' / (MULTIAGE + '.zip')) as archive:  # not among the libraries of the Arp220 run
        members = [member for member in archive.namelist() if Path(member).name == MULTIAGE]
        assert len(members) == 1
        (sed_dir / MULTIAGE).write_bytes(archive.read(members[0]))
    libraries = [lvg_dir / L.LVG_LIB, sed_dir / L.SED_LIBS[1], sed_dir / L.SED_LIBS[0], sed_dir / MULTIAGE]
    for source in libraries:
        original = lib.read_library(source)
        # the LVG demo has parameters that are not the same on every row of a template (the species, J, tau, T_ex, T_RJ), and so
        # has one library of SEDs: flux_unattenu, the flux of BC03 at every wavelength before the attenuation, which
        # michi2_make_galaxy_SED.py of v05 reads. The other SED libraries have none. They are kept through every format, and the
        # others never make a ROWS
        assert original.has_rows() == (source.name in (L.LVG_LIB, MULTIAGE)), source.name
        if source.name == MULTIAGE:
            assert lib.row_parameters(original) == [False] * 6 + [True] and original.par_name[6] == 'flux_unattenu'
            np.testing.assert_array_equal(original.row_params[0, :, 6], original.values[0])  # EBV = 0: the flux is the unattenuated one
            assert original.params[original.ntpl - 1, 5] > 0 and np.all(original.row_params[original.ntpl - 1, :, 6] >= original.values[original.ntpl - 1])
            assert np.any(original.row_params[original.ntpl - 1, :, 6] > original.values[original.ntpl - 1])  # attenuated: less than before it
        directory = source.parent
        # the core
        core_convert(core_build, directory, source.name, 'chain.fits')
        core_convert(core_build, directory, 'chain.fits', 'chain.h5')
        core_convert(core_build, directory, 'chain.h5', 'chain.lib')
        for name in ('chain.fits', 'chain.h5', 'chain.lib'):
            assert lib.difference(original, lib.read_library(directory / name)) == '', (source.name, name)
            stdout, code = core_check(core_build, directory / name)
            assert code == 0 and 'nothing wrong found' in stdout, stdout
        # Python
        for name in ('python.fits', 'python.h5', 'python.lib'):
            lib.convert(source, directory / name)
            assert lib.difference(original, lib.read_library(directory / name)) == '', (source.name, name)
        core_convert(core_build, directory, 'python.fits', 'python_by_core.h5')
        core_convert(core_build, directory, 'python.h5', 'python_by_core.fits')
        core_convert(core_build, directory, 'python.lib', 'python_by_core.fits')
        for name in ('python_by_core.h5', 'python_by_core.fits'):
            assert lib.difference(original, lib.read_library(directory / name)) == '', (source.name, name)
        # a third of the size of the ASCII format at most where the file is
        # big enough for the blocks of FITS not to count, and no problem in any of them
        size = source.stat().st_size
        for name in ('chain.fits', 'chain.h5', 'python.fits', 'python.h5'):
            if size > 1000000:
                assert (directory / name).stat().st_size < size / 3, (source.name, name)
            assert lib.library_format(directory / name) in ('fits', 'hdf5')
        for name in ('python.fits', 'python.h5', 'python.lib'):
            assert not [line for line in lib.check(directory / name) if line.startswith('PROBLEM')], (source.name, name)
        assert lib.difference(original, lib.read_library(directory / 'chain.lib')) == ''
        # the header of the ASCII library is in every format, and so is what every row has for itself
        assert lib.read_library(directory / 'chain.h5').header_lines == original.header_lines
        for name in ('chain.fits', 'chain.h5', 'chain.lib', 'python.fits', 'python_by_core.h5', 'python_by_core.fits'):
            assert lib.read_library(directory / name).has_rows() == original.has_rows(), (source.name, name)
        # and the adapters read the same of it from every format: the parameters of every template, which are those of its first
        # row (in an ASCII library, the first row of the first template was once read as the row after it), the rows of a
        # template, and the word of a text on them
        everywhere = [source] + [directory / name for name in ('chain.fits', 'chain.h5', 'chain.lib', 'python.fits', 'python.h5', 'python_by_core.fits')]
        reference = base.template_parameters(source, base.peek_library(source))
        np.testing.assert_array_equal(reference[2], original.params)
        np.testing.assert_array_equal(reference[2][0], original.row_params[0, 0] if original.has_rows() else original.params[0])
        assert reference[3] == original.param_text
        for path in everywhere:
            info = base.peek_library(path)
            had = base.template_parameters(path, info)
            np.testing.assert_array_equal(had[2], reference[2])
            assert had[3] == reference[3], path
            for index in (0, 1, original.ntpl - 1):
                x, y, parameters = base.read_template(path, info, index)
                np.testing.assert_array_equal(x, original.x)
                np.testing.assert_array_equal(y, original.values[index])
                if original.has_rows():
                    np.testing.assert_array_equal(parameters, original.row_params[index])
                else:  # what a library of version 1 of the FITS or the HDF5 format has: the template's parameters alone
                    np.testing.assert_array_equal(parameters[0] if parameters.ndim == 2 else parameters, original.params[index])
            if 'Name_{species}' in original.par_name:  # the LVG demo: the word of a text on the rows, and the first line
                name = original.par_name.index('Name_{species}')
                assert base.line_texts(path, info, 0, 'Name_{species}') == original.row_text[name][0].tolist() and original.row_text[name][0][0] == 'CO'
                assert base.read_template(path, info, 0)[2][0, original.par_name.index('J_{upper}')] == 1.0  # CO(1-0)
        with pytest.raises(ValueError, match='there is no template %d' % original.ntpl):
            base.read_template(directory / 'chain.fits', base.peek_library(directory / 'chain.fits'), original.ntpl)


def test_chi2_is_the_same_whatever_the_format(core_build, tmp_path, lvg_dir, sed_dir):
    """With the LVG library in FITS and in HDF5 the core gives the chi2 it gives
    with it in ASCII, to the bit, for every template; with it compact (float32)
    within 2e-6. The legacy search on the Arp220 configuration gives the same
    table with its libraries in FITS as with them in ASCII."""
    indices, _, chi2 = T.fit_out_rows(L.BASELINE / 'lvg_demo' / 'fit.out')
    library = lvg_dir / L.LVG_LIB
    states = [index[0] // header_key(library, 'NVAR1') for index in indices]
    assert len(set(states)) == L.LVG_N_TEMPLATES
    observation = lvg_dir / 'lines.txt'
    reference = evaluate(core_build, tmp_path / 'ascii', [library], observation, [[state] for state in states])
    for name, precision, tolerance in (('lvg.fits', 'float64', 0.0), ('lvg.h5', 'float64', 0.0), ('lvg32.fits', 'float32', 2e-6)):
        lib.convert(library, lvg_dir / name, precision)
        got = evaluate(core_build, tmp_path / name, [lvg_dir / name], observation, [[state] for state in states])
        if tolerance == 0.0:
            np.testing.assert_array_equal(got, reference)  # chi2 and coefficients, to the bit
        else:
            np.testing.assert_allclose(got[:, 1], reference[:, 1], rtol=tolerance, atol=0)
    assert_printed_equal(reference[:, 1], chi2)
    ascii_libraries = [sed_dir / name for name in L.SED_LIBS]
    other_libraries = []
    for name in L.SED_LIBS:
        lib.convert(sed_dir / name, sed_dir / (name + '.fits'))
        other_libraries.append(sed_dir / (name + '.fits'))
    keyword = dict(redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS)
    with_ascii = run_legacy(core_build, sed_dir, ascii_libraries, 'fit_5.in', L.SED_SAMPLING, 'with_ascii.out', **keyword)
    with_fits = run_legacy(core_build, sed_dir, other_libraries, 'fit_5.in', L.SED_SAMPLING, 'with_fits.out', **keyword)
    np.testing.assert_array_equal(with_ascii, with_fits)


@pytest.mark.slow
def test_v05_reads_the_ascii_written_again(v05, core_build, lvg_dir):
    """michi2_v05 on the LVG demo library after the core has taken it through
    FITS and HDF5 and written it as ASCII again: every template, the table v05
    gives of the original."""
    core_convert(core_build, lvg_dir, L.LVG_LIB, 'again.fits')
    core_convert(core_build, lvg_dir, 'again.fits', 'again.h5')
    core_convert(core_build, lvg_dir, 'again.h5', 'again.lvg')
    (lvg_dir / 'output').mkdir()
    L.run([str(v05), '-obs', 'lines.txt', '-lib', 'again.lvg', '-out', 'output/fit_again.out', '-sampling', L.LVG_SAMPLING, '-parallel', '1'], lvg_dir)
    rows = np.array(T.numeric_rows(lvg_dir / 'output' / 'fit_again.out'))
    frozen = np.array(T.numeric_rows(L.BASELINE / 'lvg_demo' / 'fit.out'))
    assert rows.shape == frozen.shape == (L.LVG_N_TEMPLATES, 4 + 16)  # i0, chi2, the index and the coefficient, then the 16 parameters
    rows, frozen = rows[np.argsort(rows[:, 2])], frozen[np.argsort(frozen[:, 2])]
    np.testing.assert_array_equal(rows[:, 2], frozen[:, 2])
    assert_printed_equal(rows[:, 1], frozen[:, 1])
    assert_printed_equal(rows[:, 3], frozen[:, 3], slack=1e-6)
    np.testing.assert_array_equal(rows[:, 4:], frozen[:, 4:])


def test_a_unit_is_the_unit_of_the_name_it_stands_under(tmp_path):
    """The line of units of the DL07 libraries has nothing under the names that have no unit. A unit is the unit of the name it stands under -- not of the next name in turn --; a name with nothing under it has none. The same in the core."""
    path = tmp_path / 'units.SED'
    path.write_text(
        '# NVAR = 2\n'
        '# NVAR1 = 2 # NVAR2 = 1 # NPAR = 3\n'
        '# TPAR1 = Umin\n'
        '# TPAR2 = lgL\n'
        '# TPAR3 = f\n'
        '# NPAR1 = 1 # NPAR2 = 1 # NPAR3 = 1\n'
        '# CPAR1 = 3 # CPAR2 = 4 # CPAR3 = 5\n'
        '#        lambda     flux      Umin        lgL        f\n'
        '#        [um]       [mJy]                 [mJy*GHz]\n'
        '  1.000000e+00  2.000000e+00  5.000000e-01  1.500000e+00  1.000000e-01\n'
        '  2.000000e+00  3.000000e+00  5.000000e-01  1.500000e+00  1.000000e-01\n')
    library = lib.read_library(path)
    assert library.column_name == ['lambda', 'flux', 'Umin', 'lgL', 'f']
    assert library.column_unit == ['[um]', '[mJy]', '', '[mJy*GHz]', '']
    assert library.par_unit == ['', 'mJy*GHz', '']
    # a unit in a gap, under no name, is the unit of the name next to it
    lines = path.read_text().splitlines()
    lines[-3] = '#        [um]       [mJy]             [K]             '
    path.write_text(''.join(line + '\n' for line in lines))
    library = lib.read_library(path)
    assert library.column_unit == ['[um]', '[mJy]', '', '[K]', '']  # nearer to lgL (3 off) than to Umin (9 off)
