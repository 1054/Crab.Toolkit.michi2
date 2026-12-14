"""Making the libraries (M5): RADEX driven from Python, a recipe of a library of line ladders (LVG) read, and the
library it makes -- with a RADEX made for the tests (fake_radex.py), and with the real RADEX where there is one
(MICHI2_RADEX is its executable, MICHI2_RADEX_DATA the directory of its molecular data): then the library of the LVG
demo comes back row for row."""

import hashlib
import math
import re
import shutil
import sys
import zipfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import yaml
from astropy.io import fits

import legacy_commands as L
from michi2 import lib, makelib
from michi2.adapters.base import peek_library
from michi2.adapters.lvg import line_label, line_names, species_of
from michi2.cli import main
from michi2.makelib import _lvg, _radex
from michi2.makelib._expression import Expression, RecipeError, number_or_expression, significant

REPO = Path(__file__).resolve().parents[1]
OUTPUTS = REPO / 'tests' / 'baseline' / 'radex'  # what the real RADEX wrote
PRESETS = REPO / 'src' / 'michi2' / 'makelib' / 'presets' / 'lvg'

# A small recipe: 2 x 2 x 2 points of the grid, CO and C I, eight parameters
TOY = '''kind: lvg
name: toy
radex: null
data_dir: null
formats: [ascii, fits]
redshift: 0.0
distance_mpc: 10.0
grid:
  X_CICO: [0.5, 2.0]
  log_n_H2: [2.0, 3.0]
  T_kin: [5.0, 20.0]
model:
  n_H2: 10**log_n_H2
  tkc: 2.0*1.380658e-16/2.99792458e10/2.99792458e10
  line_width: 5.0
  T_background: 2.73*(1+z)
  column_H2: sig(line_width*n_H2*1e18, 10)
  area_kpc2: 1.0
partners:
  - {name: o-H2, density: 0.75*n_H2}
  - {name: p-H2, density: 0.25*n_H2}
species:
  - {name: CO, id: 101, data: co.dat, abundance: 8e-5, column: 'sig(column_H2*abundance, 10)', frequency: [100, 1900]}
  - {name: C_atom, id: 102, data: catom.dat, abundance: 8e-5*X_CICO, column: 'sig(column_H2*abundance, 10)', frequency: [100, 1900]}
derived:
  omega: area_kpc2*1e6/(distance_mpc*1e6)**2
  S: T_RJ*tkc*(frequency*1e9)**2*1.0645*line_width*1e23*omega*(1+z)
library:
  channel: {name: X_species, value: id*1e6 + J_upper*1e3 + J_low, format: '%-12.0f'}
  template: {name: S_species, value: S, format: '%15.6e'}
  parameters:
    - {name: T_Kin, value: T_kin, format: '%10g', grid: T_kin}
    - {name: n_H_2, value: n_H2, format: '%15.6e', grid: log_n_H2}
    - {name: X_CICO, value: X_CICO, format: '%10.2f', grid: X_CICO}
    - {name: ID_species, value: id, format: '%12d'}
    - {name: Name_species, value: name, format: '%15s'}
    - {name: J_upper, value: J_upper, format: '%10g'}
    - {name: T_RJ, value: T_RJ, format: '%10g'}
    - {name: column, value: column, format: '%15.6e'}
run: {processes: 1, attempts: 2}
'''


@pytest.fixture
def radex(tmp_path):
    """A RADEX for the tests, and the directory of its molecular data."""
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (REPO / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('co.dat', 'catom.dat'):
        (data / name).write_text('!MOLECULE\n%s\n' % name)
    return executable, data


def toy(**changes):
    given = yaml.safe_load(TOY)
    given.update(changes)
    return _lvg.Recipe(given, text=TOY)


def jobs(*t_kin):
    return [_radex.Job('co.dat', (100, 1900), t, [('o-H2', 75.0), ('p-H2', 25.0)], 2.73, 1e16, 5.0, 'run-%d' % n) for n, t in enumerate(t_kin)]


# ---- expressions

def test_an_expression_has_the_arithmetic_of_python_and_nothing_else():
    names = {'k_B': 1.380658e-16, 'c': 2.99792458e10, 'x': np.array([1.0, 2.0, 3.0])}
    assert Expression('2.0*k_B/c/c')(names) == 2.0 * 1.380658e-16 / 2.99792458e10 / 2.99792458e10
    assert Expression('10**2.3')(names) == 10 ** 2.3
    assert Expression('-x**2 + sqrt(16)')(names).tolist() == [3.0, 0.0, -5.0]  # as Python reads it: -(x**2) + 4
    assert Expression('log10(100) + log(exp(1.0)) + abs(-2.5) + sig(1.23456789012345, 10)')(names) == 2.0 + 1.0 + 2.5 + 1.234567890
    assert Expression(8e-5)(names) == 8e-5  # a number is an expression
    assert Expression('x*2').uses() == ['x']
    assert significant(np.array([1.23456789012345]), 10).tolist() == [1.234567890]
    assert Expression('min(x, 2.5) + max(x, 2.5)')(names).tolist() == [3.5, 4.5, 5.5]  # x + 2.5, with arrays too
    assert Expression('clip(x, 1.5, 2.5)')(names).tolist() == [1.5, 2.0, 2.5] and Expression('clip(x, 1.5, 2.5)').uses() == ['x']
    assert Expression('clip(5, 1.5, 2.5)')(names) == 2.5 and Expression('4./3.*pi*2.0**3')(names) == 4.0 / 3.0 * math.pi * 8.0 and Expression('pi').uses() == []
    with pytest.raises(RecipeError, match='clip takes a value, the lowest and the highest it may have'):
        Expression('clip(x)')(names)
    with pytest.raises(RecipeError, match='max takes two values'):
        Expression('max(x)')(names)
    with pytest.raises(RecipeError, match='log_T is not known there; the names there are c, k_B, x'):
        Expression('10**log_T')(names)
    for text in ("__import__('os').system('true')", 'x.system', 'x[0]', 'x and 1', 'x < 2', '"text"', 'lambda: 1', 'True', '[1, 2]'):
        with pytest.raises(RecipeError, match='a recipe has numbers'):
            Expression(text)(names)
    with pytest.raises(RecipeError, match='sqrt takes one value'):
        Expression('sqrt(x, 2)')(names)
    with pytest.raises(RecipeError, match='f is not a function a recipe has: abs, clip, exp, log, log10, max, min, sig, sqrt'):
        Expression('f(x)')(names)
    with pytest.raises(RecipeError, match='sig takes a value and the number of its significant digits'):
        Expression('sig(x)')(names)
    for text in ('2 +', 'a=1', ''):
        with pytest.raises(RecipeError, match='is not an expression'):
            Expression(text)(names)
    with pytest.raises(RecipeError, match='model.x: a number or an expression, not None'):
        number_or_expression(None, 'model.x')
    with pytest.raises(RecipeError, match='None: a recipe has numbers'):
        Expression(None)(names)


# ---- what RADEX is given

def test_what_radex_is_given():
    job = _radex.Job('co.dat', (100, 1900), 10 ** 2.2989700043360189, [('o-H2', 0.75e6), ('p-H2', 0.25e6)], 2.73, 1.543e+20, 5.0, 'run-0')
    # the twelve lines the SuperMongo recipe of make.libs wrote for the last point of the demo library, to the digit
    assert job.input('./out/co_199.0535853_6.out').split('\n') == [
        './data/co.dat', './out/co_199.0535853_6.out', '100 1900', '199.0535853', '2', 'o-H2', '750000', 'p-H2', '250000', '2.73', '1.543e+20', '5', '0', '']
    assert _radex.number(0.75 * 10 ** 2.3) == '149.6446736'  # ten significant digits
    assert _radex.number(2.73 * (1 + 2.125)) == '8.53125'


# ---- what RADEX printed

def test_what_radex_printed_is_read():
    lines, iterations, converged = _radex.read_output((OUTPUTS / 'co_t5_n2.out').read_text())
    assert (len(lines), iterations, converged) == (16, 23, True)
    assert lines[0][:8] == (1, 0, 5.5, 115.2712, 2600.7576, 3.073, 2.419, 0.2325)
    assert (lines[-1][0], lines[-1][1]) == (16, 15)
    assert len(lines[0]) == 12
    lines, iterations, converged = _radex.read_output((OUTPUTS / 'catom_not_converged.out').read_text())
    assert (len(lines), iterations, converged) == (3, None, False)
    assert [(line[0], line[1]) for line in lines] == [(1, 0), (2, 1), (2, 0)]  # RADEX prints the forbidden 2-0 line of C I too
    with pytest.raises(ValueError, match='numbers a line "2_1_0 -- 1_1_1"'):
        _radex.read_output('x\n' * 13 + '2_1_0  -- 1_1_1' + ' 1.0' * 10 + '\n')


# ---- runs

def test_runs_at_a_time_give_what_one_after_the_other_gives(radex, tmp_path):
    given = jobs(5.0, 20.0, 50.0, 100.0, 10.0, 30.0)
    one = _radex.Radex(*radex, tmp_path / 'one').run(given, processes=1, attempts=1)
    many = _radex.Radex(*radex, tmp_path / 'many').run(given, processes=4, attempts=1)
    assert [run.lines for run in one] == [run.lines for run in many]
    assert [len(run.lines) for run in many] == [16] * 6 and all(run.status == 'done' and run.converged for run in many)
    assert one[0].lines[0][7] < one[3].lines[0][7]  # hotter: brighter
    assert _radex.Radex(*radex, tmp_path / 'none').run([], processes=4) == []


    driver = _radex.Radex(*radex, tmp_path / 'sha')
    driver.run(jobs(5.0) + [_radex.Job('catom.dat', (100, 1900), 5.0, [('o-H2', 75.0)], 2.73, 1e16, 5.0, 'run-1')], processes=1)
    assert driver.sha256 == hashlib.sha256(radex[0].read_bytes()).hexdigest()
    assert driver.files == {name: hashlib.sha256((radex[1] / name).read_bytes()).hexdigest() for name in ('catom.dat', 'co.dat')}
    assert driver.version == '30nov2011'


def test_a_run_that_fails_is_run_again(radex, tmp_path):
    runs = _radex.Radex(*radex, tmp_path / 'work').run(jobs(-4.0, 5.0), processes=1, attempts=2)
    assert (runs[0].status, runs[0].attempts, len(runs[0].lines)) == ('done', 2, 16)
    assert (runs[1].status, runs[1].attempts) == ('done', 1)


def test_a_run_that_keeps_failing_is_said_of(radex, tmp_path):
    runs = _radex.Radex(*radex, tmp_path / 'work').run(jobs(-1.0), processes=1, attempts=3)
    assert (runs[0].status, runs[0].attempts) == ('failed', 3)
    assert 'the code 3' in runs[0].error and 'Error: something is the matter' in runs[0].error  # the last attempt listened
    assert runs[0].given.split('\n')[0] == './data/co.dat'


@pytest.mark.parametrize('t_kin, what', [(-2.0, 'wrote no output file'), (-5.0, 'printed no line between 100 and 1900 GHz'),
                                         (-6.0, 'numbers a line "2_1_0 -- 1_1_1", which are not two integers')])
def test_what_makes_a_run_fail(radex, tmp_path, t_kin, what):
    run = _radex.Radex(*radex, tmp_path / 'work').run(jobs(t_kin), processes=1, attempts=1)[0]
    assert (run.status, run.converged, run.lines) == ('failed', None, []) and what in run.error


def test_a_run_that_did_not_converge_is_done_and_says_so(radex, tmp_path):
    run = _radex.Radex(*radex, tmp_path / 'work').run(jobs(-3.0), processes=1, attempts=1)[0]
    assert (run.status, run.converged, run.iterations, len(run.lines)) == ('done', False, None, 16)


def test_what_is_not_there(radex, tmp_path):
    with pytest.raises(ValueError, match='there is no RADEX to run at'):
        _radex.Radex(tmp_path / 'nowhere', radex[1], tmp_path / 'work')
    with pytest.raises(ValueError, match='is not a directory'):
        _radex.Radex(radex[0], tmp_path / 'no-data', tmp_path / 'work')
    with pytest.raises(ValueError, match='there is no such.dat in'):
        _radex.Radex(*radex, tmp_path / 'work').run([_radex.Job('such.dat', (100, 1900), 5.0, [('o-H2', 75.0)], 2.73, 1e16, 5.0, 'run-0')], 1, 1)


# ---- a recipe

def test_what_is_wrong_with_a_recipe_is_said():
    with pytest.raises(RecipeError, match="kind: the recipe of a library of line ladders says `kind: lvg`, not 'sed'"):
        toy(kind='sed')
    with pytest.raises(RecipeError, match="the recipe has 'colour', which it does not take"):
        toy(colour='blue')
    with pytest.raises(RecipeError, match='model: RADEX is asked for T_background, which neither the grid nor the model has'):
        toy(model={'line_width': 5.0})
    with pytest.raises(RecipeError, match=r"species\.0 has '10\)', which it does not take.*goes between quotes"):
        toy(species=yaml.safe_load("- {name: CO, id: 101, data: co.dat, abundance: 8e-5, column: sig(column_H2*abundance, 10), frequency: [100, 1900]}"))
    with pytest.raises(RecipeError, match='varies fastest to the slowest'):
        toy(grid={'log_n_H2': [2.0, 3.0], 'T_kin': [5.0, 20.0], 'X_CICO': [0.5, 2.0]})
    with pytest.raises(RecipeError, match='format: a printf format for one value'):
        toy(library={'channel': {'name': 'X_species', 'value': 'id', 'format': '%g %g'}})
    with pytest.raises(RecipeError, match='distance_mpc'):
        toy(distance_mpc=None)
    with pytest.raises(RecipeError, match=r"grid\.T kin: a name \(letters, digits and _\), not 'T kin'"):
        toy(grid={'T kin': [5.0, 20.0]})
    with pytest.raises(RecipeError, match='two columns have one name: column'):
        toy(species=[{'name': 'CO', 'id': 101, 'data': 'co.dat', 'abundance': 8e-5, 'column': 'column_H2*abundance', 'frequency': [100, 1900]},
                     {'name': 'CI', 'id': 102, 'data': 'catom.dat', 'abundance': 8e-5, 'column': 'column_H2*abundance', 'frequency': [100, 1900]}],
             library=yaml.safe_load(TOY)['library'] | {'parameters': yaml.safe_load(TOY)['library']['parameters'] + [{'name': 'column', 'value': 'tau', 'format': '%12.3e'}]})
    with pytest.raises(RecipeError, match='tau: a name that is given to what a recipe did not make'):
        toy(model=yaml.safe_load(TOY)['model'] | {'tau': 1.0})
    with pytest.raises(RecipeError, match='grid.T_kin: from 20 to 5 by 1 is not a line of numbers'):
        toy(grid={'T_kin': {'first': 20.0, 'last': 5.0, 'step': 1.0}})
    with pytest.raises(RecipeError, match='run.processes: a whole number from 1 up, or null for as many as there are processors, not 0'):
        toy(run={'processes': 0})
    with pytest.raises(RecipeError, match='run.keep_work: true or false, not'):
        toy(run={'keep_work': 'yes'})
    recipe = toy(grid={'X_CICO': [0.5], 'log_n_H2': [2.0], 'T_kin': {'first': 5.0, 'last': 20.0, 'step': 5.0}})
    assert recipe.axes[2] == ('T_kin', [5.0, 10.0, 15.0, 20.0]) and recipe.formats == ['ascii', 'fits'] and recipe.processes() >= 1


def test_the_luminosity_distance_of_the_macro():
    assert (_lvg.lumdist(1.25), _lvg.lumdist(2.0), _lvg.lumdist(10.0), _lvg.lumdist(0.0)) == (8527.46, 15301.8, 103347.0, 0.0)  # its knots
    assert abs(_lvg.lumdist(2.125) - 16489.98) < 0.01  # the distance the libraries of make.libs at z = 2.125 were normalised with
    assert abs(_lvg.lumdist(1.395) - 9780.3) < 0.1
    table = [_lvg.lumdist(0.25 * n) for n in range(41)]
    assert all(b > a for a, b in zip(table, table[1:]))
    with pytest.raises(RecipeError, match='calc_lumdist has no redshift 11'):
        _lvg.lumdist(11.0)
    assert makelib.lumdist(2.125) == _lvg.lumdist(2.125)


def test_the_presets_of_the_package():
    found = makelib.presets()
    assert [preset for name, preset, _, _ in found if name == 'lvg'] == [
        'co_ci', 'co_ci_varying_abundance', 'co_hcn_cs_hcop', 'one_zone_577', 'one_zone_577e', 'one_zone_577f', 'one_zone_577g', 'subbeam', 'subbeam_uniform_sphere']
    for name, preset, path, first in found:
        if name == 'lvg' and preset in ('co_ci', 'co_ci_varying_abundance'):  # the SED libraries: tests/test_makelib_sed.py; the others: below
            recipe, where = makelib.load(path)
            assert where == path and 'CO and C I' in first
            assert recipe.name.endswith(('CICO_1p0', 'XCICO'))
    for preset, redshift, geometry, grid in (('co_hcn_cs_hcop', 0.0, 'lvg', (3, 3, 3, 18, 7)), ('one_zone_577', 6.0, 'lvg', (45, 19, 16)),
                                             ('one_zone_577e', 0.0, 'lvg', (56, 19, 16)), ('one_zone_577f', 0.0, 'lvg', (61, 19, 16)),
                                             ('one_zone_577g', 0.0, 'lvg', (61, 39, 16)), ('subbeam', 4.0, 'lvg', (61, 9, 16)),
                                             ('subbeam_uniform_sphere', 4.0, 'uniform_sphere', (61, 9, 16))):
        recipe = makelib.load(PRESETS / (preset + '.yaml'))[0]
        assert (recipe.redshift, recipe.geometry) == (redshift, geometry) and [len(axis) for _, axis in recipe.axes] == list(grid), preset
    varying = makelib.load(PRESETS / 'co_ci_varying_abundance.yaml')[0]
    assert [len(axis) for _, axis in varying.axes] == [8, 41, 17] and varying.distance_mpc == 10.0
    fixed = makelib.load(PRESETS / 'co_ci.yaml')[0]
    assert [len(axis) for _, axis in fixed.axes] == [46, 60] and fixed.distance_by == 'calc_lumdist'
    assert fixed.distance_mpc == _lvg.lumdist(2.125)
    # --set changes the recipe as it does a configuration
    smaller = makelib.load(PRESETS / 'co_ci.yaml', ['grid.T_kin.first=5', 'grid.T_kin.last=5', 'grid.log_n_H2.first=2', 'grid.log_n_H2.last=2'])[0]
    assert [len(axis) for _, axis in smaller.axes] == [1, 1]


# ---- making a library

def test_a_library_is_made(radex, tmp_path):
    made = _lvg.make(toy(), tmp_path / 'out', radex=radex[0], data_dir=radex[1])
    files = {path.suffix: path for path in made['files']}
    assert set(files) == {'.lvg', '.fits'} and (made['runs'], made['failed'], made['not_converged']) == (12, 0, [])
    library = made['library']
    assert (library.ntpl, library.nchan, library.npar, library.npar_values) == (8, 19, 8, [2, 2, 2, 1, 1, 1, 1, 1])
    assert library.par_name == ['T_Kin', 'n_H_2', 'X_CICO', 'ID_species', 'Name_species', 'J_upper', 'T_RJ', 'column']
    text = files['.lvg'].read_text().split('\n')
    rows = [line for line in text if line and not line.startswith('#')]
    assert len(rows) == 8 * 19 and len({len(row) for row in rows}) == 1  # of one width, as michi2 v05 needs
    # the lines of a template: CO J=1-0 to 16-15, then C I 1-0, 2-1 and 2-0
    assert [row.split()[0] for row in rows[:19]] == ['101%03d%03d' % (j, j - 1) for j in range(1, 17)] + ['102001000', '102002001', '102002000']
    # the templates: X_CICO the slowest, T_kin the fastest
    assert [rows[t * 19].split()[4] for t in range(8)] == ['0.50'] * 4 + ['2.00'] * 4
    assert [rows[t * 19].split()[2] for t in range(8)] == ['5', '20', '5', '20'] * 2
    first = rows[0].split()
    # S of the first line: T_RJ as the RADEX of the tests printed it (2.141E-06), the recipe's formula, as it is written
    expected = 2.141e-06 * (2.0 * 1.380658e-16 / 2.99792458e10 / 2.99792458e10) * (115.0 * 1e9) ** 2 * 1.0645 * 5.0 * 1e23 * (1e6 / (10.0 * 1e6) ** 2) * (1 + 0.0)
    assert first[:8] == ['101001000', '%.6e' % expected, '5', '1.000000e+02', '0.50', '101', 'CO', '1']
    assert rows[16].split()[5:8] == ['102', 'C_atom', '1'] and rows[18].split()[0] == '102002000'
    assert rows[19].split()[2] == '20' and rows[2 * 19].split()[3:5] == ['1.000000e+03', '0.50']
    # read back, the ASCII library is the library that was made, and the FITS one the same library
    assert lib.difference(lib.read_library(files['.lvg']), lib.read_library(files['.fits'])) == ''
    assert np.array_equal(library.values, lib.read_library(files['.fits']).values, equal_nan=True)
    # every row has its parameters -- the species, the transition and the brightness of its line, the column of the species -- and the
    # FITS library keeps them for every row: version 2 of the format, with ROWS after PARAMS
    assert library.has_rows() and lib.row_parameters(library) == [False] * 3 + [True] * 5
    assert library.params.tolist() == library.row_params[:, 0, :].tolist()  # the template's: those of its first row
    on_fits = lib.read_library(files['.fits'])
    assert on_fits.has_rows() and on_fits.row_text[4][0].tolist() == ['CO'] * 16 + ['C_atom'] * 3 and on_fits.row_text[0] is None
    assert lib.difference(library, on_fits) == '' and lib.difference(lib.read_library(files['.lvg']), on_fits) == ''
    with fits.open(files['.fits']) as hdu:
        assert hdu[0].header['MICHIVER'] == 2 and hdu[0].header['NROWPAR'] == 5
        assert hdu['ROWS'].columns.names == ['ID_species', 'Name_species', 'J_upper', 'T_RJ', 'column'] and len(hdu['ROWS'].data) == 8 * 19
    for path in files.values():
        assert [line for line in lib.check(str(path)) if line.startswith('PROBLEM')] == []
    # the record of how it was made, in the header
    assert text[1] == '# PROVENANCE: made with michi2 %s, `michi2 makelib lvg`' % __import__('michi2').__version__
    assert '# RECIPESHA = %s' % hashlib.sha256(TOY.encode()).hexdigest() in text
    assert '# RADEXSHA = %s' % hashlib.sha256(radex[0].read_bytes()).hexdigest() in text
    assert '# RADEXVER = 30nov2011' in text and '# RECIPE> kind: lvg' in text
    assert '# INPUTSHA = %s co.dat' % hashlib.sha256((radex[1] / 'co.dat').read_bytes()).hexdigest() in text
    assert '# RUNS = 12 runs of RADEX, 1 at a time; 0 failed, 0 did not converge' in text
    assert '# FAILED' not in text and '# NOTCONVERGED' not in text
    # and the record of the runs: a line for each
    record = [line for line in made['record'].read_text().split('\n') if line and not line.startswith('#')]
    assert len(record) == 12
    assert record[0] == 'run-0  CO  X_CICO=0.5 log_n_H2=2 T_kin=5  4e+16  1  done  10  yes'
    assert record[1] == 'run-1  C_atom  X_CICO=0.5 log_n_H2=2 T_kin=5  2e+16  1  done  10  yes'
    assert made['record'].name == 'toy.runs.txt' and not made['work'].exists()  # the directory RADEX ran in is gone
    # the header says of the library what it is
    assert lib.header_problems(library) == [] and library.header['NVAR2'] == '8' and library.header['NPAR3'] == '2'
    assert library.column_name == ['X_species', 'S_species', 'T_Kin', 'n_H_2', 'X_CICO', 'ID_species', 'Name_species', 'J_upper', 'T_RJ', 'column']


def test_when_runs_fail(radex, tmp_path):
    out = tmp_path / 'out'
    recipe = toy(grid={'X_CICO': [0.5, 2.0], 'log_n_H2': [2.0], 'T_kin': [-1.0, 5.0]})
    with pytest.raises(RecipeError, match='3 of 6 runs of RADEX failed; no library is written. The first: CO, X_CICO=0.5 log_n_H2=2 T_kin=-1: '
                                          'RADEX ended with the code 3'):
        _lvg.make(recipe, out, radex=radex[0], data_dir=radex[1])
    assert not (out / 'toy.lvg').exists() and not (out / 'toy.fits').exists()
    assert (out / 'toy.runs.txt').exists() and (out / 'toy.radex').exists()  # the record of the runs, and where RADEX ran
    record = [line for line in (out / 'toy.runs.txt').read_text().split('\n') if line and not line.startswith('#')]
    assert len(record) == 6 and record[0].endswith('  2  failed  ?  ?  RADEX ended with the code 3. The last it said: Welcome to the RADEX of the tests. '
                                                 'T_kin -1, column 4e+16 Error: something is the matter')
    # nan: the library is written, with NaN where a run failed
    recipe.run['on_failure'] = 'nan'
    made = _lvg.make(recipe, out, radex=radex[0], data_dir=radex[1])
    assert made['failed'] == 3 and len(made['files']) == 2
    values = made['library'].values
    assert values.shape == (4, 19) and np.isnan(values[[0, 2]]).all() and not np.isnan(values[[1, 3]]).any()
    assert not np.isnan(made['library'].x).any()  # the lines are numbered as those of a run that worked
    assert [row.split()[0] for row in (out / 'toy.lvg').read_text().split('\n') if row and not row.startswith('#')][:3] == ['101001000', '101002001', '101003002']
    text = (out / 'toy.lvg').read_text().split('\n')
    assert '# RUNS = 6 runs of RADEX, 1 at a time; 3 failed, 0 did not converge' in text
    assert '# FAILED = C_atom X_CICO=0.5 log_n_H2=2 T_kin=-1' in text and '# FAILED = CO X_CICO=0.5 log_n_H2=2 T_kin=-1' in text
    assert not (out / 'toy.radex').exists()  # a library was made: the directory RADEX ran in is not kept


def test_a_run_that_did_not_converge(radex, tmp_path):
    out = tmp_path / 'out'
    recipe = toy(grid={'X_CICO': [0.5, 2.0], 'log_n_H2': [2.0], 'T_kin': [-3.0, 5.0]})
    made = _lvg.make(recipe, out, radex=radex[0], data_dir=radex[1])
    assert len(made['not_converged']) == 3 and len(made['files']) == 2
    text = (out / 'toy.lvg').read_text().split('\n')
    assert '# RUNS = 6 runs of RADEX, 1 at a time; 0 failed, 3 did not converge' in text
    assert '# NOTCONVERGED = CO X_CICO=0.5 log_n_H2=2 T_kin=-3' in text
    recipe.run['on_nonconvergence'] = 'stop'
    (out / 'toy.lvg').unlink()
    with pytest.raises(RecipeError, match='3 of 6 runs of RADEX did not converge; no library is written, as run.on_nonconvergence says'):
        _lvg.make(recipe, out, radex=radex[0], data_dir=radex[1])
    assert not (out / 'toy.lvg').exists()


def test_a_recipe_that_cannot_be_evaluated_or_written(radex, tmp_path, monkeypatch):
    monkeypatch.delenv('MICHI2_RADEX', raising=False)
    with pytest.raises(RecipeError, match='there is no RADEX to run: say --radex PATH'):
        _lvg.make(toy(), tmp_path / 'none')
    with pytest.raises(RecipeError, match='log_T is not known there'):
        _lvg.make(toy(model=yaml.safe_load(TOY)['model'] | {'n_H2': '10**log_T'}), tmp_path / 'out', radex=radex[0], data_dir=radex[1])
    with pytest.raises(RecipeError, match='not of one width'):
        recipe = toy()
        recipe.parameters[0].format = '%g'
        _lvg.make(recipe, tmp_path / 'out', radex=radex[0], data_dir=radex[1])
    with pytest.raises(RecipeError, match='run.on_failure is stop, nan or zero'):
        _lvg.make(toy(run={'on_failure': 'perhaps'}), tmp_path / 'out', radex=radex[0], data_dir=radex[1])
    with pytest.raises(RecipeError, match='run.attempts: a whole number from 1 up'):
        _lvg.make(toy(run={'attempts': 0}), tmp_path / 'out', radex=radex[0], data_dir=radex[1])


def test_a_relative_path_of_a_recipe_is_next_to_the_recipe(radex, tmp_path):
    # the recipe is in tmp_path / 'recipes'; the RADEX and the data it names are a step up from there
    (tmp_path / 'recipes').mkdir()
    shutil.copyfile(radex[0], tmp_path / 'radex')
    (tmp_path / 'radex').chmod(0o755)
    recipe = yaml.safe_load(TOY)
    recipe['radex'], recipe['data_dir'] = '../radex', '../data'
    (tmp_path / 'recipes' / 'toy.yaml').write_text(yaml.safe_dump(recipe, sort_keys=False))  # the order of the grid is kept
    made, _ = makelib.load(tmp_path / 'recipes' / 'toy.yaml')
    outcome = _lvg.make(made, tmp_path / 'out')
    assert len(outcome['files']) == 2


# ---- the command line

def test_the_command_line(radex, tmp_path, capsys, monkeypatch, core_build):
    monkeypatch.delenv('MICHI2_RADEX', raising=False)
    assert main(['makelib', 'list']) == 0
    printed = capsys.readouterr().out
    assert 'co_ci_varying_abundance *, co_ci' in printed and '13 kinds' in printed  # 2 of line ladders, 27 of SED templates
    recipe = tmp_path / 'toy.yaml'
    recipe.write_text(TOY)
    out = tmp_path / 'out'
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(out), '--radex', str(radex[0]), '--data-dir', str(radex[1]),
                 '--set', 'run.processes=2', '--formats', 'fits']) == 0
    printed = capsys.readouterr().out
    assert (out / 'toy.fits').is_file() and not (out / 'toy.lvg').exists()
    assert 'Wrote %s' % (out / 'toy.fits') in printed and 'The record of the runs: %s' % (out / 'toy.runs.txt') in printed
    assert '12 runs in' in printed and 'Done: %s' % (out / 'toy.fits') in printed
    # a preset of the package by its name, made small with --set
    out = tmp_path / 'small'
    assert main(['makelib', 'lvg', '--preset', 'co_ci', '--out', str(out), '--radex', str(radex[0]), '--data-dir', str(radex[1]), '--set', 'name=tiny',
                 '--set', 'grid.T_kin.first=5', '--set', 'grid.T_kin.last=5', '--set', 'grid.log_n_H2.first=2', '--set', 'grid.log_n_H2.last=2']) == 0
    assert (out / 'tiny.lvg').is_file() and (out / 'tiny.fits').is_file()
    assert 'templates of 19 lines, 15 parameters' in capsys.readouterr().out
    # what the adapter makes of a library in the FITS format: the same as of the ASCII one. Every row has its parameters in both
    # (version 2 of the FITS format): the lines are named as the library says of them, the table of the lines says of each one what
    # the library says (tau, T_ex, T_RJ), and the fit is the fit
    component = SimpleNamespace(library=str(out / 'tiny.fits'), info=peek_library(out / 'tiny.fits'), name='cloud')
    assert species_of(component) == {101: 'CO', 102: 'C_atom'} and line_label(101004003, {101: 'CO'}) == 'CO(4-3)'
    assert line_label(999001000, {101: 'CO'}) == '999(1-0)'
    # a library of version 1 of the format is still read: it keeps the parameters of the first line of every template only, so its
    # lines are named from their codes, and it says that it has no more
    old = lib.read_library(out / 'tiny.fits')
    old.row_params, old.row_text = None, None
    lib.write_library(old, out / 'tiny_v1.fits')
    with fits.open(out / 'tiny_v1.fits') as hdu:
        assert hdu[0].header['MICHIVER'] == 1 and 'ROWS' not in hdu
    files = {'lvg': out / 'tiny.lvg', 'fits': out / 'tiny.fits', 'v1.fits': out / 'tiny_v1.fits'}
    lib.convert(out / 'tiny.fits', out / 'tiny.fits.gz')
    files['fits.gz'] = out / 'tiny.fits.gz'
    if lib.HAVE_HDF5:
        lib.convert(out / 'tiny.fits', out / 'tiny.h5')
        files['h5'] = out / 'tiny.h5'
    for form, path in files.items():
        component.library, component.info = str(path), peek_library(path)
        assert line_names(component, [101001000, 101002001, 102001000, 999001000]) == ['CO(1-0)', 'CO(2-1)', 'C_atom(1-0)', '999001000']
    demo = tmp_path / 'demo'
    L.prepare_lvg_dir(demo)
    assert main(['init', '--lvg', '-o', str(demo / 'michi2.yaml')]) == 0
    said = {}
    for form, path in files.items():
        assert main(['lvg', 'fit', str(demo / 'michi2.yaml'), '--out', str(demo / ('run_' + form)), '--set', 'components.0.library=%s' % path,
                     '--set', 'outputs.old_tables=false', '--set', 'outputs.plots=false']) == 0
        said[form] = capsys.readouterr().out
    chi2 = re.search(r'chi2 = (\S+);', said['lvg']).group(1)  # in its line of the result
    assert all('chi2 = %s;' % chi2 in said[form] for form in files)
    assert all('keeps the parameters of the first line' not in said[form] for form in files if form != 'v1.fits')
    assert 'tiny_v1.fits is in version 1 of the FITS or the HDF5 format, which keeps the parameters of the first line of every template only' in said['v1.fits']
    columns = {form: (demo / ('run_' + form) / 'tables' / 'channels.csv').read_text().split('\n')[0].split(',') for form in files}  # csv by default
    assert all(all(name in columns[form] for name in ('tau', 'T_ex', 'T_RJ')) for form in files if form != 'v1.fits')  # what the library says of each line
    assert not any(name in columns['v1.fits'] for name in ('tau', 'T_ex', 'T_RJ'))  # which a library of version 1 does not have
    assert 'C_atom(1-0)' in (demo / 'run_fits' / 'tables' / 'channels.csv').read_text()
    # and the quantities of the fit are the same ones: what is a property of a line (CHANNELPARS, in the record of the library) is not
    # a quantity, in the FITS library as in the ASCII one
    def summary(text):  # the table of the result, up to what comes after it: the notes (their own section now) or what was written
        start = text.index('quantity')
        return text[start:min(k for k in (text.find('Notes', start), text.find('Output', start), text.index('Done:')) if k >= 0)].splitlines()
    assert all(summary(said[form]) == summary(said['lvg']) for form in files) and len(summary(said['lvg'])) >= 2  # the title of the table and the evidence
    assert all(line.split()[0] not in ('tau', 'T_ex', 'T_RJ', 'J_upper') for line in summary(said['lvg']) if line.strip())
    assert '# CHANNELPARS = ID_{species}, J_{upper}, J_{lower}, tau, T_{ex}, T_{RJ}' in (out / 'tiny.lvg').read_text().split('\n')  # said in the record
    # what is wrong is said in a line
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'out2')]) == 1
    assert 'there is no RADEX to run: say --radex PATH' in capsys.readouterr().err
    assert main(['makelib', 'lvg', '--recipe', 'nowhere.yaml']) == 1
    assert 'there is no recipe nowhere.yaml' in capsys.readouterr().err
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--formats', 'pdf']) == 1
    assert '--formats: ascii, fits, fits.gz, hdf5' in capsys.readouterr().err


# ---- the real RADEX

def test_with_the_real_radex_the_demo_library_comes_back(tmp_path, core_build, capsys, third_party_data):
    """With the RADEX of this machine and the one of its build: what it gives for one input is what it gave when
    tests/baseline/radex was written, to the last digit. The library of the demo was made with another build, on another
    machine: every line above 1 mK comes back the same, to the last digit printed; the others RADEX calculates to
    round-off, and differ in the last digits. The RADEX is $MICHI2_RADEX, or the one `michi2 makelib setup` put in the
    third-party data."""
    try:
        executable, data = _lvg.radex_to_run(makelib.load(PRESETS / 'co_ci_varying_abundance.yaml')[0])
    except RecipeError:
        pytest.skip('no RADEX to run: MICHI2_RADEX is its executable, MICHI2_RADEX_DATA the directory of its molecular data, '
                    'or `michi2 makelib setup` puts both in the third-party data')
    # one run: the input is kept, and what RADEX wrote of it
    given = (OUTPUTS / 'co_t5_n2.inp').read_text().split('\n')
    job = _radex.Job('co.dat', (100, 1900), float(given[3]), [('o-H2', float(given[6])), ('p-H2', float(given[8]))], float(given[9]),
                     float(given[10]), float(given[11]), 'kept')
    assert job.input('./out/co_t5_n2.out').split('\n') == given
    driver = _radex.Radex(executable, data, tmp_path / 'one')
    run = driver.run([job], processes=1, attempts=1)[0]
    kept = [line for line in (OUTPUTS / 'co_t5_n2.out').read_text().split('\n') if line.split()[1:2] == ['--']]
    got = [line for line in (tmp_path / 'one' / 'run-1' / 'out' / 'kept.out').read_text().split('\n') if line.split()[1:2] == ['--']]
    assert run.status == 'done' and len(got) == len(kept) == 16
    assert sum(' '.join(a.split()) == ' '.join(b.split()) for a, b in zip(got, kept)) >= 14  # the lines above 1 mK; the rest is round-off
    assert run.lines[0][:8] == (1, 0, 5.5, 115.2712, 2600.7576, 3.073, 2.419, 0.2325)

    # the library
    recipe, _ = makelib.load(PRESETS / 'co_ci_varying_abundance.yaml')
    made = _lvg.make(recipe, tmp_path / 'out')
    with zipfile.ZipFile(REPO / 'demo' / 'LVG_fitting_michi2' / 'lvg_demo' / (recipe.name + '.lvg.zip')) as archive:
        member = next(name for name in archive.namelist() if name.endswith('.lvg'))
        archive.extract(member, tmp_path / 'old')
    old, new = tmp_path / 'old' / member, next(path for path in made['files'] if path.suffix == '.lvg')
    fits = next(path for path in made['files'] if path.suffix == '.fits')

    def rows(path):
        return [line.split() for line in open(path) if line.strip() and not line.startswith('#')]

    theirs, mine = rows(old), rows(new)
    assert len(theirs) == len(mine) == 105944
    assert all(a[:1] + a[2:9] + a[12:] == b[:1] + b[2:9] + b[12:] for a, b in zip(theirs, mine))  # all but S, tau, T_ex and T_RJ
    strong = [abs(float(row[11])) > 1e-3 for row in theirs]
    assert sum(strong) == 67844
    assert all(a == b for a, b, is_strong in zip(theirs, mine, strong) if is_strong)  # to the last digit printed
    rest = [(a, b) for a, b, is_strong in zip(theirs, mine, strong) if not is_strong]
    assert sum(a == b for a, b in rest) >= 22000  # of the 38100 lines below 1 mK these are the same even so
    assert max(abs(float(b[11]) - float(a[11])) for a, b in rest) <= 2e-9  # and none of them moves by more than that
    assert lib.difference(lib.read_library(new), lib.read_library(fits)) == ''
    layout = lambda library: {key: value for key, value in library.header.items() if key in ('NVAR', 'TVAR1', 'TVAR2', 'CVAR1', 'CVAR2', 'NVAR1', 'NVAR2', 'NPAR')
                              or key.startswith(('NPAR', 'TPAR', 'CPAR'))}
    assert layout(lib.read_library(old)) == layout(lib.read_library(new))
    assert made['runs'] == 6273 and made['failed'] == 0  # and the runs that did not converge are listed in the header
    assert sum(line.startswith('# NOTCONVERGED = ') for line in new.read_text().split('\n')) == len(made['not_converged'])

    # a fit of the demo with the library made here is the fit of the demo: 52.3793, with the ASCII library and with the FITS one
    demo = tmp_path / 'demo'
    L.prepare_lvg_dir(demo)
    assert main(['init', '--lvg', '-o', str(demo / 'michi2.yaml')]) == 0
    for library in (old, new, fits):
        assert main(['lvg', 'fit', str(demo / 'michi2.yaml'), '--out', str(demo / ('run_' + library.suffix)), '--set', 'components.0.library=%s' % library,
                     '--set', 'outputs.old_tables=false', '--set', 'outputs.plots=false']) == 0
        assert 'chi2 = 52.3793; 5576 combinations' in capsys.readouterr().out
