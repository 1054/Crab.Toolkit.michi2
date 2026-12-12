"""The one-zone model of make.libs in Python (makelib, step 6): the presets of the lvg kind -- one_zone_577, _577e, _577f, _577g,
subbeam, subbeam_uniform_sphere and co_hcn_cs_hcop -- on small grids, by formulas written out here, with the RADEX of the tests;
the distance and the geometry of a recipe; the RADEX of the uniform sphere that `michi2 makelib setup` builds; and slices of the
22 libraries that make.libs keeps of these models against what the package makes (make.libs and RADEX: skipped where either is
not there, as on CI).

What is as the macros of make.libs had it, and is said in the report of the step rather than changed: the line width is what RADEX
is given as its width at half maximum, while the macros 577e, f and g integrate the line as a Gaussian of that width as its sigma
(sqrt(2 pi) for 1.0645); the line of 577f and 577g is that of Sun+2018 Eq. 13 multiplied by alpha_vir (not by its square root), as
the macro itself notes; the libraries of 2019 were made with the line of Eq. 12; four of those made for a uniform sphere before
2019-10-05 have their fluxes and masses a million times too large. The macro of the four molecules multiplies the abundances one
by another, where it names its parameters as ratios to CO: the preset takes each ratio to CO.
"""

import math
import os
import platform
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from michi2 import makelib
from michi2.makelib import _lvg
from michi2.makelib import _third_party as data
from michi2.makelib._expression import RecipeError

import test_makelib
from test_makelib_dust import make_libs_or_skip

LINES = 19  # a model of the one-zone model: CO J=1-0 to 16-15, and the three lines of C I below 1900 GHz
FIRST_LAST = {'one_zone_577': (1.8, 6.2), 'one_zone_577e': (1.0, 6.5)}  # the first and the last density of a grid; the others go from 1.0 to 7.0
EQ12 = 'model.width_raw=7.1*((10**log_N_H2)/62e20)**0.47*(radius_pc/60.0)**0.47'  # the line of Sun+2018 Eq. 12, as the libraries of 2019 were made
LVG = 'make_lib_LVG/02_Make_Lib_LVG/'
lvg_radex = test_makelib.radex  # the fixture of the RADEX of the tests: its executable and the directory of its molecular data


def densities_of(preset):
    return FIRST_LAST.get(preset, (1.0, 7.0))


def rows_of(path):
    """The rows of an ASCII library, each its numbers as the texts the format wrote."""
    return [line.split() for line in Path(path).read_text().split('\n') if line.strip() and not line.startswith('#')]


def small(preset, *sets):
    """The preset on a small grid -- the first and the last density of its grid --, in ASCII only."""
    first, last = densities_of(preset)
    recipe, _, _ = makelib.prepare('lvg', preset, ['grid.log_n_H2=%g,%g' % (first, last)] + list(sets))  # the density first: what is set after may say it again
    recipe.formats = ['ascii']
    return recipe


# ---- the model, by formulas

def test_the_one_zone_model_on_a_small_grid(tmp_path, lvg_radex):
    recipe = small('one_zone_577', 'grid.T_kin=10,50', 'grid.log_N_H2=21,24', 'run.processes=1')
    assert recipe.name == 'lib_one_zone_model_577_z6.000' and (recipe.redshift, recipe.distance_mpc, recipe.geometry) == (6.0, 10.0, 'lvg')
    points = _lvg._points(recipe)
    assert [(point['log_n_H2'], point['T_kin'], point['log_N_H2']) for point in points] == [
        (n, t, column) for n in (1.8, 6.2) for t in (10.0, 50.0) for column in (21.0, 24.0)]  # the density the slowest, the column the fastest
    for point in points:
        radius = ((10.0 ** point['log_N_H2']) / 3e18) / point['n_H2'] / 2.0
        raw = 5.77 * ((10.0 ** point['log_N_H2']) / 62e20) ** 0.5 * (radius / 40.0) ** 0.5
        assert point['radius_pc'] == radius and point['width_raw'] == raw  # not at a limit of RADEX in this grid
        assert point['line_width'] == float('%.10g' % raw) and point['dvddr'] == float('%.10g' % (raw / (2.0 * radius)))
        assert point['column_H2'] == float('%.10g' % 10.0 ** point['log_N_H2']) and point['T_background'] == 2.73 * 7.0
        assert (point['X_CO'], point['X_CI']) == (5e-5, 1.5e-5)
    made = makelib.make(recipe, tmp_path / 'out', radex=lvg_radex[0], data_dir=lvg_radex[1])
    library = made['library']
    assert made['runs'] == 16 and (library.ntpl, library.nchan, library.npar) == (8, LINES, 16)
    assert library.par_name[:3] == ['lg(N_{H_2})', 'T_{kin}', 'lg(n_{H_2})'] and library.npar_values == [2, 2, 2] + [1] * 13
    assert 'TVAR2 = S_species, assumed emitting source area 1.0 kpc^2, obs-frame flux density, in unit of Jy km/s.' in library.header_lines  # as the macro wrote it
    rows = rows_of(tmp_path / 'out' / (recipe.name + '.lvg'))
    assert len(rows) == 8 * LINES and len({len(row) for row in rows}) == 1
    for p, point in enumerate(points):
        block = rows[p * LINES:(p + 1) * LINES]
        assert [int(row[0]) for row in (block[0], block[16])] == [101001000, 102001000] and block[16][6] == 'C_atom'
        assert all(row[2:5] == ['%.1f' % point['log_N_H2'], '%g' % point['T_kin'], '%.1f' % point['log_n_H2']] for row in block)
        assert all(float(row[13]) == float('%g' % point['dvddr']) and float(row[14]) == float('%g' % point['line_width']) for row in block)
        thickness = point['line_width'] / point['dvddr']
        angle = thickness ** 2 / (10.0 * 1e6) ** 2
        for row in block:
            species, upper = divmod(int(row[0]), 1000000)[0], int(row[0]) % 1000000 // 1000
            assert float(row[12]) == (point['X_CO'] if species == 101 else point['X_CI'])
            frequency = 100.0 + 15.0 * upper  # GHz, as the RADEX of the tests numbers its lines
            expected = float(row[11]) * point['tkc'] * (frequency * 1e9) ** 2 * 1.0645 * point['line_width'] * 1e23 * angle * 7.0
            assert float(row[1]) == pytest.approx(expected, rel=2e-5)
            column = thickness * point['n_H2'] * 3.086e18
            assert float(row[15]) == pytest.approx(column, rel=2e-6) and float(row[16]) == pytest.approx(column * angle, rel=2e-6)
            assert float(row[17]) == pytest.approx(thickness * (point['line_width'] / 2.35482) ** 2 / point['G_N'], rel=2e-6)


def test_the_later_one_zone_models_on_a_small_grid(tmp_path, lvg_radex):
    """577e: the section of the sphere, the line integrated as a Gaussian of the sigma line_width, nu_rest a column. 577f: its line.
    577g: the angular diameter distance, the temperature to 200 K."""
    recipe = small('one_zone_577e', 'grid.T_kin=10,100', 'grid.log_N_H2=21,24', 'run.processes=1')
    assert (recipe.redshift, recipe.distance_mpc, recipe.run['on_failure']) == (0.0, 10.0, 'stop')
    made = makelib.make(recipe, tmp_path / 'e', radex=lvg_radex[0], data_dir=lvg_radex[1])
    library = made['library']
    assert (library.ntpl, library.nchan, library.npar) == (8, LINES, 17) and library.par_name[12:14] == ['d{V}', 'nu_{rest}']
    assert 'TVAR2 = S_species, assumed emitting solid angle, obs-frame flux density, in unit of Jy km/s.' in library.header_lines
    rows = rows_of(tmp_path / 'e' / (recipe.name + '.lvg'))
    assert len({len(row) for row in rows}) == 1
    for p, point in enumerate(_lvg._points(recipe)):
        for row in rows[p * LINES:(p + 1) * LINES]:
            upper = int(row[0]) % 1000000 // 1000
            frequency = float(row[15])
            assert frequency == pytest.approx(100.0 + 15.0 * upper, abs=1e-6) and len(row[15].split('.')[1]) == 6
            thickness = point['line_width'] / point['dvddr']
            radius = thickness / 2.0
            angle = math.pi * radius ** 2 / (10.0 * 1e6) ** 2
            expected = float(row[11]) * point['tkc'] * (frequency * 1e9) ** 2 * math.sqrt(2.0 * math.pi) * point['line_width'] * 1e23 * angle
            assert float(row[1]) == pytest.approx(expected, rel=2e-5)
            assert float(row[15 + 1]) == pytest.approx(thickness * point['n_H2'] * 3.086e18, rel=2e-6)
            assert float(row[17]) == pytest.approx(4.0 / 3.0 * math.pi * radius ** 3 * point['n_H2'] * 0.04980769993, rel=2e-6)
            assert float(row[18]) == pytest.approx(radius / 2.0 * 3.0 * point['line_width'] ** 2 / point['G_N'], rel=2e-6)
    with pytest.raises(RecipeError, match='has no redshift 10.25'):  # the table of calc_lumdist ends at 10
        makelib.prepare('lvg', 'one_zone_577e', sets=['redshift=10.25'])

    recipe = small('one_zone_577f', 'grid.T_kin=10,100', 'grid.log_N_H2=21,24')
    assert recipe.run['on_failure'] == 'zero'  # where the line is cut to 1e-3 km/s RADEX refuses: 0 there, as in the library of make.libs
    for point in _lvg._points(recipe):
        raw = point['alpha_vir'] / math.sqrt(5.77) * ((10.0 ** point['log_N_H2']) / 62e20) ** 0.5 * (point['radius_pc'] / 40.0) ** 0.5 * 2.35482
        assert point['alpha_vir'] == 2.3 and point['width_raw'] == raw

    recipe = small('one_zone_577g', 'grid.T_kin=10,200', 'grid.log_N_H2=21', 'redshift=4.0', 'run.processes=1')
    makelib.make(recipe, tmp_path / 'g', radex=lvg_radex[0], data_dir=lvg_radex[1])
    rows = rows_of(tmp_path / 'g' / (recipe.name + '.lvg'))
    assert (rows[0][3], rows[LINES][3]) == ('10', '200') and recipe.distance_mpc == _lvg.lumdist(4.0)
    point = _lvg._points(recipe)[0]
    angle = math.pi * (point['line_width'] / point['dvddr'] / 2.0) ** 2 / (recipe.distance_mpc / 5.0 ** 2 * 1e6) ** 2
    expected = float(rows[0][11]) * point['tkc'] * (115.0 * 1e9) ** 2 * math.sqrt(2.0 * math.pi) * point['line_width'] * 1e23 * angle * 5.0
    assert float(rows[0][1]) == pytest.approx(expected, rel=2e-5)


def test_where_radex_refuses_a_point(tmp_path, lvg_radex):
    """A run that fails: `on_failure: stop` writes no library, `zero` writes 0 where its lines are -- as the recipes of make.libs
    did --, `nan` writes NaN; the header says which runs failed."""
    recipe = small('one_zone_577f', 'grid.log_n_H2=1', 'grid.T_kin=-2,50', 'grid.log_N_H2=21', 'run.processes=1')  # -2: the RADEX of the tests writes no output
    made = makelib.make(recipe, tmp_path / 'zero', radex=lvg_radex[0], data_dir=lvg_radex[1])
    library = made['library']
    assert made['failed'] == 2 and library.ntpl == 2 and (library.values[0] == 0).all() and (library.values[1] > 0).all()
    assert [line for line in library.header_lines if line.startswith('FAILED = ')] == [
        'FAILED = CO log_n_H2=1 T_kin=-2 log_N_H2=21', 'FAILED = C_atom log_n_H2=1 T_kin=-2 log_N_H2=21']
    recipe.run['on_failure'] = 'nan'
    library = makelib.make(recipe, tmp_path / 'nan', radex=lvg_radex[0], data_dir=lvg_radex[1])['library']
    assert library.ntpl == 2 and np.isnan(library.values[0]).all() and (library.values[1] > 0).all()
    recipe.run['on_failure'] = 'stop'
    with pytest.raises(RecipeError, match='2 of 4 runs of RADEX failed; no library is written'):
        makelib.make(recipe, tmp_path / 'stop', radex=lvg_radex[0], data_dir=lvg_radex[1])
    assert not (tmp_path / 'stop' / (recipe.name + '.lvg')).exists()


def test_the_four_molecules_on_a_small_grid(tmp_path, lvg_radex):
    for name in ('hcn.dat', 'cs.dat', 'hco+.dat'):
        (lvg_radex[1] / name).write_text('!MOLECULE\n%s\n' % name)
    recipe, path, _ = makelib.prepare('lvg', 'co_hcn_cs_hcop', sets=[
        'grid.X_HCOPCO=0.01', 'grid.X_CSCO=0.001,0.01', 'grid.X_HCNCO=0.005', 'grid.log_n_H2=2.5', 'grid.log_T_kin=log10(5.0),log10(100.0),0.2606053', 'run.processes=1'])  # five temperatures
    assert path.name == 'co_hcn_cs_hcop.yaml' and recipe.name == 'lib_z_0.000_with_CO_HCN_CS_HCOP' and (recipe.redshift, recipe.distance_mpc) == (0.0, 10.0)
    assert [name for name, _ in recipe.axes] == ['X_HCOPCO', 'X_CSCO', 'X_HCNCO', 'log_n_H2', 'log_T_kin']
    assert [(who.id, who.name, who.data, tuple(who.frequency)) for who in recipe.species] == [
        (101, 'CO', 'co.dat', (100.0, 700.0)), (102, 'HCN', 'hcn.dat', (80.0, 400.0)), (103, 'CS', 'cs.dat', (48.0, 350.0)), (104, 'HCOP', 'hco+.dat', (80.0, 400.0))]
    made = makelib.make(recipe, tmp_path / 'out', radex=lvg_radex[0], data_dir=lvg_radex[1])
    library = made['library']
    assert library.ntpl == 10 and made['runs'] == 25 and library.npar_values == [5, 1, 1, 2, 1] + [1] * 13  # 25 runs: those RADEX is given the same are one
    assert library.par_name[:9] == ['T_{kin}', 'n_{H_2}', 'X_{HCNCO}', 'X_{CSCO}', 'X_{HCOPCO}', 'ID_{species}', 'Name_{species}', 'J_{upper}', 'J_{lower}']
    rows = rows_of(tmp_path / 'out' / (recipe.name + '.lvg'))
    per_model = len(rows) // 10
    assert per_model == 25  # 16 lines of CO and 3 of each of the others, as the RADEX of the tests numbers them
    assert len({len(row) for row in rows}) == 1
    for p, point in enumerate(_lvg._points(recipe)):
        block = rows[p * per_model:(p + 1) * per_model]
        assert {row[4] for row in block} == {'0.0050'} and {row[6] for row in block} == {'0.0100'} and {row[5] for row in block} == {'%.4f' % point['X_CSCO']}
        abundance = {101: 1e-4, 102: 1e-4 * point['X_HCNCO'], 103: 1e-4 * point['X_CSCO'], 104: 1e-4 * point['X_HCOPCO']}  # each ratio to CO
        assert all(float(row[14]) == pytest.approx(abundance[int(row[0]) // 1000000], rel=1e-5) for row in block)
        assert [row[8] for row in block[16:19]] == ['HCN'] * 3 and [row[8] for row in block[19:22]] == ['CS'] * 3 and [row[0] for row in block[22:25]][0] == '104001000'


# ---- the distance and the geometry

def test_the_distance_and_the_geometry_of_a_recipe():
    recipe = makelib.prepare('lvg', 'co_ci_varying_abundance', sets=['distance_mpc=calc_lumdist'])[0]
    assert (recipe.redshift, recipe.distance_mpc, recipe.distance_by) == (0.0, 10.0, 'calc_lumdist')  # 10 Mpc at z <= 0.0025, as the recipes of make.libs had it
    assert makelib.prepare('lvg', 'co_ci_varying_abundance', sets=['distance_mpc=calc_lumdist', 'redshift=0.0025'])[0].distance_mpc == 10.0
    above = makelib.prepare('lvg', 'co_ci_varying_abundance', sets=['distance_mpc=calc_lumdist', 'redshift=0.003'])[0]
    assert above.distance_mpc == _lvg.lumdist(0.003) > 10.0 and above.redshift == 0.003
    assert makelib.prepare('lvg', 'co_ci')[0].distance_mpc == _lvg.lumdist(2.125)
    for redshift, expected in ((0.49, 10.0), (0.5, _lvg.lumdist(0.5)), (6.0, _lvg.lumdist(6.0))):  # the macros of the one-zone model: the table from z = 0.5 on
        assert makelib.prepare('lvg', 'one_zone_577e', sets=['redshift=%g' % redshift])[0].distance_mpc == expected
    assert makelib.prepare('lvg', 'one_zone_577', sets=['redshift=0.0'])[0].distance_mpc == 10.0  # at every redshift, as its macro had it
    assert makelib.prepare('lvg', 'subbeam')[0].geometry == 'lvg' and makelib.prepare('lvg', 'subbeam_uniform_sphere')[0].geometry == 'uniform_sphere'
    assert makelib.prepare('lvg', 'subbeam', sets=['geometry=uniform_sphere'])[0].geometry == 'uniform_sphere'
    with pytest.raises(RecipeError, match='geometry: sphere is not one of those there are: lvg, uniform_sphere'):
        makelib.prepare('lvg', 'subbeam', sets=['geometry=sphere'])
    given = makelib.read(makelib.kind('lvg').preset('subbeam')[1])[0]
    for wrong, said in (({'geometry': 'sphere'}, 'geometry: lvg or uniform_sphere, not'),
                        ({'distance_mpc': {'calc_lumdist': -1.0}}, 'distance_mpc.calc_lumdist: a redshift, not below 0'),
                        ({'model': dict(given['model'], pi=3.0)}, 'pi: a name that is given to what a recipe did not make')):
        with pytest.raises(RecipeError, match=said):
            _lvg.Recipe(dict(given, **wrong))


# ---- the RADEX of each geometry, and the one of the uniform sphere built

def test_the_radex_of_each_geometry_on_each_machine(tmp_path, monkeypatch):
    for place, name in (('bin', 'radex'), ('bin_mac', 'radex_LVG'), ('bin_linux', 'radex_LVG'), ('bin', 'radex_uniform_sphere'),
                        ('bin_mac', 'radex_uniform_sphere'), ('bin_linux', 'radex_uniform_sphere')):
        path = tmp_path / 'radex' / place / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('')
        path.chmod(0o755)
    machine = {}
    monkeypatch.setattr(platform, 'system', lambda: machine['system'])
    monkeypatch.setattr(platform, 'machine', lambda: machine['machine'])
    for system, name, wanted in (('Darwin', 'arm64', ('bin/radex', 'bin/radex_uniform_sphere')), ('Darwin', 'x86_64', ('bin_mac/radex_LVG', 'bin_mac/radex_uniform_sphere')),
                                 ('Linux', 'x86_64', ('bin_linux/radex_LVG', 'bin_linux/radex_uniform_sphere')), ('Linux', 'aarch64', (None, None)), ('Windows', 'ARM64', (None, None))):
        machine.update(system=system, machine=name)
        for geometry, relative in zip(('lvg', 'uniform_sphere'), wanted):
            assert data.radex_executable(tmp_path, geometry) == (str(tmp_path / 'radex' / relative) if relative else None), (system, name, geometry)
    assert data.radex_executable(tmp_path, 'sphere') is None and data.radex_executable(None) is None
    machine.update(system='Darwin', machine='arm64')
    (tmp_path / 'radex' / 'bin' / 'radex').chmod(0o644)
    assert data.radex_executable(tmp_path) == str(tmp_path / 'radex' / 'bin_mac' / 'radex_LVG')  # what macOS on x86_64 has, when the other is not to be run
    assert data.radex_executable(tmp_path, 'uniform_sphere') == str(tmp_path / 'radex' / 'bin' / 'radex_uniform_sphere')


def test_setup_builds_the_radex_of_the_uniform_sphere(tmp_path, monkeypatch):
    source = tmp_path / data.UNIFORM_SOURCE
    source.mkdir(parents=True)
    for name in [each + '.f' for each in data.SOURCES] + [data.UNIFORM_INCLUDE]:
        (source / name).write_text('c a source of the test\n')
    built, said = [], []

    def compile(command, where, name):
        built.append([str(part) for part in command[:3]])
        if name == 'radex':
            (where / 'radex').write_text('#!/bin/sh\n')

    monkeypatch.setattr(data, '_compile', compile)
    monkeypatch.setattr(data.shutil, 'which', lambda name: '/opt/bin/gfortran')
    machine = {'system': 'Darwin', 'machine': 'arm64'}
    monkeypatch.setattr(data.platform, 'system', lambda: machine['system'])
    monkeypatch.setattr(data.platform, 'machine', lambda: machine['machine'])
    first = str(tmp_path / 'radex' / 'bin' / data.UNIFORM_NAME)
    assert data.build_uniform_sphere(tmp_path, said.append) == first
    assert built == [['/opt/bin/gfortran', '-O2', '-c']] * len(data.SOURCES) + [['/opt/bin/gfortran', '-O2', 'main.o']]
    assert said == ['Built the RADEX of the uniform sphere: %s, from %s with /opt/bin/gfortran' % (first, source)]
    assert os.access(first, os.X_OK) and not list(tmp_path.rglob('*.o')) and not list(tmp_path.rglob('radex.inc'))  # nothing is left of the building
    assert data.radex_executable(tmp_path, 'uniform_sphere') == first and data.radex_executable(tmp_path) is None
    built.clear()
    assert data.build_uniform_sphere(tmp_path, said.append) == first and not built and len(said) == 1  # there: not built again
    machine['machine'] = 'x86_64'
    assert data.build_uniform_sphere(tmp_path) == str(tmp_path / 'radex' / 'bin_mac' / data.UNIFORM_NAME)
    machine['system'] = 'Linux'
    assert data.build_uniform_sphere(tmp_path) == str(tmp_path / 'radex' / 'bin_linux' / data.UNIFORM_NAME)
    # not built, and why
    machine['system'] = 'Windows'
    said.clear()
    assert data.build_uniform_sphere(tmp_path, said.append) is None and said == ['The RADEX of the uniform sphere was not built: RADEX does not run on Windows x86_64']
    machine['system'] = 'Linux'
    (tmp_path / 'radex' / 'bin_linux' / data.UNIFORM_NAME).unlink()
    monkeypatch.setattr(data.shutil, 'which', lambda name: None)
    said.clear()
    assert data.build_uniform_sphere(tmp_path, said.append) is None and said == ['The RADEX of the uniform sphere was not built: there is no gfortran to compile it with']
    monkeypatch.setattr(data.shutil, 'which', lambda name: '/opt/bin/gfortran')
    (source / data.UNIFORM_INCLUDE).unlink()
    said.clear()
    assert data.build_uniform_sphere(tmp_path, said.append) is None
    assert said[0].startswith('The RADEX of the uniform sphere was not built: its source is not all under %s' % source)
    assert data.build_uniform_sphere(None) is None


def test_the_radex_of_the_uniform_sphere_is_built_and_runs(tmp_path, third_party_data):
    """With the source of RADEX that `michi2 makelib setup` took from make.libs, and gfortran: built as setup does, and run once."""
    if third_party_data is None or not (third_party_data / data.UNIFORM_SOURCE / data.UNIFORM_INCLUDE).is_file():
        pytest.skip('the source of RADEX is not in the third-party data: `michi2 makelib setup` takes it from make.libs')
    if shutil.which('gfortran') is None:
        pytest.skip('no gfortran to build the RADEX of the uniform sphere with')
    shutil.copytree(third_party_data / data.UNIFORM_SOURCE, tmp_path / data.UNIFORM_SOURCE)
    built = data.build_uniform_sphere(tmp_path)
    assert built == str(tmp_path / 'radex' / data.radex_places()[0] / data.UNIFORM_NAME)
    (tmp_path / 'data').mkdir()
    shutil.copyfile(third_party_data / 'radex' / 'data' / 'co.dat', tmp_path / 'data' / 'co.dat')
    for geometry in ('Uniform sphere', 'Expanding sphere'):  # run where its paths are short and its log stays in the directory of the test
        for executable in (built, data.radex_executable(third_party_data)):
            (tmp_path / 'out.txt').unlink(missing_ok=True)
            made = subprocess.run([executable], input='./data/co.dat\n./out.txt\n100 1900\n10.0\n2\no-H2\n75.0\np-H2\n25.0\n2.73\n5e16\n5.0\n0\n',
                                  cwd=tmp_path, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
            assert made.returncode == 0, made.stdout[-600:]
            if '* Geometry             : %s' % geometry in (tmp_path / 'out.txt').read_text():
                break
        else:
            pytest.fail('neither RADEX says its geometry is %s' % geometry)


# ---- against the libraries of make.libs

def the_reference(relative):
    return make_libs_or_skip(LVG + relative) / LVG / relative


def compare(made, reference, about, million=False):
    """What the package made (`made`, what `_lvg.make` returns) against the library `reference` of make.libs, row for row, of the
    models that are in both. The lines RADEX calculates to more than round-off (|T_RJ| above 1e-5 K in both) have every column that
    is not RADEX's own the same text; RADEX's own (the flux, tau, T_ex, T_RJ) in all but one in a hundred, and the others to
    within 2e-4: another build of RADEX converges a line in another last digit. `million`: the library of make.libs has its fluxes
    and its masses of H2 a million times too large. Returns how many strong rows there are."""
    mine = rows_of([file for file in made['files'] if str(file).endswith('.lvg')][0])
    wanted = {(float(row[4]), float(row[3])) for row in mine}
    theirs = [row for row in rows_of(reference) if (float(row[4]), float(row[3])) in wanted]
    assert len(mine) == len(theirs) and len(mine) > 2 * LINES, (about, len(mine), len(theirs))
    assert all(a[0] == b[0] and a[2:9] == b[2:9] for a, b in zip(mine, theirs)), about  # the same lines of the same models, in the same order
    strong = [k for k, (a, b) in enumerate(zip(mine, theirs)) if abs(float(a[11])) >= 1e-5 and abs(float(b[11])) >= 1e-5]
    assert len(strong) > 0.2 * len(mine), (about, len(strong), len(mine))
    of_radex = (1, 9, 10, 11)  # S_species, tau, T_ex, T_RJ
    for k in [n for n in range(len(mine[0])) if n not in of_radex and (not million or n != 16)]:
        assert all(mine[i][k] == theirs[i][k] for i in strong), (about, k + 1)
    same = [sum(mine[i][k] == theirs[i][k] for i in strong) for k in of_radex if not million or k != 1]
    assert min(same) >= 0.99 * len(strong), (about, same, len(strong))
    least = {9: 1e-3, 10: 0.1}  # an optical depth under 1e-3 and an excitation temperature under 0.1 K are round-off too
    for k in of_radex + ((16,) if million else ()):
        factor = 1e6 if million and k in (1, 16) else 1.0  # the flux and the mass of H2 are a million times too large there
        assert all(abs(float(mine[i][k]) * factor / float(theirs[i][k]) - 1.0) < 2e-4 for i in strong if abs(float(theirs[i][k])) >= least.get(k, 0.0)), (about, k + 1)
    return len(strong)


def real_radex_or_skip(preset):
    try:
        return _lvg.radex_to_run(makelib.prepare('lvg', preset)[0])
    except RecipeError as error:
        pytest.skip('no RADEX to run: %s' % error)


@pytest.mark.slow
def test_the_libraries_of_the_one_zone_model_in_make_libs_come_back(tmp_path, third_party_data):
    """Slices of the 16 libraries of make.libs made with the RADEX of the large velocity gradient: the first and the last density,
    the first and the last temperature, every column."""
    real_radex_or_skip('one_zone_577')
    one = 'makeliblvg_one_zone_model_%s/lib_one_zone_model_%s_z%s.lvg'
    cases = [(preset, one % (tag, tag, z), ['redshift=%s' % redshift], last_temperature)
             for preset, tag, last_temperature in (('one_zone_577', '577', '100'), ('one_zone_577e', '577e', '100'), ('one_zone_577f', '577f', '100'))
             for z, redshift in (('0.000', '0.0'), ('1.500', '1.5'), ('4.000', '4.0'), ('6.000', '6.0'))]
    cases += [('subbeam', 'makeliblvg_subbeam_modeling_LVG_z%s_extended/lib_subbeam_modeling.lvg' % z, ['redshift=%s' % redshift, EQ12], '50')
              for z, redshift in (('0', '0.0'), ('1.5', '1.5'), ('4', '4.0'), ('6', '6.0'))]
    assert len(cases) == 16
    strong = 0
    for preset, relative, sets, last in cases:
        recipe = small(preset, *(sets + ['grid.T_kin=10,%s' % last, 'run.processes=4']))
        made = makelib.make(recipe, tmp_path / re.sub(r'\W', '_', relative))
        strong += compare(made, the_reference(relative), relative)
    assert strong > 0


@pytest.mark.slow
def test_the_libraries_for_a_uniform_sphere_in_make_libs_come_back(tmp_path, third_party_data):
    """Slices of the 6 libraries of make.libs made with a RADEX of the uniform sphere (2019-09-21 to 2019-10-05); the four made
    before 2019-09-23 was over have their fluxes and their masses a million times too large."""
    real_radex_or_skip('subbeam_uniform_sphere')
    for z, redshift in (('0', '0.0'), ('1.5', '1.5'), ('6', '6.0')):
        for extended in ('_extended', ''):
            relative = 'makeliblvg_subbeam_modeling_usph_z%s%s/lib_subbeam_modeling.lvg' % (z, extended)
            sets = ['redshift=%s' % redshift, EQ12, 'grid.T_kin=%s' % ('10,50' if extended else '25,50'), 'run.processes=4']
            recipe = small('subbeam_uniform_sphere', *sets)
            made = makelib.make(recipe, tmp_path / re.sub(r'\W', '_', relative))
            compare(made, the_reference(relative), relative, million=(not extended or z == '0'))
