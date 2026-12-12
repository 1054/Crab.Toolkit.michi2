"""The kinds of library that read the models of Siebenmorgen et al. and that draw the lines of the radio, the millimetre and the
far-infrared with the calibrations of CrabPdBI (makelib, step 5): on little inputs, by formulas written out here; and the
libraries against those that were made before. The lines of 2018 are in data/lib_SED and the kind reads nothing else, so that
comparison runs on a fresh checkout. The AGN of Siebenmorgen et al. is in data/lib_SED too, but needs the third-party data: that
comparison is skipped where there are none. What every preset makes is in tests/baseline/makelib_digests.json; what the two
presets of the lines make is compared with it here, where CI runs too.

Three things are as the old scripts had them, and are said in the report of the step rather than changed: the library of the
lines is made for 1e12 Lsun at z = 3, its wavelengths and fluxes divided by 1 + z, and says z, dL and LIR as parameters, that
a fit may undo it; the IR colour of the calibrations is 0.6 + starburstiness; the AGN extrapolated falls beyond the model as the
wavelength to the power -3.8, where the macro's comment spoke of the frequency to the power -2. One thing is not as the
library of the lines of 2018 had it: there the starburstiness varies fastest with the width the first parameter, which the
format does not allow -- the first parameter is the one that varies fastest --; here the columns are the same and the rows are
in the order of the width."""

import contextlib
import io
import json
import math
import re
import zipfile
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from michi2 import lib, makelib, pdbi
from michi2.cli import main
from michi2.makelib import _kernel
from michi2.makelib._expression import RecipeError

from test_makelib_digests import digest
from test_makelib_sed import clean, data_rows, models_or_skip

pytestmark = pytest.mark.filterwarnings('ignore::DeprecationWarning:michi2.pdbi')  # CrabPdBI passes re.IGNORECASE where re.sub takes a count

SHIPPED = Path(__file__).resolve().parents[1] / 'data' / 'lib_SED'
KEPT = Path(__file__).parent / 'baseline' / 'makelib_digests.json'
C = 2.99792458e5  # the speed of light in um GHz
LITTLE = np.logspace(-2, 3, 40)  # the wavelengths of the little models: 0.01 to 1000 um


def quiet(function, *arguments, **keywords):
    """What a function of CrabPdBI gives with what it prints left out (it prints lines of DEBUG even when not asked to)."""
    with contextlib.redirect_stdout(io.StringIO()):
        return function(*arguments, **keywords)


def line_flux_of(name):
    return quiet(pdbi.calc_radio_line_flux_from_IR_luminosity, name, 1e12, 1.0, starburstiness=0.0, IR_color=0.6, verbose=False)


def little_models(where):
    """Four models in `where`/siebenmorgen, as the files of Siebenmorgen et al. are -- a line of comment, then the longest wavelength
    first --, of two radii and two angles, and a fifth on other wavelengths. What the files hold, as they hold it:
    {the file: (the wavelengths, the flux)}."""
    given = {'R0300_Vc015_Ac0000_Ad0000.th1': (1.0, True), 'R1000_Vc015_Ac0000_Ad0000.th1': (2.0, False),
             'R1000_Vc015_Ac0000_Ad0000.th5': (3.0, False), 'R0300_Vc015_Ac0000_Ad0000.th5': (4.0, False)}
    (where / 'siebenmorgen').mkdir(parents=True, exist_ok=True)
    held = {}
    for named, (scale, dark) in given.items():
        flux = scale * 10.0 ** -((np.log10(LITTLE) - 1.5) ** 2)
        flux[LITTLE < 0.1] = 0.0 if dark else 1e-9
        rows = ['%12.6f %12.6e' % (wave, value) for wave, value in zip(LITTLE[::-1], flux[::-1])]
        (where / 'siebenmorgen' / named).write_text(' #  wave [mic.]  Flux [Jy] \n' + '\n'.join(rows) + '\n')
        held[named] = (np.array([float('%12.6f' % wave) for wave in LITTLE]), np.array([float('%12.6e' % value) for value in flux]))
    (where / 'siebenmorgen' / 'R0772_Vc015_Ac0000_Ad0000.th1').write_text('# wave flux\n' + '\n'.join('%12.6f %12.6e' % (wave, 1e-3) for wave in LITTLE[:31][::-1]) + '\n')
    return held


# ---- Siebenmorgen et al. on little models

def test_siebenmorgen_agn_on_little_models(tmp_path):
    held = little_models(tmp_path)
    two = ['R0300_Vc015_Ac0000_Ad0000.th1', 'R1000_Vc015_Ac0000_Ad0000.th5']
    recipe, path, of_kind = makelib.prepare('siebenmorgen_agn', sets=['spectra=' + ','.join(two), 'floor=1e-80'])
    assert path.name == 'plain.yaml' and recipe.command == 'michi2 makelib siebenmorgen_agn' and of_kind.template_count(recipe) == '2 models: 2 templates'
    made = makelib.make(recipe, tmp_path / 'out', models=tmp_path)
    name, library = made['libraries'][0]
    assert name == 'lib.SiebenmorgenAGN' and (library.ntpl, library.nchan, library.npar) == (2, 40, 7) and library.npar_values == [2, 1, 1, 1, 1, 1, 1]
    assert library.par_name == ['AGN_TYPE', 'R', 'Vc', 'Ac', 'Ad', 'th', 'Lbol'] and library.par_unit == ['', '1e15 cm', '%', '', '', '', 'Lsun/Mpc^2']
    assert library.params[:, 0].tolist() == [1, 2] and library.params[:, 1].tolist() == [300, 1000] and library.params[:, 2].tolist() == [1.5, 1.5]
    assert library.params[:, 3].tolist() == [0, 0] and library.params[:, 4].tolist() == [0, 0] and library.params[:, 5].tolist() == [1, 5]
    # the wavelengths of the files after a turn through the logarithm; a flux that is not positive is the floor, the others as they were
    wave, first = held[two[0]]
    assert np.allclose(library.x, wave, rtol=1e-6) and (library.values[0][:8] == 1e-80).all()  # the first model has no flux short of 0.1 um
    assert np.allclose(library.values[0][8:], first[8:], rtol=1e-6) and np.allclose(library.values[1], held[two[1]][1], rtol=1e-6)
    # Lbol: the integral over 1-1000 um with the step 0.005, as calc_ltir gave it
    assert library.params[:, 6].tolist() == pytest.approx([_kernel.integrated(wave, np.where(first <= 0, 1e-80, first), [1.0, 1000.0], 0.005),
                                                           _kernel.integrated(wave, held[two[1]][1], [1.0, 1000.0], 0.005)], rel=1e-6)
    assert 'TPAR1 = AGN_TYPE # the type: the number of the model in the list of the recipe, the first is 1' in library.header_lines
    assert 'NPAR1 = 2 # values on the grid' in library.header_lines
    assert 'NPAR2 = 1 # not on the grid: a value for each template, that the others of its template determine' in library.header_lines  # R is 300 and 1000
    assert 'TPAR7 = Lbol # the flux integrated over rest-frame 1-1000 um. a*Lbol*4*pi*dL**2 makes the final AGN luminosity in Lsun, where a is the normalization' in library.header_lines
    assert library.header_lines[1].endswith('`michi2 makelib siebenmorgen_agn`, recipe lib.SiebenmorgenAGN (the models of Siebenmorgen et al., each model on its own wavelengths)')
    assert [line.split()[-1] for line in library.header_lines if line.startswith('INPUTSHA')] == ['siebenmorgen/' + named for named in two]
    clean(library, *made['files'])

    # one model alone: its parameters are the same for every template, and the header says so
    recipe = makelib.prepare('siebenmorgen_agn', preset='single_hotest', sets=['spectra=R1000_Vc015_Ac0000_Ad0000.th5', 'floor=1e-80'])[0]
    name, library = makelib.make(recipe, tmp_path / 'one', models=tmp_path)['libraries'][0]
    assert name == 'lib.SiebenmorgenAGN.Single.Hotest' and of_kind.template_count(recipe) == '1 model, R1000_Vc015_Ac0000_Ad0000.th5: 1 template'
    assert (library.ntpl, library.npar_values) == (1, [1, 1, 1, 1, 1, 1, 1]) and library.params[0, :6].tolist() == [1, 1000, 1.5, 0, 0, 5]
    assert sum(line.endswith('# one value, the same for every template') for line in library.header_lines) == 7


def test_siebenmorgen_agn_extrapolated_on_little_models(tmp_path):
    held = little_models(tmp_path)
    two = ['R0300_Vc015_Ac0000_Ad0000.th1', 'R1000_Vc015_Ac0000_Ad0000.th1']
    sets = ['spectra=' + ','.join(two), 'extrapolate=true', 'wavelength=-2,4,0.25', 'floor=1e-60', 'slope=2.0', 'cut=[0.1, 100]']
    recipe = makelib.prepare('siebenmorgen_agn', sets=sets)[0]
    made = makelib.make(recipe, tmp_path / 'out', models=tmp_path)
    name, library = made['libraries'][0]
    grid = 10.0 ** (np.arange(-2.0, 4.0 + 0.25, 0.25))
    assert name == 'lib.SiebenmorgenAGN' and (library.ntpl, library.nchan) == (2, grid.size) and np.allclose(library.x, grid, rtol=1e-6)
    for t, named in enumerate(two):
        wave, flux = held[named]
        keep = flux > 0
        if t == 0:  # the first model is cut to 0.1-100 um
            keep &= (wave >= 0.1) & (wave <= 100.0)
        wave, flux = wave[keep], flux[keep]
        log_wave, log_flux = np.log10(wave), np.log10(flux)
        value = CubicSpline(log_wave, log_flux, bc_type='natural', extrapolate=False)(np.clip(np.log10(grid), log_wave[0], log_wave[-1]))
        value = np.where(grid < wave[0], -60.0, value)  # shorter than the model: the floor
        value = np.where(grid > wave[-1], log_flux[-1] - 2.0 * (np.log10(grid) - log_wave[-1]), value)  # longer: the wavelength to the power -2
        assert np.allclose(library.values[t], 10.0 ** value, rtol=2e-6), named
        assert library.values[t][-1] == pytest.approx(flux[-1] * (grid[-1] / wave[-1]) ** -2.0, rel=1e-5)  # at 1 cm: from the last point of the model
        short, long = grid < wave[0], grid > wave[-1]
        assert (library.values[t][short] == 1e-60).all() and short.sum() == (5 if t == 0 else 0) and long.sum() == (9 if t == 0 else 4)
        assert (0.1 <= wave[0] and wave[-1] <= 100.0) if t == 0 else (wave[0], wave[-1]) == (0.01, 1000.0)
        assert library.params[t, 6] == pytest.approx(_kernel.integrated(grid, 10.0 ** value, [1.0, 1000.0], 0.005), rel=1e-6)
    assert library.header_lines[1].endswith('(the models of Siebenmorgen et al., a spline of each model on a grid in log10 of the wavelength, extrapolated)')
    clean(library, *made['files'])
    # a cut that leaves too little of the first model
    with pytest.raises(RecipeError, match='R0300_Vc015_Ac0000_Ad0000.th1: fewer than eight wavelengths with a flux above 0 within 90-100 um'):
        makelib.make(makelib.prepare('siebenmorgen_agn', sets=sets[:5] + ['cut=[90, 100]'])[0], tmp_path / 'no', models=tmp_path)


def test_siebenmorgen_agn_on_the_grid(tmp_path):
    held = little_models(tmp_path)
    sets = ['grid.r=300,1000', 'grid.vc=1.5', 'grid.ac=0', 'grid.ad=0', 'grid.th=1,5']
    recipe, path, of_kind = makelib.prepare('siebenmorgen_agn', preset='grid', sets=sets)
    assert path.name == 'grid.yaml' and of_kind.template_count(recipe) == '4 models: 4 templates'
    assert recipe.spectra == [(300.0, 1.5, 0.0, 0.0, 1.0), (300.0, 1.5, 0.0, 0.0, 5.0), (1000.0, 1.5, 0.0, 0.0, 1.0), (1000.0, 1.5, 0.0, 0.0, 5.0)]  # the radius slow, the angle fast
    name, library = makelib.make(recipe, tmp_path / 'out', models=tmp_path)['libraries'][0]
    assert name == 'lib.SiebenmorgenAGN.Grid' and library.ntpl == 4 and library.params[:, 0].tolist() == [1, 2, 3, 4]
    assert library.params[:, 1].tolist() == [300, 300, 1000, 1000] and library.params[:, 5].tolist() == [1, 5, 1, 5]
    for t, named in enumerate(['R0300_Vc015_Ac0000_Ad0000.th1', 'R0300_Vc015_Ac0000_Ad0000.th5', 'R1000_Vc015_Ac0000_Ad0000.th1', 'R1000_Vc015_Ac0000_Ad0000.th5']):
        assert np.allclose(library.values[t], np.where(held[named][1] <= 0, 1e-90, held[named][1]), rtol=1e-6), named
    # a model of the grid that is not there; and models that are not on the same wavelengths
    with pytest.raises(RecipeError, match='there is no file .*siebenmorgen/R1000_Vc777_Ac0000_Ad0000.th1'):
        makelib.make(makelib.prepare('siebenmorgen_agn', preset='grid', sets=['grid.r=1000', 'grid.vc=77.7'])[0], tmp_path / 'no', models=tmp_path)
    with pytest.raises(RecipeError, match='the models are not all on the same wavelengths'):
        makelib.make(makelib.prepare('siebenmorgen_agn', sets=['spectra=R0300_Vc015_Ac0000_Ad0000.th1,R0772_Vc015_Ac0000_Ad0000.th1'])[0], tmp_path / 'no', models=tmp_path)


def test_the_siebenmorgen_libraries_of_2018(tmp_path, third_party_data):
    models = models_or_skip()
    for preset, zipped, differing in ((None, 'lib.SiebenmorgenAGN.SED', 0), ('extrapolated', 'lib.SiebenmorgenAGN.Extrapolated.SED', 5)):
        made = makelib.make(makelib.prepare('siebenmorgen_agn', preset)[0], tmp_path / 'out', models=models)
        name, library = made['libraries'][0]
        mine = [row.split() for row in data_rows(tmp_path / 'out' / (name + '.SED'))]
        with zipfile.ZipFile(SHIPPED / (zipped + '.zip')) as archive:
            member = [member for member in archive.namelist() if member.endswith('.SED')]
            assert len(member) == 1
            theirs = [line.split() for line in archive.read(member[0]).decode().split('\n') if line.strip() and not line.startswith('#')]
        assert len(mine) == len(theirs) == 4 * library.nchan and library.npar_values == [4, 1, 1, 1, 1, 1, 1]
        bad = [(k, n) for k in range(len(mine)) for n in range(9) if mine[k][n] != theirs[k][n]]
        assert len(bad) == differing and all(n == 1 for _, n in bad), bad[:6]  # the nine columns of every row to the digit, but what is said below
        if differing:
            # in the flux extrapolated beyond the models (longer than 200 um), by one in the last digit: the old macro, run in
            # SuperMonkey today, gives the old library exactly -- its logarithm and numpy's part in the tenth digit there
            for k, _ in bad:
                assert float(mine[k][0]) > 200.0 and abs(float(mine[k][1]) / float(theirs[k][1]) - 1.0) < 2e-6
        clean(library, *made['files'])


# ---- the lines, on small inputs

def test_the_lines_on_small_inputs(tmp_path):
    sets = ['lines=CO(1-0)', 'linewidth=120', 'starburst=0', 'velocity=300', 'resolution=10', 'wavelength=2,3,0.1', 'redshift=1']
    recipe, path, of_kind = makelib.prepare('radio_mm_fir_lines', sets=sets)
    assert path.name == 'default.yaml' and recipe.command == 'michi2 makelib radio_mm_fir_lines'
    assert of_kind.template_count(recipe) == '1 width by 1 starburstiness: 1 template'
    made = makelib.make(recipe, tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    rest = quiet(pdbi.calc_radio_line_frequencies, 'CO(1-0)')
    flux = line_flux_of('CO(1-0)')
    velocity = np.arange(300.0, -300.0 - 10.0, -10.0)
    assert name == 'lib.Radio.mm.FIR.lines' and (library.ntpl, library.nchan, library.npar) == (1, 61 + 11, 5)
    assert library.par_name == ['linewidth', 'starburst', 'z', 'dL', 'LIR'] and library.par_unit == ['km/s', '', '', 'Mpc', 'Lsun'] and library.npar_values == [1, 1, 1, 1, 1]
    assert library.params[0, :4].tolist() == [120.0, 0.0, 1.0, pytest.approx(pdbi.cosmo.luminosity_distance(1.0).value, rel=1e-6)] and library.params[0, 4] == 1e12
    # the grid between the lines, from 100 to 1000 um, with no flux; then the line, from +300 to -300 km/s about its centre, the
    # observed wavelengths and fluxes divided by 1 + z
    assert np.allclose(library.x[:11], 10.0 ** np.arange(2.0, 3.01, 0.1) / 2.0, rtol=1e-6) and (library.values[0][:11] == 0).all()
    assert np.allclose(library.x[11:], (C / (velocity / C * rest / 2.0 + rest / 2.0)) / 2.0, rtol=1e-6)
    sigma = 120.0 / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    gaussian = lambda shift: 1.0 / (sigma * math.sqrt(2.0 * math.pi)) * np.exp(-(shift) ** 2 / (2.0 * sigma ** 2))  # per km/s
    assert np.allclose(library.values[0][11:], gaussian(velocity) * flux * 1e3 / 2.0, rtol=2e-6)
    # what the line holds: the flux CrabPdBI gives it, as the integral of the template over the rest frequency (the points run
    # from the short wavelengths on, so the integral comes out negative)
    assert abs(np.trapezoid(library.values[0][11:], C / library.x[11:])) == pytest.approx(flux * 1e3 * (rest / 2.0) / C, rel=5e-3)
    assert library.header_lines[1].endswith('`michi2 makelib radio_mm_fir_lines`, recipe lib.Radio.mm.FIR.lines (1 lines, each a Gaussian)')
    assert 'TPAR5 = LIR # the IR luminosity the model was made for, non-independent. Final L_IR = a * PAR4^2 / dL^2 * (1.+z) * PAR5, where a is the fitted normalization of this model, and z and dL are the redshift and luminosity distance of the input source' in library.header_lines
    # the far wings of the Gaussian are numbers as small as 1e-321: every row is of one width all the same
    assert len({len(row) for row in data_rows(tmp_path / 'out' / (name + '.SED'))}) == 1
    clean(library, *made['files'])

    # two widths by two starburstinesses: the width the first parameter, the one that varies fastest; the wider the line the lower
    # its peak and the same what it holds; a starburstiness scales a line, its shape whole
    recipe = makelib.prepare('radio_mm_fir_lines', sets=sets[:1] + ['linewidth=100,200', 'starburst=0,0.5'] + sets[3:])[0]
    name, library = makelib.make(recipe, tmp_path / 'grid', models=None)['libraries'][0]
    assert of_kind.template_count(recipe) == '2 widths by 2 starburstinesses: 4 templates' and library.npar_values == [2, 2, 1, 1, 1]
    assert library.params[:, 0].tolist() == [100.0, 200.0, 100.0, 200.0] and library.params[:, 1].tolist() == [0.0, 0.0, 0.5, 0.5]
    peaks = library.values[:, 11 + 30]  # the centre of the line: (100, 0), (200, 0), (100, 0.5), (200, 0.5) in km/s and starburstiness
    assert peaks[1] / peaks[0] == pytest.approx(peaks[3] / peaks[2], rel=1e-6) and peaks[1] / peaks[0] == pytest.approx(0.5, rel=1e-6)
    integrals = [abs(np.trapezoid(value[11:], C / library.x[11:])) for value in library.values]
    assert integrals[1] == pytest.approx(integrals[0], rel=1e-3) and integrals[3] == pytest.approx(integrals[2], rel=1e-3)
    assert integrals[2] / integrals[0] == pytest.approx(peaks[2] / peaks[0], rel=1e-3) and integrals[0] > 0

    # two lines close together -- H2O at 1153.1 GHz and CO(10-9) at 1152.0 GHz -- are drawn on one array: the line of the higher
    # frequency, H2O, first and whole; then a point of CO(10-9) within half a resolution of a point already there is not added,
    # that line is interpolated onto the points there and added to them; its other points are its own. What a point holds is
    # within a straight segment's distance of the sum of the two Gaussians: a segment between points 10 km/s apart lies off a
    # Gaussian of 120 km/s by at most h^2 / (8 sigma^2), half a percent of its peak
    recipe = makelib.prepare('radio_mm_fir_lines', sets=['lines=CO(10-9),H2O(3_{1,2}-2_{2,1})'] + sets[1:])[0]
    name, library = makelib.make(recipe, tmp_path / 'two', models=None)['libraries'][0]
    water, rest_water = line_flux_of('H2O(3_{1,2}-2_{2,1})'), quiet(pdbi.calc_radio_line_frequencies, 'H2O(3_{1,2}-2_{2,1})')
    carbon, rest_carbon = line_flux_of('CO(10-9)'), quiet(pdbi.calc_radio_line_frequencies, 'CO(10-9)')
    assert rest_water > rest_carbon
    wave_of = lambda rest: (C / (velocity / C * rest / 2.0 + rest / 2.0)) / 2.0
    wave_water, wave_carbon = wave_of(rest_water), wave_of(rest_carbon)
    tolerance = (C / (rest_carbon / 2.0) - C / (10.0 / C * rest_carbon / 2.0 + rest_carbon / 2.0)) / 2.0  # half the step of CO(10-9), the line added
    close = np.isclose(wave_carbon[:, None], wave_water, atol=tolerance).any(1)  # the points of CO(10-9) that are one of H2O's
    assert library.nchan == 61 + int((~close).sum()) + 11 and close.any() and not close.all()
    line = np.flatnonzero((library.x >= wave_water[0] * (1.0 - 1e-6)) & (library.x <= wave_carbon[-1] * (1.0 + 1e-6)))  # the points of the two lines; the file keeps seven digits of a wavelength
    assert len(line) == 61 + int((~close).sum()) and np.all([np.isclose(library.x[line], point, rtol=1e-6).any() for point in wave_water])
    spectrum_carbon = gaussian(velocity) * carbon * 1e3 / 2.0
    for n in np.flatnonzero(close)[::4]:  # a point of CO(10-9) given up for one of H2O's: both lines there, CO(10-9) put on it by a segment
        here = wave_water[np.isclose(wave_water, wave_carbon[n], atol=tolerance).argmax()]
        of_carbon = np.interp(here, wave_carbon[close], spectrum_carbon[close])
        # the file keeps seven digits of a flux and of a wavelength
        assert library.values[0][line[np.argmin(np.abs(library.x[line] - here))]] == pytest.approx(gaussian((C / here - rest_water) / rest_water * C) * water * 1e3 / 2.0 + of_carbon, rel=1e-6)
    # every point of the two: the sum of the two Gaussians, to half a percent of the peak
    truth = lambda x: (gaussian((C / x - rest_water) / rest_water * C) * water + gaussian((C / x - rest_carbon) / rest_carbon * C) * carbon) * 1e3 / 2.0
    assert np.all(np.abs(library.values[0][line] - truth(library.x[line])) < 0.005 * truth(library.x).max())
    # what the two hold together
    integral = abs(np.trapezoid(library.values[0][line], C / library.x[line]))
    assert integral == pytest.approx((water * rest_water + carbon * rest_carbon) * 1e3 / 2.0 / C, rel=5e-3)
    # every line CrabPdBI has within a range
    recipe = makelib.prepare('radio_mm_fir_lines', sets=['lines=all', 'range=40,600'] + sets[1:])[0]
    name, library = makelib.make(recipe, tmp_path / 'all', models=None)['libraries'][0]
    assert library.nchan > 61 * 7 and library.header_lines[1].endswith('(every line CrabPdBI has within 40-600 um, each a Gaussian)')


def test_the_lines_of_2018(tmp_path):
    """The library of the lines of 2018: every wavelength to the digit, and the fluxes -- made with the CrabPdBI and the astropy of
    that day, whose calibrations and distances differ from today's in the seventh digit -- to a unit of the last digit."""
    made = makelib.make(makelib.prepare('radio_mm_fir_lines')[0], tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    mine = [row.split() for row in data_rows(tmp_path / 'out' / (name + '.SED'))]
    with zipfile.ZipFile(SHIPPED / 'lib.Radio.mm.FIR.lines.SED.zip') as archive:
        member = [member for member in archive.namelist() if member.endswith('.SED')]
        assert len(member) == 1
        old = [line.split() for line in archive.read(member[0]).decode().split('\n') if line.strip() and not line.startswith('#')]
    nchan = library.nchan
    # there the starburstiness is the fast one: template j * 3 + i here (a starburstiness j, a width i) is template i * 2 + j there
    theirs = [old[(i * 2 + j) * nchan + n] for j in range(2) for i in range(3) for n in range(nchan)]
    assert len(mine) == len(theirs) == 53904 and (library.ntpl, library.nchan, library.npar) == (6, 8984, 5)
    assert library.par_name == ['linewidth', 'starburst', 'z', 'dL', 'LIR'] and library.npar_values == [3, 2, 1, 1, 1]
    assert all(a[0] == b[0] for a, b in zip(mine, theirs))  # every wavelength
    for n in (2, 3, 4, 6):  # the width, the starburstiness, the redshift and the luminosity
        assert all(a[n] == b[n] for a, b in zip(mine, theirs)), n
    same = sum(a[1] == b[1] for a, b in zip(mine, theirs))
    assert same > 0.93 * len(mine) and all(abs(float(a[1]) / float(b[1]) - 1.0) < 1.2e-6 for a, b in zip(mine, theirs) if a[1] != b[1])
    assert abs(float(mine[0][5]) - float(theirs[0][5])) < 0.01  # the luminosity distance: astropy's has moved since 2018
    clean(library, *made['files'])
    # the lines CrabPdBI has today are four more than those of 2018
    more = makelib.make(makelib.prepare('radio_mm_fir_lines', preset='all_lines')[0], tmp_path / 'all', models=None)['libraries'][0][1]
    assert more.ntpl == 6 and more.nchan == 10985


def test_the_lines_are_the_sum_of_their_gaussians(tmp_path):
    """Every point of every template of each preset holds the sum of the Gaussians of its lines: the lines are put on one
    another's points by segments, and that loses or doubles nothing -- to 2% where the spectrum is above a millionth of its
    peak, and nowhere by more than half a percent of the peak (the most it comes to is 0.004% of the peak)."""
    for preset in ('default', 'all_lines'):
        recipe, _, _ = makelib.prepare('radio_mm_fir_lines', preset)
        names, rests = recipe.lines_of()
        assert len(names) == (19 if preset == 'default' else 23)
        for width in recipe.linewidth:
            for burst in recipe.starburst:
                wave, flux = recipe.spectrum((names, rests), width, burst)
                sigma = width / (2.0 * math.sqrt(2.0 * math.log(2.0)))
                truth = np.zeros_like(wave)
                for name, rest in zip(names, rests):
                    of_line = quiet(pdbi.calc_radio_line_flux_from_IR_luminosity, name, recipe.l_ir, recipe.redshift, starburstiness=burst,
                                    IR_color=recipe.ir_color + burst, verbose=False)
                    truth += 1.0 / (sigma * math.sqrt(2.0 * math.pi)) * np.exp(-((C / wave - rest) / rest * C) ** 2 / (2.0 * sigma ** 2)) * of_line * 1e3 / (1.0 + recipe.redshift)
                assert (flux >= 0).all() and len(wave) == (8984 if preset == 'default' else 10985)
                high = truth > 1e-6 * truth.max()
                assert np.all(np.abs(flux[high] - truth[high]) < 0.02 * truth[high]), (preset, width, burst)
                assert np.all(np.abs(flux - truth) < 0.005 * truth.max()), (preset, width, burst)


def test_what_the_lines_make_is_kept(tmp_path):
    """The kind of the lines reads nothing: what its presets make is compared with tests/baseline here, where CI runs too."""
    kept = json.loads(KEPT.read_text())['libraries']
    looked = [preset for kind, preset, _, _ in makelib.presets() if kind == 'radio_mm_fir_lines']
    assert len(looked) == 2
    for preset in looked:
        recipe, _, _ = makelib.prepare('radio_mm_fir_lines', preset)
        recipe.formats = ['ascii']
        files = makelib.make(recipe, tmp_path / preset, models=None)['files']
        assert {Path(file).name: digest(file) for file in files} == kept['radio_mm_fir_lines/%s' % preset], preset


# ---- the command line, the wizard

def test_the_command_line(tmp_path, capsys, monkeypatch):
    monkeypatch.setenv('COLUMNS', '200')
    assert main(['makelib', 'radio_mm_fir_lines', '--out', str(tmp_path / 'out'), '--formats', 'fits', '--set', 'lines=CO(1-0),CII(1-0)', '--set', 'linewidth=120', '--name', 'two']) == 0
    library = lib.read_library(str(tmp_path / 'out' / 'two.fits'))
    assert library.ntpl == 2 and library.npar_values == [1, 2, 1, 1, 1] and library.params[:, 1].tolist() == [0.0, 1.0]
    assert library.header_lines[1].endswith('`michi2 makelib radio_mm_fir_lines`, recipe two (2 lines, each a Gaussian)')
    assert 'SET = lines=CO(1-0),CII(1-0)' in library.header_lines and 'SET = linewidth=120' in library.header_lines
    assert main(['makelib', 'radio_mm_fir_lines', '--set', 'lines=co', '--out', str(tmp_path / 'no')]) == 1
    assert "lines: 'co' names more than one line; name one, CO(1-0)" in capsys.readouterr().err
    assert main(['makelib', 'siebenmorgen_agn', '--out', str(tmp_path / 'no')]) == 1  # no third-party data here
    assert 'there is no directory of the models' in capsys.readouterr().err
    assert main(['makelib', 'siebenmorgen_agn', '--preset', 'nowhere', '--out', str(tmp_path / 'no')]) == 1
    assert "siebenmorgen_agn has no preset 'nowhere': extrapolated, extrapolated_single_hotest, grid, plain, single_hotest" in capsys.readouterr().err
    assert main(['makelib', 'siebenmorgen_agn', '--set', 'grid.r=0300', '--out', str(tmp_path / 'no')]) == 1  # a zero in front is not an octal
    assert 'there is no directory of the models' in capsys.readouterr().err
    for kind, said in (('siebenmorgen_agn', 'presets: plain (the one made when none is said), extrapolated, extrapolated_single_hotest, grid, single_hotest'),
                       ('siebenmorgen_agn', 'the third-party data it reads: siebenmorgen: NOT there'),
                       ('radio_mm_fir_lines', 'the third-party data it reads: nothing'), ('radio_mm_fir_lines', '  lines          = CO(1-0),CO(2-1)'),
                       ('radio_mm_fir_lines', '  linewidth      = 300,500,800')):
        assert main(['makelib', 'list', kind]) == 0 and said in capsys.readouterr().out, said


def test_the_wizard_on_the_new_kinds(tmp_path):
    from test_makelib_kinds import wizard
    out = tmp_path / 'out'
    code, printed = wizard(['12', '', 'lines CO(1-0),CII(1-0)', '', 'thin', str(out), 'ascii', '', 'n'])
    assert code == 0, printed
    assert 'Its presets: default (the default), all_lines.' in printed and re.search(r'\n  linewidth += 300,500,800\n', printed)
    assert 'lines = CO(1-0),CII(1-0); 3 widths by 2 starburstinesses: 6 templates.' in printed
    assert "  michi2 makelib radio_mm_fir_lines --set 'lines=CO(1-0),CII(1-0)' --name thin --out %s --formats ascii" % out in printed  # shlex.join: in quotes
    code, printed = wizard(['10', 'grid', 'grid.r 300,1000', 'grid.th 1', '', '', str(out), 'ascii', '', 'n'])
    assert code == 0, printed
    assert 'grid.r = 300,1000; 1440 models: 1440 templates.' in printed and 'grid.th = 1; 160 models: 160 templates.' in printed
    assert 'The library: 160 models: 160 templates, with grid.r=300,1000 and grid.th=1.' in printed
    assert '  michi2 makelib siebenmorgen_agn --preset grid --set grid.r=300,1000 --set grid.th=1 --out %s --formats ascii' % out in printed
