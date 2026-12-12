"""Making the libraries of SED templates (M5): what the IDL and SuperMongo scripts of make.libs did, in Python -- the
law of Calzetti, the integral of calc_ltir, the readers of the models, a recipe of every kind on small inputs written
for the tests, the command line; and, where the models are ($MICHI2_SED_MODELS is the directory of the models, as the
user guide says), the libraries that michi2 v05 shipped made again and compared with them row by row."""

import hashlib
import math
import os
import zipfile
from pathlib import Path

import numpy as np
import pytest

from michi2 import lib, makelib
from michi2.adapters.base import Component, peek_library
from michi2.adapters.sed import kind_of
from michi2.cli import main
from michi2.makelib import _assemble, _kernel, _kinds, _readers
from michi2.makelib._expression import RecipeError

REPO = Path(__file__).resolve().parents[1]
PRESETS = REPO / 'src' / 'michi2' / 'makelib' / 'presets'
SHIPPED = REPO / 'data' / 'lib_SED'


# ---- what the old scripts computed

def test_the_law_of_calzetti():
    wave = np.array([0.05, 0.12, 0.3, 0.55, 0.6299, 0.63, 0.6301, 1.0, 2.2, 5500.0, 1e4, 2e4])
    k = _kernel.calzetti(wave)
    ultraviolet = lambda w: 2.659 * (-2.156 + 1.509 / w - 0.198 / w ** 2 + 0.011 / w ** 3) + 4.05
    optical = lambda w: 2.659 * (-1.857 + 1.040 / w) + 4.05
    for n, w in enumerate(wave):
        if w < 0.63:
            assert k[n] == pytest.approx(max(ultraviolet(w), 0.0), rel=1e-15)
        elif w <= 1e4:
            assert k[n] == pytest.approx(max(optical(w), 0.0), rel=1e-15)
        else:
            assert k[n] == 0.0
    # at 0.63 um exactly, where the two polynomials of the law meet, it is the second one: the condition as the macros wrote it
    assert k[5] == pytest.approx(optical(0.63)) and k[5] != pytest.approx(ultraviolet(0.63))
    assert abs(ultraviolet(0.63) - optical(0.63)) < 0.03  # the law is continuous to a per cent there
    # the second polynomial turns negative beyond 3.1 um, where the law is not measured (it goes to 2.2 um): as the macros
    # did, no attenuation there, where the first one never is negative
    assert optical(5500.0) < 0 and k[9] == 0.0 and k[0] > 100.0 and k[1] > 10.0
    assert 4.0 < ultraviolet(0.55) < 10.0 and np.all(k >= 0)  # R_V is 4.05
    with pytest.raises(RecipeError, match='wavelengths must be above 0'):
        _kernel.calzetti([0.1, 0.0])


def test_attenuation():
    wave = np.logspace(-1, 4, 300)
    flux = 1e-20 * (wave / 10.0) ** -1.5
    np.testing.assert_allclose(_kernel.attenuate(flux, wave, 0.0), flux, rtol=1e-13, atol=0)
    for ebv in (0.1, 0.5, 1.3):
        dimmed = _kernel.attenuate(flux, wave, ebv)
        np.testing.assert_allclose(dimmed / flux, 10.0 ** (-0.4 * ebv * _kernel.calzetti(wave)), rtol=1e-12)
        assert np.all(dimmed <= flux * (1 + 1e-12)) and np.all(dimmed[wave < 3.0] < flux[wave < 3.0]) and np.all(dimmed >= 1e-30)  # none where k is 0
    # nothing under 1e-30 is kept: the old scripts made sure a library had no flux of 0
    np.testing.assert_allclose(_kernel.attenuate([1e-40, 1e-30, 1e-29], [1.0, 1.0, 1.0], 0.0), [1e-30, 1e-30, 1e-29], rtol=1e-12)
    np.testing.assert_array_equal(_kernel.attenuate(np.zeros(50), np.logspace(0, 3, 50), 1.0), np.full(50, 1e-30))


def test_the_integral_is_what_calc_ltir_gave():
    wave = np.logspace(0, 3, 400)  # um
    # nu f_nu linear in the wavelength: the spline is exact, beyond the ends of the spectrum too, and the integral is known in closed form
    a, b = 2.0, -0.5
    flux = (a + b * wave) * wave / _kernel.C_UM_GHZ
    for (w1, w2), step in (((8.0, 1000.0), 0.005), ((40.0, 400.0), 0.0001), ((1.0, 1000.0), 0.005), ((0.5, 3000.0), 0.002)):
        got = _kernel.integrated(wave, flux, (w1, w2), step)
        # the grid: from lg(c/w1) down by `step` as long as it is above lg(c/w2), as SuperMongo makes a sequence
        count = int(math.floor((math.log10(_kernel.C_UM_GHZ / w1) - math.log10(_kernel.C_UM_GHZ / w2)) / step + 1e-9)) + 1
        lognu = math.log10(_kernel.C_UM_GHZ / w1) - step * np.arange(count)
        grid = _kernel.C_UM_GHZ / 10.0 ** lognu
        # the integral is the sum of nu f_nu on the grid times the step in ln(nu) -- each point standing for a whole
        # step, not a trapezoid --, and nu f_nu is a + b w there, the spline of it being exact: the sum is in closed form, the
        # wavelength climbing by 10**step a point, in mJy GHz per Mpc^2
        ratio = 10.0 ** step
        exact = step * math.log(10.0) * (count * a + b * grid[0] * (ratio ** count - 1.0) / (ratio - 1.0))
        assert got == pytest.approx(exact / _kernel.MJY_GHZ_PER_LSUN_MPC2, rel=1e-10)
    # 1 mJy at every wavelength: nu f_nu is c over lambda; its spline is not exact, but to a part in 1e5 of the sum it is
    w = np.logspace(-1, 4, 1000)
    got = _kernel.integrated(w, np.ones_like(w), (8.0, 1000.0), 0.005)
    ratio, count = 10.0 ** 0.005, 420
    exact = 0.005 * math.log(10.0) * _kernel.C_UM_GHZ / 8.0 * (1.0 - ratio ** -count) / (1.0 - ratio ** -1)
    assert got == pytest.approx(exact / _kernel.MJY_GHZ_PER_LSUN_MPC2, rel=1e-4)
    # the order of the spectrum is not kept: a descending one gives the same
    assert _kernel.integrated(wave[::-1], flux[::-1], (8.0, 1000.0), 0.005) == _kernel.integrated(wave, flux, (8.0, 1000.0), 0.005)
    for bad in ((1000.0, 8.0), (0.0, 1000.0)):
        with pytest.raises(RecipeError, match='the band goes from a shorter wavelength'):
            _kernel.integrated(wave, flux, bad, 0.005)
    with pytest.raises(RecipeError, match='the step is above 0'):
        _kernel.integrated(wave, flux, (8.0, 1000.0), 0.0)
    with pytest.raises(RecipeError, match='at least three'):
        _kernel.integrated([1.0, 2.0], [1.0, 2.0], (1.0, 2.0), 0.1)


def test_the_dust_of_draine_and_li_is_normalised():
    wave, vfv = np.array([10.0, 100.0]), np.array([1e-24, 2e-24])
    got = _kernel.dl07_flux(wave, vfv, 0.01)
    # as the macro wrote it: per H, then a solar mass of dust at a square megaparsec (Magdis et al. 2012, eq. 2)
    per_hydrogen = (vfv * 1e23 / 2.99792458e8 * wave * 1e-6) * 1e3
    np.testing.assert_allclose(got, per_hydrogen * (1.98892e33 / 1.67262158e-24 / 0.01) / (4 * math.pi * 9.52140e48), rtol=1e-12)
    assert np.all(_kernel.dl07_flux(wave, vfv, 0.02) == 0.5 * got)  # twice the dust for the same emission: half per solar mass of dust


# ---- reading what the models left

FSPS_SPEC = '''#   Log(Z/Zsol):  0.000
#   IMF: 1
#   log(age) log(mass) Log(lbol) log(SFR) spectra
 3 5
   91.0000 94.0000 100.0000 1000.0000 10000.0000
  5.0000 -1.0000 1.0000 -3.0000  1.0 2.0 3.0 4.0 5.0
  6.0000  0.0000 2.0000 -2.0000  2.0 3.0 4.0 5.0 6.0
  7.0000  0.5000 3.0000 -5.0000  3.0 4.0 5.0 6.0 7.0
'''


def test_reading_the_output_of_fsps(tmp_path):
    path = tmp_path / 'CSP.out.spec'
    path.write_text(FSPS_SPEC)
    run = _readers.read_fsps(path)
    np.testing.assert_array_equal(run['wave_A'], [91.0, 94.0, 100.0, 1000.0, 10000.0])
    np.testing.assert_array_equal(run['log_age'], [5.0, 6.0, 7.0])
    np.testing.assert_array_equal(run['log_mass'], [-1.0, 0.0, 0.5])
    np.testing.assert_array_equal(run['log_lbol'], [1.0, 2.0, 3.0])
    np.testing.assert_array_equal(run['log_sfr'], [-3.0, -2.0, -5.0])
    np.testing.assert_array_equal(run['spec'], [[1.0, 2.0, 3.0, 4.0, 5.0], [2.0, 3.0, 4.0, 5.0, 6.0], [3.0, 4.0, 5.0, 6.0, 7.0]])
    path.write_text(FSPS_SPEC.replace(' 3 5', ' 3 4'))
    with pytest.raises(RecipeError, match='says 3 ages and 4 wavelengths, and has 32 numbers where 28 were expected'):
        _readers.read_fsps(path)
    path.write_text('# nothing\n')
    with pytest.raises(RecipeError, match='no data in it'):
        _readers.read_fsps(path)
    with pytest.raises(RecipeError, match='cannot read'):
        _readers.read_fsps(tmp_path / 'nowhere.spec')


# ---- a library of every kind, on inputs written for the tests

def bc03_spectrum(scale=1.0):
    wave = np.array([910.0, 1000.0, 1300.0, 2500.0, 5000.0, 20000.0, 1e6])
    llambda = scale * np.array([1e5, 2e5, 3e5, 4e5, 5e5, 6e5, 7e5])
    return '# a spectrum of BC03\n' + ''.join('%15.4E %15.4E\n' % (w, f) for w, f in zip(wave, llambda))


def write_dl07(root, layout, umin, code, high):
    """A file of Draine and Li: numbers in its header, then a spectrum from 1e4 um down, 40 wavelengths."""
    lines = ['Dust emission spectrum from Draine & Li (2007)',
             ' 1.000E-01 1.000E+07 2.000E+00 = Umin, Umax, beta (dN/dU propto U^{-beta})',
             ' 4.000E-08 4.000E-01 0.000E+00 = a_01 (cm) , sigma_1 , b_C1',
             '', 'lambda    nu*dP/dnu     j_nu', ' (um)   (erg s-1 H-1)']
    lines += ['%9.3E %11.3E %11.3E %11.3E' % (1e4 / 1.25 ** i, (2.0 if high else 1.0) * 1e-30 * 1.25 ** (-i), 1e-20 * 1.25 ** (-i), 1e-21) for i in range(40)]
    if layout == '2014':
        name = root / ('U%s_%s_MW3.1_%s' % (umin, '1e7' if high else umin, code))
        name.mkdir(parents=True)
        (name / ('spec_%s.dat' % ('2.0' if high else '1.0'))).write_text('\n'.join(lines) + '\n')
    else:
        (root / ('U%s' % umin)).mkdir(parents=True, exist_ok=True)
        (root / ('U%s' % umin) / ('U%s_%s_MW3.1_%s.txt' % (umin, '1e6' if high else umin, code))).write_text('\n'.join(lines) + '\n')


def write_mullaney(root):
    (root / 'mullaney').mkdir(parents=True)
    lines = ['#Table 3 of Mullaney et al. (2011)', '#Wavelength(um), Mean, HiLum, LoLum, SB1']
    for i in range(60):  # 6 um to 1400 um
        lines.append('%10.2E %10.2E %10.2E %10.2E %10.2E' % (6.0 * 1.1 ** i, 1.0 * 1.1 ** (-0.5 * i), 1.2 * 1.1 ** (-0.5 * i), 0.8 * 1.1 ** (-0.5 * i), 1.0))
    (root / 'mullaney' / 'Mullaney_AGN_table3.txt').write_text('\n'.join(lines) + '\n')


def write_fsps(root, *taus):
    (root / 'FSPS').mkdir(parents=True)
    for tau in taus:
        ((root / 'FSPS' / ('CSP_tau%s.out.spec' % tau)) if tau is not None else (root / 'FSPS' / 'CSP.out.spec')).write_text(FSPS_SPEC)


def recipe_of(kind, tmp_path, **more):
    given = {'kind': 'sed.' + kind, 'name': 'test', 'formats': ['ascii', 'fits']}
    given.update(more)
    return _kinds.BUILDERS['sed.' + kind](given, text='kind: sed.%s' % kind, base=tmp_path)


def data_rows(path):
    return [line for line in Path(path).read_text().splitlines() if line.strip() and not line.startswith('#')]


def clean(library, *paths):
    """Nothing wrong with the files of a library as `check` sees it, and every file the same library."""
    for path in paths:
        assert not [line for line in lib.check(str(path)) if line.startswith('PROBLEM')], path
        assert lib.difference(library, lib.read_library(str(path))) == '', path


def test_a_library_of_bc03_on_a_table(tmp_path):
    models = tmp_path / 'models'
    (models / 'BC03').mkdir(parents=True)
    table = '# age mass_tot sfr mass_gas\n   1.000000e+08 8.153459e+07 1.000000e+00 1.846534e+07\n   3.000000e+08 2.273611e+08 1.000000e+00 7.263606e+07\n'
    (models / 'BC03' / 'age_and_mass.txt').write_text(table)
    (models / 'BC03' / 'at_100Myr.txt').write_text(bc03_spectrum())
    (models / 'BC03' / 'at_300Myr.txt').write_text(bc03_spectrum(1.5))
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, table='BC03/age_and_mass.txt', spectra=['BC03/at_100Myr.txt', 'BC03/at_300Myr.txt'],
                       ebv={'first': 0.0, 'last': 1.0, 'step': 0.5}, flux_unattenu=True)
    made = makelib.make(recipe, tmp_path / 'out', models=models)
    assert [path.name for path in made['files']] == ['test.SED', 'test.fits']
    library = made['libraries'][0][1]
    assert (library.ntpl, library.nchan, library.npar, library.npar_values) == (6, 7, 7, [1, 2, 1, 1, 1, 3, 1])
    assert library.par_name == ['Metal', 'Age', 'Mass', 'SFR', 'Mgas', 'EBV', 'flux_unattenu']
    assert library.params[:, 5].tolist() == [0.0, 0.0, 0.5, 0.5, 1.0, 1.0]  # E(B-V) the slowest, the age the fastest
    np.testing.assert_array_equal(library.params[:, 1], [0.1, 0.3] * 3)
    np.testing.assert_array_equal(library.params[:, 2], [8.153459e+07, 2.273611e+08] * 3)
    assert library.has_rows() and lib.row_parameters(library) == [False] * 6 + [True]
    k = _kernel.calzetti(library.x)
    np.testing.assert_allclose(library.values[2] / library.values[0], 10.0 ** (-0.4 * 0.5 * k), rtol=2e-6)
    np.testing.assert_allclose(library.values[5] / library.values[1], 10.0 ** (-0.4 * 1.0 * k), rtol=2e-6)
    np.testing.assert_allclose(library.row_params[1, :, 6] / library.row_params[0, :, 6], 1.5, rtol=2e-6)  # the flux before the attenuation
    # the library is as the ASCII format prints it, its header says what it is, and the record says how it was made
    text = (tmp_path / 'out' / 'test.SED').read_text().split('\n')
    assert text[0].startswith('# 20') and text[1] == '# PROVENANCE: made with michi2 %s, `michi2 makelib sed`, recipe test (BC03 of constant star formation)' % __import__('michi2').__version__
    assert text[2] == '# RECIPESHA = %s' % hashlib.sha256(recipe.text.encode()).hexdigest() and text[3] == '# RECIPE> kind: sed.bc03'
    inputs = [line for line in text if line.startswith('# INPUTSHA = ')]
    assert [line.split()[4] for line in inputs] == ['BC03/age_and_mass.txt', 'BC03/at_100Myr.txt', 'BC03/at_300Myr.txt']
    assert all(len(line.split()[3]) == 64 for line in inputs) and inputs[0].split()[3] == hashlib.sha256(table.encode()).hexdigest()
    assert '# TVAR2 = Flux # flux density in unit of solar luminosity per Hz | (VAR2*3.839e33*1e26/(4*pi*dL**2*9.52140e48)/(1+z)) becomes [mJy], dL is [Mpc].' in text
    assert '# TPAR7 = flux_unattenu # the flux density before the attenuation, a property of a wavelength' in text and '# NPAR6 = 3 # values on the grid' in text
    assert '# NVAR1 = 7 # the number of wavelengths in one spectrum' in text and '# NVAR2 = 6 # the number of spectra -- the product of all the independent PAR' in text
    assert len({len(row) for row in data_rows(tmp_path / 'out' / 'test.SED')}) == 1
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')
    back = lib.read_library(str(tmp_path / 'out' / 'test.fits'))
    assert back.has_rows() and back.npar_values == [1, 2, 1, 1, 1, 3, 1] and back.par_unit[1] == 'Gyr'
    assert kind_of(Component('a', 1, Path('a.SED'), peek_library(tmp_path / 'out' / 'test.SED'))) == 'stellar'


def test_a_library_of_bc03_at_one_age(tmp_path):
    (tmp_path / 'BC03').mkdir()
    (tmp_path / 'BC03' / 'one.txt').write_text(bc03_spectrum())
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'BC03/one.txt', 'age_myr': 200}], ebv=[0.0, 0.1])
    library = makelib.make(recipe, tmp_path / 'out', models=tmp_path)['libraries'][0][1]
    assert (library.ntpl, library.npar_values, library.par_name) == (2, [1, 1, 1, 2], ['Metal', 'Age', 'Mass', 'EBV'])
    assert library.params[:, 1].tolist() == [0.2, 0.2] and library.params[0, 2] == pytest.approx(2.0e8, rel=1e-6)  # 1 Msun/yr for 200 Myr
    assert not library.has_rows() and library.par_name[1:3] == ['Age', 'Mass']
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')


def test_a_library_of_fsps_composite_populations(tmp_path):
    write_fsps(tmp_path, None, 0.5, 1.5)
    recipe = recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=[{'file': 'FSPS/CSP_tau0.5.out.spec', 'tau': 0.5}, {'file': 'FSPS/CSP_tau1.5.out.spec', 'tau': 1.5}],
                       ages={'every': 1, 'last': True}, ebv=[0.0, 0.2])
    library = makelib.make(recipe, tmp_path / 'out', models=tmp_path)['libraries'][0][1]
    assert (library.ntpl, library.nchan, library.npar_values) == (12, 5, [1, 3, 2, 1, 1, 1, 2])
    assert library.par_name == ['Metal', 'Age', 'Tau', 'Mass', 'SFR', 'Lbol', 'EBV']
    assert library.params[:, 2].tolist() == [0.5, 0.5, 0.5, 1.5, 1.5, 1.5] * 2 and library.params[:, 6].tolist() == [0.0] * 6 + [0.2] * 6
    np.testing.assert_allclose(library.params[:6, 1], [1e-4, 1e-3, 1e-2] * 2)
    assert library.params[0, 3] == pytest.approx(0.1) and library.params[2, 4] == pytest.approx(1e-5) and library.params[2, 5] == pytest.approx(1000.0)
    # dimmed by E(B-V) = 0.2; below 0.01 um the first polynomial of the law climbs without bound: nothing is left over 1e-30
    np.testing.assert_allclose(library.values[9], np.maximum(library.values[3] * 10.0 ** (-0.4 * 0.2 * _kernel.calzetti(library.x)), 1e-30), rtol=2e-6)
    assert library.values[9, :3].tolist() == [1e-30] * 3
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')
    # of the ages of a run, one in `every` from the first, the last one too; `until` is the age of the system
    recipe = recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 2, 'last': True}, ebv=[0.0])
    assert recipe.selected(np.array([1e-3, 1e-2, 1.0, 5.0, 14.0])) == [0, 2, 4]
    assert recipe.selected(np.array([1e-3, 1e-2, 1.0, 5.0, 14.0, 15.0])) == [0, 2, 4, 5]
    assert recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 2, 'last': False}, ebv=[0.0]).selected(
        np.array([1e-3, 1e-2, 1.0, 5.0, 14.0, 15.0])) == [0, 2, 4]
    # the age of the system: nothing beyond it, but for the first of the ages taken past it
    assert recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 2, 'last': False, 'until': 0.3}, ebv=[0.0]).selected(
        np.array([1e-3, 1e-2, 1.0, 5.0, 14.0])) == [0, 2]
    assert recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 2, 'last': False, 'until': 1e-9}, ebv=[0.0]).selected(
        np.array([1.0, 2.0, 3.0])) == [0]  # every age past the age of the system: the first, which is nearest to it
    # a scale goes into everything, and the header says it
    small = makelib.make(recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 1}, ebv=[0.0]), tmp_path / 'small', models=tmp_path)['libraries'][0][1]
    big = makelib.make(recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['FSPS/CSP.out.spec'], ages={'every': 1}, ebv=[0.0], scale=1e10), tmp_path / 'big', models=tmp_path)['libraries'][0][1]
    np.testing.assert_allclose(big.values / small.values, 1e10, rtol=1e-6)
    assert big.params[2, 2] == pytest.approx(10 ** 0.5 * 1e10) and big.params[2, 4] == pytest.approx(1000.0 * 1e10)
    assert '# TVAR2 = Flux # flux density in unit of 1e10 solar luminosity per Hz | (VAR2/1e10*3.839e33*1e26/(4*pi*dL**2*9.52140e48)/(1+z)) becomes [mJy], dL is [Mpc].' in \
        (tmp_path / 'big' / 'test.SED').read_text().split('\n')


def test_a_library_of_fsps_simple_stellar_populations(tmp_path):
    write_fsps(tmp_path, None)
    recipe = recipe_of('fsps_ssp', tmp_path, spectra=[{'file': 'FSPS/CSP.out.spec', 'metallicity': 0.019}], ages={'every': 1, 'keep': [0.0001, 0.01]}, ebv=[0.0, 0.3])
    library = makelib.make(recipe, tmp_path / 'out', models=tmp_path)['libraries'][0][1]
    assert (library.ntpl, library.npar_values, library.par_name) == (4, [1, 2, 1, 2], ['Metal', 'Age', 'Mass', 'EBV'])
    np.testing.assert_allclose(library.params[:, 1], [1e-4, 1e-2] * 2)
    assert library.params[:, 2].tolist() == [0.1, 3.1623] * 2  # as the library that was shipped wrote them, to 5 significant digits
    assert library.params[:, 3].tolist() == [0.0, 0.0, 0.3, 0.3]
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')
    with pytest.raises(RecipeError, match=r'ages\.keep: of spectra\.0 no age one in 1 is within a per mil of 5 Gyr \(the nearest is 0\.01\)'):
        makelib.make(recipe_of('fsps_ssp', tmp_path, spectra=[{'file': 'FSPS/CSP.out.spec', 'metallicity': 0.019}], ages={'every': 1, 'keep': [5.0]}, ebv=[0.0]), tmp_path / 'no', models=tmp_path)


@pytest.mark.parametrize('layout, counts, names', (('2014', [2, 2, 1, 1], ['Umin', 'qPAH', 'lgLTIR', 'fGDR']), ('2007', [2, 2, 1], ['Umin', 'qPAH', 'lgLTIR'])))
def test_two_libraries_of_draine_and_li(tmp_path, layout, counts, names):
    models = tmp_path / 'models'
    models.mkdir()
    for umin in ('0.10', '1.00'):
        for code, qpah in (('000' if layout == '2014' else '00', 0.0), ('010' if layout == '2014' else '10', 0.01)):
            for high in (True, False):
                write_dl07(models, layout, umin, code, high)
    given = {'kind': 'sed.dl07', 'name': 'test', 'formats': ['ascii', 'fits', 'hdf5'], 'layout': layout, 'directory': '.', 'umin': ['0.10', '1.00'],
             'qpah': [0.0, 0.01], 'dust_to_gas': [0.01, 0.0101]}
    if layout == '2007':
        given['codes'] = ['00', '10']
    made = makelib.make(_kinds.BUILDERS['sed.' + 'dl07'](given, text='kind: sed.dl07', base=tmp_path), tmp_path / 'out', models=models)
    assert [path.name for path in made['files']] == ['test.HiExCom.SED', 'test.HiExCom.fits', 'test.HiExCom.h5', 'test.LoExCom.SED', 'test.LoExCom.fits', 'test.LoExCom.h5']
    high, low = (library for _, library in made['libraries'])
    for library in (high, low):
        assert (library.ntpl, library.nchan, library.npar_values, library.par_name) == (4, 40, counts, names)
        assert library.params[:, 0].tolist() == [0.1, 1.0, 0.1, 1.0] and library.params[:, 1].tolist() == [0.0, 0.0, 0.01, 0.01]  # Umin the fastest
        assert library.x[0] == float('%.3E' % (1e4 / 1.25 ** 39)) and library.x[-1] == 1e4  # the wavelength climbs, as the files give it
    assert np.allclose(high.values / low.values, 2.0, rtol=1e-3) and np.allclose(high.params[:, 2] - low.params[:, 2], math.log10(2.0), atol=1e-3)  # as the files give it, 4 digits
    assert np.allclose(low.values[2] / low.values[0], 0.01 / 0.0101, rtol=2e-6)  # more gas for the dust of the second qPAH: less per solar mass of dust
    clean(high, tmp_path / 'out' / 'test.HiExCom.SED', tmp_path / 'out' / 'test.HiExCom.fits', tmp_path / 'out' / 'test.HiExCom.h5')
    clean(low, tmp_path / 'out' / 'test.LoExCom.SED')
    assert kind_of(Component('d', 1, Path('d.SED'), peek_library(tmp_path / 'out' / 'test.HiExCom.SED'))) == 'dust'
    assert sum(line.startswith('# INPUTSHA = ') for line in (tmp_path / 'out' / 'test.HiExCom.SED').read_text().split('\n')) == 8  # both components in the record of each
    assert '# TVAR2 = Flux # flux, in unit of mJy per dust mass in solar mass unit and Mpc^2' in (tmp_path / 'out' / 'test.LoExCom.SED').read_text().split('\n')
    # a file that is not there is said: in the files updated in 2014 the name of the directory has alpha, in the original ones the qPAH
    wrong = dict(given, alpha=9.0) if layout == '2014' else dict(given, codes=['00', '99'])
    with pytest.raises(RecipeError, match='there is no file .*' + ('spec_9.0.dat' if layout == '2014' else 'MW3.1_99.txt')):
        makelib.make(_kinds.BUILDERS['sed.' + 'dl07'](wrong, text='', base=tmp_path), tmp_path / 'no', models=models)
    short = (models / 'U0.10_0.10_MW3.1_000' / 'spec_1.0.dat') if layout == '2014' else (models / 'U0.10' / 'U0.10_0.10_MW3.1_00.txt')
    short.write_text('#\n1.0 1.0 1.0 1.0\n2.0 1.0 1.0 1.0\n3.0 1.0 1.0 1.0\n4.0 1.0 1.0 1.0\n')
    with pytest.raises(RecipeError, match='the models of Draine and Li are not all on the same wavelengths'):
        makelib.make(_kinds.BUILDERS['sed.' + 'dl07'](given, text='', base=tmp_path), tmp_path / 'no', models=models)


def test_a_library_of_mullaney_agn(tmp_path):
    write_mullaney(tmp_path)
    recipe = recipe_of('mullaney_agn', tmp_path, table='mullaney/Mullaney_AGN_table3.txt')
    library = makelib.make(recipe, tmp_path / 'out', models=tmp_path)['libraries'][0][1]
    assert (library.ntpl, library.nchan, library.npar_values, library.par_name) == (3, 63, [3, 1], ['AGN_TYPE', 'Lbol'])
    np.testing.assert_allclose(library.x[:4], [10 ** 0.1, 10 ** 0.344, 10 ** 0.65, 6.0], rtol=1e-6)  # as the ASCII format prints a wavelength
    assert library.values[0, :4].tolist() == pytest.approx([0.01, 0.1208, 0.4898, 1.2])  # type 1 is the third column of the table: HiLum
    assert library.values[1, 3] == pytest.approx(1.0) and library.values[2, 3] == pytest.approx(0.8)
    assert library.params[:, 0].tolist() == [1.0, 2.0, 3.0]
    for t in range(3):  # the luminosity is the integral of each spectrum from 1 to 1000 um, by the same spline
        assert library.params[t, 1] == pytest.approx(_kernel.integrated(library.x, library.values[t], (1.0, 1000.0), 0.005), rel=1e-6)
    assert library.params[0, 1] > library.params[1, 1] > library.params[2, 1]
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')
    assert kind_of(Component('a', 1, Path('a.SED'), peek_library(tmp_path / 'out' / 'test.SED'))) == 'agn'
    assert any('normalized to Lbol (1-1000um) column value' in line for line in library.header_lines)
    with pytest.raises(RecipeError, match='table: 5 columns, where column 9 is wanted'):
        makelib.make(recipe_of('mullaney_agn', tmp_path, table='mullaney/Mullaney_AGN_table3.txt', types=[9]), tmp_path / 'no', models=tmp_path)


def test_a_library_of_radio_power_laws(tmp_path):
    recipe = recipe_of('radio_powerlaw', tmp_path)
    library = makelib.make(recipe, tmp_path / 'out', models=None)['libraries'][0][1]  # nothing to read: no models
    assert (library.ntpl, library.nchan, library.npar_values, library.par_name) == (6, 101, [6], ['POWER_INDEX'])
    assert library.x[0] == pytest.approx(10 ** 1.5) and library.x[-1] == pytest.approx(10 ** 6.5)
    np.testing.assert_allclose(library.values[3], (library.x / 2e5) ** 0.6, rtol=2e-6)
    assert library.values[0, 0] == pytest.approx(1.0) and library.params[:, 0].tolist() == [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    clean(library, tmp_path / 'out' / 'test.SED', tmp_path / 'out' / 'test.fits')
    assert kind_of(Component('r', 1, Path('r.SED'), peek_library(tmp_path / 'out' / 'test.SED'))) == 'radio'
    assert not any(line.startswith('# INPUTSHA') for line in library.header_lines)  # nothing was read
    one = makelib.make(recipe_of('radio_powerlaw', tmp_path, slopes=[0.8], name='one', normalised_at=1e6), tmp_path / 'one', models=None)['libraries'][0][1]
    assert one.ntpl == 1 and np.allclose(one.values[0], (one.x / 1e6) ** 0.8) and any('normalized to 1e+06 um=1mJy' in line for line in one.header_lines)


# ---- what is wrong is said

def test_what_is_wrong_in_a_recipe_is_said(tmp_path):
    one = {'file': 'a', 'age_myr': 1}
    with pytest.raises(RecipeError, match='kind: sed.bc03, not'):
        _kinds.BUILDERS['sed.' + 'bc03']({'kind': 'sed.radio_powerlaw', 'name': 't', 'formats': ['ascii']}, text='', base=tmp_path)
    with pytest.raises(RecipeError, match="the recipe has 'spectrum', which it does not take"):
        recipe_of('bc03', tmp_path, spectrum=1)
    for name in ('a/b', 'a b', '.hidden', ''):
        with pytest.raises(RecipeError, match='name: the name of the library'):
            recipe_of('radio_powerlaw', tmp_path, name=name)
    with pytest.raises(RecipeError, match='formats: ascii, fits, fits.gz, hdf5, in a list; not'):
        recipe_of('radio_powerlaw', tmp_path, formats=['pdf'])
    with pytest.raises(RecipeError, match='the recipe has no formats'):
        _kinds.BUILDERS['sed.' + 'radio_powerlaw']({'kind': 'sed.radio_powerlaw', 'name': 't'}, text='', base=tmp_path)
    with pytest.raises(RecipeError, match='models: the directory of the models, not'):
        recipe_of('radio_powerlaw', tmp_path, models=7)
    with pytest.raises(RecipeError, match='spectra: a list, one item a spectrum of BC03'):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra='a')
    with pytest.raises(RecipeError, match='spectra: each has an age_myr, or a table gives them'):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra=['a'], ebv=[0.0])
    with pytest.raises(RecipeError, match='ebv: the values must climb'):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[one], ebv=[0.0, 0.0])
    with pytest.raises(RecipeError, match='metallicity: a number, not .red.'):
        recipe_of('bc03', tmp_path, metallicity='red', spectra=[one], ebv=[0.0])
    with pytest.raises(RecipeError, match="spectra.0 has 'colour', which it does not take"):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'a', 'colour': 1}], ebv=[0.0])
    with pytest.raises(RecipeError, match='flux_unattenu: true or false'):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[one], ebv=[0.0], flux_unattenu='yes')
    with pytest.raises(RecipeError, match='sfr: a number above 0'):
        recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[one], ebv=[0.0], sfr=0)
    # YAML reads 2e5 as text, its exponent wanting a sign: a number written so is a number all the same
    assert recipe_of('bc03', tmp_path, metallicity='1.9e-2', spectra=[one], ebv=[0.0]).metallicity == pytest.approx(0.019)
    assert recipe_of('radio_powerlaw', tmp_path, normalised_at='2e5').normalised_at == 2e5
    with pytest.raises(RecipeError, match='spectra: all have a tau, or none does'):
        recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=[{'file': 'a', 'tau': 1.0}, 'b'], ages={'every': 1}, ebv=[0.0])
    with pytest.raises(RecipeError, match='ages.every: a whole number from 1 up, not 0'):
        recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['a'], ages={'every': 0}, ebv=[0.0])
    with pytest.raises(RecipeError, match='ages.last: true or false'):
        recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['a'], ages={'every': 1, 'last': 'no'}, ebv=[0.0])
    with pytest.raises(RecipeError, match='ages: a mapping, not 11'):
        recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['a'], ages=11, ebv=[0.0])
    with pytest.raises(RecipeError, match='scale: a number above 0'):
        recipe_of('fsps_csp', tmp_path, metallicity=0.019, spectra=['a'], ages={'every': 1}, ebv=[0.0], scale=-1)
    with pytest.raises(RecipeError, match='ages.keep: a list of ages in Gyr, not None'):
        recipe_of('fsps_ssp', tmp_path, spectra=[{'file': 'a', 'metallicity': 0.019}], ages={'every': 1}, ebv=[0.0])
    with pytest.raises(RecipeError, match='spectra.0.metallicity: a number above 0'):
        recipe_of('fsps_ssp', tmp_path, spectra=[{'file': 'a'}], ages={'every': 1, 'keep': [1.0]}, ebv=[0.0])
    with pytest.raises(RecipeError, match='layout: 2014'):
        recipe_of('dl07', tmp_path, layout=2011)
    with pytest.raises(RecipeError, match='qpah and dust_to_gas: as many of one as of the other'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0], dust_to_gas=[0.01, 0.02])
    with pytest.raises(RecipeError, match='umin: a list of the Umin of the models as their directories are named'):
        recipe_of('dl07', tmp_path, umin=[0.1], qpah=[0.0], dust_to_gas=[0.01])
    with pytest.raises(RecipeError, match='bands.lgLTIR: the two wavelengths of the band in um'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0], dust_to_gas=[0.01], bands={'lgLTIR': [8.0]})
    with pytest.raises(RecipeError, match='bands: the name of a parameter, not'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0], dust_to_gas=[0.01], bands={'lg TIR': [8.0, 1000.0]})
    with pytest.raises(RecipeError, match='dgr_column: true or false'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0], dust_to_gas=[0.01], dgr_column='no')
    with pytest.raises(RecipeError, match='codes: a list of what the directories of Draine and Li call the qPAH'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0], dust_to_gas=[0.01], codes='00')
    with pytest.raises(RecipeError, match='codes: one a qPAH'):
        recipe_of('dl07', tmp_path, umin=['0.10'], qpah=[0.0, 0.01], dust_to_gas=[0.01, 0.01], codes=['00'])
    # the files updated in 2014 name a qPAH by its fraction in per mille: 0.01 is 010
    assert recipe_of('dl07', tmp_path, umin=['0.10'], qpah={'first': 0.0, 'last': 0.02, 'step': 0.01}, dust_to_gas=[0.01, 0.0101, 0.0102]).codes == ['000', '010', '020']
    with pytest.raises(RecipeError, match='types: for each type of the library the column of the table'):
        recipe_of('mullaney_agn', tmp_path, table='t', types=[0])
    with pytest.raises(RecipeError, match='prepend: as many wavelengths as fluxes'):
        recipe_of('mullaney_agn', tmp_path, table='t', prepend={'wavelength': [0.1, 0.3], 'flux': [0.01]})
    with pytest.raises(RecipeError, match='band: the two wavelengths of Lbol in um'):
        recipe_of('mullaney_agn', tmp_path, table='t', band=[1.0])
    with pytest.raises(RecipeError, match='table: the file of table 3 of Mullaney'):
        recipe_of('mullaney_agn', tmp_path, table=None)
    with pytest.raises(RecipeError, match='slopes: from 0 to 1 by -0.2 is not a line of numbers'):
        recipe_of('radio_powerlaw', tmp_path, slopes={'first': 0.0, 'last': 1.0, 'step': -0.2})
    with pytest.raises(RecipeError, match='normalised_at: a number above 0'):
        recipe_of('radio_powerlaw', tmp_path, normalised_at=0)
    with pytest.raises(RecipeError, match='a parameter of a library is called'):
        _assemble.Parameter('a=b')
    with pytest.raises(RecipeError, match='the note of EBV has a # in it'):
        _assemble.Parameter('EBV', note='E(B-V) #1')


def test_what_is_wrong_in_the_models_is_said(tmp_path, monkeypatch):
    monkeypatch.delenv('MICHI2_SED_MODELS', raising=False)
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'BC03/none.txt', 'age_myr': 1}], ebv=[0.0])
    with pytest.raises(RecipeError, match='there is no directory of the models: say --models DIR'):
        makelib.make(recipe, tmp_path / 'out')
    with pytest.raises(RecipeError, match='there is no directory of the models at'):
        makelib.make(recipe, tmp_path / 'out', models=tmp_path / 'nowhere')
    with pytest.raises(RecipeError, match=r'spectra\.0: there is no file .*none\.txt'):
        makelib.make(recipe, tmp_path / 'out', models=tmp_path)
    (tmp_path / 'BC03').mkdir()
    (tmp_path / 'BC03' / 'bad.txt').write_text('# a\n1.0 2.0\nthree\n')
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'BC03/bad.txt', 'age_myr': 1}], ebv=[0.0])
    with pytest.raises(RecipeError, match='a line that is not numbers'):
        makelib.make(recipe, tmp_path / 'out', models=tmp_path)
    (tmp_path / 'BC03' / 'short.txt').write_text('# a\n1.0\n')
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'BC03/short.txt', 'age_myr': 1}], ebv=[0.0])
    with pytest.raises(RecipeError, match='a spectrum of BC03 has the wavelength and the flux on a line'):
        makelib.make(recipe, tmp_path / 'out', models=tmp_path)
    (tmp_path / 'BC03' / 'a.txt').write_text(bc03_spectrum())
    recipe = recipe_of('bc03', tmp_path, metallicity=0.019, spectra=[{'file': 'BC03/a.txt', 'age_myr': 1}, {'file': 'BC03/a.txt', 'age_myr': 2}], ebv=[0.0, 0.5])
    with pytest.raises(RecipeError, match=r'table: 1 rows of 1 numbers, where there are 2 spectra'):
        makelib.make(recipe_of('bc03', tmp_path, metallicity=0.019, table='BC03/short.txt', spectra=['BC03/a.txt', 'BC03/a.txt'], ebv=[0.0]), tmp_path / 'out', models=tmp_path)
    # a relative directory of the models is taken relative to the recipe; the variable of the environment does too
    (tmp_path / 'here').mkdir()
    (tmp_path / 'here' / 'recipe.yaml').write_text('kind: sed.radio_powerlaw\nname: rel\nmodels: ..\nformats: [ascii]\nslopes: {first: 0.0, last: 1.0, step: 0.2}\n')
    recipe, path = makelib.load(tmp_path / 'here' / 'recipe.yaml', ['slopes.first=0.5'])
    assert recipe.root is None and recipe.overrides == ['slopes.first=0.5']
    made = makelib.make(recipe, tmp_path / 'here' / 'out')
    assert made['libraries'][0][1].params[0, 0] == 0.5 and 'SET = slopes.first=0.5' in made['libraries'][0][1].header_lines


# ---- the command line

def test_the_command_line(tmp_path, capsys, monkeypatch):
    monkeypatch.delenv('MICHI2_SED_MODELS', raising=False)
    assert main(['makelib', 'list']) == 0
    printed = capsys.readouterr().out
    assert 'mullaney_agn ' in printed and 'dl14_dust ' in printed and 'fsps ' in printed and 'radio_powerlaw ' in printed and 'mbb_dust ' in printed and 'siebenmorgen_agn ' in printed and 'radio_mm_fir_lines ' in printed and '13 kinds' in printed
    assert 'tau_varying *, const_50myr, tau_0p1gyr, tau_1gyr' in printed and 'multiage *, age200myr, age400myr' in printed and 'varied_slope *, single' in printed
    assert main(['makelib', 'list', 'bc03']) == 0
    printed = capsys.readouterr().out
    assert 'ebv            = 0,1.3,0.1' in printed and 'ages           = 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1' in printed
    assert 'the default preset makes: 10 spectra at 14 values of E(B-V): 140 templates' in printed
    assert main(['makelib', 'list', 'nowhere']) == 1 and 'there is no kind of library called' in capsys.readouterr().err
    assert main(['makelib', 'radio_powerlaw', '--preset', 'single', '--out', str(tmp_path / 'out'), '--formats', 'hdf5']) == 0
    printed = capsys.readouterr().out
    assert (tmp_path / 'out' / 'lib.RadioPowerlaw.Single.h5').is_file() and not (tmp_path / 'out' / 'lib.RadioPowerlaw.Single.SED').exists()
    assert 'lib.RadioPowerlaw.Single: 1 templates of 101 wavelengths, 1 parameters' in printed
    assert 'Wrote %s' % (tmp_path / 'out' / 'lib.RadioPowerlaw.Single.h5') in printed and printed.rstrip().endswith('Done: %s' % (tmp_path / 'out' / 'lib.RadioPowerlaw.Single.h5'))
    # --set changes the recipe, as it does a configuration; the record of the library says what was changed
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'steep'), '--formats', 'ascii', '--set', 'slopes.first=0.5', '--set', 'name=steep']) == 0
    library = lib.read_library(str(tmp_path / 'steep' / 'steep.SED'))
    assert library.params[:, 0].tolist() == [0.5, 0.7, 0.9] and library.npar_values == [3]  # from 0.5 to 1 by 0.2: the last is not gone past
    assert 'SET = slopes.first=0.5' in library.header_lines and 'SET = name=steep' in library.header_lines
    # a parameter of the kind is a line of values, or the values one by one; three values as YAML are three one by one
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'line'), '--formats', 'ascii', '--set', 'slopes=0.4,1,0.2', '--name', 'line']) == 0
    library = lib.read_library(str(tmp_path / 'line' / 'line.SED'))
    assert library.params[:, 0].tolist() == [0.4, 0.6, 0.8, 1.0] and library.npar_values == [4] and 'SET = slopes=0.4,1,0.2' in library.header_lines
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'three'), '--formats', 'ascii', '--set', 'slopes=[0.4, 0.7, 1]', '--name', 'three']) == 0
    assert lib.read_library(str(tmp_path / 'three' / 'three.SED')).params[:, 0].tolist() == [0.4, 0.7, 1.0] and lib.read_library(str(tmp_path / 'three' / 'three.SED')).npar_values == [3]
    # a file of one's own
    (tmp_path / 'mine.yaml').write_text('# mine\nkind: sed.radio_powerlaw\nname: mine\nformats: [ascii]\nslopes: [0.7]\n')
    assert main(['makelib', 'radio_powerlaw', '--recipe', str(tmp_path / 'mine.yaml'), '--out', str(tmp_path / 'mine')]) == 0 and (tmp_path / 'mine' / 'mine.SED').is_file()
    assert '`michi2 makelib radio_powerlaw`' in lib.read_library(str(tmp_path / 'mine' / 'mine.SED')).header_lines[1]  # said in the record
    # a recipe of another kind is not taken by a kind, and what is wrong is said in a line
    assert main(['makelib', 'bc03', '--recipe', str(tmp_path / 'mine.yaml'), '--out', str(tmp_path / 'no')]) == 1
    assert '%s is a recipe of another kind (sed.radio_powerlaw), not of bc03' % (tmp_path / 'mine.yaml') in capsys.readouterr().err
    assert main(['makelib', 'radio_powerlaw', '--preset', 'co_ci', '--out', str(tmp_path / 'no')]) == 1
    assert "radio_powerlaw has no preset 'co_ci': single, varied_slope" in capsys.readouterr().err
    assert main(['makelib', 'radio_powerlaw', '--recipe', 'nowhere.yaml', '--out', str(tmp_path / 'no')]) == 1
    assert 'there is no recipe nowhere.yaml' in capsys.readouterr().err
    (tmp_path / 'bad.yaml').write_text('kind: sed.nothing\nname: x\nformats: [ascii]\n')
    assert main(['makelib', 'radio_powerlaw', '--recipe', str(tmp_path / 'bad.yaml'), '--out', str(tmp_path / 'no')]) == 1
    assert 'is a recipe of another kind (sed.nothing), not of radio_powerlaw' in capsys.readouterr().err
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'no')]) == 1
    assert 'there is no directory of the models: say --models DIR, set MICHI2_SED_MODELS' in capsys.readouterr().err
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'no'), '--formats', 'pdf']) == 1
    assert '--formats: ascii, fits, fits.gz, hdf5, comma-separated' in capsys.readouterr().err
    # the models by --models, or by the variable of the environment
    write_mullaney(tmp_path / 'models')
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'agn'), '--formats', 'ascii', '--models', str(tmp_path / 'models')]) == 0
    assert (tmp_path / 'agn' / 'lib.MullaneyAGN.SED').is_file()
    monkeypatch.setenv('MICHI2_SED_MODELS', str(tmp_path / 'models'))
    assert main(['makelib', 'mullaney_agn', '--out', str(tmp_path / 'agn2'), '--formats', 'fits']) == 0 and (tmp_path / 'agn2' / 'lib.MullaneyAGN.fits').is_file()


def test_the_presets_of_the_package():
    assert [(name, preset) for name, preset, _, _ in makelib.presets()] == [
        ('lvg', 'co_ci'), ('lvg', 'co_ci_varying_abundance'), ('lvg', 'co_hcn_cs_hcop'), ('lvg', 'one_zone_577'), ('lvg', 'one_zone_577e'),
        ('lvg', 'one_zone_577f'), ('lvg', 'one_zone_577g'), ('lvg', 'subbeam'), ('lvg', 'subbeam_uniform_sphere'),
        ('bc03', 'age200myr'), ('bc03', 'age400myr'), ('bc03', 'multiage'),
        ('fsps', 'const_50myr'), ('fsps', 'tau_0p1gyr'), ('fsps', 'tau_1gyr'), ('fsps', 'tau_varying'), ('fsps_ssp', 'default'),
        ('mullaney_agn', 'default'), ('dl07_dust', 'default'), ('dl14_dust', 'default'), ('dl14_dust', 'fir_40_122um'), ('mbb_dust', 'default'),
        ('fir_thick_dust', 'default'), ('fir_thick_dust', 'lambda_eff_100um'), ('fir_thick_dust', 'lambda_eff_80_100_120um'),
        ('fir_thick_dust', 'lambda_eff_80_100_300um'), ('siebenmorgen_agn', 'extrapolated'), ('siebenmorgen_agn', 'extrapolated_single_hotest'),
        ('siebenmorgen_agn', 'grid'), ('siebenmorgen_agn', 'plain'), ('siebenmorgen_agn', 'single_hotest'), ('radio_powerlaw', 'single'), ('radio_powerlaw', 'varied_slope'),
        ('radio_mm_fir_lines', 'all_lines'), ('radio_mm_fir_lines', 'default'), ('hfls3_sb', 'default')]
    for name, preset, path, first in makelib.presets():
        recipe, where = makelib.load(path)
        assert where == path and where.parent == PRESETS / name and Path(recipe.base) == path.parent and recipe.name and recipe.formats
        assert first and not first.startswith('#')


# ---- against the libraries that michi2 v05 shipped, where the models are

MODELS = os.environ.get('MICHI2_SED_MODELS')

SHIPPED_LIBRARIES = [  # (the kind of library, its preset -- None: the default one --, the zip in data/lib_SED, what IDL did in single precision on the way:
    # what may differ, and where -- 'bc03', 'fsps', 'ssp' --; None where SuperMongo alone made the library)
    ('radio_powerlaw', 'varied_slope', 'lib.RadioPowerlaw.Varied.Slope.SED', None),
    ('radio_powerlaw', 'single', 'RadioPowerlaw.Single.lib.SED', None),
    ('mullaney_agn', None, 'lib.MullaneyAGN.SED', None),
    ('dl14_dust', None, 'lib.DL07UPD2010.DuoCom.SED', None),
    ('dl14_dust', 'fir_40_122um', 'lib.DL07UPD2010FIR40122.DuoCom.SED', None),
    ('dl07_dust', None, 'lib.DL07.DuoCom.SED', None),
    ('bc03', 'age200myr', 'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.Age200Myr.EBV.SED', 'bc03'),
    ('bc03', 'age400myr', 'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.Age400Myr.EBV.SED', 'bc03'),
    ('bc03', 'multiage', 'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED', 'bc03'),
    ('fsps', 'tau_1gyr', 'lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED', 'fsps'),
    ('fsps', 'tau_0p1gyr', 'lib.FSPS.CSP.tau.0p1Gyr.Padova.BaSeL.Z0.0190.EBV.SED', 'fsps'),
    ('fsps', 'const_50myr', 'lib.FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.EBV.SED', 'fsps'),
    ('fsps_ssp', None, 'lib.FSPS.SSP.Padova.BaSeL.Z0.0190.EBV.SED', 'ssp'),
]


def models_or_skip():
    """The directory of the models: $MICHI2_SED_MODELS, or the third-party data of the machine (`michi2 makelib setup`);
    the test is skipped when there are none."""
    from michi2.makelib import _third_party
    if MODELS:
        if not Path(MODELS).is_dir():
            pytest.skip('no models to read at %s: MICHI2_SED_MODELS names a directory that is not there' % MODELS)
        return Path(MODELS)
    root = _third_party.third_party_root()
    if root is None or not (root / 'bc03').is_dir():
        pytest.skip('no models to read: MICHI2_SED_MODELS is the directory of the models, or `michi2 makelib setup` puts them '
                    'where the recipes read them (the user guide, making a library of SEDs)')
    return root


@pytest.mark.slow
@pytest.mark.parametrize('kind, preset, zipped, single', SHIPPED_LIBRARIES, ids=[preset or kind for kind, preset, _, _ in SHIPPED_LIBRARIES])
def test_the_libraries_that_were_shipped_come_back(tmp_path, third_party_data, kind, preset, zipped, single):
    models = models_or_skip()
    made = makelib.make(makelib.prepare(kind, preset)[0], tmp_path / 'out', models=models)
    with zipfile.ZipFile(SHIPPED / (zipped + '.zip')) as archive:
        members = [member for member in archive.namelist() if member.endswith('.SED')]
    assert len(made['libraries']) == len(members) == (2 if zipped.startswith('lib.DL07') else 1)
    for name, library in made['libraries']:
        # the two components of Draine and Li are told apart by HiExCom and LoExCom: the files updated in 2014 are in
        # their zip under the names they had before (lib.DL07.2010.03.18.spec.2.0.*)
        member = members[0] if len(members) == 1 else [member for member in members if member.endswith(name.rsplit('.', 1)[1] + '.SED')][0]
        with zipfile.ZipFile(SHIPPED / (zipped + '.zip')) as archive:
            old = archive.read(member).decode().split('\n')
        theirs = [line for line in old if line.strip() and not line.startswith('#')]
        mine = data_rows(tmp_path / 'out' / (name + '.SED'))
        assert len(mine) == len(theirs) == library.ntpl * library.nchan and len(mine[0].split()) == len(theirs[0].split())
        if single is None:  # made by SuperMongo alone: the same rows to the digit
            assert mine == theirs, (name, sum(a != b for a, b in zip(mine, theirs)))
            continue
        nchan = library.nchan
        column_of = {text: n + 2 for n, text in enumerate(library.par_name)}
        # what differs by a part in 1e5 at most, and what differs more: (the column, the template, the channel, by how much)
        worst, larger = 0.0, []
        for i, (a, b) in enumerate(zip(mine, theirs)):
            if a == b:
                continue
            for column, (x, y) in enumerate(zip(a.split(), b.split())):
                if x != y:
                    here, there = float(x), float(y)
                    relative = math.inf if here == 0.0 or there == 0.0 else abs(here / there - 1.0)
                    if relative > 1e-5:
                        larger.append((column, i // nchan, i % nchan, relative))
                    else:
                        worst = max(worst, relative)
        columns = {column for column, _, _, _ in larger}
        if single == 'bc03':
            assert worst < 2e-6, (name, worst)  # the wavelength and the flux as IDL read them: a unit of the seventh significant digit
            # and at 0.63 um the law of Calzetti takes its other polynomial (decided on 2026-12-12): the flux there, and only it
            at = int(np.argmin(np.abs(library.x - 0.63)))
            assert columns == {1} and {channel for _, _, channel, _ in larger} == {at} and max(relative for *_, relative in larger) < 0.035
        elif single == 'fsps':
            assert worst < 1e-5, (name, worst)  # the wavelength as IDL kept it, in single precision, in the far ultraviolet (below)
            # the SFR of ages past the star formation was below what a single-precision number holds: 0 there, or not to a per mil
            assert columns <= {column_of['SFR']} and all(library.params[t, library.par_name.index('SFR')] < 1e-38 for _, t, _, _ in larger)
            kept = [relative for *_, relative in larger if math.isfinite(relative)]  # those that were a subnormal number, not 0
            assert not kept or max(kept) < 2e-3
            # every flux that differs was dimmed: the law of Calzetti at the wavelength as IDL kept it (745 A is 0.07449999 um
            # in single precision), where the law is steep; so the difference is a part in 1e5 of the flux at E(B-V) = 1 in the
            # far ultraviolet, a part in 1e7 where the law is flat; what was not dimmed is the same to the digit
            x_theirs = np.array([float(line.split()[0]) for line in theirs[:nchan]])
            dimmed = 0
            for i, (a, b) in enumerate(zip(mine, theirs)):
                t, channel = divmod(i, nchan)
                if a.split()[1] != b.split()[1]:
                    ebv = library.params[t, library.par_name.index('EBV')]
                    assert ebv > 0 and x_theirs[channel] != library.x[channel], (name, t, channel)
                    said = 10.0 ** (-0.4 * ebv * (_kernel.calzetti([x_theirs[channel]])[0] - _kernel.calzetti([library.x[channel]])[0]))
                    assert float(b.split()[1]) == pytest.approx(float(a.split()[1]) * said, rel=3e-6), (name, t, channel)
                    dimmed += 1
            assert dimmed
        else:  # the first age of the simple stellar populations was typed in as 0.0075; FSPS says 0.0074989
            assert worst < 1e-5, (name, worst)  # the spectrum as IDL read it, in single precision
            assert columns == {column_of['Age']} and max(relative for *_, relative in larger) < 2e-4
            assert all(library.params[t, 1] == pytest.approx(0.0075, rel=2e-4) for _, t, _, _ in larger)


@pytest.mark.slow
def test_the_library_of_fsps_with_every_tau(tmp_path, third_party_data):
    models = models_or_skip()
    library = makelib.make(makelib.prepare('fsps')[0], tmp_path / 'out', models=models)['libraries'][0][1]
    assert (library.ntpl, library.nchan, library.npar_values) == (1800, 1963, [1, 20, 15, 1, 1, 1, 6])
    assert library.params[::20, 2].tolist() == pytest.approx([0.1 * (n + 1) for n in range(15)] * 6)
    assert library.params[0, 3] == pytest.approx(3.15137e7, rel=1e-5)  # 1e10 solar masses of models: 1 - exp(-0.00316) of them
    assert library.values.min() >= 1e-30 and kind_of(Component('s', 1, Path('s.SED'), peek_library(tmp_path / 'out' / (library.path + '.SED')))) == 'stellar'
