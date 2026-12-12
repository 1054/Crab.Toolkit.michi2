"""The kinds of library that compute and read no model (makelib, step 4): modified blackbodies, dust grey and thick in the
far-infrared, the starburst template of HFLS-3, and a third band of Draine and Li -- what the kernel computes, by formulas
written out here; the grids and the order of the templates on small inputs; and the libraries against those the old scripts
made. Two of those are shipped in data/lib_SED: the dust grey and thick, compared here, and Draine and Li with three bands,
in the list of the shipped libraries of test_makelib_sed.py -- so both are compared on a fresh checkout. The modified
blackbodies and the HFLS-3 template are in make.libs when it is on the machine, and the latter needs the third-party data
too: those two tests are skipped elsewhere. What every preset makes is kept in tests/baseline/makelib_digests.json."""

import json
import math
import os
import zipfile
from pathlib import Path

import numpy as np
import pytest

from michi2 import lib, makelib
from michi2.cli import main
from michi2.makelib import _kernel
from michi2.makelib import _third_party as data
from michi2.makelib._expression import RecipeError

from test_makelib_digests import digest
from test_makelib_sed import clean, data_rows, models_or_skip

SHIPPED = Path(__file__).resolve().parents[1] / 'data' / 'lib_SED'
KEPT = Path(__file__).parent / 'baseline' / 'makelib_digests.json'
THICK = 'lib.FIR.optical.thick.graybody.dust'
COLUMNS = ['%.6e', '%.6e', '%.3f', '%.3f', '%.3f', '%.3f', '%.3f']  # how the library of dust grey and thick prints its seven columns
OVERFLOW = math.log(np.finfo(float).max / (2.99792458e8 ** 2))  # 670.75: above it c^2 (e^x - 1) overflows a double
EXPM1 = math.log(np.finfo(float).max)  # 709.78: above it e^x - 1 overflows a double


def lost_in_the_old_library(wave, temperature):
    """Where the library of 2023 has 0 and the formula a number: x = h nu / k T is above 670.75, where astropy's BlackBody --
    which multiplied e^x - 1 by c^2 before dividing by it -- overflowed, and below 709.78, where the formula overflows too.
    `wave` is (nchan,), `temperature` (ntpl,)."""
    x = _kernel.H_2018 * (_kernel.C_CMS / (np.asarray(wave, dtype=float) * 1e-4))[None, :] / (_kernel.K_B_2018 * np.asarray(temperature, dtype=float)[:, None])
    return (x > OVERFLOW) & (x < EXPM1)


def make_libs_or_skip(*there):
    """make.libs where `michi2 makelib setup` takes it by default; the test is skipped when it is not there, or has not the files."""
    where = Path(os.path.expanduser(os.environ.get('MICHI2_MAKE_LIBS', data.DEFAULT_SOURCE)))
    if not all((where / name).is_file() for name in there):
        pytest.skip('no make.libs at %s with %s in it: the library is compared where it is' % (where, there[-1]))
    return where


def numbers(text):
    """The numbers of the library of dust grey and thick as text: seven a row, read in one go."""
    found = np.fromstring(text, sep=' ')
    assert found.size % 7 == 0, found.size
    return found.reshape(-1, 7)


def shipped(name, rows=None):
    """The header and the rows -- as numbers, seven a row -- of a library shipped in data/lib_SED: the first `rows` of them
    when said (reading a zip from its start, not to its end)."""
    with zipfile.ZipFile(SHIPPED / (name + '.zip')) as archive:
        member = [member for member in archive.namelist() if member.endswith('.SED')]
        assert len(member) == 1
        with archive.open(member[0]) as stream:
            head = []
            line = stream.readline()
            while line.startswith(b'#'):
                head.append(line.decode().rstrip('\n'))
                line = stream.readline()
            text = line.decode() + stream.read((rows - 1) * 91 if rows else None).decode()  # a row is 91 bytes
    return head, numbers(text[:text.rfind('\n') + 1])


# ---- what the kernel computes

def test_blackbody_by_hand():
    h, k, c = _kernel.H_2018, _kernel.K_B_2018, _kernel.C_CMS
    wave = np.logspace(0, 5, 2001)  # from 1 um to 10 cm
    temperature = 37.0
    frequency = c / (wave * 1e-4)
    x = h * frequency / (k * temperature)
    mine = _kernel.blackbody(wave, temperature)
    assert np.array_equal(mine, 2 * h * frequency ** 3 / c ** 2 / np.expm1(x))
    rayleigh_jeans, wien = x < 1e-3, x > 30
    assert np.allclose(mine[rayleigh_jeans], 2 * frequency[rayleigh_jeans] ** 2 * k * temperature / c ** 2, rtol=1e-6)
    assert np.allclose(mine[wien], 2 * h * frequency[wien] ** 3 / c ** 2 * np.exp(-x[wien]), rtol=1e-10)
    # the peak is at h nu / k T = 2.8214394, where 3 (1 - e^-x) = x; the integral over frequency is sigma T^4 / pi
    nu = np.logspace(math.log10(frequency.min()) - 2, math.log10(frequency.max()) + 2, 40001)
    assert math.log10(nu[np.argmax(_kernel.blackbody(c / nu * 1e4, temperature))]) == pytest.approx(math.log10(2.8214394 * k * temperature / h), abs=1.5e-4)
    sigma = 2 * math.pi ** 5 * k ** 4 / (15 * h ** 3 * c ** 2)
    assert np.trapezoid(_kernel.blackbody(c / nu * 1e4, temperature), nu) == pytest.approx(sigma * temperature ** 4 / math.pi, rel=1e-5)
    # what astropy gives with the constants of CODATA 2018; and the constants of CODATA 2014 are within 3e-8 of them
    from astropy import units
    from astropy.modeling.physical_models import BlackBody
    assert np.allclose(mine[x < 700], BlackBody(temperature=temperature * units.K)(wave[x < 700] * units.um).value, rtol=1e-11)
    # what the constants of CODATA 2014 give: h moved by 1.7e-8 and k_B by 3.5e-7, so h nu / k T by 3.3e-7 and B_nu by that times x
    small = h * (c / (np.array([100.0, 1000.0]) * 1e-4)) / (k * 20.0)
    other = _kernel.blackbody(np.array([100.0, 1000.0]), 20.0, _kernel.H_2014, _kernel.K_B_2014) / _kernel.blackbody(np.array([100.0, 1000.0]), 20.0) - 1.0
    assert np.allclose(other, _kernel.H_2014 / h - 1.0 - small / (1.0 - np.exp(-small)) * 3.3106e-7, rtol=1e-3)
    # nothing where the exponential has grown past what a double can hold, and no warning about it
    far = _kernel.blackbody(np.array([1e-3, 1000.0]), 10.0)
    nu_1000 = c / (1000.0 * 1e-4)
    assert far[0] == 0.0 and far[1] == pytest.approx(2 * h * nu_1000 ** 3 / c ** 2 / np.expm1(h * nu_1000 / (k * 10.0)), rel=1e-15)
    assert _kernel.blackbody(wave, np.array([[10.0], [50.0]])).shape == (2, wave.size)


def test_graybody_flux_by_hand():
    h, k, c = _kernel.H_2014, _kernel.K_B_2014, _kernel.C_CMS
    wave, temperature, kappa = np.array([30.0, 100.0, 850.0, 2000.0]), 24.0, 1.5
    frequency = c / (wave * 1e-4)
    mass = 1.3271244e20 / 6.67408e-11 * 1e3  # the solar mass astropy 2 to 3 made of the nominal GM_sun and G of CODATA 2014
    megaparsec = 1.49597870700e11 / np.tan(np.radians(1.0 / 3600.0)) * 1e8  # and its megaparsec: the au over tan of a second of arc
    for beta in (1.5, 2.0, 3.2):
        flux = _kernel.graybody_flux(wave, beta, temperature, kappa)
        formula = (2 * h * frequency ** 3 / c ** 2 / np.expm1(h * frequency / (k * temperature)) * mass * kappa
                   * (2.99792458e5 / wave / (2.99792458e5 / 850.0)) ** beta / megaparsec ** 2 * 1e26)
        assert np.allclose(flux, formula, rtol=1e-13)
    # at 850 um the slope is not felt; the flux is proportional to the opacity
    at_850 = [_kernel.graybody_flux(850.0, beta, temperature, kappa) for beta in (1.5, 2.0, 3.2)]
    assert min(at_850) == max(at_850)
    assert np.allclose(_kernel.graybody_flux(wave, 2.0, temperature, 2 * kappa), 2 * _kernel.graybody_flux(wave, 2.0, temperature, kappa), rtol=1e-15)
    # deep in the tail of Wien at 10 K: the number itself down to where e^x - 1 overflows, checked in the logarithm
    tail_wave = np.array([2.0661, 2.04, 2.0])
    x = h * c / (tail_wave * 1e-4) / (k * 10.0)
    assert x[0] < 704.4 < x[1] < 709.78 < x[2]
    tail = _kernel.graybody_flux(tail_wave, 2.0, 10.0, kappa)
    logarithm = (np.log(2 * h * (c / (tail_wave * 1e-4)) ** 3 / c ** 2) - x
                 + np.log(mass * kappa * (2.99792458e5 / tail_wave / (2.99792458e5 / 850.0)) ** 2.0 * 1e26 / megaparsec ** 2))
    assert tail[0] > 0 and tail[1] > 0 and tail[2] == 0 and tail[:2] == pytest.approx(np.exp(logarithm[:2]), rel=1e-12)
    # the constants are those astropy gave when each library was made; between the two the solar mass went down by 3.3e-5
    assert _kernel.M_SUN_2019 == pytest.approx(1.98847541533e33, rel=1e-10) and _kernel.M_SUN_2023 == pytest.approx(1.9884098707e33, rel=1e-10)
    assert _kernel.M_SUN_2019 == (1.3271244e20 / 6.67408e-11) * 1e3 and _kernel.M_SUN_2023 == (1.3271244e20 / 6.67430e-11) * 1e3  # as astropy: in kg, then in g
    assert _kernel.M_SUN_2023 != 1.3271244e26 / 6.67430e-8  # divided in grams it is another double, and one number of the library of 2023 would differ
    assert _kernel.M_SUN_2023 / _kernel.M_SUN_2019 == pytest.approx(1 - 3.3e-5, abs=2e-7)
    assert _kernel.MPC_2019 == pytest.approx(3.085677581467e24, rel=1e-10) and _kernel.MPC_2023 == pytest.approx(3.085677581491e24, rel=1e-10)


def test_thick_dust_flux_by_hand():
    h, k, c = _kernel.H_2018, _kernel.K_B_2018, _kernel.C_CMS
    lambda_eff, beta, temperature, kappa = 120.0, 2.0, 30.0, 6.0
    wave = np.array([6.0, 12.0, 60.0, 120.0, 1200.0, 12000.0])  # a twentieth, a tenth, a half, one, ten and a hundred times lambda_eff
    frequency, frequency_eff, frequency_0 = c / (wave * 1e-4), c / (lambda_eff * 1e-4), c / (250.0 * 1e-4)
    mass = 1.3271244e20 / 6.67430e-11 * 1e3  # the solar mass astropy 4 and later make of the nominal GM_sun and G of CODATA 2018
    megaparsec = 1.49597870700e11 / np.radians(1.0 / 3600.0) * 1e8  # and its megaparsec, the au over a second of arc in radians
    kappa_eff = kappa * (frequency_eff / frequency_0) ** beta
    tau = (frequency / frequency_eff) ** beta
    flux = _kernel.thick_dust_flux(wave, beta, temperature, lambda_eff, kappa)
    scale = mass * 1e26 / megaparsec ** 2  # the mass, the Jy and the distance: what turns the flux into mJy
    formula = kappa_eff * (-np.expm1(-tau)) * 2 * h * frequency ** 3 / c ** 2 / np.expm1(h * frequency / (k * temperature)) * scale
    assert np.allclose(flux, formula, rtol=1e-13)
    # the script of 2023 wrote the opacity as 1 - exp(-tau): the same to a part in 1e11 where tau is smallest here, and the
    # subtraction loses digits -- at tau = 1e-4 the last digit of the product depended on the platform it ran on
    assert np.allclose(1.0 - np.exp(-tau), -np.expm1(-tau), rtol=1e-11, atol=0) and np.all((-np.expm1(-tau)) / tau <= 1.0)
    body = _kernel.blackbody(wave, temperature)
    # thick (the optical depth 400 and 100): the opacity is kappa_eff and the flux goes as the black body
    assert flux[0] / flux[1] == pytest.approx(body[0] / body[1], rel=1e-12)
    # the optical depth 4 and 1: the opacity is kappa_eff (1 - e^-tau)
    assert flux[2] == pytest.approx(kappa_eff * (1.0 - math.exp(-4.0)) * body[2] * scale, rel=1e-13)
    assert flux[3] == pytest.approx(kappa_eff * (1.0 - math.exp(-1.0)) * body[3] * scale, rel=1e-13)
    # thin (the optical depth 0.01 and 0.0001): the flux goes as nu^beta times the black body, to half a per cent
    assert flux[4] / flux[5] == pytest.approx(body[4] / body[5] * 10.0 ** beta, rel=6e-3)
    # at lambda_eff = lambda_0 the opacity beyond is kappa_250, whatever beta
    for other in (1.6, 2.4):
        assert _kernel.thick_dust_flux(np.array([25.0]), other, temperature, 250.0, kappa)[0] == pytest.approx(kappa * _kernel.blackbody(25.0, temperature) * scale, rel=1e-13)
    assert _kernel.thick_dust_flux(wave, beta, np.array([[10.0], [30.0]]), lambda_eff, kappa).shape == (2, wave.size)
    # deep in the tail of Wien, at 10 K: the number itself down to where e^x - 1 overflows, and 0 beyond -- nothing is
    # lost on the way. The number is checked in the logarithm, where no product can underflow.
    tail_wave = np.array([2.0661, 2.04, 2.0])
    x = h * c / (tail_wave * 1e-4) / (k * 10.0)
    assert 670.75 < x[0] < 704.4 < x[1] < 709.78 < x[2]
    tail = _kernel.thick_dust_flux(tail_wave, beta, 10.0, lambda_eff, kappa)
    opacity = kappa * (c / (lambda_eff * 1e-4) / (c / (250.0 * 1e-4))) ** beta * (1.0 - np.exp(-(c / (tail_wave * 1e-4) / (c / (lambda_eff * 1e-4))) ** beta))
    logarithm = np.log(2 * h * (c / (tail_wave * 1e-4)) ** 3 / c ** 2) - x + np.log(opacity * scale)
    assert tail[0] > 0 and tail[1] > 0 and tail[2] == 0 and tail[:2] == pytest.approx(np.exp(logarithm[:2]), rel=1e-12)


def test_the_two_integrals_by_hand():
    wave = np.array([1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    nu = _kernel.C_UM_GHZ / wave
    flat, rising = np.ones(wave.size), np.arange(1.0, 7.0)
    # a constant flux: the trapezoid rule, from the first pair of wavelengths within the band to the last, telescopes to two frequencies
    assert _kernel.trapezoid_in_frequency(wave, flat, [1.0, 16.0]) == pytest.approx(nu[0] - nu[4], rel=1e-15)
    assert _kernel.trapezoid_in_frequency(wave, flat, [1.5, 20.0]) == pytest.approx(nu[1] - nu[4], rel=1e-15)
    # the sum: a wavelength stands for its distance to the next one in frequency, the last for its distance to the one before
    assert _kernel.summed_in_frequency(wave, flat, [2.0, 8.0]) == pytest.approx(nu[1] - nu[3], rel=1e-15)
    assert _kernel.summed_in_frequency(wave, flat, [8.0, 20.0]) == pytest.approx(nu[3] - nu[5], rel=1e-15)
    assert _kernel.summed_in_frequency(wave, flat, [8.0, 1000.0]) == pytest.approx((nu[3] - nu[4]) + (nu[4] - nu[5]) + (nu[4] - nu[5]), rel=1e-15)  # to the end of the vector
    assert _kernel.trapezoid_in_frequency(wave, rising, [1.0, 16.0]) == pytest.approx(sum((rising[n] + rising[n + 1]) / 2 * (nu[n] - nu[n + 1]) for n in range(4)), rel=1e-15)
    assert _kernel.summed_in_frequency(wave, rising, [2.0, 8.0]) == pytest.approx((nu[1] - nu[2]) * 2 + (nu[2] - nu[3]) * 3, rel=1e-15)
    assert _kernel.trapezoid_in_frequency(wave, np.array([flat, rising]), [1.0, 16.0]).shape == (2,)
    assert _kernel.summed_in_frequency(wave, np.array([flat, rising]), [1.0, 16.0]).shape == (2,)


def test_running_mean():
    values = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]
    assert _kernel.running_mean(values, 3).tolist() == pytest.approx([4 / 3, 2.0, 3.0, 4.0, 5.0, 6.0, 20 / 3])
    assert _kernel.running_mean(values, 1).tolist() == values
    assert _kernel.running_mean(values, 7).tolist() == pytest.approx([13 / 7, 17 / 7, 22 / 7, 4.0, 34 / 7, 39 / 7, 43 / 7])  # the end stands in for what is beyond it
    assert _kernel.running_mean(values, 5).tolist() == pytest.approx([np.mean([values[min(max(n + d, 0), 6)] for d in range(-2, 3)]) for n in range(7)])
    for width in (0, 2, 8, -3, 13.0, True):
        with pytest.raises(RecipeError, match='a running mean takes an odd number of points, not'):
            _kernel.running_mean(values, width)


# ---- the kinds on small grids

def test_mbb_dust_on_a_small_grid(tmp_path):
    sets = ['beta=1.5,2.5,1.0', 't_dust=20,40,20', 'wavelength=2,3,0.5', 'kappa_850=2', 'band=8,500']
    recipe, path, of_kind = makelib.prepare('mbb_dust', sets=sets)
    assert of_kind.name == 'mbb_dust' and path.name == 'default.yaml' and recipe.command == 'michi2 makelib mbb_dust' and recipe.overrides == sets
    assert of_kind.template_count(recipe) == '2 slopes by 2 temperatures: 4 templates'
    made = makelib.make(recipe, tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    assert name == 'lib.dust.MBB' and (library.ntpl, library.nchan, library.npar) == (4, 3, 3) and library.npar_values == [2, 2, 1]
    assert library.par_name == ['beta', 'T_dust', 'L_dust'] and library.par_unit == ['', 'K', 'Lsun/Mpc^2'] and library.column_name == ['lambda', 'flux', 'beta', 'T_dust', 'L_dust']
    assert library.x.tolist() == pytest.approx([100.0, 10 ** 2.5, 1000.0], rel=1e-6)  # as the ASCII format prints them, in seven digits
    assert library.params[:, 0].tolist() == [1.5, 2.5, 1.5, 2.5] and library.params[:, 1].tolist() == [20.0, 20.0, 40.0, 40.0]  # the temperature slow, beta fast
    rows = data_rows(tmp_path / 'out' / (name + '.SED'))
    assert len(rows) == 12 and len({len(row) for row in rows}) == 1 and rows[0].split()[2:4] == ['1.5', '20.0'] and rows[3].split()[2:4] == ['2.5', '20.0']
    # the flux is what the kernel gives, to the digit; L_dust is the trapezoid rule over the pairs of wavelengths within 8-500 um: here (100, 316) um alone
    wave = 10.0 ** np.array(recipe.log_wave)
    for t, (beta, temperature) in enumerate([(1.5, 20.0), (2.5, 20.0), (1.5, 40.0), (2.5, 40.0)]):
        flux = _kernel.graybody_flux(wave, beta, temperature, 2.0)
        assert [row.split()[1] for row in rows[t * 3:(t + 1) * 3]] == ['%.6e' % value for value in flux]
        expected = (flux[0] + flux[1]) / 2 * (_kernel.C_UM_GHZ / 100.0 - _kernel.C_UM_GHZ / 10 ** 2.5) / _kernel.MJY_GHZ_PER_LSUN_MPC2
        assert rows[t * 3].split()[4] == '%.6e' % expected
    assert 'TPAR3 = L_dust # the flux integrated over rest-frame 8-500 um with the trapezoid rule on the wavelengths of the library, in Lsun per Mpc^2 for a solar mass of dust per Mpc^2' in library.header_lines
    assert 'TVAR2 = Flux # flux, in unit of mJy per dust mass in solar mass unit and Mpc^2 | (VAR2*Mdust/(dL**2)*(1+z)) makes obs flux in [mJy], dL in [Mpc], Mdust in [Msun].' in library.header_lines
    clean(library, *made['files'])  # nothing wrong as `check` sees it, and every file the same library


def test_fir_thick_dust_on_a_small_grid(tmp_path):
    recipe, path, of_kind = makelib.prepare('fir_thick_dust', sets=['lambda_eff=[100, 200]', 'beta=1.8,2.0', 't_dust=1.0,1.5,0.5', 'wavelength=1,3,1.0', 'kappa_250=5', 'band=10,1000'])
    assert path.name == 'default.yaml' and of_kind.template_count(recipe) == '2 lambda_eff by 2 slopes by 2 temperatures: 8 templates'
    made = makelib.make(recipe, tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    assert name == THICK and (library.ntpl, library.nchan, library.npar) == (8, 3, 5) and library.npar_values == [2, 2, 2, 1, 1]
    assert library.par_name == ['Tdust', 'beta', 'lambda_eff', 'lgLIR', 'Mdust'] and library.par_unit == ['K', '', 'um', 'mJy*GHz', 'Msun']
    assert library.column_unit == ['um', 'mJy', 'K', '', 'um', 'mJy*GHz', 'Msun'] and library.x.tolist() == [10.0, 100.0, 1000.0]
    # the temperature the fastest, then beta, then lambda_eff
    assert library.params[:, 0].tolist() == pytest.approx([10.0, 10 ** 1.5] * 4, abs=1e-3)  # as printed, with three decimals and library.params[:, 1].tolist() == [1.8, 1.8, 2.0, 2.0] * 2
    assert library.params[:, 2].tolist() == [100.0] * 4 + [200.0] * 4 and library.params[:, 4].tolist() == [1.0] * 8
    rows = data_rows(tmp_path / 'out' / (name + '.SED'))
    wave = 10.0 ** np.array(recipe.log_wave)
    nu = _kernel.C_UM_GHZ / wave
    for t, (temperature, beta, lambda_eff) in enumerate([(t, b, l) for l in (100.0, 200.0) for b in (1.8, 2.0) for t in (10.0, 10 ** 1.5)]):
        flux = _kernel.thick_dust_flux(wave, beta, temperature, lambda_eff, 5.0, 250.0)
        assert [row.split()[1] for row in rows[t * 3:(t + 1) * 3]] == ['%.6e' % value for value in flux]
        # lgLIR: the flux at 10 and at 100 um, each for its distance to the next frequency; 1000 um is out of the band
        assert rows[t * 3].split()[5] == '%.3f' % math.log10((nu[0] - nu[1]) * flux[0] + (nu[1] - nu[2]) * flux[1])
    assert 'TPAR5 = Mdust # the mass of dust the flux is for: one solar mass' in library.header_lines
    clean(library, *made['files'])


def test_hfls3_sb_on_a_little_table(tmp_path):
    (tmp_path / 'little.txt').write_text('# wave flux\n1.0 1.0\n2.0 2.0\n3.0 3.0\n4.0 4.0\n5.0 5.0\n6.0 6.0\n7.0 7.0\n')
    given = dict(kind='sed.hfls3_sb', name='little', formats=['ascii', 'fits', 'hdf5'], table='little.txt', smooth=3)
    made = makelib.make(makelib.of(given, '# little\n', tmp_path)[0], tmp_path / 'out', models=tmp_path)
    name, library = made['libraries'][0]
    assert name == 'little' and (library.ntpl, library.nchan, library.npar) == (1, 7, 1) and library.par_name == ['None'] and library.params[:, 0].tolist() == [0.0]
    assert library.header_lines[[n for n, line in enumerate(library.header_lines) if line.startswith('NPAR1')][0]] == 'NPAR1 = 1 # one value, the same for every template'
    # the wavelength times the flux is the square of the wavelength, and then a running mean of 3
    squares = np.arange(1.0, 8.0) ** 2
    # at the ends the first and the last number stand in for what is beyond them, as the macro of 2017 had it
    expected = [np.mean([squares[min(max(n + d, 0), 6)] for d in (-1, 0, 1)]) for n in range(7)]
    assert library.values[0].tolist() == pytest.approx(expected, rel=1e-5) and library.x.tolist() == list(range(1, 8))
    clean(library, *made['files'])
    library = makelib.make(makelib.of(dict(given, smooth=1, formats=['ascii']), '# little\n', tmp_path)[0], tmp_path / 'plain', models=tmp_path)['libraries'][0][1]
    assert library.values[0].tolist() == squares.tolist()
    for other, said in ((dict(table=7), 'table: the file of the template of HFLS-3, not 7'),
                        (dict(smooth=12), 'smooth: the width of the running mean in points, an odd number, not 12'),
                        (dict(smooth=0), 'smooth: the width of the running mean in points, an odd number, not 0')):
        with pytest.raises(RecipeError, match=said):
            makelib.of(dict(given, **other), '# little\n', tmp_path)
    (tmp_path / 'falling.txt').write_text('2.0 1.0\n1.0 1.0\n3.0 1.0\n')
    with pytest.raises(RecipeError, match='table: the wavelengths of falling.txt are to climb from above 0'):
        makelib.make(makelib.of(dict(given, table='falling.txt'), '# little\n', tmp_path)[0], tmp_path / 'no', models=tmp_path)
    with pytest.raises(RecipeError, match='table: there is no file .*nowhere.txt'):
        makelib.make(makelib.of(dict(given, table='nowhere.txt'), '# little\n', tmp_path)[0], tmp_path / 'no', models=tmp_path)


# ---- against the libraries the old scripts made

def test_the_two_edges_of_the_dust_grey_and_thick_that_was_shipped(tmp_path):
    """The first and the last temperature of the first slope at 80 um -- the rows 0 to 999 and 19000 to 19999 of the library of
    2023 --, made with the preset and `--set`: every number printed again the same. The whole library is in the slow test below."""
    made = makelib.make(makelib.prepare('fir_thick_dust', sets=['lambda_eff=80', 'beta=1.6', 't_dust=1.0,2.0,1.0'])[0], tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    head, rows = shipped(THICK + '.SED', rows=20000)
    theirs = np.concatenate([rows[:1000], rows[19000:20000]]).reshape(2, 1000, 7)
    mine = numbers(' '.join(data_rows(tmp_path / 'out' / (name + '.SED')))).reshape(2, 1000, 7)
    assert len(head) == 27 and theirs.shape == mine.shape == (2, 1000, 7)
    for n, form in enumerate(COLUMNS):
        same = np.char.mod(form, mine[:, :, n]) == np.char.mod(form, theirs[:, :, n])
        # but the flux in the cells where the old library overflowed: the slow test below says which they are
        assert (same.all() if n != 1 else np.array_equal(~same, lost_in_the_old_library(theirs[0, :, 0], theirs[:, 0, 2]))), n
    assert library.par_name == ['Tdust', 'beta', 'lambda_eff', 'lgLIR', 'Mdust'] and library.npar_values == [2, 1, 1, 1, 1]


@pytest.mark.slow
def test_the_dust_grey_and_thick_that_was_shipped(tmp_path):
    """The whole library of 2023: every number printed again the same, but 3150 fluxes deep in the tail of Wien (below 4.4e-284 mJy) and five
    at the longest wavelengths. In the tail the old library has 0: its x = h nu / k T is above 670.75, where astropy's BlackBody -- which
    multiplied e^x - 1 by c^2 before dividing by it -- overflowed; the formula divides by c^2 first and has the number itself until e^x - 1
    overflows too, above 709.78. At the longest wavelengths the script wrote its opacity as 1 - exp(-tau), a subtraction that loses digits
    where tau is small (the last digit of these five depended on the platform it ran on); the kernel has -expm1(-tau)."""
    made = makelib.make(makelib.prepare('fir_thick_dust')[0], tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    head, theirs = shipped(THICK + '.SED')
    mine = numbers(' '.join(data_rows(tmp_path / 'out' / (name + '.SED'))))
    assert theirs.shape == mine.shape == (1800000, 7) and (library.ntpl, library.nchan) == (1800, 1000)
    for n, form in enumerate(COLUMNS):
        same = np.char.mod(form, mine[:, n]) == np.char.mod(form, theirs[:, n])
        if n != 1:
            assert same.all(), (n, int((~same).sum()))
        else:
            differing = ~same.reshape(1800, 1000)
            lost = lost_in_the_old_library(theirs[:1000, 0], theirs[::1000, 2])  # every cell where it overflowed differs, and the old library has 0 there
            assert not (lost & ~differing).any() and int(lost.sum()) == 3150 and (theirs[:, 1].reshape(1800, 1000)[lost] == 0).all()
            # every other number the old library has is here again, but five at the longest wavelengths, by one in the last digit:
            # 1 - exp(-tau) there against -expm1(-tau) here
            rest = differing & ~lost
            assert 0 < int(rest.sum()) <= 10 and (np.tile(theirs[:1000, 0], (1800, 1))[rest] > 1e4).all()
            assert np.allclose(mine[:, 1].reshape(1800, 1000)[rest], theirs[:, 1].reshape(1800, 1000)[rest], rtol=2e-6)
            assert mine[:, 1].reshape(1800, 1000)[lost].max() < 4.4e-284 and (theirs[:, 1].reshape(1800, 1000) == 0).sum() == 23580


def test_mbb_dust_is_the_library_of_2019(tmp_path):
    reference = make_libs_or_skip('make_lib_SED/02_Make_Lib_SED/ModifiedBlackbody/lib.dust.MBB.SED') / 'make_lib_SED/02_Make_Lib_SED/ModifiedBlackbody/lib.dust.MBB.SED'
    made = makelib.make(makelib.prepare('mbb_dust')[0], tmp_path / 'out', models=None)
    name, library = made['libraries'][0]
    theirs = [line.split() for line in reference.read_text().splitlines() if line.strip() and not line.startswith('#')]
    mine = [row.split() for row in data_rows(tmp_path / 'out' / (name + '.SED'))]
    assert len(mine) == len(theirs) == 458712 and mine == theirs  # lambda, flux, beta, T_dust and L_dust: every number to the digit


def test_hfls3_sb_is_the_library_of_2017(tmp_path, third_party_data):
    reference = make_libs_or_skip('make_lib_SED/02_Make_Lib_SED/HFLS-3_SB_Template/lib.HFLS-3_SB.SED') / 'make_lib_SED/02_Make_Lib_SED/HFLS-3_SB_Template/lib.HFLS-3_SB.SED'
    models = models_or_skip()
    made = makelib.make(makelib.prepare('hfls3_sb')[0], tmp_path / 'out', models=models)
    name, library = made['libraries'][0]
    assert name == 'lib.HFLS-3_SB' and (library.ntpl, library.nchan, library.npar) == (1, 1985, 1) and library.par_name == ['None']
    theirs = [line.split() for line in reference.read_text().splitlines() if line.strip() and not line.startswith('#')]
    mine = [row.split() for row in data_rows(tmp_path / 'out' / (name + '.SED'))]
    assert [token[1:] for token in mine] == [token[1:] for token in theirs]  # the flux, to the digit, and the 0 of the parameter
    assert np.allclose([float(token[0]) for token in mine], [float(token[0]) for token in theirs], rtol=6e-6)  # the wavelengths: one digit more than in 2017
    assert 'TVAR2 = Flux # flux, in unit of mJy, for the galaxy HFLS-3 (z=6.3369) (Riechers et al. 2013Natur.496..329R)' in library.header_lines
    clean(library, *made['files'])


def test_what_the_two_kinds_that_compute_make_is_kept(tmp_path):
    """mbb_dust and fir_thick_dust read nothing: what their presets make is compared with tests/baseline here, where CI runs too
    (the slow test of every preset is skipped where there are no third-party data)."""
    kept = json.loads(KEPT.read_text())['libraries']
    for kind, preset, _, _ in makelib.presets():
        if kind in ('mbb_dust', 'fir_thick_dust'):
            recipe, _, _ = makelib.prepare(kind, preset)
            recipe.formats = ['ascii']
            files = makelib.make(recipe, tmp_path / (kind + '_' + preset), models=None)['files']
            assert {Path(file).name: digest(file) for file in files} == kept['%s/%s' % (kind, preset)], (kind, preset)


# ---- the command line

def test_the_command_line(tmp_path, capsys, monkeypatch):
    monkeypatch.setenv('COLUMNS', '200')
    assert main(['makelib', 'mbb_dust', '--out', str(tmp_path / 'out'), '--formats', 'fits', '--set', 'beta=1.8,2.0,0.2', '--set', 'name=two']) == 0
    library = lib.read_library(str(tmp_path / 'out' / 'two.fits'))
    assert library.ntpl == 92 and library.params[:, 0].tolist() == [1.8, 2.0] * 46
    assert library.header_lines[1].endswith('`michi2 makelib mbb_dust`, recipe two (modified blackbodies, kappa_850 = 1.5 cm^2 g^-1)')
    assert 'SET = beta=1.8,2.0,0.2' in library.header_lines and 'SET = name=two' in library.header_lines
    assert main(['makelib', 'fir_thick_dust', '--preset', 'lambda_eff_100um', '--out', str(tmp_path / 'thick'), '--formats', 'hdf5']) == 0
    assert lib.read_library(str(tmp_path / 'thick' / (THICK + '.lambda_eff.100um.h5'))).ntpl == 60
    assert main(['makelib', 'fir_thick_dust', '--preset', 'nowhere', '--out', str(tmp_path / 'no')]) == 1
    assert "fir_thick_dust has no preset 'nowhere': default, lambda_eff_100um, lambda_eff_80_100_120um, lambda_eff_80_100_300um" in capsys.readouterr().err
    assert main(['makelib', 'mbb_dust', '--set', 'band=8', '--out', str(tmp_path / 'no')]) == 1
    assert 'band: the two wavelengths of L_dust in um, not [8]' in capsys.readouterr().err
    assert main(['makelib', 'hfls3_sb', '--out', str(tmp_path / 'no'), '--formats', 'ascii']) == 1  # no directory of the models here: the table is not read
    assert 'there is no directory of the models' in capsys.readouterr().err
    for kind, said in (('mbb_dust', 'the third-party data it reads: nothing'), ('hfls3_sb', 'the third-party data it reads: hfls3: NOT there'),
                       ('fir_thick_dust', 'presets: default (the one made when none is said), lambda_eff_100um, lambda_eff_80_100_120um, lambda_eff_80_100_300um')):
        assert main(['makelib', 'list', kind]) == 0 and said in capsys.readouterr().out, kind
