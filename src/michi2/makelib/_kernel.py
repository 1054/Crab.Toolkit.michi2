"""What the old scripts computed, and nothing else: the law of Calzetti, the integral of calc_ltir, the flux of a
model of Draine and Li, the luminosity distance of calc_lumdist, a black body and the emission of dust grey and thin
or grey and thick, and the constants they go with. Nothing here reads a file or a recipe; the kinds of library
(`_kinds/`) call these from what the readers (`_readers.py`) give them.
"""

import math

import numpy as np
from scipy.interpolate import CubicSpline

from ._expression import RecipeError

C_UM_GHZ = 2.99792458e5  # the speed of light in um GHz
C_MS = 2.99792458e8  # and in m/s
FLOOR = 1e-30  # the old scripts made no flux smaller than this
MJY_GHZ_PER_LSUN_MPC2 = 40.31970  # of the SuperMongo macro calc_ltir: the mJy GHz per Mpc^2 that are one Lsun per Mpc^2
LUMDIST = 'calc_lumdist'  # what a recipe may say instead of a distance in Mpc: the table below
M_SUN = 1.98892e9  # the solar mass in 1e-24 g
M_H = 1.67262158  # the mass of the hydrogen atom in 1e-24 g
MPC2 = 9.52140  # one Mpc^2 in 1e48 cm^2

# What astropy gave the old scripts that were written in Python; written out here, that a library does not change with
# the version of astropy. Two libraries, two sets: the modified blackbodies of 2019 were made with astropy 2 to 3, the
# dust grey and thick of 2023 with astropy 5. Between the two the constant of gravitation went from CODATA 2014 to
# CODATA 2018, and with it the solar mass astropy made of the nominal GM_sun: the second is the smaller by 3.3e-5.
C_CMS = 2.99792458e10  # the speed of light in cm/s
AU_M = 1.49597870700e11  # the astronomical unit in m
NOMINAL_GM_SUN = 1.3271244e20  # the nominal solar mass parameter in m^3 s^-2 (IAU 2015)
G_2014, G_2018 = 6.67408e-11, 6.67430e-11  # the constant of gravitation in m^3 kg^-1 s^-2, CODATA 2014 and CODATA 2018
H_2014, K_B_2014 = 6.626070040e-27, 1.38064852e-16  # the Planck constant in erg s and the Boltzmann constant in erg K^-1, CODATA 2014
H_2018, K_B_2018 = 6.62607015e-27, 1.380649e-16  # and CODATA 2018
M_SUN_2019 = NOMINAL_GM_SUN / G_2014 * 1e3  # the solar mass in g, as astropy 2 to 3 had it: GM_sun over G of CODATA 2014, in kg first (1.98847541533e33)
M_SUN_2023 = NOMINAL_GM_SUN / G_2018 * 1e3  # as astropy 4 and later have it: GM_sun over G of CODATA 2018, in kg first (1.9884098707e33)
MPC_2019 = AU_M / math.tan(math.radians(1.0 / 3600.0)) * 1e8  # the megaparsec in cm, as astropy 2 to 3 had it: the au over tan of one second of arc
MPC_2023 = AU_M / math.radians(1.0 / 3600.0) * 1e8  # as astropy 4 and later have it: the au over a second of arc in radians


def blackbody(wave_um, temperature, h=H_2018, k_b=K_B_2018):
    """The spectral radiance of a black body per Hz and per sr, B_nu = 2 h nu^3 / c^2 / (exp(h nu / k_B T) - 1), in
    erg s^-1 cm^-2 Hz^-1 sr^-1 -- per steradian, no pi in it --, as astropy's blackbody_nu and BlackBody gave it; 0 where
    the exponential has grown past what a double can hold. The temperature may be one number or a column."""
    frequency = C_CMS / (np.asarray(wave_um, dtype=float) * 1e-4)
    with np.errstate(over='ignore'):
        return 2 * h * frequency ** 3 / C_CMS ** 2 / np.expm1(h * frequency / (k_b * temperature))


def graybody_flux(wave_um, beta, temperature, kappa_850=1.5):
    """The flux of a modified blackbody in mJy per solar mass of dust per Mpc^2: B_nu(T) times the mass-opacity
    kappa_850 (nu / nu_850)^beta in cm^2 g^-1, for a solar mass of dust a megaparsec away. As the script that made
    lib.dust.MBB.SED in 2019 computed it, with what astropy 2 to 3 gave: h and k_B of CODATA 2014, the solar mass and
    the megaparsec of 2019 above. The mass, the opacity, the 1e26 of the Jy and the square of the distance are one factor,
    that nothing underflows on the way: the flux is 0 only where e^x - 1 overflows, x = h nu / k_B T above 709.78.
    `beta` and `temperature` are numbers."""
    wave = np.asarray(wave_um, dtype=float)
    nu = C_UM_GHZ / wave
    return blackbody(wave, temperature, H_2014, K_B_2014) * (M_SUN_2019 * kappa_850 * np.power(nu / (C_UM_GHZ / 850.0), beta) * 1e26 / MPC_2019 ** 2)


def thick_dust_flux(wave_um, beta, temperature, lambda_eff, kappa_250=6.0, lambda_0=250.0):
    """The flux in mJy per solar mass of dust per Mpc^2 of dust that is grey and thick in the far-infrared: B_nu(T) times
    an opacity kappa = kappa_eff (1 - exp(-(nu / nu_eff)^beta)), which grows as (nu / nu_eff)^beta up to the wavelength
    `lambda_eff` where the optical depth is one and stays at kappa_eff = kappa_250 (nu_eff / nu_0)^beta beyond -- for a
    solar mass of dust a megaparsec away. As the script that made the library of 2023 computed it, with what astropy 5
    gave: h and k_B of CODATA 2018, the solar mass and the megaparsec of 2023 above. The mass, the 1e26 of the Jy and the
    square of the distance are one factor, as the turning of the units of astropy made them: nothing underflows on the way,
    and the flux is 0 only where e^x - 1 overflows, x = h nu / k_B T above 709.78. (The library of 2023 has 0 from x =
    670.75 on: its BlackBody multiplied e^x - 1 by c^2 before dividing by it.) The opacity is 1 - e^-tau as -expm1(-tau):
    the script wrote 1 - exp(-tau), a subtraction that loses digits where tau is small, so that the last digit of a few of
    its numbers depended on the platform it ran on; five of them, at the longest wavelengths, differ from ours by one.
    `beta`, `lambda_eff` and `lambda_0` are numbers; `temperature` may be one number or a column."""
    wave = np.asarray(wave_um, dtype=float)
    frequency = C_CMS / (wave * 1e-4)
    frequency_eff, frequency_0 = C_CMS / (lambda_eff * 1e-4), C_CMS / (lambda_0 * 1e-4)
    kappa = kappa_250 * (frequency_eff / frequency_0) ** beta * (-np.expm1(-(frequency / frequency_eff) ** beta))
    return blackbody(wave, temperature) * kappa * (M_SUN_2023 * 1e26 / MPC_2023 ** 2)


def trapezoid_in_frequency(wave_um, flux_mjy, band):
    """The flux in mJy integrated over frequency with the trapezoid rule, from the first pair of neighbouring wavelengths
    that lie both within `band` to the last, in mJy GHz -- as the script of 2019 integrated L_dust of the modified
    blackbodies. `flux_mjy` is (nchan,) or (ntpl, nchan)."""
    wave, flux = np.asarray(wave_um, dtype=float), np.asarray(flux_mjy, dtype=float)
    frequency = C_UM_GHZ / wave
    within = (wave[:-1] >= band[0]) & (wave[1:] <= band[1])
    steps = np.abs(frequency[1:] - frequency[:-1])
    return np.sum(((flux[..., 1:] + flux[..., :-1]) / 2.0)[..., within] * steps[within], axis=-1)


def summed_in_frequency(wave_um, flux_mjy, band):
    """The sum of delta-nu S_nu over the wavelengths from `band`[0] up to `band`[1] -- the first in, the last out --, in
    mJy GHz: each wavelength stands for its distance to the next one in frequency, the last for its distance to the one
    before. As the script of 2023 integrated lgLIR of the dust grey and thick. `flux_mjy` is (nchan,) or (ntpl, nchan)."""
    wave, flux = np.asarray(wave_um, dtype=float), np.asarray(flux_mjy, dtype=float)
    frequency = C_UM_GHZ / wave
    steps = np.abs(np.concatenate([np.diff(frequency), [frequency[-2] - frequency[-1]]]))
    within = (wave >= band[0]) & (wave < band[1])
    return np.sum(steps[within] * flux[..., within], axis=-1)


def running_mean(values, width):
    """Each number of `values` made the mean of it and its neighbours, `width` of them in all -- an odd number, so that the one
    in the middle stays where it is --; where the vector ends, its first or its last number stands in for those beyond. This is
    what the macro of the HFLS-3 template did: six copies of the first and of the last number about the vector, a smooth of 13,
    and the copies cut off again."""
    if isinstance(width, bool) or not isinstance(width, (int, np.integer)) or width < 1 or width % 2 == 0:
        raise RecipeError('a running mean takes an odd number of points, not %r' % (width,))
    values = np.asarray(values, dtype=float)
    half = width // 2
    padded = np.concatenate([np.repeat(values[:1], half), values, np.repeat(values[-1:], half)])
    return np.lib.stride_tricks.sliding_window_view(padded, width).mean(axis=1)


def calzetti(wave_um):
    """k(lambda) of the attenuation law of Calzetti et al. (2000) with R_V = 4.05, as the SuperMongo macros wrote it:
    one polynomial below 0.63 um, the other from 0.63 um to 1 cm, nothing beyond, and never below 0."""
    wave = np.asarray(wave_um, dtype=float)
    if np.any(wave <= 0):
        raise RecipeError('calzetti: the wavelengths must be above 0')
    k = np.zeros_like(wave)
    ultraviolet = wave < 0.63
    k[ultraviolet] = 2.659 * (-2.156 + 1.509 / wave[ultraviolet] - 0.198 / wave[ultraviolet] ** 2 + 0.011 / wave[ultraviolet] ** 3) + 4.05
    optical = (wave >= 0.63) & (wave <= 1e4)
    k[optical] = 2.659 * (-1.857 + 1.040 / wave[optical]) + 4.05
    return np.where(k < 0.0, 0.0, k)


def attenuate(flux_nu, wave_um, ebv):
    """A spectrum in Lsun/Hz dimmed by E(B-V) = `ebv` with the law of Calzetti et al. (2000), as the SuperMongo macros
    did it: turned into Lsun per m, multiplied by 10^(-0.4 E(B-V) k), turned back, and no less than 1e-30."""
    wave = np.asarray(wave_um, dtype=float)
    flux_lambda = np.asarray(flux_nu, dtype=float) / (wave / 1e6) ** 2 * C_MS
    dimmed = flux_lambda * 10.0 ** (-0.4 * (ebv * calzetti(wave)))
    out = dimmed * (wave / 1e6) ** 2 / C_MS
    return np.where(out < FLOOR, FLOOR, out)


def integrated(wave_um, flux_mjy, band, step):
    """What the SuperMongo macro calc_ltir (astroSfig.sm) gave for a flux in mJy at z = 0: the integral of the flux
    over frequency, from one end of `band` to the other (in um), in Lsun per Mpc^2. Nu f_nu is put on a grid of
    wavelengths equally spaced in log10(nu), of a step `step` in log10(nu), that starts at the short end of the band
    and takes as many points as fit in the band; the interpolation is a natural cubic spline in wavelength, going straight
    on beyond the ends of the spectrum with the slope it has there. The integral is the sum over the grid -- each point
    standing for a whole step --, times step x ln(10), the flux in mJy GHz per Mpc^2, divided by 40.31970."""
    wave, flux = np.asarray(wave_um, dtype=float), np.asarray(flux_mjy, dtype=float)
    if wave.ndim != 1 or wave.shape != flux.shape or wave.size < 3:
        raise RecipeError('integrated: as many wavelengths as fluxes, and at least three of them')
    if np.any(np.diff(wave) <= 0):
        order = np.argsort(wave, kind='stable')
        wave, flux = wave[order], flux[order]
    w1, w2 = float(band[0]), float(band[1])
    if not 0 < w1 < w2:
        raise RecipeError('integrated: the band goes from a shorter wavelength to a longer one, not %r' % ([w1, w2],))
    if not step > 0:
        raise RecipeError('integrated: the step is above 0, not %r' % step)
    vfv = flux * C_UM_GHZ / wave
    high, low = np.log10(C_UM_GHZ / w1), np.log10(C_UM_GHZ / w2)
    count = int(math.floor((high - low) / step + 1e-9)) + 1
    grid = C_UM_GHZ / 10.0 ** (high - step * np.arange(count))
    spline = CubicSpline(wave, vfv, bc_type='natural', extrapolate=False)
    slope = spline.derivative()
    values = spline(np.clip(grid, wave[0], wave[-1]))
    for beyond, end in ((grid < wave[0], 0), (grid > wave[-1], -1)):
        if beyond.any():
            values[beyond] = vfv[end] + slope(wave[end]) * (grid[beyond] - wave[end])
    return float(np.sum(values) * step / math.log10(math.e) / MJY_GHZ_PER_LSUN_MPC2)


def dl07_flux(wave_um, vfv, dust_to_gas):
    """The emission of Draine & Li (2007) per H nucleon turned into mJy per solar mass of dust per Mpc^2, as the
    SuperMongo macros did it (Magdis et al. 2012, eq. 2): `vfv` is nu dP/dnu in erg/s/H, `dust_to_gas` the dust-to-gas
    ratio of the model."""
    wave = np.asarray(wave_um, dtype=float)
    fv = (np.asarray(vfv, dtype=float) * 1e23 / C_MS * wave * 1e-6) * 1e3
    return fv * (M_SUN / M_H / float(dust_to_gas)) / (4.0 * math.pi * MPC2)



_TABLE = (0.00000, 1215.03, 2745.16, 4510.80, 6452.30, 8527.46, 10706.9, 12970.0, 15301.8, 17691.5, 20130.7, 22613.1,
          25133.5, 27687.9, 30272.8, 32885.3, 35523.2, 38184.2, 40866.7, 43569.1, 46289.9, 49028.1, 51782.5, 54552.0,
          57336.0, 60133.5, 62943.8, 65766.3, 68600.4, 71445.5, 74301.2, 77166.8, 80042.1, 82926.6, 85819.9, 88721.7,
          91631.6, 94549.3, 97474.6, 100407.0, 103347.0)


def lumdist(redshift):
    """The luminosity distance [Mpc] as the SuperMongo macro calc_lumdist (astroSfig.sm) gave it: a cubic spline
    through a table of 41 values, at z = 0.00 to 10.00 by 0.25. The recipes of make.libs took it for z above 0.0025.
    Which cosmology the table was computed with is not written there; above z = 1 it is within a few per cent of a
    flat universe with H0 = 70 and Omega_m = 0.3."""
    x = [0.25 * i for i in range(len(_TABLE))]
    if not x[0] <= redshift <= x[-1]:
        raise RecipeError('distance_mpc: %s has no redshift %.4g (it goes from %g to %g): give the distance in Mpc'
                          % (LUMDIST, redshift, x[0], x[-1]))
    h = [x[i + 1] - x[i] for i in range(len(x) - 1)]
    count = len(x) - 2  # the second derivatives of the points within; zero at both ends
    lower, diagonal, upper, right = [0.0] * count, [0.0] * count, [0.0] * count, [0.0] * count
    for k in range(count):
        i = k + 1
        lower[k] = h[i - 1] if k > 0 else 0.0
        diagonal[k] = 2.0 * (h[i - 1] + h[i])
        upper[k] = h[i] if k < count - 1 else 0.0
        right[k] = 6.0 * ((_TABLE[i + 1] - _TABLE[i]) / h[i] - (_TABLE[i] - _TABLE[i - 1]) / h[i - 1])
    for k in range(1, count):  # the three diagonals made two
        factor = lower[k] / diagonal[k - 1]
        diagonal[k] -= factor * upper[k - 1]
        right[k] -= factor * right[k - 1]
    inner = [0.0] * count
    inner[count - 1] = right[count - 1] / diagonal[count - 1]
    for k in range(count - 2, -1, -1):
        inner[k] = (right[k] - upper[k] * inner[k + 1]) / diagonal[k]
    second = [0.0] + inner + [0.0]
    for i in range(len(x) - 1):
        if x[i] <= redshift <= x[i + 1]:
            a, b = (x[i + 1] - redshift) / h[i], (redshift - x[i]) / h[i]
            return a * _TABLE[i] + b * _TABLE[i + 1] + ((a ** 3 - a) * second[i] + (b ** 3 - b) * second[i + 1]) * h[i] ** 2 / 6.0
    raise RecipeError('distance_mpc: %s cannot be evaluated at z = %g' % (LUMDIST, redshift))


# ---- reading a recipe
