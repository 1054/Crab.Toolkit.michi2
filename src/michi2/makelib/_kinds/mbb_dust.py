"""The kind of library mbb_dust: modified blackbodies -- the emission of dust as B_nu(T) times (nu / nu_850)^beta -- on a
grid of the slope beta and of the temperature."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _listing, _number, _repeated, _tiled
from .._expression import RecipeError
from .._kernel import MJY_GHZ_PER_LSUN_MPC2, graybody_flux, trapezoid_in_frequency
from .._kind import Kind, Setting
from .._lvg import _axis


class MbbDust(Recipe):
    """Modified blackbodies in mJy per solar mass of dust per Mpc^2, for a mass-opacity of `kappa_850` cm^2 g^-1 at 850 um:
    B_nu(T_dust) times (nu / nu_850)^beta (`_kernel.graybody_flux`). `beta`, `t_dust` and `wavelength` are the values on the
    grid, the last in log10 of the wavelength in um. The temperature is the slower parameter of the grid and beta the
    faster, as in the library of 2019. L_dust is the flux integrated over `band` with the trapezoid rule, in Lsun per
    Mpc^2 for a solar mass of dust per Mpc^2."""

    kind = 'mbb_dust'
    KEYS = COMMON + ('beta', 't_dust', 'wavelength', 'kappa_850', 'band')
    FLUX_NOTE = 'flux, in unit of mJy per dust mass in solar mass unit and Mpc^2 | (VAR2*Mdust/(dL**2)*(1+z)) makes obs flux in [mJy], dL in [Mpc], Mdust in [Msun].'

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.beta = _axis(given.get('beta', {'first': 1.5, 'last': 3.2, 'step': 0.1}), 'beta')
        self.t_dust = _axis(given.get('t_dust', {'first': 10.0, 'last': 100.0, 'step': 2.0}), 't_dust')
        if self.t_dust[0] <= 0:
            raise RecipeError('t_dust: temperatures above 0, not %g K' % self.t_dust[0])
        self.log_wave = _axis(given.get('wavelength', {'first': 'log10(3.0)', 'last': 6.01, 'step': 0.01}), 'wavelength')
        self.kappa_850 = _number(given.get('kappa_850', 1.5), 'kappa_850', positive=True)
        band = _listing(given.get('band', [8.0, 1000.0]), 'band')
        if len(band) != 2:
            raise RecipeError('band: the two wavelengths of L_dust in um, not %r' % (band,))
        self.band = [_number(value, 'band', positive=True) for value in band]
        if not self.band[0] < self.band[1]:
            raise RecipeError('band: from a shorter wavelength to a longer one, not %r' % (self.band,))

    def build(self):
        wave = 10.0 ** np.array(self.log_wave)
        flux = np.array([graybody_flux(wave, beta, temperature, self.kappa_850) for temperature in self.t_dust for beta in self.beta])
        l_dust = trapezoid_in_frequency(wave, flux, self.band) / MJY_GHZ_PER_LSUN_MPC2
        parameters = [
            (Parameter('beta', note='the slope of the opacity, the flux proportional to (nu / nu_850)^beta', count=len(self.beta), format='%5.1f'),
             _tiled(self.beta, len(self.t_dust))),
            (Parameter('T_dust', 'K', 'the temperature of the dust', count=len(self.t_dust), format='%6.1f'), _repeated(self.t_dust, len(self.beta))),
            (Parameter('L_dust', 'Lsun/Mpc^2', 'the flux integrated over rest-frame %g-%g um with the trapezoid rule on the wavelengths of the library, in Lsun '
                                             'per Mpc^2 for a solar mass of dust per Mpc^2' % tuple(self.band), format='%13.6e'), l_dust),
        ]
        return [self.one(wave, flux, parameters, 'mJy', self.FLUX_NOTE, 'modified blackbodies, kappa_850 = %g cm^2 g^-1' % self.kappa_850)]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('mbb_dust', 'Modified blackbodies: the emission of dust as B_nu(T) (nu / nu_850)^beta, on a grid of the slope beta and of the '
            'temperature, in mJy per solar mass of dust per Mpc^2', MbbDust, (), [
    Setting('beta', 'the slope of the opacity, the flux proportional to (nu / nu_850)^beta: the values of it on the grid',
            default={'first': 1.5, 'last': 3.2, 'step': 0.1}),
    Setting('t_dust', 'the temperature of the dust: the values of it on the grid', 'K', default={'first': 10.0, 'last': 100.0, 'step': 2.0}),
    Setting('wavelength', 'log10 of the wavelength in um: the values of it on the grid',
            default={'first': 'log10(3.0)', 'last': 6.01, 'step': 0.01}),
    Setting('kappa_850', 'the mass-opacity of the dust at 850 um', 'cm^2/g', form='one', default=1.5),
    Setting('band', 'the band of L_dust: its two wavelengths in um', 'um', form='list', default=[8.0, 1000.0]),
], default='default', count=lambda recipe: '%d slopes by %d temperatures: %d templates' % (len(recipe.beta), len(recipe.t_dust), len(recipe.beta) * len(recipe.t_dust)))
