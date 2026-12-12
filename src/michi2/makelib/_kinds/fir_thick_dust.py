"""The kind of library fir_thick_dust: the emission of dust that is grey and thick in the far-infrared -- B_nu(T) times an
opacity that grows as (nu / nu_eff)^beta up to the wavelength lambda_eff where the optical depth is one and stays there
-- on a grid of lambda_eff, beta and the temperature."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _listing, _number, _repeated, _tiled
from .._expression import RecipeError
from .._kernel import summed_in_frequency, thick_dust_flux
from .._kind import Kind, Setting
from .._lvg import _axis


class FirThickDust(Recipe):
    """Dust grey and thick in mJy per solar mass of dust per Mpc^2 (`_kernel.thick_dust_flux`): `kappa_250` is the
    mass-opacity in cm^2 g^-1 at `lambda_0`, 250 um. `lambda_eff`, `beta` and `t_dust` are the values on the grid, the
    temperature in log10 of K; `wavelength` is the grid in log10 of the wavelength in um. The temperature is the fastest
    parameter of the grid, then beta, then lambda_eff, as in the library of 2023. lgLIR is the log10 of the flux summed
    over `band` in mJy GHz per Mpc^2 for a solar mass of dust per Mpc^2; Mdust is the mass the flux is made for, one
    solar mass."""

    kind = 'fir_thick_dust'
    KEYS = COMMON + ('lambda_eff', 'beta', 't_dust', 'wavelength', 'kappa_250', 'lambda_0', 'band')
    FLUX_NOTE = 'flux, in unit of mJy per dust mass in solar mass unit and Mpc^2 | (VAR2*Mdust/(dL**2)*(1+z)) makes obs flux in [mJy], dL in [Mpc], Mdust in [Msun].'

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.lambda_eff = _axis(given.get('lambda_eff', {'first': 80.0, 'last': 200.0, 'step': '120.0/9.0'}), 'lambda_eff')
        if self.lambda_eff[0] <= 0:
            raise RecipeError('lambda_eff: wavelengths above 0, not %g um' % self.lambda_eff[0])
        self.beta = _axis(given.get('beta', {'first': 1.6, 'last': 2.4, 'step': 0.1}), 'beta')
        self.log_t_dust = _axis(given.get('t_dust', {'first': 1.0, 'last': 2.0, 'step': '1.0/19.0'}), 't_dust')
        self.log_wave = _axis(given.get('wavelength', {'first': 0.0, 'last': 'log10(5e4)', 'step': 'log10(5e4)/999'}), 'wavelength')
        self.kappa_250 = _number(given.get('kappa_250', 6.0), 'kappa_250', positive=True)
        self.lambda_0 = _number(given.get('lambda_0', 250.0), 'lambda_0', positive=True)
        band = _listing(given.get('band', [8.0, 1000.0]), 'band')
        if len(band) != 2:
            raise RecipeError('band: the two wavelengths of lgLIR in um, not %r' % (band,))
        self.band = [_number(value, 'band', positive=True) for value in band]
        if not self.band[0] < self.band[1]:
            raise RecipeError('band: from a shorter wavelength to a longer one, not %r' % (self.band,))

    def build(self):
        wave = 10.0 ** np.array(self.log_wave)
        temperatures = 10.0 ** np.array(self.log_t_dust)
        flux, lg_lir = [], []
        for lambda_eff in self.lambda_eff:  # the temperature the fastest, then beta, then lambda_eff, as the library of 2023
            for beta in self.beta:
                made = thick_dust_flux(wave, beta, temperatures[:, None], lambda_eff, self.kappa_250, self.lambda_0)
                flux.append(made)
                lg_lir.append(np.log10(summed_in_frequency(wave, made, self.band)))
        flux, lg_lir = np.concatenate(flux), np.concatenate(lg_lir)
        n_temperature, n_beta = len(temperatures), len(self.beta)
        parameters = [
            (Parameter('Tdust', 'K', 'the temperature of the dust', count=n_temperature, format='%11.3f'), _tiled(temperatures, len(self.lambda_eff) * n_beta)),
            (Parameter('beta', note='the slope of the opacity, kappa proportional to nu^beta below lambda_eff', count=n_beta, format='%11.3f'),
             _repeated(_tiled(self.beta, len(self.lambda_eff)), n_temperature)),
            (Parameter('lambda_eff', 'um', 'the wavelength where the optical depth of the dust is one; kappa_eff = kappa_250 (nu_eff / nu_0)^beta',
                       count=len(self.lambda_eff), format='%11.3f'), _repeated(self.lambda_eff, n_beta * n_temperature)),
            (Parameter('lgLIR', 'mJy*GHz', 'log10 of the flux integrated over rest-frame %g-%g um, in mJy GHz per Mpc^2 for a solar mass of dust per Mpc^2 '
                                            '(divided by 40.31970: Lsun per Mpc^2)' % tuple(self.band), format='%11.3f'), lg_lir),
            (Parameter('Mdust', 'Msun', 'the mass of dust the flux is for: one solar mass', format='%11.3f'), np.full(lg_lir.size, 1.0)),
        ]
        return [self.one(wave, flux, parameters, 'mJy', self.FLUX_NOTE, 'dust grey and thick in the far-infrared, kappa_250 = %g cm^2 g^-1' % self.kappa_250,
                         flux_format='%14.6e', space=' ')]


def _count(recipe):
    return '%d lambda_eff by %d slopes by %d temperatures: %d templates' % (len(recipe.lambda_eff), len(recipe.beta), len(recipe.log_t_dust),
                                                                              len(recipe.lambda_eff) * len(recipe.beta) * len(recipe.log_t_dust))


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

# the grids of the preset that was shipped: 10 wavelengths lambda_eff from 80 to 200 um, 9 slopes from 1.6 to 2.4, and 20
# temperatures from 10 to 100 K equally spaced in log10 -- a line of equally spaced points has for its step the distance
# over the number of its intervals
LAMBDA_EFF = {'first': 80.0, 'last': 200.0, 'step': '120.0/9.0'}
BETA = {'first': 1.6, 'last': 2.4, 'step': 0.1}
T_DUST = {'first': 1.0, 'last': 2.0, 'step': '1.0/19.0'}
WAVELENGTH = {'first': 0.0, 'last': 'log10(5e4)', 'step': 'log10(5e4)/999'}

KIND = Kind('fir_thick_dust', 'Dust grey and thick in the far-infrared: B_nu(T) times an opacity that grows as (nu / nu_eff)^beta up to the '
            'wavelength lambda_eff where the optical depth is one and stays there, on a grid of lambda_eff, beta and the temperature, in mJy '
            'per solar mass of dust per Mpc^2', FirThickDust, (), [
    Setting('lambda_eff', 'the wavelength in um where the optical depth of the dust is one: the values of it on the grid', 'um', default=LAMBDA_EFF),
    Setting('beta', 'the slope of the opacity below lambda_eff: the values of it on the grid', default=BETA),
    Setting('t_dust', 'log10 of the temperature of the dust in K: the values of it on the grid', default=T_DUST),
    Setting('wavelength', 'log10 of the wavelength in um: the values of it on the grid', default=WAVELENGTH),
    Setting('kappa_250', 'the mass-opacity of the dust at lambda_0', 'cm^2/g', form='one', default=6.0),
    Setting('lambda_0', 'the wavelength in um kappa_250 is given at', 'um', form='one', default=250.0),
    Setting('band', 'the band of lgLIR: its two wavelengths in um', 'um', form='list', default=[8.0, 1000.0]),
], default='default', count=_count)
