"""The kind of library radio_powerlaw: power laws of the radio continuum, the slope on a grid or one."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number
from .._kind import Kind, Setting
from .._lvg import _axis

class RadioPowerlaw(Recipe):
    """Power laws of the radio continuum, (lambda / normalised_at)^slope, in mJy, 1 mJy at the wavelength they are
    normalised to; the wavelengths are a grid in log10 of the wavelength in um."""

    kind = 'radio_powerlaw'
    KEYS = COMMON + ('slopes', 'wavelength', 'normalised_at')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.slopes = _axis(given.get('slopes', {'first': 0.0, 'last': 1.0, 'step': 0.2}), 'slopes')
        self.log_wave = _axis(given.get('wavelength', {'first': 1.5, 'last': 6.5, 'step': 0.05}), 'wavelength')
        self.normalised_at = _number(given.get('normalised_at', 2e5), 'normalised_at', positive=True)

    def build(self):
        wave = 10.0 ** np.array(self.log_wave)
        flux = np.array([(wave / self.normalised_at) ** slope for slope in self.slopes])
        parameters = [(Parameter('POWER_INDEX', note='the slope of the power law', count=len(self.slopes), format='%15.1f'), np.array(self.slopes))]
        note = 'flux, in unit of mJy, normalized to f20cm=1mJy' if self.normalised_at == 2e5 else 'flux, in unit of mJy, normalized to %g um=1mJy' % self.normalised_at
        return [self.one(wave, flux, parameters, 'mJy', note, 'power laws of the radio continuum')]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('radio_powerlaw', 'Power laws of the radio continuum, 1 mJy at the wavelength they are normalised to, on a grid of wavelengths in '
            'log10', RadioPowerlaw, (), [
    Setting('slopes', 'the slope of the power law, the flux proportional to (lambda / normalised_at)^slope: the values of it on the grid',
            default={'first': 0.0, 'last': 1.0, 'step': 0.2}),
    Setting('wavelength', 'log10 of the wavelength in um: the values of it on the grid', default={'first': 1.5, 'last': 6.5, 'step': 0.05}),
    Setting('normalised_at', 'the wavelength in um the power laws are 1 mJy at', 'um', form='one', default=2.0e5),
], default='varied_slope', count=lambda recipe: '%d slopes: %d templates' % (len(recipe.slopes), len(recipe.slopes)))
