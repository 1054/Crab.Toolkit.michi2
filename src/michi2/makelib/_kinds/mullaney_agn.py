"""The kind of library mullaney_agn: the mean spectra of AGN of Mullaney et al. (2011), their table 3."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number
from .._expression import RecipeError
from .._kernel import integrated
from .._kind import Kind, Setting
from .._lvg import _listing, _mapping, _only
from .._readers import _rows

class MullaneyAgn(Recipe):
    """The spectra of AGN of Mullaney et al. (2011), their table 3. `types` are the columns of the table in the order
    of the types of the library (1 the luminous AGN, 2 the mean of all, 3 the less luminous: columns 3, 2 and 4);
    `prepend` is a few points at shorter wavelengths, in log10 of the wavelength in um, and of the flux in mJy, as the
    table's columns 1 and 2 give them; Lbol is the flux integrated over `band`."""

    kind = 'mullaney_agn'
    KEYS = COMMON + ('table', 'prepend', 'types', 'band', 'step')
    FLUX_NOTE = 'flux, in unit of mJy, normalized to Lbol (1-1000um) column value.'
    PREPEND = ([0.1, 0.344, 0.65], [0.01, 0.1208, 0.4898])

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        if not isinstance(given.get('table'), str) or not given['table']:
            raise RecipeError('table: the file of table 3 of Mullaney et al. (2011), not %r' % (given.get('table'),))
        self.table = given['table']
        prepend = _mapping(given.get('prepend', {}), 'prepend')
        _only(prepend, ('wavelength', 'flux'), 'prepend')
        waves = [_number(value, 'prepend.wavelength') for value in _listing(prepend.get('wavelength', self.PREPEND[0]), 'prepend.wavelength')]
        fluxes = [_number(value, 'prepend.flux') for value in _listing(prepend.get('flux', self.PREPEND[1]), 'prepend.flux')]
        if len(waves) != len(fluxes) or any(b <= a for a, b in zip(waves, waves[1:])):
            raise RecipeError('prepend: as many wavelengths as fluxes, the wavelengths climbing, in log10 of the wavelength')
        self.prepend = (waves, fluxes)
        types = _listing(given.get('types', [3, 2, 4]), 'types')
        if not types or any(isinstance(value, bool) or not isinstance(value, int) or value < 1 for value in types):
            raise RecipeError('types: for each type of the library the column of the table, a whole number from 1 up, not %r' % (given.get('types'),))
        self.types = types
        band = _listing(given.get('band', [1.0, 1000.0]), 'band')
        if len(band) != 2:
            raise RecipeError('band: the two wavelengths of Lbol in um, not %r' % (band,))
        self.band = [_number(value, 'band', positive=True) for value in band]
        self.step = _number(given.get('step', 0.005), 'step', positive=True)

    def build(self):
        table = _rows(self.file(self.table, 'table'))
        if table.shape[1] < max(self.types):
            raise RecipeError('table: %d columns, where column %d is wanted' % (table.shape[1], max(self.types)))
        if np.any(np.diff(table[:, 0]) <= 0):
            raise RecipeError('table: the wavelengths do not climb')
        spectra = []
        for column in self.types:
            spectra.append((10.0 ** np.concatenate([self.prepend[0], np.log10(table[:, 0])]), np.concatenate([self.prepend[1], table[:, column - 1]])))
        lbol = [integrated(wave, flux, self.band, self.step) for wave, flux in spectra]
        note = 'integrated over %g-%g um. a*Lbol*4*pi*dL**2 makes the final AGN luminosity in Lsun, where a is the normalization' % (self.band[0], self.band[1])
        parameters = [(Parameter('AGN_TYPE', note='1 the luminous AGN of Mullaney et al. (2011), 2 the mean of all, 3 the less luminous', count=len(spectra), format='%12d'),
                       np.arange(1, len(spectra) + 1, dtype=float)),
                      (Parameter('Lbol', 'Lsun/Mpc^2', note, format='%12.7g'), np.array(lbol))]
        return [self.one(spectra[0][0], np.array([spectrum[1] for spectrum in spectra]), parameters, 'mJy', self.FLUX_NOTE, 'Mullaney et al. (2011)')]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('mullaney_agn', 'The mean spectra of AGN of Mullaney et al. (2011), their table 3, with Lbol a parameter', MullaneyAgn, ('mullaney',), [
    Setting('types', 'the types of AGN, by the column of the table that gives the spectrum: 3 the luminous AGN, 2 the mean of all, 4 the less '
            'luminous; the type of the library is the place in this list', form='list', among=(2, 3, 4), default=[3, 2, 4]),
    Setting('band', 'the band of Lbol: its two wavelengths in um', 'um', form='list', default=[1.0, 1000.0]),
    Setting('step', 'the step of the integral of Lbol, in dex', 'dex', form='one', default=0.005),
], default='default', count=lambda recipe: '%d types of AGN: %d templates' % (len(recipe.types), len(recipe.types)))
