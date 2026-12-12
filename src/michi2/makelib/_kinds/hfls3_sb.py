"""The kind of library hfls3_sb: the starburst template of HFLS-3, one template, from the table of Riechers et al. (2013)."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe
from .._expression import RecipeError
from .._kernel import running_mean
from .._kind import Kind, Setting
from .._readers import _rows


class Hfls3Sb(Recipe):
    """The starburst template of HFLS-3 (Riechers et al. 2013, z = 6.3369): the wavelength times the flux of column 2 of the
    `table`, its first column the wavelength in um, made a running mean of `smooth` points. One template, without a
    parameter: the column of the parameter is 0, as in the library of 2017."""

    kind = 'hfls3_sb'
    KEYS = COMMON + ('table', 'smooth')
    FLUX_NOTE = 'flux, in unit of mJy, for the galaxy HFLS-3 (z=6.3369) (Riechers et al. 2013Natur.496..329R)'

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.table = given.get('table', 'hfls3/sed_z101_U101_radio.Riechers.txt')
        if not isinstance(self.table, str) or not self.table:
            raise RecipeError('table: the file of the template of HFLS-3, not %r' % (given.get('table'),))
        smooth = given.get('smooth', 13)
        if isinstance(smooth, bool) or not isinstance(smooth, int) or smooth < 1 or smooth % 2 == 0:
            raise RecipeError('smooth: the width of the running mean in points, an odd number, not %r' % (given.get('smooth'),))
        self.smooth = smooth

    def build(self):
        table = _rows(self.file(self.table, 'table'))
        if table.ndim != 2 or table.shape[1] < 2 or table.shape[0] < 3:
            raise RecipeError('table: %s is to have a wavelength and a flux on each of at least three rows' % self.table)
        wave, flux = table[:, 0], table[:, 1]
        if np.any(np.diff(wave) <= 0) or wave[0] <= 0:
            raise RecipeError('table: the wavelengths of %s are to climb from above 0' % self.table)
        flux = running_mean(wave * flux, self.smooth) if self.smooth > 1 else wave * flux
        parameters = [(Parameter('None', note='the template has no parameter', format='%3g'), np.zeros(1))]
        return [self.one(wave, flux[None, :], parameters, 'mJy', self.FLUX_NOTE, 'the starburst template of HFLS-3, a running mean of %d points' % self.smooth,
                         flux_format='%12g')]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('hfls3_sb', 'The starburst template of HFLS-3 (Riechers et al. 2013): the wavelength times the flux of the table, a running mean, '
            'one template, in mJy', Hfls3Sb, ('hfls3',), [
    Setting('smooth', 'the width of the running mean the flux is made into, in points; 1: no running mean', form='one', default=13),
], default='default', count=lambda recipe: '1 template, %s' % ('not smoothed' if recipe.smooth == 1 else 'a running mean of %d points' % recipe.smooth))
