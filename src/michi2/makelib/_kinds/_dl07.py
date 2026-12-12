"""The class behind the kinds of library dl07_dust and dl14_dust: the dust emission of Draine and Li (2007) in two
components -- over radiation fields up to the maximum of the model, and at Umin alone --, on the files as they were
first published (`layout: 2007`) or on those updated in 2014 (`layout: 2014`, the default)."""

import math
from pathlib import Path

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number, _repeated, _tiled, _values, assemble
from .._expression import RecipeError
from .._kernel import dl07_flux, integrated
from .._lvg import _listing, _mapping
from .._readers import read_dl07

class Dl07(Recipe):
    """The dust emission of Draine & Li (2007) on a grid of the minimum radiation field Umin and of the fraction qPAH
    of the mass in PAHs, in two components: the high-excitation one, over radiation fields up to the maximum of the
    model (`alpha` the exponent of their distribution), and the low-excitation one at Umin alone. `codes` is how the
    directories name the qPAH when they do not name it by its fraction in per mille (0.01 is 010). `dgr_column` makes
    the dust-to-gas ratio a column, as the files updated in 2014 have it. `layout` is 2014 for
    the files updated in 2014 (a directory a model, with spec_alpha.dat in it) or 2007 for the original ones. Two
    libraries are made, <name>.HiExCom and <name>.LoExCom; every entry of `bands`, named as its parameter, is the
    flux integrated over its two wavelengths, in Lsun per Mpc^2 for a solar mass of dust per Mpc^2, as log10."""

    kind = 'dl07'
    KEYS = COMMON + ('layout', 'directory', 'alpha', 'umin', 'qpah', 'codes', 'dust_to_gas', 'bands', 'step', 'dgr_column')
    FLUX_NOTE = 'flux, in unit of mJy per dust mass in solar mass unit and Mpc^2'

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.layout = str(given.get('layout', '2014'))
        if self.layout not in ('2014', '2007'):
            raise RecipeError('layout: 2014 (the files updated in 2014) or 2007 (the original files of Draine and Li), not %r' % (given.get('layout'),))
        self.directory = given.get('directory', '.')
        if not isinstance(self.directory, str) or not self.directory:
            raise RecipeError('directory: where the files of Draine and Li are, not %r' % (self.directory,))
        self.alpha = _number(given.get('alpha', 2.0), 'alpha', positive=True)
        umin = _listing(given.get('umin'), 'umin')
        if not umin or any(not isinstance(value, str) or not value for value in umin):
            raise RecipeError('umin: a list of the Umin of the models as their directories are named ("0.100", "12.0"), not %r' % (given.get('umin'),))
        try:
            self.umin_values = [float(value) for value in umin]
        except ValueError:
            raise RecipeError('umin: a list of numbers as text, not %r' % (given.get('umin'),)) from None
        self.umin = umin
        self.qpah = _values(given.get('qpah'), 'qpah')
        self.codes = given.get('codes')  # how the directories name the qPAH; else the fraction in per mille, three digits
        if self.codes is not None and (not isinstance(self.codes, list) or any(not isinstance(code, str) or not code for code in self.codes)):
            raise RecipeError('codes: a list of what the directories of Draine and Li call the qPAH, not %r' % (self.codes,))
        self.dust_to_gas = [_number(value, 'dust_to_gas', positive=True) for value in _listing(given.get('dust_to_gas'), 'dust_to_gas')]
        if not self.qpah or len(self.qpah) != len(self.dust_to_gas):
            raise RecipeError('qpah and dust_to_gas: as many of one as of the other, one dust-to-gas ratio a qPAH')
        if self.codes is None:
            self.codes = ['%03d' % int(round(1000 * qpah)) for qpah in self.qpah]  # as the files updated in 2014 name it: 0.01 is 010
        elif len(self.codes) != len(self.qpah):
            raise RecipeError('codes: one a qPAH')
        bands = _mapping(given.get('bands', {'lgLTIR': [8.0, 1000.0]}), 'bands')
        self.bands = []
        for name, band in bands.items():
            if not isinstance(name, str) or not name.replace('_', '').isalnum():
                raise RecipeError('bands: the name of a parameter, not %r' % (name,))
            band = _listing(band, 'bands.%s' % name)
            if len(band) != 2:
                raise RecipeError('bands.%s: the two wavelengths of the band in um, not %r' % (name, band))
            self.bands.append((name, [_number(value, 'bands.%s' % name, positive=True) for value in band]))
        self.step = _number(given.get('step', 0.005), 'step', positive=True)
        self.dgr_column = given.get('dgr_column', self.layout == '2014')
        if not isinstance(self.dgr_column, bool):
            raise RecipeError('dgr_column: true or false, not %r' % (self.dgr_column,))

    def spectrum(self, umin, code, high):
        """The emission per H nucleon of a model: (the wavelength in um, nu dP/dnu in erg/s/H), the wavelength climbing."""
        if self.layout == '2014':
            path = Path(self.directory) / ('U%s_%s_MW3.1_%s' % (umin, '1e7' if high else umin, code)) / ('spec_%s.dat' % ('%.1f' % self.alpha if high else '1.0'))
        else:
            path = Path(self.directory) / ('U%s' % umin) / ('U%s_%s_MW3.1_%s.txt' % (umin, '1e6' if high else umin, code))
        return read_dl07(self.file(str(path), 'the files of Draine and Li'))

    def build(self):
        n_umin, n_qpah = len(self.umin), len(self.qpah)
        read = {True: [], False: []}
        for dust_to_gas, code in zip(self.dust_to_gas, self.codes):  # qPAH the slowest, as the libraries that were shipped
            for umin in self.umin:
                for high in (True, False):
                    wave, vfv = self.spectrum(umin, code, high)
                    read[high].append((wave, dl07_flux(wave, vfv, dust_to_gas), dust_to_gas))
        made = []
        for high, label in ((True, 'HiExCom'), (False, 'LoExCom')):
            wave = read[high][0][0]
            if any(not np.array_equal(other[0], wave) for other in read[high]):
                raise RecipeError('the models of Draine and Li are not all on the same wavelengths')
            flux = np.array([other[1] for other in read[high]])
            wide = ['%11.6f'] * (2 + len(self.bands)) + ['%9.6f']
            formats, flux_format, space = ((wide, '%14.6e', ' ') if self.layout == '2014' else (['%12.6f'] * (2 + len(self.bands)), '%15.6e', ''))
            parameters = [(Parameter('Umin', note='the minimum radiation field, in units of the Mathis interstellar field', count=n_umin, format=formats[0]),
                           _tiled(self.umin_values, n_qpah)),
                          (Parameter('qPAH', note='the fraction of the mass of the dust in PAHs', count=n_qpah, format=formats[1]), _repeated(self.qpah, n_umin))]
            for n, (name, limits) in enumerate(self.bands):
                parameters.append((
                    Parameter(name, 'Lsun/Mpc^2', 'log10 of the flux integrated over rest-frame %g-%g um, in Lsun per Mpc^2 for a solar mass of dust per Mpc^2'
                              % (limits[0], limits[1]), format=formats[2 + n]),
                    np.array([math.log10(integrated(other[0], other[1], limits, self.step)) for other in read[high]])))
            if self.dgr_column:
                parameters.append((Parameter('fGDR', note='the dust-to-gas ratio of the model, so named in the libraries of v05, not independent', format='%9.6f'),
                                   _repeated(self.dust_to_gas, n_umin)))
            name = '%s.%s' % (self.name, label)
            library, rows = assemble(name, wave, flux, parameters, 'mJy', self.FLUX_NOTE, self.record('Draine and Li (2007), the %s component' % label), flux_format, space)
            made.append((name, library, rows, space))
        return made
