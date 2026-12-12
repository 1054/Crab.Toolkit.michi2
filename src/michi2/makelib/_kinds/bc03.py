"""The kind of library bc03: stellar populations of constant star formation (BC03) on a grid of E(B-V)."""

import math

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number, _repeated, _tiled
from .._kind import Kind, Setting
from .._expression import RecipeError
from .._kernel import attenuate
from .._lvg import _axis, _mapping, _only
from .._readers import _rows, bc03_lnu, read_bc03

class Bc03(Recipe):
    """Stellar populations of constant star formation (BC03) at the ages of a run of BC03, on a grid of E(B-V):
    `spectra` are what BC03 printed at each age. A `table` gives, a row a spectrum, the age in yr, the stellar mass,
    the SFR and the mass returned to the gas; without one, each spectrum has its `age_myr`, a constant SFR of `sfr`
    and no mass loss. `flux_unattenu` keeps the flux before the attenuation, a property of every wavelength."""

    kind = 'bc03'
    KEYS = COMMON + ('metallicity', 'spectra', 'table', 'sfr', 'ebv', 'flux_unattenu')
    FLUX_NOTE = ('flux density in unit of solar luminosity per Hz | (VAR2*3.839e33*1e26/(4*pi*dL**2*9.52140e48)/(1+z)) becomes [mJy], '
                 'dL is [Mpc].')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.metallicity = _number(given.get('metallicity'), 'metallicity')
        if not isinstance(given.get('spectra'), list) or not given['spectra']:
            raise RecipeError('spectra: a list, one item a spectrum of BC03 -- {file: ..., age_myr: ...} --, not %r' % (given.get('spectra'),))
        self.spectra = []
        for n, item in enumerate(given['spectra']):
            what = 'spectra.%d' % n
            item = _mapping(item if isinstance(item, dict) else {'file': item}, what)
            _only(item, ('file', 'age_myr'), what)
            age = None if item.get('age_myr') is None else _number(item['age_myr'], what + '.age_myr', positive=True)
            self.spectra.append((item.get('file'), age))
        self.table = given.get('table')
        if self.table is not None and (not isinstance(self.table, str) or not self.table):
            raise RecipeError('table: the file of BC03 with the age, the mass, the SFR and the gas mass of every spectrum, not %r' % (self.table,))
        said = [age is not None for _, age in self.spectra]
        self.by_age = all(said)  # every spectrum says its age: next to a table, the row of that age is its row
        if self.table is None and not self.by_age:
            raise RecipeError('spectra: each has an age_myr, or a table gives them')
        if self.table is not None and any(said) and not self.by_age:
            raise RecipeError('spectra: next to a table, all say their age_myr -- the row of that age is read --, or none does')
        self.sfr = _number(given.get('sfr', 1.0), 'sfr', positive=True)
        self.ebv = _axis(given.get('ebv'), 'ebv')
        self.unattenuated = given.get('flux_unattenu', False)
        if not isinstance(self.unattenuated, bool):
            raise RecipeError('flux_unattenu: true or false, not %r' % (self.unattenuated,))

    def build(self):
        table = _rows(self.file(self.table, 'table')) if self.table is not None else None
        if table is not None and (table.shape[1] < 4 or not self.by_age and len(table) != len(self.spectra)):
            raise RecipeError('table: %d rows of %d numbers, where there are %d spectra, and it takes the age, the mass, the SFR and '
                              'the gas mass' % (len(table), table.shape[1], len(self.spectra)))
        wave, spectra, of_age = None, [], []
        for n, (file, age_myr) in enumerate(self.spectra):
            wave_A, llambda = read_bc03(self.file(file, 'spectra.%d' % n))
            if np.any(np.diff(wave_A) <= 0):
                raise RecipeError('spectra.%d: the wavelengths of BC03 do not climb' % n)
            if wave is not None and not np.array_equal(wave_A, wave):
                raise RecipeError('spectra.%d: not on the wavelengths of the first spectrum' % n)
            wave = wave_A
            spectra.append(bc03_lnu(wave_A, llambda))
            if table is not None:
                row = _row_of_age(table, age_myr, n)
                of_age.append([table[row, 0] / 1e9, table[row, 1], table[row, 2], table[row, 3]])  # the age in Gyr
            else:
                age = age_myr * 1e6 / 1e9
                of_age.append([age, self.sfr * age * 1e9, 0.0, 0.0])
        of_age = np.array(of_age)
        n_ebv, n_age = len(self.ebv), len(spectra)
        ntpl = n_ebv * n_age
        wave_um = wave / 1e4
        flux = np.concatenate([np.concatenate([attenuate(spectrum, wave_um, ebv)[None, :] for spectrum in spectra]) for ebv in self.ebv])
        if table is None:  # one age, a constant SFR: as the library of one age that was shipped
            parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15.5f'), np.full(ntpl, self.metallicity)),
                          (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=1, format='%12.5f'), _tiled(of_age[:, 0], n_ebv)),
                          (Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass (associated with Age, not independent)', format='%15.6e'), _tiled(of_age[:, 1], n_ebv))]
        else:
            parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15.6f'), np.full(ntpl, self.metallicity)),
                          (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=n_age, format='%12.6f'), _tiled(of_age[:, 0], n_ebv)),
                          (Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass, associated with Age, not independent', format='%15.6e'), _tiled(of_age[:, 1], n_ebv)),
                          (Parameter('SFR', 'Msun/yr', 'SFR in unit of solar mass per year, associated with Age, not independent', format='%15.6e'), _tiled(of_age[:, 2], n_ebv)),
                          (Parameter('Mgas', 'Msun', 'The mass returned to the ISM in gas phase as feedback, in unit of solar mass, not independent', format='%15.6e'),
                           _tiled(of_age[:, 3], n_ebv))]
        parameters.append((Parameter('EBV', note='E(B-V), the attenuation law of Calzetti et al. (2000)', count=n_ebv, format='%9g' if table is not None else '%12g'),
                           _repeated(self.ebv, n_age)))
        if self.unattenuated:
            parameters.append((Parameter('flux_unattenu', 'Lsun/Hz', 'the flux density before the attenuation, a property of a wavelength', format='%16.6e', on_rows=True),
                               np.concatenate(spectra * n_ebv).reshape(ntpl, wave.size)))  # a spectrum at every age, at every E(B-V)
        return [self.one(wave_um, flux, parameters, 'Lsun/Hz', self.FLUX_NOTE, 'BC03 of constant star formation')]


def _row_of_age(table, age_myr, n):
    """The row of the table of a spectrum: the `n`-th when the spectra do not say their age (a row a spectrum), else
    the one of its age in years."""
    if age_myr is None:
        return n
    rows = [row for row in range(len(table)) if math.isclose(table[row, 0], age_myr * 1e6, rel_tol=1e-4)]
    if len(rows) != 1:
        raise RecipeError('table: %d rows are of age %g Myr, where spectrum %d wants one' % (len(rows), age_myr, n))
    return rows[0]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

# what BC03 printed, in the third-party data: a spectrum of constant star formation at each of these ages, in Gyr
AGES = {'2Myr': 0.002, '4Myr': 0.004, '100Myr': 0.1, '200Myr': 0.2, '300Myr': 0.3, '400Myr': 0.4, '500Myr': 0.5, '600Myr': 0.6,
        '700Myr': 0.7, '800Myr': 0.8, '900Myr': 0.9, '1Gyr': 1.0}
TABLE = 'bc03/out_constant_SFH_age_and_mass_tot.txt'  # a row an age, from 100 Myr to 1 Gyr


def _spectra(ages):
    """What the recipe takes for ages in Gyr: the spectrum BC03 printed at each, and the table of the masses when
    every age is in it."""
    if len(set(ages)) != len(ages):
        raise RecipeError('ages: %s: an age twice' % ', '.join('%.10g' % age for age in ages))
    return {'spectra': [{'file': 'bc03/out_constant_SFH_wave_flux_at_%s.txt' % label, 'age_myr': 1000.0 * age}
                        for age in ages for label, at in AGES.items() if at == age],
            'table': TABLE if all(age >= 0.1 for age in ages) else None}


def _ages_of(given):
    """The ages a recipe has, in Gyr: of its spectra -- the age one says, or the name of the file of BC03."""
    found = []
    for spectrum in given.get('spectra', []):
        age = spectrum.get('age_myr') if isinstance(spectrum, dict) else None
        if age is None:
            label = str(spectrum if not isinstance(spectrum, dict) else spectrum.get('file', '')).split('_at_')[-1].split('.')[0]
            age = None if label not in AGES else AGES[label] * 1000.0
        found.append(None if age is None else age / 1000.0)
    return found if all(age is not None for age in found) else None


def _count(recipe):
    return '%d spectra at %d values of E(B-V): %d templates' % (len(recipe.spectra), len(recipe.ebv), len(recipe.spectra) * len(recipe.ebv))


KIND = Kind('bc03', 'Stellar populations of constant star formation (BC03), dimmed by the law of Calzetti on a grid of E(B-V)', Bc03, ('bc03',), [
    Setting('ebv', 'E(B-V), the attenuation of Calzetti et al. (2000): the values of it on the grid'),
    Setting('ages', 'the ages of the spectra, among those BC03 printed; the table of the masses is read when every age is in it, from 100 Myr',
            'Gyr', form='list', among=AGES.values(), gives=_spectra, found=_ages_of),
    Setting('flux_unattenu', 'keep the flux before the attenuation, as a property of every wavelength', form='flag', default=False),
    Setting('sfr', 'the rate of star formation the mass of a spectrum is made with, when no table gives it', 'Msun/yr', form='one', default=1.0),
], default='multiage', count=_count)
