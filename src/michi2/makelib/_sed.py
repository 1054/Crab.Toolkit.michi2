"""Libraries of SED templates from a recipe: what the IDL and SuperMongo
scripts of make.libs did, in Python, in double precision.

A recipe is a YAML file. It says what to read -- the outputs of BC03, FSPS,
Draine & Li (2007) or Mullaney et al. (2011), which do not come with michi2
-- and the grid the library is made on. The recipes of the package are in
recipes/sed/; each is one of the libraries that were shipped with michi2 v05,
and gives it back: the same rows to the digit where the old library came
from SuperMongo alone, and within a unit of the seventh significant digit
where IDL had a hand (it read its inputs in single precision; this does
everything in double).

Every library is made as the ASCII format prints it (docs/library_format.md),
so that the FITS and the HDF5 library hold the same numbers; and its header
says how it was made: the recipe, and every file that was read by its SHA-256.
"""

import hashlib
import math
import os
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from .. import __version__
from ..lib import Library, difference, header_problems, read_library, row_parameters, write_library
from ._expression import RecipeError
from ._lvg import FORMATS, _axis, _listing, _mapping, _only, _plain_number


def _number(value, what, positive=False):
    """A number -- as YAML gives it, or as text: YAML takes 2e5 for text, its exponent wanting a sign (2e+5)."""
    if isinstance(value, str):
        try:
            value = float(value)
        except ValueError:
            raise RecipeError('%s: a number, not %r' % (what, value)) from None
    return _plain_number(value, what, positive)


C_UM_GHZ = 2.99792458e5  # the speed of light in um GHz
C_MS = 2.99792458e8  # and in m/s
FLOOR = 1e-30  # the old scripts made no flux smaller than this
MJY_GHZ_PER_LSUN_MPC2 = 40.31970  # of the SuperMongo macro calc_ltir: the mJy GHz per Mpc^2 that are one Lsun per Mpc^2
M_SUN = 1.98892e9  # the solar mass in 1e-24 g
M_H = 1.67262158  # the mass of the hydrogen atom in 1e-24 g
MPC2 = 9.52140  # one Mpc^2 in 1e48 cm^2
EXTENSION = {'ascii': 'SED', 'fits': 'fits', 'fits.gz': 'fits.gz', 'hdf5': 'h5'}  # the file of a format
COMMON = ('kind', 'name', 'formats', 'models')


# ---- what the old scripts computed
# ---------------------------------------------------------------------------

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


# ---- reading what the models left
# ---------------------------------------------------------------------------

def _numbers(line):
    """The words of a line as numbers; None where one is not a number."""
    try:
        return [float(word) for word in line.split()]
    except ValueError:
        return None


def _rows(path, block=False):
    """The rows of a text file of a model as numbers: the lines whose words are all numbers. With `block`, the longest
    run of such lines that have at least three numbers on them -- the spectra of Draine & Li have numbers in their
    headers too."""
    try:
        text = Path(path).read_text()
    except OSError as error:
        raise RecipeError('cannot read %s: %s' % (path, error)) from None
    lines = text.split('\n')
    rows = [(_numbers(line) if line.split() and not line.lstrip().startswith('#') else []) for line in lines]
    if not block:
        found = [row for row in rows if row]
        bad = next((line for line, row in zip(lines, rows) if row is None), None)
        if bad is not None:
            raise RecipeError('%s: a line that is not numbers: %r' % (path, bad[:80]))
        if not found:
            raise RecipeError('%s: no numbers in it' % path)
        return np.array(found, dtype=float)
    best, here = [], []
    for number, row in enumerate(rows):
        if row is not None and len(row) >= 3:
            here.append(number)
        elif here:
            best, here = (here, []) if len(here) > len(best) else (best, [])
    if len(here) > len(best):
        best = here
    if not best:
        raise RecipeError('%s: no block of lines of numbers in it' % path)
    return np.array([rows[number] for number in best], dtype=float)


def read_bc03(path):
    """A spectrum of BC03 as its two columns give it: the wavelength in Angstrom, and lambda L_lambda in Lsun per Angstrom."""
    rows = _rows(path)
    if rows.shape[1] < 2:
        raise RecipeError('%s: a spectrum of BC03 has the wavelength and the flux on a line' % path)
    return rows[:, 0], rows[:, 1]


def bc03_lnu(wave_A, llambda_A):
    """Lsun per Hz of a spectrum of BC03: lambda L_lambda / nu, with the wavelength in um and nu in Hz."""
    wave_A, llambda_A = np.asarray(wave_A, dtype=float), np.asarray(llambda_A, dtype=float)
    return wave_A * llambda_A / (C_UM_GHZ / (wave_A / 1e4) * 1e9)


def read_fsps(path):
    """What a *.out.spec of FSPS gives: the wavelength in Angstrom, and for every age of it log10 of the age in yr,
    of the mass in Msun, of Lbol in Lsun and of the SFR in Msun/yr, and the spectrum in Lsun/Hz."""
    try:
        text = Path(path).read_text()
    except OSError as error:
        raise RecipeError('cannot read %s: %s' % (path, error)) from None
    lines = [line for line in text.split('\n') if line.strip() and not line.lstrip().startswith('#')]
    if not lines:
        raise RecipeError('%s: not the output of FSPS: no data in it' % path)
    try:
        ages, channels = (int(word) for word in lines[0].split()[:2])
    except (ValueError, IndexError):
        raise RecipeError('%s: not the output of FSPS: the first line of data says how many ages and wavelengths there are' % path) from None
    try:
        words = np.array(' '.join(lines[1:]).split(), dtype=float)
    except ValueError:
        raise RecipeError('%s: not the output of FSPS: a word of it is not a number' % path) from None
    if ages < 1 or channels < 3 or words.size != channels + ages * (4 + channels):
        raise RecipeError('%s: not the output of FSPS: it says %d ages and %d wavelengths, and has %d numbers where %d were expected'
                          % (path, ages, channels, words.size, channels + ages * (4 + channels)))
    wave = words[:channels]
    table = words[channels:].reshape(ages, 4 + channels)
    if np.any(np.diff(wave) <= 0):
        raise RecipeError('%s: the wavelengths of FSPS do not climb' % path)
    return {'wave_A': wave, 'log_age': table[:, 0], 'log_mass': table[:, 1], 'log_lbol': table[:, 2], 'log_sfr': table[:, 3],
            'spec': table[:, 4:]}


# ---- putting a library together
# ---------------------------------------------------------------------------

class Parameter:
    """A parameter of the templates of a library: what it is called in the header (TPARn) and on the line of the names
    of the columns; its unit, and the note that follows it in the header; how many values it has on the grid (`count`;
    the first parameter varies fastest); and the printf format the ASCII library writes it with. A parameter of the
    rows (`on_rows`) is a property of a row, not of a template: the template has that of its first row."""

    def __init__(self, text, unit='', note='', count=1, format='%g', on_rows=False):
        if not isinstance(text, str) or not text.replace('_', '').isalnum():
            raise RecipeError('a parameter of a library is called %r: letters, digits and _ only' % (text,))
        if '#' in note:
            raise RecipeError('the note of %s has a # in it: %r' % (text, note))
        self.text, self.unit, self.note, self.count, self.format = text, unit, note, int(count), format
        self.on_rows = bool(on_rows)


def _file_name(value, what):
    """The name of a library: what its files are called before their extension -- letters, digits, _, - and .; not a
    path, and not starting with a dot."""
    if not isinstance(value, str) or not value or value[0] in '.-' or any(character not in 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-.'
                                                                          for character in value):
        raise RecipeError('%s: the name of the library -- letters, digits, _, - and . -- not %r' % (what, value))
    return value


def _values(spec, what):
    """Numbers given one by one, or from `first` to `last` by `step`."""
    if isinstance(spec, list):
        if not spec:
            raise RecipeError('%s: no value' % what)
        return [_number(value, what) for value in spec]
    return _axis(spec, what)


def _plain(unit):
    """A unit as a reader of the ASCII format gives it: '[Gyr]' is 'Gyr'; '---' and '' are ''."""
    unit = str(unit).strip()
    return '' if unit in ('', '---') else unit.strip('[]')


def assemble(name, wave, flux, parameters, flux_unit, flux_note, record, flux_format='%15.6e', space=''):
    """A library from what it holds, as the ASCII format prints it: the channel coordinate `wave` (nchan,); the value
    of every template, `flux` (ntpl, nchan); and `parameters`, a list of (parameter, values) with the values (ntpl,),
    or (ntpl, nchan) for a parameter of the rows. `flux_unit` and `flux_note` say in the header what the value of a
    template is; the first lines of the header are `record`; a blank (`space`) between the columns of a row when the
    old library had one. Returns the library, and its rows as the ASCII format writes them."""
    wave, flux = np.asarray(wave, dtype=float), np.asarray(flux, dtype=float)
    if wave.ndim != 1 or wave.size < 2 or flux.ndim != 2 or flux.shape[1] != wave.size or flux.shape[0] < 1:
        raise RecipeError('%s: a library needs a channel coordinate and one value of every template at every channel' % name)
    ntpl, nchan = flux.shape
    if math.prod(parameter.count for parameter, _ in parameters) != ntpl:
        raise RecipeError('%s: the counts of the parameters on the grid do not multiply up to the number of templates' % name)
    texts, numbers = [], []
    for parameter, values in parameters:
        values = np.asarray(values, dtype=float)
        if values.shape != ((ntpl, nchan) if parameter.on_rows else (ntpl,)):
            raise RecipeError('%s: the parameter %s has the shape %s, where the library is %d templates by %d channels%s'
                              % (name, parameter.text, values.shape, ntpl, nchan, '' if parameter.on_rows else ' and it is not a parameter of the rows'))
        written = [parameter.format % value for value in values.ravel()]
        texts.append(written)
        numbers.append(np.array([float(word) for word in written]))
    x_text = ['%15.6e' % value for value in wave]
    flux_text = [flux_format % value for value in flux.ravel()]
    library = Library()
    library.path = name
    library.ntpl, library.nchan, library.npar = ntpl, nchan, len(parameters)
    library.x = np.array([float(word) for word in x_text])
    library.values = np.array([float(word) for word in flux_text]).reshape(ntpl, nchan)
    library.row_params = np.empty((ntpl, nchan, len(parameters)))
    for n, (parameter, _) in enumerate(parameters):
        library.row_params[:, :, n] = numbers[n].reshape((ntpl, nchan) if parameter.on_rows else (ntpl, 1))
    library.row_text = [None] * len(parameters)
    library.par_name = [parameter.text for parameter, _ in parameters]
    library.par_unit = [_plain(parameter.unit) for parameter, _ in parameters]
    library.npar_values = [parameter.count for parameter, _ in parameters]
    names = ['lambda', 'flux'] + [parameter.text for parameter, _ in parameters]
    units = ['[um]', '[%s]' % flux_unit] + ['[%s]' % parameter.unit if parameter.unit else '---' for parameter, _ in parameters]
    library.column_name, library.column_unit = names, [_plain(unit) for unit in units]

    lines = list(record)
    lines += ['NVAR  = 2 # Wave & Flux',
              'TVAR1 = Wave # band wavelength (rest-frame) (lambda) [um]',
              'TVAR2 = Flux # ' + flux_note,
              'CVAR1 = 1 # the column of the channel coordinate',
              'CVAR2 = 2 # the column of the value of a template',
              'NVAR1 = %d # the number of wavelengths in one spectrum' % nchan,
              'NVAR2 = %d # the number of spectra -- the product of all the independent PAR' % ntpl,
              'NPAR  = %d # %s' % (len(parameters), ', '.join(parameter.text for parameter, _ in parameters))]
    for n, (parameter, _) in enumerate(parameters, start=1):
        lines.append('TPAR%d = %s%s' % (n, parameter.text, (' # ' + parameter.note) if parameter.note else ''))
        lines.append('NPAR%d = %d # %s' % (n, parameter.count, 'values on the grid' if parameter.count > 1 else (
            'a property of a row, not of the grid' if parameter.on_rows else 'one value, the same for every template')))
        lines.append('CPAR%d = %d # the column of this parameter' % (n, n + 2))
    lines.append('')
    widths = [max(len(word) for word in column) for column in [x_text, flux_text] + texts]
    lines.append(''.join((word + ' ').rjust(width + 1) for word, width in zip(names, widths)).rstrip())
    lines.append(''.join((word + ' ').rjust(width + 1) for word, width in zip(units, widths)).rstrip())
    library.header_lines = [line.strip() for line in lines]  # kept as a reader keeps the lines of a header
    library.finish(name)
    if not any(row_parameters(library)):  # what every row has is the template's: the library has no parameters of the rows
        library.row_params, library.row_text = None, None

    rows = []
    for t in range(ntpl):
        for i in range(nchan):
            words = [x_text[i], flux_text[t * nchan + i]]
            words += [column[t * nchan + i] if parameters[n][0].on_rows else column[t] for n, column in enumerate(texts)]
            rows.append(space.join(words))
    if len({len(row) for row in rows}) != 1:
        raise RecipeError('%s: the rows of the library are not of one width, which the ASCII format needs: a format must give one width '
                          'whatever the number' % name)
    return library, rows


def _short(number):
    """A scale in a note of the header: 1e+10 is 1e10, 1e-4 is 1e-4, 2.5 stays 2.5."""
    text = '%.0e' % number if float(number) == int(number) and (number >= 1e4 or number < 1e-2) else '%g' % number
    return text.replace('e+', 'e')


def _tiled(values, times):
    """A list, repeated whole `times` times."""
    return np.tile(np.asarray(values, dtype=float), times)


def _repeated(values, each):
    """A list, each value `each` times in a row."""
    return np.repeat(np.asarray(values, dtype=float), each)


# ---- recipes
# ---------------------------------------------------------------------------

class _Recipe:
    """What every recipe of a SED library has: its kind, name, formats, and where the models are. The files it reads
    are remembered for the record of the library. `build` gives a list of (name, library, rows, space)."""

    kind = ''
    KEYS = COMMON

    def __init__(self, given, text, base):
        given = _mapping(given, 'the recipe')
        _only(given, self.KEYS, 'the recipe')
        if given.get('kind') != 'sed.' + self.kind:
            raise RecipeError('kind: sed.%s, not %r' % (self.kind, given.get('kind')))
        self.text, self.base = text, Path(base)
        self.name = _file_name(given.get('name'), 'name')
        if 'formats' not in given:
            raise RecipeError('the recipe has no formats: ascii, fits, fits.gz, hdf5 -- a list')
        self.formats = [str(form) for form in _listing(given['formats'], 'formats')]
        if not self.formats or any(form not in FORMATS for form in self.formats):
            raise RecipeError('formats: ascii, fits, fits.gz, hdf5, in a list; not %r' % given['formats'])
        self.models = given.get('models')
        if self.models is not None and (not isinstance(self.models, str) or not self.models):
            raise RecipeError('models: the directory of the models, not %r' % (self.models,))
        self.root, self.read, self.overrides = None, [], []

    def file(self, relative, what):
        """Where a file of the models is, given in the recipe relative to the directory of the models."""
        if not isinstance(relative, str) or not relative:
            raise RecipeError('%s: a file, not %r' % (what, relative))
        path = Path(relative)
        if not path.is_absolute():
            if self.root is None:  # no directory of the models was given: a recipe that reads nothing never comes here
                raise RecipeError('there is no directory of the models: say --models DIR, set MICHI2_SED_MODELS, put `models:` in the recipe, '
                                  'or run `michi2 makelib setup`')
            path = self.root / path
        if not path.is_file():
            from ._third_party import third_party_root
            hint = ' (`michi2 makelib setup` puts the third-party data there)' if self.root == third_party_root() else ''
            raise RecipeError('%s: there is no file %s%s' % (what, path, hint))
        self.read.append((relative, path))
        return path

    def record(self, title):
        """The first lines of the header of a library: how it was made."""
        lines = [datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
                 'PROVENANCE: made with michi2 %s, `michi2 makelib sed`, recipe %s (%s)' % (__version__, self.name, title),
                 'RECIPESHA = %s' % hashlib.sha256(self.text.encode('utf-8')).hexdigest()]
        lines += ['RECIPE> ' + text for text in self.text.rstrip('\n').split('\n')]
        lines += ['SET = %s' % option for option in self.overrides]  # what the command line changed in the recipe
        lines += ['INPUTSHA = %s %s' % (hashlib.sha256(path.read_bytes()).hexdigest(), relative) for relative, path in self.read]
        return lines

    def build(self):
        raise NotImplementedError

    def one(self, wave, flux, parameters, flux_unit, flux_note, title, flux_format='%15.6e', space=''):
        """The library of a recipe of one library, as `make` wants it."""
        library, rows = assemble(self.name, wave, flux, parameters, flux_unit, flux_note, self.record(title), flux_format, space)
        return (self.name, library, rows, space)


class Bc03(_Recipe):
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
        if self.table is None and any(age is None for _, age in self.spectra):
            raise RecipeError('spectra: each has an age_myr, or a table gives them')
        self.sfr = _number(given.get('sfr', 1.0), 'sfr', positive=True)
        self.ebv = _axis(given.get('ebv'), 'ebv')
        self.unattenuated = given.get('flux_unattenu', False)
        if not isinstance(self.unattenuated, bool):
            raise RecipeError('flux_unattenu: true or false, not %r' % (self.unattenuated,))

    def build(self):
        table = _rows(self.file(self.table, 'table')) if self.table is not None else None
        if table is not None and (table.shape[1] < 4 or len(table) != len(self.spectra)):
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
                of_age.append([table[n, 0] / 1e9, table[n, 1], table[n, 2], table[n, 3]])  # the age in Gyr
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


class FspsCsp(_Recipe):
    """Composite populations of FSPS on a grid of ages and of E(B-V): `spectra` are the *.out.spec of runs of FSPS,
    each with its `tau` in Gyr when there are several. Of the ages of a run one in `ages.every` is taken from the
    first, the last one too (`ages.last`); `ages.until` is the age of the system in Gyr: of those, none beyond it
    but the first one past it -- the age of the system as the grid of FSPS has it. Everything is multiplied by `scale`."""

    kind = 'fsps_csp'
    KEYS = COMMON + ('metallicity', 'spectra', 'ages', 'ebv', 'scale')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.metallicity = _number(given.get('metallicity'), 'metallicity')
        if not isinstance(given.get('spectra'), list) or not given['spectra']:
            raise RecipeError('spectra: a list, one item a run of FSPS -- {file: ..., tau: ...} --, not %r' % (given.get('spectra'),))
        self.spectra = []
        for n, item in enumerate(given['spectra']):
            what = 'spectra.%d' % n
            item = _mapping(item if isinstance(item, dict) else {'file': item}, what)
            _only(item, ('file', 'tau'), what)
            tau = None if item.get('tau') is None else _number(item['tau'], what + '.tau', positive=True)
            self.spectra.append((item.get('file'), tau))
        if any(tau is None for _, tau in self.spectra) and any(tau is not None for _, tau in self.spectra):
            raise RecipeError('spectra: all have a tau, or none does')
        ages = _mapping(given.get('ages'), 'ages')
        _only(ages, ('every', 'last', 'until'), 'ages')
        if isinstance(ages.get('every'), bool) or not isinstance(ages.get('every'), int) or ages['every'] < 1:
            raise RecipeError('ages.every: a whole number from 1 up, not %r' % (ages.get('every'),))
        self.every, self.last = ages['every'], ages.get('last', True)
        if not isinstance(self.last, bool):
            raise RecipeError('ages.last: true or false, not %r' % (self.last,))
        self.until = None if ages.get('until') is None else _number(ages['until'], 'ages.until')
        self.ebv = _axis(given.get('ebv'), 'ebv')
        self.scale = _number(given.get('scale', 1.0), 'scale', positive=True)

    def selected(self, age_gyr):
        """The numbers of the ages of a run of FSPS that the library takes."""
        indices = list(range(0, len(age_gyr), self.every))
        if self.last and indices[-1] != len(age_gyr) - 1:
            indices.append(len(age_gyr) - 1)
        if self.until is not None:  # the age of the system: nothing beyond it, but for the first age past it, which is that age on the grid
            indices = [index for index in indices if age_gyr[index] <= self.until] + [index for index in indices if age_gyr[index] > self.until][:1]
        return indices

    def build(self):
        wave, rows = None, []
        for n, (file, tau) in enumerate(self.spectra):
            run = read_fsps(self.file(file, 'spectra.%d' % n))
            if wave is not None and not np.array_equal(run['wave_A'], wave):
                raise RecipeError('spectra.%d: not on the wavelengths of the first run' % n)
            wave = run['wave_A']
            for index in self.selected(10.0 ** run['log_age'] / 1e9):
                rows.append((10.0 ** run['log_age'][index] / 1e9, tau, 10.0 ** run['log_mass'][index] * self.scale,
                             10.0 ** run['log_sfr'][index] * self.scale, 10.0 ** run['log_lbol'][index] * self.scale, run['spec'][index] * self.scale))
        n_ebv, n_run = len(self.ebv), len(self.spectra)
        n_age = len(rows) // n_run
        ntpl = n_ebv * len(rows)
        wave_um = wave * 1e-4
        flux = np.concatenate([np.concatenate([attenuate(row[5], wave_um, ebv)[None, :] for row in rows]) for ebv in self.ebv])
        parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15.5f'), np.full(ntpl, self.metallicity)),
                      (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=n_age, format='%13.5e'), _tiled([row[0] for row in rows], n_ebv))]
        if self.spectra[0][1] is not None:
            parameters.append((Parameter('Tau', 'Gyr', 'Tau in unit of Gyr', count=n_run, format='%13.5e'), _tiled([row[1] for row in rows], n_ebv)))
        parameters += [(Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass, Chabrier2003 IMF (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[2] for row in rows], n_ebv)),
                       (Parameter('SFR', 'Msun/yr', 'SFR in unit of solar mass per year, Chabrier2003 IMF (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[3] for row in rows], n_ebv)),
                       (Parameter('Lbol', 'Lsun', 'Lbol in unit of solar luminosity (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[4] for row in rows], n_ebv)),
                       (Parameter('EBV', note='E(B-V), the attenuation law of Calzetti et al. (2000)', count=n_ebv, format='%7.1f'), _repeated(self.ebv, len(rows)))]
        note = Bc03.FLUX_NOTE if self.scale == 1.0 else (
            'flux density in unit of %s solar luminosity per Hz | (VAR2/%s*3.839e33*1e26/(4*pi*dL**2*9.52140e48)/(1+z)) becomes [mJy], dL is [Mpc].'
            % (_short(self.scale), _short(self.scale)))
        return [self.one(wave_um, flux, parameters, 'Lsun/Hz', note, 'FSPS, composite populations')]


class FspsSsp(_Recipe):
    """Simple stellar populations of FSPS at a few ages, on a grid of E(B-V): `spectra` are the *.out.spec of FSPS,
    each with its `metallicity`. Of the ages of a run one in `ages.every` is taken from the first, and of those the
    ones nearest to the ages in `ages.keep` (in Gyr), each within a per mil of one of them."""

    kind = 'fsps_ssp'
    KEYS = COMMON + ('spectra', 'ages', 'ebv')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        if not isinstance(given.get('spectra'), list) or not given['spectra']:
            raise RecipeError('spectra: a list, one item a run of FSPS -- {file: ..., metallicity: ...} --, not %r' % (given.get('spectra'),))
        self.spectra = []
        for n, item in enumerate(given['spectra']):
            what = 'spectra.%d' % n
            item = _mapping(item, what)
            _only(item, ('file', 'metallicity'), what)
            self.spectra.append((item.get('file'), _number(item.get('metallicity'), what + '.metallicity', positive=True)))
        ages = _mapping(given.get('ages'), 'ages')
        _only(ages, ('every', 'keep'), 'ages')
        if isinstance(ages.get('every'), bool) or not isinstance(ages.get('every'), int) or ages['every'] < 1:
            raise RecipeError('ages.every: a whole number from 1 up, not %r' % (ages.get('every'),))
        self.every = ages['every']
        if not isinstance(ages.get('keep'), list):
            raise RecipeError('ages.keep: a list of ages in Gyr, not %r' % (ages.get('keep'),))
        keep = ages['keep']
        if not keep:
            raise RecipeError('ages.keep: a list of ages in Gyr, not %r' % (ages.get('keep'),))
        self.keep = [_number(value, 'ages.keep', positive=True) for value in keep]
        self.ebv = _axis(given.get('ebv'), 'ebv')

    def build(self):
        wave, rows = None, []
        for n, (file, metallicity) in enumerate(self.spectra):
            run = read_fsps(self.file(file, 'spectra.%d' % n))
            if wave is not None and not np.array_equal(run['wave_A'], wave):
                raise RecipeError('spectra.%d: not on the wavelengths of the first run' % n)
            wave = run['wave_A']
            age_gyr = 10.0 ** run['log_age'] / 1e9
            taken = list(range(0, len(age_gyr), self.every))
            for wanted in self.keep:
                near = min(taken, key=lambda index: abs(age_gyr[index] - wanted))
                if abs(age_gyr[near] - wanted) > 1e-3 * wanted:  # the ages are given to a per mil; one in 11 is a factor 1.3 from the next
                    raise RecipeError('ages.keep: of spectra.%d no age one in %d is within a per mil of %g Gyr (the nearest is %g)'
                                      % (n, self.every, wanted, age_gyr[near]))
                rows.append((metallicity, age_gyr[near], 10.0 ** run['log_mass'][near], run['spec'][near]))
        n_ebv = len(self.ebv)
        wave_um = wave * 1e-4
        flux = np.concatenate([np.concatenate([attenuate(row[3], wave_um, ebv)[None, :] for row in rows]) for ebv in self.ebv])
        parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15g'), _tiled([row[0] for row in rows], n_ebv)),
                      (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=len(rows), format='%12.5g'), _tiled([row[1] for row in rows], n_ebv)),
                      (Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass (associated with Age, not independent)', format='%12.5g'), _tiled([row[2] for row in rows], n_ebv)),
                      (Parameter('EBV', note='E(B-V), the attenuation law of Calzetti et al. (2000)', count=n_ebv, format='%12g'), _repeated(self.ebv, len(rows)))]
        return [self.one(wave_um, flux, parameters, 'Lsun/Hz', Bc03.FLUX_NOTE, 'FSPS, simple stellar populations')]


class Dl07(_Recipe):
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
        rows = _rows(self.file(str(path), 'the files of Draine and Li'), block=True)
        order = np.argsort(rows[:, 0], kind='stable')
        return rows[order, 0], rows[order, 1]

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


class MullaneyAgn(_Recipe):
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


class RadioPowerlaw(_Recipe):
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


KINDS = {recipe.kind: recipe for recipe in (Bc03, FspsCsp, FspsSsp, Dl07, MullaneyAgn, RadioPowerlaw)}


# ---- reading a recipe, making the libraries
# ---------------------------------------------------------------------------

def load(path, overrides=()):
    """The recipe a YAML file gives, with the `--set key=value` texts of `overrides` on it; (recipe, path)."""
    import yaml
    from ..config import ConfigError, apply_overrides
    path = Path(path)
    try:
        text = path.read_text()
    except OSError as error:
        raise ConfigError('there is no recipe %s: %s' % (path, error)) from None
    try:
        given = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not YAML: %s' % (path, error)) from None
    if not isinstance(given, dict):
        raise ConfigError('%s: the recipe is not a mapping' % path)
    apply_overrides(given, overrides)
    kind = given.get('kind')
    if not isinstance(kind, str) or not kind.startswith('sed.') or kind[4:] not in KINDS:
        raise ConfigError('%s: kind is one of %s; not %r' % (path, ', '.join('sed.' + name for name in KINDS), kind))
    recipe = KINDS[kind[4:]](given, text=text, base=path.parent)
    recipe.overrides = [str(option) for option in overrides]  # what --set changed: said in the record of the library
    return recipe, path


def recipes():
    """The recipes of SED libraries that the package has: (name, path, the first line of comment above them)."""
    found = []
    for path in sorted((Path(__file__).parent / 'recipes' / 'sed').glob('*.yaml')):
        first = next((line.lstrip('#').strip() for line in path.read_text().split('\n') if line.strip()), '')
        found.append((path.stem, path, first))
    return found


def make(recipe, directory, log=lambda text: None, models=None):
    """Make the libraries of the recipe in `directory`. The models are read in `models`, or where the recipe says
    (`models:`), or in $MICHI2_SED_MODELS, or where `michi2 makelib setup` put the third-party data (`_third_party`);
    a file of the models, when relative, is relative to that directory, and that directory itself, when relative, to
    where it is given: the recipe, or the directory one is in. A recipe that reads nothing needs none. Returns what
    was made: the files, and the libraries with their names."""
    directory = Path(directory)
    if models is not None:
        said, here = models, Path.cwd()
    elif recipe.models is not None:
        said, here = recipe.models, Path(os.path.expanduser(str(recipe.base)))
    else:
        from ._third_party import third_party_root
        said, here = os.environ.get('MICHI2_SED_MODELS') or third_party_root(), Path.cwd()
    recipe.root = None
    if said is not None:
        said = Path(os.path.expanduser(str(said)))
        recipe.root = Path(os.path.abspath(said if said.is_absolute() else here / said))
        if not recipe.root.is_dir():
            raise RecipeError('there is no directory of the models at %s' % recipe.root)
    built = recipe.build()
    directory.mkdir(parents=True, exist_ok=True)
    written, libraries = [], []
    for name, library, rows, space in built:
        problems = header_problems(library)
        if problems:
            raise RecipeError('%s: the header of the library says %s, which is not what the library is' % (name, problems[0]))
        for form in recipe.formats:
            path = directory / (name + '.' + EXTENSION[form])
            if form == 'ascii':
                with open(path, 'w', encoding='utf-8', newline='') as stream:
                    for line in library.header_lines:
                        stream.write('# ' + line + '\n')  # a '#' and a blank: michi2 v05 reads no header line that has not the blank
                    stream.write('\n'.join(rows) + '\n')
                read = read_library(path)
                differs = difference(library, read)
                if differs:
                    os.remove(path)
                    raise RecipeError('%s: read back, it is not the library that was made: %s' % (path, differs))
            else:
                write_library(library, path)
            written.append(path)
        libraries.append((name, library))
    return {'files': written, 'libraries': libraries}
