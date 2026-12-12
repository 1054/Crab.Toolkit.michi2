"""Putting a library together: the parameters of its templates, the library as the ASCII format prints it, and what
every recipe of a library of SED templates has -- its kind, name, formats, where the models are, and the record of
the header that says how it was made."""

import hashlib
import math
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from ..lib import Library, row_parameters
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

EXTENSION = {'ascii': 'SED', 'fits': 'fits', 'fits.gz': 'fits.gz', 'hdf5': 'h5'}  # the file of a format
COMMON = ('kind', 'name', 'formats', 'models')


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
            'a property of a row, not of the grid' if parameter.on_rows else 'one value, the same for every template' if (numbers[n - 1] == numbers[n - 1][0]).all()
            else 'not on the grid: a value for each template, that the others of its template determine')))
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



class Recipe:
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
                 'PROVENANCE: made with michi2 %s, `%s`, recipe %s (%s)' % (__version__, getattr(self, 'command', 'michi2 makelib sed'), self.name, title),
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
