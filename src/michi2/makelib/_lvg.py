"""A library of line ladders (LVG) from a recipe: the grid of the recipe, RADEX
on every point of it, and what RADEX printed gathered into a library -- in
the ASCII format of michi2 v05, and in the FITS or the HDF5 format
(docs/library_format.md).

A recipe is a YAML file: the grid, the model of a point of it (what RADEX is
asked), the species, and the columns of the library as expressions of all
that. The recipes of the package are in recipes/lvg/; the first is the
SuperMongo macro makeliblvg_z_with_CO_and_C_atom_varying_abundance.sm of
make.libs in Python, and gives the same library row for row.
"""

import hashlib
import itertools
import math
import os
import re
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from ..lib import Library, difference, header_problems, numbers_of_texts, read_library, row_parameters, write_library
from ._expression import Expression, RecipeError, number_or_expression
from ._radex import Job, Radex, number

KEYS = ('kind', 'name', 'radex', 'data_dir', 'formats', 'redshift', 'distance_mpc', 'grid', 'model', 'partners',
        'species', 'derived', 'library', 'run')
RUN_KEYS = ('processes', 'attempts', 'timeout_seconds', 'on_failure', 'on_nonconvergence', 'keep_work')
SPECIES_KEYS = ('name', 'id', 'data', 'abundance', 'column', 'frequency')
COLUMN_KEYS = ('name', 'value', 'format', 'text', 'note', 'grid')
FORMATS = ('ascii', 'fits', 'fits.gz', 'hdf5')
EXTENSION = {'ascii': 'lvg', 'fits': 'fits', 'fits.gz': 'fits.gz', 'hdf5': 'h5'}  # the file of a format
LUMDIST = 'calc_lumdist'  # what `distance_mpc` may say instead of a number
# what the model of a point of the grid says that RADEX is asked for
OF_MODEL = ('T_kin', 'T_background', 'line_width')
# what there is of a species and of a line in the expressions of a library
OF_SPECIES = ('id', 'abundance', 'column')
OF_LINE = ('J_upper', 'J_low', 'E_up', 'frequency', 'wavelength', 'T_ex', 'tau', 'T_RJ', 'pop_up', 'pop_low', 'flux_K_kms', 'flux_erg')
GIVEN = ('z', 'distance_mpc', 'name') + OF_SPECIES + OF_LINE  # the names a recipe may not give to a parameter
CONVERSION = re.compile(r'%(?!%)[#0\- +]*\d*(?:\.\d+)?[diouxXeEfFgGcrsa]')
LISTED = 100  # the runs that did not converge or failed, listed in the header of the library up to so many


# ---- the luminosity distance of the SuperMongo macro calc_lumdist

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

def _only(mapping, allowed, what):
    """That a mapping has no key outside `allowed`."""
    unknown = [key for key in mapping if key not in allowed]
    if unknown:
        raise RecipeError('%s has %s, which it does not take; it takes %s%s' % (
            what, ', '.join(repr(key) for key in unknown), ', '.join(allowed),
            ' (an expression with a comma in it goes between quotes in a mapping written with braces: {column: ''sig(a*b, 10)''})'
            if any(')' in key or key.replace('.', '').isdigit() for key in unknown if isinstance(key, str)) else ''))


def _mapping(value, what):
    if not isinstance(value, dict):
        raise RecipeError('%s: a mapping, not %r' % (what, value))
    return value


def _listing(value, what):
    if not isinstance(value, list):
        raise RecipeError('%s: a list, not %r' % (what, value))
    return value


def _name(value, what):
    if not isinstance(value, str) or not value.replace('-', '_').isidentifier():
        raise RecipeError('%s: a name (letters, digits and _), not %r' % (what, value))
    return value


def _plain_number(value, what, positive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or (positive and value <= 0):
        raise RecipeError('%s: %s, not %r' % (what, 'a number above 0' if positive else 'a number', value))
    return float(value)


def _evaluate(value, scope):
    """A number, or an expression with what `scope` holds."""
    return value(scope) if isinstance(value, Expression) else value


def _axis(spec, what):
    """The values of a parameter of the grid: given one by one, or from `first` to `last` by `step` (the last is not gone past)."""
    if isinstance(spec, list):
        if not spec:
            raise RecipeError('%s: no value' % what)
        values = [_plain_number(value, what) for value in spec]
    else:
        spec = _mapping(spec, what)
        _only(spec, ('first', 'last', 'step'), what)
        for key in ('first', 'last', 'step'):
            if key not in spec:
                raise RecipeError('%s has no %s' % (what, key))
        first = _evaluate(number_or_expression(spec['first'], what + '.first'), {})
        last = _evaluate(number_or_expression(spec['last'], what + '.last'), {})
        step = _evaluate(number_or_expression(spec['step'], what + '.step'), {})
        if step == 0 or (last - first) * step < 0:
            raise RecipeError('%s: from %g to %g by %g is not a line of numbers' % (what, first, last, step))
        values = [first + step * i for i in range(int(math.floor((last - first) / step + 1e-9)) + 1)]
    if any(np.diff(values) <= 0):
        raise RecipeError('%s: the values must climb, one by one' % what)
    return values


class Column:
    """A column of the library: its `name`; what it holds (`value`: a number, an expression, or `name` for the name of the
    species); the printf `format` it is written with in the ASCII format; the `text` that names it in the header (TPARn)
    and the `note` that follows it there; and, for a parameter, the parameter of the grid it is (`grid`), when it is one
    -- such a parameter is independent, the others are not."""

    def __init__(self, given, what, parameter=False):
        given = _mapping(given, what)
        _only(given, COLUMN_KEYS, what)
        self.name = _name(given.get('name'), what + '.name')
        if 'value' not in given:
            raise RecipeError('%s has no value' % what)
        self.is_text = isinstance(given['value'], str) and given['value'].strip() == 'name'
        self.expression = None if self.is_text else number_or_expression(given['value'], what + '.value')
        self.text = str(given.get('text', self.name))
        if not self.text or '=' in self.text or '#' in self.text:
            raise RecipeError('%s.text: a text without = and # (it goes into the header as TPARn), not %r' % (what, self.text))
        self.note = str(given.get('note', '')).strip()
        if '#' in self.note:
            raise RecipeError('%s.note: a text without # (it goes into the header after a #), not %r' % (what, self.note))
        if 'format' not in given:
            raise RecipeError('%s has no format: how a value is written in the ASCII format (%%15.6e, %%10g, %%12d, %%15s)' % what)
        self.format = given['format']
        if not isinstance(self.format, str) or len(CONVERSION.findall(self.format)) != 1:
            raise RecipeError('%s.format: a printf format for one value, not %r' % (what, self.format))
        try:
            self.format % ('CO' if self.is_text else 1.0)
        except (TypeError, ValueError) as error:
            raise RecipeError('%s.format: %s takes what the column holds (%s)' % (what, self.format, error)) from None
        self.grid = None if not parameter or given.get('grid') is None else _name(given['grid'], what + '.grid')
        if not parameter and given.get('grid') is not None:
            raise RecipeError('%s: the channel and the value of a template are not a parameter of the grid' % what)

    def of(self, scope):
        """The column over the rows, from what `scope` holds: an array of texts for the name of the species, of numbers for the rest."""
        return scope['name'] if self.is_text else np.atleast_1d(_evaluate(self.expression, scope))


def _cells(column, values):
    """A column as its recipe writes it: a text for a row of `values`."""
    try:
        return [column.format % value for value in np.asarray(values).tolist()]
    except (TypeError, ValueError) as error:
        raise RecipeError('the format %r of the column %s does not take what it holds: %s' % (column.format, column.name, error)) from None


class Species:
    """A species of the library: every point of the grid is a run of RADEX for it, given the column of the species
    (`column`: an expression with the `abundance` in it) and asked for the lines within a range of frequency."""

    def __init__(self, given, what):
        given = _mapping(given, what)
        _only(given, SPECIES_KEYS, what)
        self.name = str(given.get('name', ''))
        if not self.name or any(character.isspace() for character in self.name) or '#' in self.name:
            raise RecipeError('%s.name: one word, not %r' % (what, self.name))
        if isinstance(given.get('id'), bool) or not isinstance(given.get('id'), int) or not 0 < given['id'] < 1000:
            raise RecipeError('%s.id: a whole number from 1 to 999 (a line is id*1e6 + J_upper*1e3 + J_low), not %r' % (what, given.get('id')))
        self.id = int(given['id'])
        self.data = str(given.get('data', ''))
        if not self.data or os.path.basename(self.data) != self.data:
            raise RecipeError('%s.data: the name of a file of molecular data (it is looked for in the directory of the data), not %r'
                              % (what, self.data))
        for key in ('abundance', 'column'):
            if key not in given:
                raise RecipeError('%s has no %s%s' % (what, key, ' (what RADEX is given, with the abundance in it)' if key == 'column' else ''))
            setattr(self, key, number_or_expression(given[key], what + '.' + key))
        frequency = _listing(given.get('frequency'), what + '.frequency')
        if len(frequency) != 2:
            raise RecipeError('%s.frequency: two numbers in GHz, not %r' % (what, given.get('frequency')))
        self.frequency = [_plain_number(value, what + '.frequency') for value in frequency]
        if self.frequency[1] <= self.frequency[0]:
            raise RecipeError('%s.frequency: the second number must be above the first' % what)


class Recipe:
    """A recipe of a library of line ladders as its YAML file gives it, checked. An expression is evaluated with the
    names of the grid and of the model, then of the species, of the line, and of what was derived before it."""

    def __init__(self, given, text='', base=None):
        _only(_mapping(given, 'the recipe'), KEYS, 'the recipe')
        if given.get('kind') != 'lvg':
            raise RecipeError('kind: the recipe of a library of line ladders says `kind: lvg`, not %r' % given.get('kind'))
        self.text = text  # the recipe as it was read: it goes into the header of the library
        self.base = Path(base) if base is not None else Path.cwd()
        self.name = str(given.get('name', ''))
        if not self.name or os.path.basename(self.name) != self.name or self.name.startswith('.'):
            raise RecipeError('name: the name of the library (its files are <name>.lvg, <name>.fits), not %r' % self.name)
        for key in ('radex', 'data_dir'):
            if given.get(key) is not None and not isinstance(given[key], str):
                raise RecipeError('%s: a path or null, not %r' % (key, given[key]))
        self.radex, self.data_dir = given.get('radex'), given.get('data_dir')
        formats = [str(form) for form in _listing(given.get('formats', ['fits', 'ascii']), 'formats')]
        if not formats or len(set(formats)) != len(formats) or any(form not in FORMATS for form in formats):
            raise RecipeError('formats: any of %s, each once; not %r' % (', '.join(FORMATS), given.get('formats')))
        self.formats = formats
        self.redshift = _plain_number(given.get('redshift', 0.0), 'redshift')
        if self.redshift < 0:
            raise RecipeError('redshift: not below 0')
        self.distance_by = LUMDIST if given.get('distance_mpc') == LUMDIST else None
        self.distance_mpc = (lumdist(self.redshift) if self.distance_by
                             else _plain_number(given.get('distance_mpc'), 'distance_mpc (in Mpc, or %s)' % LUMDIST, positive=True))

        # the grid: the first parameter is the slowest
        self.axes = [(_name(name, 'grid.%s' % name), _axis(spec, 'grid.%s' % name)) for name, spec in _mapping(given.get('grid'), 'grid').items()]
        if not self.axes:
            raise RecipeError('grid: a library has at least one parameter on a grid')
        # the model of a point of the grid
        self.model = [(_name(name, 'model.%s' % name), number_or_expression(value, 'model.%s' % name))
                      for name, value in _mapping(given.get('model', {}), 'model').items()]
        missing = [name for name in OF_MODEL if name not in [what for what, _ in self.axes] + [what for what, _ in self.model]]
        if missing:
            raise RecipeError('model: RADEX is asked for %s, which neither the grid nor the model has' % ', '.join(missing))
        taken = [name for name, _ in self.axes] + [name for name, _ in self.model]
        if len(set(taken)) != len(taken):
            raise RecipeError('a name is given to two of the parameters of the grid and of the model: %s' % ', '.join(sorted(set(name for name in taken if taken.count(name) > 1))))
        wrong = [name for name in taken if name in GIVEN]
        if wrong:
            raise RecipeError('%s: a name that is given to what a recipe did not make (z, distance_mpc, and what there is of a species and of a line)'
                              % ', '.join(wrong))
        # the collision partners
        self.partners = []
        for partner in _listing(given.get('partners', []), 'partners'):
            what = 'partners.%d' % len(self.partners)
            partner = _mapping(partner, what)
            _only(partner, ('name', 'density'), what)
            self.partners.append((str(partner.get('name', '')), number_or_expression(partner.get('density'), what + '.density')))
        if not 1 <= len(self.partners) <= 9:
            raise RecipeError('partners: RADEX takes from one to nine collision partners, not %d' % len(self.partners))
        # the species
        self.species = [Species(spec, 'species.%d' % n) for n, spec in enumerate(_listing(given.get('species'), 'species'))]
        if not self.species:
            raise RecipeError('species: a library has at least one species')
        if len({spec.id for spec in self.species}) != len(self.species):
            raise RecipeError('species: two species have one id')
        # what is derived of a line
        self.derived = [(_name(name, 'derived'), number_or_expression(value, 'derived.%s' % name))
                        for name, value in _mapping(given.get('derived', {}), 'derived').items()]
        # the library
        library = _mapping(given.get('library'), 'library')
        _only(library, ('channel', 'template', 'parameters'), 'library')
        self.channel = Column(library.get('channel'), 'library.channel')
        self.template = Column(library.get('template'), 'library.template')
        self.parameters = [Column(column, 'library.parameters.%d' % n, parameter=True)
                           for n, column in enumerate(_listing(library.get('parameters', []), 'library.parameters'))]
        names = [column.name for column in [self.channel, self.template] + self.parameters]
        if len(set(names)) != len(names):
            raise RecipeError('library: two columns have one name: %s' % ', '.join(sorted(set(name for name in names if names.count(name) > 1))))
        texts = [column.text for column in self.parameters]
        if len(set(texts)) != len(texts):
            raise RecipeError('library.parameters: two parameters have one text in the header: %s' % ', '.join(sorted(set(text for text in texts if texts.count(text) > 1))))
        independent = [column.grid for column in self.parameters if column.grid is not None]
        if independent != [name for name, _ in self.axes][::-1]:
            raise RecipeError('library.parameters: the parameters that are on the grid (`grid:`) must be the grid from the one that varies fastest '
                              'to the slowest; the grid is listed the slowest first (%s), so the parameters on it are %s -- what is given is %s'
                              % (', '.join(name for name, _ in self.axes), ', '.join(name for name, _ in self.axes[::-1]), ', '.join(independent) or 'none'))
        # the run
        self.run = _mapping(given.get('run', {}), 'run')
        _only(self.run, RUN_KEYS, 'run')
        processes = self.run.get('processes')
        if processes is not None and (isinstance(processes, bool) or not isinstance(processes, int) or processes < 1):
            raise RecipeError('run.processes: a whole number from 1 up, or null for as many as there are processors, not %r' % processes)
        if not isinstance(self.run.get('keep_work', False), bool):
            raise RecipeError('run.keep_work: true or false, not %r' % self.run.get('keep_work'))

    def processes(self):
        return self.run.get('processes') or os.cpu_count() or 1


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
    recipe = Recipe(given, text=text, base=path.parent)
    recipe.overrides = [str(option) for option in overrides]  # what --set changed: said in the record of the library
    return recipe, path


def recipes():
    """The recipes of line ladders that the package has: (name, path, the first line of comment above them)."""
    found = []
    for path in sorted((Path(__file__).parent / 'recipes' / 'lvg').glob('*.yaml')):
        first = next((line.lstrip('#').strip() for line in path.read_text().split('\n') if line.strip()), '')
        found.append((path.stem, path, first))
    return found


# ---- making the library

def _points(recipe):
    """Every point of the grid with its model: a mapping of names to numbers; the first parameter of the grid is the slowest."""
    points = []
    for values in itertools.product(*(axis for _, axis in recipe.axes)):
        scope = dict(zip((name for name, _ in recipe.axes), values))
        scope['z'], scope['distance_mpc'] = recipe.redshift, recipe.distance_mpc
        for name, value in recipe.model:
            scope[name] = _evaluate(value, scope)
        points.append(scope)
    return points


def _jobs(recipe, points):
    """A Job for every species of every point of the grid; runs that RADEX would be given the same are one job. Returns the jobs,
    the species each is of, and for (point, species) which job is its."""
    jobs, of, seen, owner = [], [], {}, {}
    grid = [name for name, _ in recipe.axes]
    for p, scope in enumerate(points):
        about = ' '.join('%s=%s' % (name, number(scope[name])) for name in grid)
        partners = [(name, _evaluate(density, scope)) for name, density in recipe.partners]
        for s, species in enumerate(recipe.species):
            abundance = _evaluate(species.abundance, scope)
            job = Job(species.data, species.frequency, scope['T_kin'], partners, scope['T_background'],
                      _evaluate(species.column, dict(scope, abundance=abundance)), scope['line_width'], tag='run-%d' % len(jobs), about=about)
            key = job.input('./out/x.out')
            owner[(p, s)] = seen.setdefault(key, len(jobs))
            if owner[(p, s)] == len(jobs):
                jobs.append(job)
                of.append(species.name)
    return jobs, of, owner


def _table(recipe, points, jobs, runs, owner):
    """The rows of the library as arrays, in the order of the library: a point of the grid, then a species of it, then a line.
    The lines of a run that failed are numbered as those of a run of the species that worked, and are not calculated (NaN).
    Returns what the expressions of the library are evaluated with (a row a line of a template), and how many lines
    a template has of each species."""
    species = recipe.species
    count = [max(len(runs[owner[(p, s)]].lines) for p in range(len(points))) for s in range(len(species))]
    if 0 in count:
        raise RecipeError('%s: no run of RADEX gave a line, so the library cannot say how many a template has of it'
                          % ', '.join(who.name for who, lines in zip(species, count) if lines == 0))
    worked = {}  # a species: the lines of a run of it that worked
    for p in range(len(points)):
        for s in range(len(species)):
            if runs[owner[(p, s)]].status == 'done':
                worked.setdefault(s, runs[owner[(p, s)]].lines)
    numbers = [name for name, _ in recipe.axes] + [name for name, _ in recipe.model] + ['z', 'distance_mpc'] + list(OF_SPECIES) + list(OF_LINE)
    scope = {name: [] for name in numbers}
    scope['name'] = []
    for p, point in enumerate(points):
        for s, who in enumerate(species):
            job, run = jobs[owner[(p, s)]], runs[owner[(p, s)]]
            if len(run.lines) not in (count[s], 0) or count[s] == 0:
                raise RecipeError('%s gives %d lines at one point of the grid and %d at %s: the lines of a template must be the same over the grid'
                                  % (who.name, count[s], len(run.lines), job.about))
            lines = np.array(run.lines if run.status == 'done' else worked[s], dtype=float).reshape(count[s], len(OF_LINE))
            if run.status != 'done':
                lines[:, 5:] = np.nan  # numbered as the lines of a run that worked; T_ex, tau, T_RJ and the rest not calculated
            for name, value in point.items():
                if name in scope:
                    scope[name].append(np.full(count[s], value))
            scope['id'].append(np.full(count[s], who.id))
            scope['abundance'].append(np.full(count[s], _evaluate(who.abundance, point)))
            scope['column'].append(np.full(count[s], job.column))
            scope['name'].append(np.full(count[s], who.name, dtype=object))
            for n, name in enumerate(OF_LINE):
                scope[name].append(lines[:, n])
    for name in scope:
        scope[name] = np.concatenate(scope[name])
    for name, value in recipe.derived:
        scope[name] = _evaluate(value, scope)
    return scope, count


def _record(recipe, driver, jobs, of, runs, processes, when, failed, not_converged, of_a_line=()):
    """The record of how the library was made, the first lines of the header of the library: the date, the program, the recipe as it
    was read and its SHA-256, RADEX and the files of molecular data by their SHA-256, and what became of the runs (`failed` and
    `not_converged`: the runs that did, by their number)."""
    lines = [when,
            'PROVENANCE: made with michi2 %s, `michi2 makelib lvg`' % __version__,
            'RECIPESHA = %s' % hashlib.sha256(recipe.text.encode('utf-8')).hexdigest()]
    lines += ['RECIPE> ' + text for text in recipe.text.rstrip('\n').split('\n')]
    lines += ['SET = %s' % option for option in getattr(recipe, 'overrides', [])]  # what the command line changed in the recipe
    lines += ['RADEXSHA = %s' % driver.sha256,
              'RADEXVER = %s' % (driver.version or 'not said'),
              'RUNS = %d runs of RADEX, %d at a time; %d failed, %d did not converge' % (len(runs), processes, len(failed), len(not_converged)),
              'SPECIES = %s' % ', '.join('%d %s' % (who.id, who.name) for who in recipe.species)]  # what a code of a line names
    if of_a_line:
        lines.append('CHANNELPARS = %s' % ', '.join(of_a_line))  # the parameters that are a property of a line, not of a template
    lines += ['INPUTSHA = %s %s' % (digest, name) for name, digest in sorted(driver.files.items())]
    for label, chosen in (('FAILED', failed), ('NOTCONVERGED', not_converged)):  # the runs that did not go as wanted, by their point of the grid
        lines += ['%s = %s %s' % (label, of[index], _one_line(jobs[index].about)) for index in chosen[:LISTED]]
        if len(chosen) > LISTED:
            lines.append('%s = ... and %d more, in the record of the runs' % (label, len(chosen) - LISTED))
    return lines


def _header(recipe, counts, ntpl, record):
    """The lines of the header of the ASCII library: the record of how it was made; what every library of michi2 v05 says of
    itself; and the names of the columns with, under them, "---" where a column has no unit."""
    lines = list(record)
    lines += ['NVAR  = 2 # Variable X Y',
              'TVAR1 = ' + recipe.channel.text,
              'TVAR2 = ' + recipe.template.text,
              'CVAR1 = 1' + ((' # ' + recipe.channel.note) if recipe.channel.note else ' # the channel coordinate is in column 1'),
              'CVAR2 = 2' + ((' # ' + recipe.template.note) if recipe.template.note else ' # the value of a template is in column 2'),
              'NVAR1 = %d # %s' % (sum(counts), ', '.join('%s: %d lines' % (who.name, count) for who, count in zip(recipe.species, counts))),
              'NVAR2 = %d # combination of all independent parameters' % ntpl,
              'NPAR  = %d # Parameter 1 2 3 ...' % len(recipe.parameters)]
    lines += ['TPAR%d = %s' % (n + 1, column.text) + ((' # ' + column.note) if column.note else '') for n, column in enumerate(recipe.parameters)]
    lines += ['NPAR%d = %d%s' % (n + 1, len(dict(recipe.axes)[column.grid]) if column.grid is not None else 1,
                                 '' if column.grid is not None else ' # this PAR is non-independent') for n, column in enumerate(recipe.parameters)]
    lines += ['CPAR%d = %d # column number of this PAR' % (n + 1, n + 3) for n in range(len(recipe.parameters))]
    lines.append('')
    names = [recipe.channel.name, recipe.template.name] + [column.name for column in recipe.parameters]
    widths = [max(len(name), 3) for name in names]
    lines.append(''.join(name.ljust(width) + '  ' for name, width in zip(names, widths)).rstrip())
    lines.append(''.join('---'.ljust(width) + '  ' for width in widths).rstrip())
    return lines


def _varies(values, nchan):
    """Whether what every line has (a value a line, a template after the other) is not the same on every line of a template."""
    rows = np.asarray(values, dtype=float).reshape(-1, nchan)
    return bool(np.any((rows != rows[:, :1]) & np.isfinite(rows)))


def _one_line(text):
    return ' '.join(str(text).split())


def _run_log(recipe, jobs, of, runs):
    """The record of every run of RADEX, one line for each: what it was given and what it gave."""
    lines = ['# The runs of RADEX that made %s: one line for each.' % recipe.name,
             '# tag  species  the point of the grid  column [cm-2]  attempts  status  iterations  converged  what went wrong']
    for job, name, run in zip(jobs, of, runs):
        lines.append('  '.join([job.tag, name, job.about, number(job.column), '%d' % run.attempts, run.status,
                                '%d' % run.iterations if run.iterations is not None else '?', {True: 'yes', False: 'no', None: '?'}[run.converged]]
                               + ([_one_line(run.error)] if run.error else [])))
    return lines


def radex_to_run(recipe, radex=None, data_dir=None):
    """The RADEX to run and the directory of its molecular data: what is given, or what the recipe says (`radex:`,
    `data_dir:`, relative to the recipe), or what the environment says ($MICHI2_RADEX, $MICHI2_RADEX_DATA), or -- for
    RADEX -- the third-party data of the machine (`michi2 makelib setup`, `_third_party.radex_executable`). The files
    of molecular data, when none is said, are ../data next to RADEX, or those of the third-party data."""
    executable = radex or recipe.radex or os.environ.get('MICHI2_RADEX')
    from ._third_party import radex_data, radex_executable
    executable = executable or radex_executable()
    if not executable:
        raise RecipeError('there is no RADEX to run: say --radex PATH, set MICHI2_RADEX, put `radex:` in the recipe, or run `michi2 makelib setup`')
    if not os.path.isabs(executable) and os.path.exists(recipe.base / executable):
        executable = str(recipe.base / executable)  # a path of the recipe is relative to the recipe
    data = data_dir or recipe.data_dir or os.environ.get('MICHI2_RADEX_DATA')
    if data and not os.path.isabs(data) and os.path.exists(recipe.base / data):
        data = str(recipe.base / data)
    if not data:
        data = os.path.join(os.path.dirname(str(executable)), os.pardir, 'data')
        if not os.path.isdir(data):
            data = radex_data()
    if not data:
        raise RecipeError('there are no files of molecular data for RADEX: say --data-dir PATH, set MICHI2_RADEX_DATA, or run `michi2 makelib setup`')
    return executable, os.path.normpath(data)


def make(recipe, directory, log=lambda text: None, radex=None, data_dir=None, processes=None):
    """Make the library of the recipe in `directory`. RADEX is `radex`, or what the recipe says, or $MICHI2_RADEX, or
    the RADEX of the third-party data (`radex_to_run`); its molecular data are in `data_dir`, or where the recipe says,
    or $MICHI2_RADEX_DATA, or ../data next to RADEX. Returns what was made: the files, the library, the numbers of the runs.

    A run that fails is run again (run.attempts, 2 by default). When runs fail after that and the recipe says
    `on_failure: stop` (the default), no library is written; `nan` writes it with NaN where a run failed. RADEX
    writes its lines even when it did not converge: they are in the library as RADEX left them (`on_nonconvergence:
    keep`, the default, as the libraries of make.libs are), or `stop` writes no library. What every run was given and
    gave is in <name>.runs.txt whatever comes."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    processes = processes or recipe.processes()
    attempts, timeout = recipe.run.get('attempts', 2), recipe.run.get('timeout_seconds', 600.0)
    if isinstance(attempts, bool) or not isinstance(attempts, int) or attempts < 1:
        raise RecipeError('run.attempts: a whole number from 1 up, not %r' % attempts)
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not timeout > 0:
        raise RecipeError('run.timeout_seconds: a number above 0, not %r' % timeout)
    on_failure, on_nonconvergence = recipe.run.get('on_failure', 'stop'), recipe.run.get('on_nonconvergence', 'keep')
    if on_failure not in ('stop', 'nan') or on_nonconvergence not in ('keep', 'stop'):
        raise RecipeError('run.on_failure is stop or nan, and run.on_nonconvergence is keep or stop, not %r and %r' % (on_failure, on_nonconvergence))
    executable, data = radex_to_run(recipe, radex, data_dir)

    started = time.time()
    points = _points(recipe)
    jobs, of, owner = _jobs(recipe, points)
    log('RADEX on %d points of the grid: %d runs, %d at a time.' % (len(points), len(jobs), processes))
    driver = Radex(executable, data, directory / (recipe.name + '.radex'), timeout)
    runs = driver.run(jobs, processes, attempts)
    seconds = time.time() - started
    failed = [index for index, run in enumerate(runs) if run.status != 'done']
    not_converged = [index for index, run in enumerate(runs) if run.status == 'done' and run.converged is False]
    record_of_runs = directory / (recipe.name + '.runs.txt')
    record_of_runs.write_text('\n'.join(_run_log(recipe, jobs, of, runs)) + '\n')
    log('%d runs in %.1f s: %d failed, %d did not converge.' % (len(runs), seconds, len(failed), len(not_converged)))
    if failed and on_failure == 'stop':
        raise RecipeError('%d of %d runs of RADEX failed; no library is written. The first: %s, %s: %s. What every run was given and gave is in %s, '
                          'and the directory RADEX ran in is kept. run.on_failure: nan writes the library with NaN where a run failed.'
                          % (len(failed), len(jobs), of[failed[0]], jobs[failed[0]].about, _one_line(runs[failed[0]].error), record_of_runs))
    if not_converged and on_nonconvergence == 'stop':
        driver.clean()
        raise RecipeError('%d of %d runs of RADEX did not converge; no library is written, as run.on_nonconvergence says. The first: %s, %s. '
                          'What every run was given and gave is in %s.' % (len(not_converged), len(jobs), of[not_converged[0]], jobs[not_converged[0]].about, record_of_runs))

    try:
        scope, counts = _table(recipe, points, jobs, runs, owner)
        columns = [recipe.channel, recipe.template] + recipe.parameters
        cells = [_cells(column, column.of(scope)) for column in columns]  # what the ASCII format says: a text for a row
        rows = [' '.join(row) for row in zip(*cells)]
        widths = {len(row) for row in rows}
        if len(widths) != 1:
            raise RecipeError('the rows of the library are not of one width (%s), which the ASCII format needs: a format must give one width whatever '
                              'the number (%%15.6e, %%10g, %%12d, %%15s)' % ' and '.join(str(width) for width in sorted(widths)[:3]))
        # the library is what the ASCII format says of it: every number as its format writes it, read back; so the FITS and the HDF5
        # library hold what the ASCII library holds. A text is kept as it is, and is what michi2 v05 makes of it in the numbers (the
        # number it starts with, 0 as a rule)
        numbers = [numbers_of_texts(texts) if column.is_text else np.array([float(text) for text in texts]) for column, texts in zip(columns, cells)]

        nchan, ntpl, npar = sum(counts), len(points), len(recipe.parameters)
        library = Library()
        library.path = str(directory / (recipe.name + '.lvg'))
        library.nchan, library.ntpl, library.npar = nchan, ntpl, npar
        library.x = numbers[0][:nchan].copy()
        library.values = numbers[1].reshape(ntpl, nchan)
        # every row -- a line -- has its parameters: the optical depth and the excitation temperature of the line, the species it is a
        # line of. The ASCII format writes them row by row, and version 2 of the FITS and the HDF5 formats keeps those that are not the
        # same on every row of a template for every row (docs/library_format.md). The parameters of a template are those of its first
        # row, as every reader makes them (Library.finish); only a text that differs from a line to the other is kept for every row
        library.row_params = (np.stack(numbers[2:], axis=1) if npar else np.zeros((len(rows), 0))).reshape(ntpl, nchan, npar)
        library.row_text = [text.reshape(ntpl, nchan) if text is not None else None
                            for text in (np.array([cell.strip() for cell in cells[n + 2]], dtype=object) if column.is_text else None
                                         for n, column in enumerate(recipe.parameters))]
        library.row_text = [text if varies else None for text, varies in zip(library.row_text, row_parameters(library))]
        library.par_name = [column.text for column in recipe.parameters]
        library.npar_values = [len(dict(recipe.axes)[column.grid]) if column.grid is not None else 1 for column in recipe.parameters]
        library.par_unit = [''] * len(recipe.parameters)
        library.column_name = [column.name for column in columns]
        library.column_unit = [''] * len(columns)
        # kept as a reader keeps the lines of a header: without blanks at either end
        # the parameters that differ from a line to the other within a template are a property of a line, not of the template (as
        # the ASCII format makes them out: by their numbers; a text is not looked at)
        of_a_line = [column.text for n, column in enumerate(recipe.parameters) if not column.is_text and _varies(numbers[n + 2], nchan)]
        library.header_lines = [line.strip() for line in _header(recipe, counts, ntpl, _record(
            recipe, driver, jobs, of, runs, processes, datetime.now().strftime('%Y-%m-%d %H:%M:%S'), failed, not_converged, of_a_line))]
        library.finish(recipe.name)
        problems = header_problems(library)
        if problems:
            raise RecipeError('the header of the library says %s, which is not what the library is' % problems[0])

        written = []
        for form in recipe.formats:
            path = directory / (recipe.name + '.' + EXTENSION[form])
            if form == 'ascii':
                with open(path, 'w', encoding='utf-8', newline='') as stream:
                    for line in library.header_lines:
                        stream.write('# ' + line + '\n')  # a '#' and a blank: michi2 v05 reads no header line that has not the blank
                    stream.write('\n'.join(rows) + '\n')
                read = read_library(path)
                differs = difference(library, read)
                if differs == 'the header':  # which line, as the reader keeps it
                    differs += '; the first that is not as it was written: %s' % next(
                        ('%r for %r' % (b, a) for a, b in itertools.zip_longest(library.header_lines, read.header_lines) if a != b), 'another number of lines')
                if differs:
                    os.remove(path)
                    raise RecipeError('%s: read back, it is not the library that was made: %s' % (path, differs))
            else:
                write_library(library, path)
            written.append(path)
    except RecipeError:
        if not recipe.run.get('keep_work'):
            driver.clean()
        raise
    if not recipe.run.get('keep_work'):
        driver.clean()
    return {'files': written, 'library': library, 'runs': len(runs), 'failed': len(failed), 'not_converged': not_converged,
            'jobs': jobs, 'of': of, 'record': record_of_runs, 'seconds': seconds, 'processes': processes, 'radex': driver,
            'work': Path(driver.work_dir)}
