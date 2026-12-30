"""What the adapters share: a fit as the core sees it and as the tables and
the plots want it (docs/refactor/design.md, section 4.1).

An adapter does four things for one kind of fit:

- `prepare(config)`: the run specification for the core (the observation, the
  libraries, the constraints) and what is needed to read the result back;
- `interpret(run, preparation)`: what the core found, as a `FitResult`: every
  fitted combination with its chi2 and its weight, and the physical
  quantities (`Quantity`) each of them has;
- the same from a table of michi2 v05 (`fit.out`), so that what was fitted
  long ago has the new tables and plots;
- `plot(fit, directory, config)`.

The tables are written for every fit alike (`michi2.tables`).
"""

import os
import re
from dataclasses import dataclass, field
from functools import cached_property, lru_cache
from pathlib import Path

import numpy as np
from astropy.table import Table

from ..core import CoreRun
from ..lib import library_format, read_library
from ..lib._library import ascii_layout, column_words, header_pairs, plain_unit


# ---------------------------------------------------------------------------
# Libraries: what the header says, and the parameters of the templates
# ---------------------------------------------------------------------------
@dataclass
class LibraryInfo:
    """What the header of a library says, without its values: the shape, the
    names and the units of the parameters, the header itself."""
    path: Path
    ntpl: int
    nchan: int
    npar: int
    par_name: list
    par_unit: list
    npar_values: list
    header: dict
    header_lines: list
    column_name: list
    column_unit: list
    cpar: list  # the column of every parameter (CPAR1, CPAR2, ... of the ASCII header)
    kind: str = ''  # what the library is, told by an adapter ('stellar', 'agn', 'dust', ...)

    def parameter(self, name):
        """The number of the parameter with this name (from 0); ValueError when there is none."""
        try:
            return self.par_name.index(name)
        except ValueError:
            raise ValueError('%s: the library has no parameter %r (it has %s)' % (self.path, name, ', '.join(self.par_name))) from None


def read_table(path):
    """A table in ASCII (any of the formats astropy knows) or in FITS (by the first bytes of the file)."""
    from astropy.io import ascii as asciitable
    path = Path(path)
    with open(path, 'rb') as stream:
        first = stream.read(80)
    if first.startswith(b'SIMPLE'):
        return Table.read(str(path), format='fits')
    return asciitable.read(str(path))


def write_points(table, path):
    """A table of points (the first three columns: the x, the value, its error) in the style of the `fit_<n>.in` of michi2 v05: a
    header line that starts with '#', then the rows; the IPAC writer's, with four spaces between the columns."""
    from astropy.io import ascii as asciitable
    asciitable.write(table, str(path), format='ipac', delimiter='    ', overwrite=True)
    lines, out, header = Path(path).read_text().splitlines(keepends=True), [], 0
    for line in lines:
        if line.startswith('\\'):  # a comment of the IPAC format
            out.append('#' + line[1:])
        elif header == 0:  # the line of the names of the columns: '#' for its first character
            out.append(('#' + line[1:]) if line[:1] == ' ' else ('#' + line))
            header += 1
        elif header < 4:  # the other three header lines of the IPAC format
            header += 1
        else:
            out.append(line)
    Path(path).write_text(''.join(out))


def resolved(path, base='.'):
    """A path given in a configuration, absolute: as it is when it is absolute already, else taken relative to `base` (the directory of
    the configuration file). The core reads the files where it runs, so it must have absolute paths."""
    path = Path(path).expanduser()
    return str(path) if path.is_absolute() else os.path.abspath(os.path.join(os.path.expanduser(str(base)), str(path)))


@lru_cache(maxsize=8)
def _read_kept(key, stamp, path):
    """What the cache keeps: a library read once for a file while the file stands as it was (the key says when it was last
    written and how big it is), the last eight in memory."""
    return read_library(path)


def library_of(path):
    """The library of a file in the FITS or the HDF5 format, as michi2.lib
    reads it. A file is read once while it is not rewritten: the adapters ask
    for the same library again and again (every line of a plot is a template)."""
    path = Path(path)
    status = path.stat()
    return _read_kept(str(path.resolve()), (status.st_mtime_ns, status.st_size), str(path))


def peek_library(path):
    """The header of a library in any format, read alone: for the ASCII format
    only the leading '#' lines are read."""
    path = Path(path)
    if library_format(str(path)) != 'ascii':
        library = library_of(path)
        npar = int(library.npar)
        return LibraryInfo(path, int(library.ntpl), int(library.nchan), npar, list(library.par_name), list(library.par_unit),
                            list(library.npar_values), dict(library.header), list(library.header_lines), list(library.column_name), list(library.column_unit),
                            list(range(3, 3 + npar)))
    lines = []
    with open(path, encoding='utf-8', errors='surrogateescape') as stream:
        for raw in stream:
            line = raw.rstrip('\r\n')
            if not line or line[0] != '#':
                break
            lines.append(line[1:].strip())
    layout = ascii_layout(header_pairs(lines), str(path))
    words = column_words(lines)
    names, units = words if words is not None else (['x', 'y'] + layout['par_name'], [''] * (2 + layout['npar']))
    units = [plain_unit(unit) for unit in units]
    return LibraryInfo(path, layout['ntpl'], layout['nchan'], layout['npar'], list(layout['par_name']),
                       [units[column - 1] if column - 1 < len(units) else '' for column in layout['cpar']],
                       list(layout['npar_values']), header_pairs(lines), lines, list(names), units, list(layout['cpar']))


def template_parameters(path, info=None):
    """The parameters of every template of a library: (names, units, values,
    texts). `values` is ntpl * npar; where a parameter is a text `values` has
    what michi2 v05 makes of it (0 as a rule) and `texts` the text."""
    info = info or peek_library(path)
    if library_format(str(path)) != 'ascii':
        library = library_of(path)
        return list(library.par_name), list(library.par_unit), np.array(library.params, dtype=float), [list(row) for row in library.param_text]
    # the ASCII format: NVAR2 blocks of NVAR1 rows, the parameters repeated on
    # every row of a block -- only the first row of each block is read
    cpar = info.cpar
    rows, count = [], 0
    with open(path, encoding='utf-8', errors='surrogateescape') as stream:
        for raw in stream:
            text = raw.strip()
            if not text or text[0] == '#':  # a header line, or a blank one: not a row
                continue
            if count % info.nchan == 0:
                rows.append(text)
                if len(rows) == info.ntpl:
                    break
            count += 1
    cells = [row.split() for row in rows]
    picked = [[row[column - 1] if column - 1 < len(row) else 'nan' for column in cpar] for row in cells]
    try:
        values = np.array([[float(cell) for cell in row] for row in picked], dtype=float).reshape(info.ntpl, info.npar)
    except ValueError:
        values = np.array([[float(cell) if _is_number(cell) else 0.0 for cell in row] for row in picked], dtype=float).reshape(info.ntpl, info.npar)
    texts = [['' if _is_number(cell) else cell for cell in row] for row in picked]
    return list(info.par_name), list(info.par_unit), values, texts


def _is_number(token):
    try:
        float(token)
    except ValueError:
        return False
    return True


@dataclass
class Component:
    """One component of the model: its library, what the library is, and its number (LIB1, LIB2, ...) in the constraints."""
    name: str
    number: int
    library: Path
    info: LibraryInfo
    kind: str = ''
    role: str = None  # of a dust library: 'warm' or 'cold'
    parameters: tuple = None  # what template_parameters gives (the names, the units, the values, the texts), once read
    level: list = None  # what template_level gives, once read

    def values(self):
        """(names, units, values, texts) of the parameters of every template of the library."""
        if self.parameters is None:
            self.parameters = template_parameters(self.library, self.info)
        return self.parameters

    def parameter(self, name):
        """The column (from 0) of the parameter `name` in the values of the templates."""
        return self.values()[0].index(name) if name in self.values()[0] else self.info.parameter(name)

    def template_level(self):
        """Of every parameter: whether it is a property of the template (the same on every channel of it). What is not -- the optical
        depth or the excitation temperature of a line in an LVG library -- is a property of a channel, and is not a quantity of a fit."""
        if self.level is None:
            if library_format(str(self.library)) != 'ascii' and not library_of(self.library).has_rows():
                # a library of version 1 of the FITS or the HDF5 format has the parameters of the first line of every template only: the
                # record of its header says which of them are a property of a line (CHANNELPARS, which `michi2 makelib` writes); where it
                # says nothing, they are all the template's
                of_a_line = [word.strip() for word in str(self.info.header.get('CHANNELPARS', '')).split(',') if word.strip()]
                level = [name not in of_a_line for name in self.info.par_name]
            else:
                _, _, parameters = read_template(self.library, self.info, 0)
                level = parameters.ndim == 2 and [bool(np.all(parameters[:, n] == parameters[0, n])) for n in range(min(parameters.shape[1], self.info.npar))]
            self.level = list(level or []) + [True] * (self.info.npar - len(level or []))
        return self.level


# ---------------------------------------------------------------------------
# What was fitted
# ---------------------------------------------------------------------------
@dataclass
class Solutions:
    """The fitted combinations: one row each.

    `chi2` is the chi2 at the best coefficients (the profile's); `weight` the
    share of each in the posterior (None when none is had); `index` and
    `coefficient` the template and the normalisation of every component;
    `parameter` the value of every parameter of the template of every
    component (NaN where a component has fewer parameters).
    """
    chi2: np.ndarray
    index: np.ndarray
    coefficient: np.ndarray
    parameter: np.ndarray
    weight: np.ndarray = None
    equal_weights: bool = False  # the rows are draws of one weight from the posterior
    chain: np.ndarray = None  # of the draws: the chain or the run they came from
    complete: bool = False  # every combination that is fitted is a row (the exact enumeration with all its states)
    source: str = 'core'

    def __len__(self):
        return int(len(self.chi2))

    def take(self, mask):
        """The solutions the mask picks."""
        mask = np.asarray(mask, dtype=bool)
        return Solutions(self.chi2[mask], self.index[mask], self.coefficient[mask], self.parameter[mask],
                         None if self.weight is None else self.weight[mask], self.equal_weights,
                         None if self.chain is None else self.chain[mask], False, self.source)

    def with_weights(self, weight, equal=False):
        """The same solutions with these weights (`equal`: they are the draws of one weight from the posterior)."""
        return Solutions(self.chi2, self.index, self.coefficient, self.parameter, np.asarray(weight, dtype=float), equal, self.chain, self.complete, self.source)

    @cached_property
    def best(self):
        """The row of the lowest chi2 (found once); -1 when there is none."""
        finite = np.isfinite(self.chi2)
        return int(np.argmin(np.where(finite, self.chi2, np.inf))) if finite.any() else -1


@dataclass
class Quantity:
    """A physical quantity with a value for every solution.

    `values` are what is tabulated: the logarithm in base 10 when `log` is
    set (Mstar in solar masses is tabulated as its log10, as the scripts of
    michi2 v05 tabulate it). `legacy` is what the scripts of v05 made of the
    same quantity, for a table that compares: {'delta_chisq', 'range',
    'nbin', 'step'}; None when there was no such table.
    """
    name: str
    label: str
    unit: str
    values: np.ndarray
    component: str = None
    log: bool = False
    legacy: dict = None
    description: str = ''
    raw: np.ndarray = None  # when log: the quantity itself, before the logarithm (NaN in `values` where it is not above 0)
    axis_log: bool = False  # the values themselves are drawn on an axis in log, its ticks saying them as they are: a quantity whose grid is log spaced (Tkin of the LVG)

    def __post_init__(self):
        self.values = np.asarray(self.values, dtype=float)
        if self.raw is not None:
            self.raw = np.asarray(self.raw, dtype=float)

    @property
    def varied(self):
        """The quantity is not the same in every solution. A nan is no value; -inf is one -- the logarithm of a quantity
        that is 0 --, so that a quantity that is 0 in some solutions and not in others varies."""
        values = self.values[~np.isnan(self.values)]
        if values.size < 2:
            return False
        if not np.all(np.isfinite(values)):
            return np.isfinite(values).any() or not np.all(values == values[0])
        return not np.allclose(np.diff(values), 0.0, rtol=0.0, atol=1e-10 * max(1e-300, abs(values[0])))


@dataclass
class Context:
    """What a fit was: the configuration, the components, the distances."""
    fit_type: str
    config: dict
    components: list
    redshift: float = 0.0
    distance_mpc: float = np.nan  # the luminosity distance the quantities are computed with
    constraints: list = field(default_factory=list)
    observation: dict = field(default_factory=dict)  # what was fitted: for the tables and the plots
    notes: list = field(default_factory=list)

    def component(self, name):
        for component in self.components:
            if component.name == name:
                return component
        raise KeyError(name)


@dataclass
class FitResult:
    context: Context
    solutions: Solutions
    quantities: list
    evidence: dict = None
    diagnostics: dict = None
    solver: str = ''
    log_z: float = None
    log_z_error: float = None
    channels: list = None  # the table of what was observed against the model: columns of (name, values, kind, description)

    def quantity(self, name, component=None):
        """The quantity with this name (and of this component); None when the fit has none."""
        for quantity in self.quantities:
            if quantity.name == name and (component is None or quantity.component == component):
                return quantity
        return None

    @property
    def best(self):
        return self.solutions.best

    @property
    def best_chi2(self):
        return float(self.solutions.chi2[self.best]) if self.best >= 0 else np.nan


# ---------------------------------------------------------------------------
# Solutions from the core, and from a table of michi2 v05
# ---------------------------------------------------------------------------
def solutions_from_core(run, components):
    """The rows of samples.bin as Solutions, with the parameters of the templates from the libraries."""
    records = run.samples
    n = len(records)
    npar = max(component.info.npar for component in components)
    # a field of one component is one number a record, of several an array a record
    index = np.asarray(records['index']).reshape(n, len(components)).astype(int)
    coefficient = np.asarray(records['coefficient']).reshape(n, len(components)).astype(float)
    parameter = np.full((n, len(components), npar), np.nan)
    for k, component in enumerate(components):
        values = component.values()[2]
        if component.info.npar:
            parameter[:, k, :component.info.npar] = values[index[:, k], :]
    chi2 = np.array(records['profile_chi2'] if 'profile_chi2' in records.dtype.names else records['chi2'], dtype=float)
    weight = np.array(records['weight'], dtype=float)
    # every fitted combination is a row when the exact enumeration kept all its states
    complete = run.solver == 'enumerate' and run.diagnostics.get('samples') == 'every combination that is fitted'
    chain = np.array(records['chain'], dtype=int) if 'chain' in records.dtype.names else None
    return Solutions(chi2, index, coefficient, parameter, weight, not run.samples_head['weighted'], chain, complete, 'core')


def logged(values):
    """The logarithm in base 10 of a quantity for the tables: (the logarithm, NaN where the quantity is negative and -inf where it is 0,
    as the scripts of michi2 v05 wrote it; the quantity itself)."""
    values = np.asarray(values, dtype=float)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.log10(values), values


def pairs_of(config, quantities, primary):
    """What pairs of quantities the chi2 maps show: `outputs.chisq_pairs` of the configuration ('Tkin,nH2'), else every pair of
    `primary` that the fit has."""
    names = [quantity.name for quantity in quantities]
    given = (config.get('outputs') or {}).get('chisq_pairs') if config else None
    if given:
        pairs = []
        for pair in given:
            first, second = pair.split(',') if isinstance(pair, str) else pair
            first, second = first.strip(), second.strip()
            if first not in names or second not in names:
                raise ValueError('outputs.chisq_pairs: %s is not a quantity of the fit (%s)' % (first if first not in names else second, ', '.join(names)))
            pairs.append((first, second))
        return pairs
    return [(a, b) for i, b in enumerate(primary) for a in primary[:i] if a in names and b in names]


def without_the_same_values(quantities):
    """The quantities without the ones another has the values of: of components a constraint holds to the same
    values (the abundance ratios two clouds share, say), the second of them says nothing the first does not,
    and on the corner and the maps of chi2 they are one column the same. Of the tables they are both, for
    there a value of every component is one."""
    kept, values = [], []
    for quantity in quantities:
        if not any(np.array_equal(quantity.values, other) for other in values):
            kept.append(quantity)
            values.append(quantity.values)
    return kept


def standard_plots(fit, directory, config, formats, main=None, name='fit', delta=1.0, primary=(), as_v05=False, more=()):
    """The plots every fit has, written into `directory`: the figure `main` (a function of the fit, or None) as `<name>`, the figures
    of `more` -- (a function of the fit, the name of its file), as many as a kind of fit has of its own --, the chi2 distribution as
    `chisq_grid` (the pairs of `primary`), the posterior of the quantities as two corners when it is spread over enough solutions
    for one to show it -- `corner_grid` (the cells of the grid, the style of v05) and `corner_density` (smoothed, in the manner of
    the corner package) --, and the chains when the solver ran any. With `as_v05` the main figure and those of `more` are made and
    saved in the look of the plotting scripts of michi2 v05, as they are laid out. The files written."""
    import contextlib
    from .. import plotting
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    written = []
    title = fit.context.config['run']['name']
    for function, its_name in ([] if main is None else [(main, name)]) + list(more):
        if fit.channels:
            with plotting.look() if as_v05 else contextlib.nullcontext():
                written += plotting.save(function(fit), directory / its_name, formats, tight=not as_v05)
    shown = without_the_same_values([quantity for quantity in fit.quantities if quantity.legacy and quantity.varied])
    if shown and len(fit.solutions):
        pairs = [(fit.quantity(a), fit.quantity(b)) for a, b in pairs_of(config, shown, primary)]
        figure = plotting.chisq_maps(shown, fit.solutions.chi2, delta, pairs, columns=4,
                                      title='%s: the chi2 distribution (ringed: within chi2_min + %g)' % (title, delta))
        written += plotting.save(figure, directory / 'chisq_grid', formats)
        if plotting.spread(fit.solutions.weight) >= 20:
            written += plotting.save(plotting.corner([q.values for q in shown], [q.label for q in shown], fit.solutions.weight,
                                                      title='%s: the posterior (%s)' % (title, fit.solver or 'profile')),
                                     directory / 'corner_grid', formats)
            written += plotting.save(plotting.corner_density([q.values for q in shown], [q.label for q in shown], fit.solutions.weight,
                                                             title='%s: the posterior, smoothed (%s)' % (title, fit.solver or 'profile')),
                                     directory / 'corner_density', formats)
    chains = fit.solutions.chain
    if chains is not None and len(np.unique(chains)) and fit.solver in ('mcmc', 'nested'):
        labels = ['%s template' % component.name for component in fit.context.components]
        written += plotting.save(plotting.traces(chains, fit.solutions.chi2, [fit.solutions.index[:, k] for k in range(len(fit.context.components))], labels),
                                 directory / 'chains', formats)
    return written


def legacy_setup(fit_type, fit_out, config, info_path, base='.'):
    """What a fit made by michi2 v05 was, from its table and the .info next to it: (the configuration -- what was given, with the
    libraries, the observation and the redshift of the .info, checked and completed with the defaults --, the files of its libraries
    --, the .info). The libraries are taken as the .info names them, next to the table or above it, then in `base`; a configuration
    adds what it says about a component (its name, what it is) in the order of the libraries."""
    import copy
    from ..config import validate
    fit_out = Path(fit_out)
    info = read_fit_info(info_path or str(fit_out) + '.info')
    libraries = []
    for number in range(1, int(info.get('NLIB', '1')) + 1):
        given = info.get('LIB%d' % number)
        found = near_the_table(fit_out, given, base) if given else None
        if found is None:
            raise ValueError('%s: the library %s of LIB%d is not where the .info file says' % (info_path or str(fit_out) + '.info', given, number))
        libraries.append(found)
    given = [dict(component) for component in (config or {}).get('components', [])]
    config = copy.deepcopy(config or {})
    config['fit_type'] = fit_type
    components = []
    for k, (number, path) in enumerate(zip(range(1, len(libraries) + 1), libraries)):
        component = dict(given[k]) if k < len(given) else {}
        component.setdefault('name', 'component%d' % number)
        component['library'] = str(path)
        components.append(component)
    config['components'] = components
    observation = config.setdefault('observation', {})
    observation.setdefault('file', info.get('OBS') or 'the table of the fit')
    if fit_type == 'sed':
        # from a table of v05 what v05 computed is the default; sed.agn_luminosity in the configuration says otherwise
        config.setdefault('sed', {}).setdefault('agn_luminosity', 'v05')
    if observation.get('redshift') is None and 'REDSHIFT' in info:
        observation['redshift'] = float(info['REDSHIFT'])
    if observation.get('distance_mpc') is None and 'DISTANCE' in info:
        observation['distance_mpc'] = float(info['DISTANCE'])
    return validate(config, fit_type), libraries, info


def profile_weights(fit, fit_out=None):
    """The weights of the solutions of a fit that has none (a table of michi2 v05): exp(-chi2 / 2) over the solutions, as the core
    weighs every combination when the coefficients are at their best values -- the posterior over the templates, at the profile. A note says
    how many of the combinations of the libraries the table has."""
    import math
    solutions = fit.solutions
    if solutions.weight is not None or not len(solutions):
        return
    chi2 = solutions.chi2
    finite = np.isfinite(chi2)
    total = 1
    for component in fit.context.components:
        total *= int(component.info.ntpl)
    rows = len(np.unique(solutions.index, axis=0))
    text = 'The weights are exp(-chi2 / 2) over the solutions of the table: the posterior over the templates with the coefficients at their best values.'
    if rows < total:
        text += ' The table has %d of the %d combinations of the libraries (a constraint, or the sampling of michi2 v05); what is not in it counts for nothing.' % (rows, total)
    fit.context.notes.append(text)
    weight = np.zeros(len(chi2))
    weight[finite] = np.exp(-0.5 * (chi2[finite] - np.nanmin(chi2[finite])))
    fit.solutions = solutions.with_weights(weight / weight.sum())


def read_fit_out(path):
    """A table of michi2 v05 (fit.out) as (header names, rows, info lines): the names of the columns as the first '#' line has them, the rows as floats, the other '#' lines."""
    names, others, rows = None, [], []
    with open(path, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if line.lstrip().startswith('#'):
                words = line.lstrip().lstrip('#').split()
                if names is None and words:
                    names = words
                elif words:
                    others.append(words)
                continue
            words = line.split()
            if not words:
                continue
            try:
                rows.append([float(word) for word in words])
            except ValueError:
                continue
    if names is None or not rows:
        raise ValueError('%s: not a fit table of michi2 v05 (a "# i0 chi2 i1 a1 ..." line and rows of numbers are needed)' % path)
    return names, np.array(rows, dtype=float).reshape(len(rows), len(names)), others


def near_the_table(fit_out, name, base='.', levels=3):
    """Where a file the .info of a table of michi2 v05 names is: the path is taken as it is when it is absolute, else next to the table,
    then in the directories above it (michi2 v05 was run in a working directory and wrote its table into a directory of it), then in
    `base`, then as it is. None when there is none."""
    if not name:
        return None
    fit_out = Path(fit_out).resolve()
    path = Path(name)
    if path.is_absolute():
        return path if path.is_file() else None
    here = fit_out.parent
    candidates = []
    for _ in range(levels):
        candidates.append(here / path)
        if here.parent == here:
            break
        here = here.parent
    candidates += [Path(base) / path, path]
    return next((candidate for candidate in candidates if candidate.is_file()), None)


def read_fit_info(path):
    """The .info file next to a table of michi2 v05, as a dictionary of its "KEY = value" lines."""
    info = {}
    with open(path, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if '=' in line:
                key, value = line.split('=', 1)
                info[key.strip()] = value.strip()
    return info


def solutions_from_fit_out(path, components):
    """The rows of a fit table of michi2 v05 as Solutions: the parameters as the table has them (what michi2 v05 makes of a text is 0)."""
    names, rows, _ = read_fit_out(path)
    nlib = len(components)
    if len(names) != 2 + 2 * nlib + sum(component.info.npar for component in components):
        raise ValueError('%s: its header describes %d columns, but the %d libraries have %d' % (path, len(names), nlib, 2 + 2 * nlib + sum(c.info.npar for c in components)))
    # the i<k> columns of michi2 v05 are the number of the first row of the template in the library file, not the number of the template
    rows_of = rows[:, 2:2 + 2 * nlib:2]
    index = np.zeros(rows_of.shape, dtype=int)
    for k, component in enumerate(components):
        if not np.all(np.isfinite(rows_of[:, k])) or np.any(rows_of[:, k] != np.floor(rows_of[:, k])) or np.any(rows_of[:, k] % component.info.nchan):
            raise ValueError('%s: its i%d column is not a row number of %s (a multiple of its %d channels)' % (path, k + 1, component.library, component.info.nchan))
        index[:, k] = (rows_of[:, k] // component.info.nchan).astype(int)
        if index[:, k].max() >= component.info.ntpl:
            raise ValueError('%s: its i%d column names template %d of %s, which has %d' % (path, k + 1, index[:, k].max(), component.library, component.info.ntpl))
    coefficient = rows[:, 3:3 + 2 * nlib:2]
    npar = max(component.info.npar for component in components)
    parameter = np.full((len(rows), nlib, npar), np.nan)
    at = 2 + 2 * nlib
    for k, component in enumerate(components):
        parameter[:, k, :component.info.npar] = rows[:, at:at + component.info.npar]
        at += component.info.npar
    return Solutions(rows[:, 1], index, coefficient, parameter, None, False, None, False, 'legacy')


class Adapter:
    """What an adapter is: see the module. The methods raise NotImplementedError until the adapter has them."""
    name = ''

    def prepare(self, config, directory):
        raise NotImplementedError

    def interpret(self, run, preparation):
        raise NotImplementedError

    def interpret_legacy(self, fit_out, config, info_path=None):
        raise NotImplementedError

    def plot(self, fit, directory, config):
        raise NotImplementedError

    def register_cli(self, subparsers):
        raise NotImplementedError


ADAPTERS = {}


def get_adapter(fit_type):
    """The adapter of 'sed' or 'lvg' (michi2.adapters.<fit_type> is imported when first needed)."""
    if fit_type not in ADAPTERS:
        import importlib
        if fit_type not in ('sed', 'lvg'):
            raise ValueError('there is no adapter for %r: sed or lvg' % fit_type)
        importlib.import_module(__package__ + '.' + fit_type)
    return ADAPTERS[fit_type]


def register(adapter_class):
    """On the class of an adapter: an instance of it is the adapter of its kind of fit."""
    ADAPTERS[adapter_class.name] = adapter_class()
    return adapter_class


# ---------------------------------------------------------------------------
# What every adapter needs to talk to the core
# ---------------------------------------------------------------------------
@dataclass
class Preparation:
    """What an adapter made of a configuration for the core: the run
    specification, the context the result is read back with, and the
    directory the files written for the core are in."""
    spec: dict
    context: Context
    directory: Path


def cosmology():
    """The cosmology of the toolkit: flat Lambda-CDM, H0 = 70, Om0 = 0.27."""
    from astropy.cosmology import FlatLambdaCDM
    return FlatLambdaCDM(H0=70.0, Om0=0.27, Tcmb0=2.725)


def luminosity_distance_mpc(redshift, distance_mpc=None):
    """The luminosity distance in Mpc: the one given, else the one the
    cosmology makes of the redshift (nan when the redshift is 0 or less and
    none is given)."""
    if distance_mpc is not None:
        return float(distance_mpc)
    if redshift is not None and redshift > 0.0:
        return float(cosmology().luminosity_distance(redshift).value)
    return np.nan


def assignment(constraint):
    """The variable a constraint assigns -- 'LIB3_INDEX', 'LIB5_NORM' --, or None when it is a condition. As the core reads it: EQ and
    a single = (and :=) assign, while == != < > <= >= compare. A component whose INDEX is assigned is not searched: it takes the
    value of the expression in every state. When two constraints assign one variable the core keeps the last."""
    text = re.sub(r'\bEQ\b', ':=', constraint, flags=re.IGNORECASE)
    text = re.sub(r'(^|[^<>!=:])=(?!=)', r'\1:=', text)
    found = re.match(r'\s*LIB(\d+)[ _]?(INDEX|I|NORM|NORMALIZATION)\s*:=', text, flags=re.IGNORECASE)  # the names the core knows
    return 'LIB%s_%s' % (found.group(1), 'INDEX' if found.group(2).upper() in ('INDEX', 'I') else 'NORM') if found else None


def assigned(constraints, what):
    """The numbers (from 0) of the components whose INDEX (or NORM) the
    constraints assign."""
    found = set()
    for constraint in constraints:
        target = assignment(constraint)
        if target and target.endswith('_' + what.upper()):
            found.add(int(target[3:target.index('_')]) - 1)
    return found


def combinations(components, constraints):
    """How many combinations of the templates the components that are not
    assigned by an INDEX constraint make: their product. A condition that
    restricts the INDEX of a searched component is not counted: the number is
    the most there can be."""
    fixed = assigned(constraints, 'index')
    count = 1
    for k, component in enumerate(components):
        if k not in fixed:
            count *= int(component.info.ntpl)
    return count


def solver_spec(config, components):
    """The `solver` block of the run specification. When nothing is said of
    keeping every fitted combination, they are kept when there are not more
    than two millions of them (what the core allows): the tables of the
    parameters are made of them."""
    solver = config['solver']
    spec = {'type': solver['type'], 'budget_seconds': solver['budget_seconds'], 'evidence': solver['evidence']}
    total = combinations(components, config['constraints'])
    spec['enumerate'] = dict(solver['enumerate'])
    if spec['enumerate']['keep_states'] is None:
        spec['enumerate']['keep_states'] = total <= 2000000
    for name in ('mcmc', 'nested'):
        spec[name] = dict(solver[name])
    # what the core is not told: the chains that did not converge are made longer in the Python of the fit
    # (fit.py, solver.mcmc.auto_extend and retries), and the core runs each time as the spec of it says
    spec['mcmc'].pop('auto_extend', None)
    spec['mcmc'].pop('retries', None)
    if spec['mcmc'].get('start_combinations') is None:
        spec['mcmc'].pop('start_combinations', None)  # none said: the chains start anywhere, as always
    return spec


def coefficients_spec(config, components):
    """The `coefficients` block of the run specification. A component whose
    coefficient is tied has no prior of its own: the core wants a number
    there all the same, and is given 1."""
    coefficients = config['coefficients']
    spec = {'non_negative': True}
    if coefficients['mode'] == 'marginal':
        spec['mode'] = 'marginal'
        tied = assigned(config['constraints'], 'norm')
        spec['prior_max'] = [1.0 if k in tied or limit is None else float(limit) for k, limit in enumerate(coefficients['prior_max'])]
    return spec


def core_spec(config, components, observation):
    """The run specification of the core (version 1) from a configuration:
    `components` the Component's (their libraries and numbers),
    `observation` the 'observation' block of the core, made by the adapter."""
    constraints = config['constraints']
    spec = {
        'michifmt': 'MICHI2-RUN', 'version': 1,
        'run': {'name': config['run']['name'], 'seed': config['run']['seed'], 'threads': config['run']['threads']},
        'observation': observation,
        'components': [{'name': component.name, 'library': str(component.library)} for component in components],
        'coefficients': coefficients_spec(config, components),
        'solver': solver_spec(config, components),
        'outputs': {'legacy_compat': config['outputs']['legacy_compat']},
    }
    if constraints:
        spec['constraints'] = list(constraints)
    return spec


def read_rows(path, info, index):
    """The rows of one template of an ASCII library, as the words of the file: a list of lists (NaN where a row is short)."""
    first, last = index * info.nchan, (index + 1) * info.nchan
    rows = []
    with open(path, encoding='utf-8', errors='surrogateescape') as stream:
        count = 0
        for raw in stream:
            text = raw.strip()
            if not text or text[0] == '#':
                continue
            if count >= last:
                break
            if count >= first:
                rows.append(text.split())
            count += 1
    if len(rows) < info.nchan:
        raise ValueError('%s: expected %d rows for template %d, found %d' % (path, info.nchan, index, len(rows)))
    width = max(len(row) for row in rows)
    return [row + ['nan'] * (width - len(row)) for row in rows]


def read_template(path, info, index):
    """One template of a library: (x, y, parameters) -- the grid, the values
    of the template on it, and the parameters of every row of the template
    (nchan * npar; what the library repeats on every row, and what it gives
    per channel). A parameter that is a text is 0, as michi2 v05 makes of it;
    its words are had with read_rows and line_texts. A library of version 1 of
    the FITS or the HDF5 format has the parameters of the first row only, and
    gives them alone (npar,)."""
    info = info or peek_library(path)
    if library_format(str(path)) != 'ascii':
        library = library_of(path)
        if index < 0 or index >= library.ntpl:
            raise ValueError('%s: there is no template %d' % (path, index))
        values = np.asarray(library.values, dtype=float)  # the library is kept and read again: what is given of it is a copy of its own
        if library.has_rows():
            return np.array(library.x, dtype=float), np.array(values[index], dtype=float), np.array(library.row_params[index], dtype=float)
        return np.array(library.x, dtype=float), np.array(values[index], dtype=float), np.array(library.params[index], dtype=float)
    rows = read_rows(path, info, index)
    try:
        table = np.array([[float(cell) for cell in row] for row in rows], dtype=float)
    except ValueError:  # a parameter that is a text: 0, as michi2 v05 makes of it
        table = np.array([[_number_or_zero(cell) for cell in row] for row in rows], dtype=float)
    return table[:, 0], table[:, 1], table[:, np.array(info.cpar) - 1]


def line_texts(path, info, index, parameter):
    """The word a text parameter (the name of a species, say) has on every channel of a template: as the rows of an ASCII library say,
    or those of version 2 of the FITS and the HDF5 formats. A library of version 1 of these formats has the first line of a template
    only: its word on every channel."""
    if library_format(str(path)) != 'ascii':
        library, n = library_of(path), info.parameter(parameter)
        if index < 0 or index >= library.ntpl:
            raise ValueError('%s: there is no template %d' % (path, index))
        if library.text_on_rows(n):
            return [str(word) for word in library.row_text[n][index]]
        return [library.param_text[index][n]] * info.nchan
    rows = read_rows(path, info, index)
    column = info.cpar[info.parameter(parameter)] - 1
    return [row[column] if column < len(row) else '' for row in rows]


_UNNAMEABLE = re.compile(r'[^A-Za-z0-9]+')


def column_name(name, taken=()):
    """The name of a column of a table (and of a file): letters, digits and
    _ only -- what the IPAC format and file names allow -- and not one that is
    taken: 'T_{ex}' is T_ex, 'd{V}/d{r}' is dV_d_r."""
    clean = _UNNAMEABLE.sub('_', str(name).replace('{', '').replace('}', '')).strip('_') or 'x'
    if clean[0].isdigit():
        clean = 'x' + clean
    candidate, number = clean, 2
    while candidate in taken:
        candidate = '%s_%d' % (clean, number)
        number += 1
    return candidate


def _number_or_zero(token):
    try:
        return float(token)
    except ValueError:
        return 0.0
