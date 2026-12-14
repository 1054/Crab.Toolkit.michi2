"""The tables of a fit.

Two families:

- those the scripts of michi2 v05 wrote, with their names and their columns,
  so that what reads them keeps working: `best-fit_param_<name>.txt` (the
  median, the best value, sigma, L68 and H68 in the definition of v05: see
  michi2.postprocess.legacy_profile) and `chi-square_table_<name>.txt` (the
  chi2 and the quantity, every fitted solution a row);
- the new ones, in ASCII (IPAC) and in FITS: `parameters` (every quantity a
  row, with its intervals in the three definitions and its posterior
  quantiles), `templates` (what every template of every component is worth),
  `samples` (every solution or every draw, with the quantities),
  `channels` (what was observed against the model), `minima` (the local
  minima of chi2, when the solver looked for them).
"""

from pathlib import Path

import numpy as np
import csv
from astropy.io import ascii as asciitable
from astropy.table import Table

from . import postprocess
from .adapters.base import get_adapter


def write_csv(table, path):
    """A table as CSV: the names of the columns in the first line, then a row a line; a number as Python writes it (nan, inf, -inf as
    such), a masked value as nothing."""
    def text(value):
        if value is np.ma.masked or value is None:
            return ''
        if isinstance(value, (bool, np.bool_)):
            return 'True' if value else 'False'
        if isinstance(value, (float, np.floating)):
            return 'nan' if value != value else 'inf' if value == np.inf else '-inf' if value == -np.inf else repr(float(value))
        if isinstance(value, (int, np.integer)):
            return str(int(value))
        return str(value)
    with open(path, 'w', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')  # lines end with a newline, as text files do here
        writer.writerow(table.colnames)
        for row in table:
            writer.writerow([text(value) for value in row])


def _write_ipac(table, path, **kwargs):
    """An IPAC table, with '#' before the header lines (astropy 8 no longer
    takes a Writer class; the format is named)."""
    asciitable.write(table, str(path), format='ipac', overwrite=True, **kwargs)


def _text(value):
    return '' if value is None else str(value)


def parameter_rows(fit):
    """What the `parameters` table says of every quantity of a fit: a list of
    dictionaries, one row each, in the order of the quantities."""
    solutions = fit.solutions
    chi2 = solutions.chi2
    weights = None if solutions.weight is None else np.asarray(solutions.weight, dtype=float)
    rows = []
    for quantity in fit.quantities:
        values = quantity.values
        legacy = quantity.legacy or {}
        stats = old_profile(solutions.chi2, quantity) if legacy else None
        low, high = postprocess.dchi2_interval(values, chi2, 1.0)
        quantiles = postprocess.posterior_interval(values, weights)
        at_best = float(values[fit.best]) if fit.best >= 0 else np.nan
        rows.append({
            'name': quantity.name,
            'component': _text(quantity.component),
            'description': quantity.description or quantity.label,
            'unit': quantity.unit,
            'log': bool(quantity.log),
            'best': at_best,
            'chi2': fit.best_chi2,
            'legacy_median': stats['median'] if stats else np.nan,
            'legacy_sigma': stats['sigma'] if stats else np.nan,
            'legacy_L68': stats['L68'] if stats else np.nan,
            'legacy_H68': stats['H68'] if stats else np.nan,
            'legacy_best': stats['best'] if stats else np.nan,
            'dchi2_1_lo': low,
            'dchi2_1_hi': high,
            'peaks': postprocess.peaks(values, chi2, 1.0) if np.isfinite(low) else 0,
            'p025': quantiles['p2.5'],
            'p16': quantiles['p16'],
            'p50': quantiles['p50'],
            'p84': quantiles['p84'],
            'p975': quantiles['p97.5'],
        })
    return rows


def chi2_tables_written(count, old_tables):
    """Whether the chi-square tables of v05 are written for a fit of `count` solutions under `outputs.old_tables`: true, always;
    false, never (nor the best-fit tables); a number, when there are not more than that many solutions -- a chi-square table has a
    row for each (18 tables of the 427 680 solutions of the Arp 220 configuration are about 320 MB)."""
    return old_tables is True or (old_tables is not False and count <= int(old_tables))


LEFT_OUT_START = 'chi-square_table_*.txt are not written'
LEFT_OUT = (LEFT_OUT_START + ': the fit has %d solutions, more than outputs.old_tables = %d (they are tables of michi2 v05, with a '
            'row a solution). best-fit_param_*.txt are written, and the parameters table has what both would have said. '
            'outputs.old_tables: true writes the chi-square tables too.')


def say_left_out(fit, config):
    """The note (LEFT_OUT) among the notes of the fit when its chi-square tables of v05 are not written (chi2_tables_written)."""
    old = config['outputs']['old_tables']
    if old is False or chi2_tables_written(len(fit.solutions), old):
        return
    if not any(note.startswith(LEFT_OUT_START) for note in fit.context.notes):
        fit.context.notes.append(LEFT_OUT % (len(fit.solutions), int(old)))


def write_old_tables(fit, directory, chi2=True):
    """`best-fit_param_<name>.txt` and -- unless `chi2` is false (chi2_tables_written) -- `chi-square_table_<name>.txt` for every
    quantity that had them in michi2 v05 (and that is not the same in every solution: v05 wrote no table then). The files written."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    written = []
    for quantity in fit.quantities:
        if not quantity.legacy or not quantity.varied:
            continue
        stats = old_profile(fit.solutions.chi2, quantity)
        row = [stats['median'], stats['best'], stats['sigma'], stats['L68'], stats['H68']] if stats['valid'] else [0.0] * 5  # not valid: a table of zeros, as v05 wrote it
        names = ['param_median', 'param_best', 'param_sigma', 'param_L68', 'param_H68']
        best_fit = directory / ('best-fit_param_%s.txt' % quantity.name)
        # as the old script of this kind of fit wrote it: with '|' or with four spaces between the columns
        delimiter = get_adapter(fit.context.fit_type).legacy_delimiter
        _write_ipac(Table(rows=[row], names=names), best_fit, formats={name: '%20.10g' for name in names}, **({'delimiter': delimiter} if delimiter else {}))
        written.append(best_fit)
        if not chi2:
            continue
        # the chi2 and the quantity itself -- not its logarithm --, every fitted solution a row
        tabulated = quantity.raw if quantity.raw is not None else quantity.values
        good = np.isfinite(tabulated) & np.isfinite(fit.solutions.chi2)
        chi_square = directory / ('chi-square_table_%s.txt' % quantity.name)
        asciitable.write(Table(rows=list(zip(fit.solutions.chi2[good], tabulated[good])), names=['chisq_array', 'param_array']),
                         str(chi_square), format='fixed_width', bookend=True, delimiter=' ', overwrite=True)
        with open(chi_square, 'r+') as stream:  # the header line starts with '#', as in the tables of v05
            stream.seek(0)
            stream.write('#')
        written.append(chi_square)
    return written


def old_profile(chi2, quantity):
    """The statistics the scripts of michi2 v05 gave a quantity: its binned chi2 profile as they made it -- of the quantity itself, the
    logarithm taken inside, over the range they binned, with the one delta chi2 of the fit. Computed once for a quantity."""
    if getattr(quantity, '_profile_of', None) is chi2:
        return quantity.profile
    legacy = quantity.legacy
    quantity.profile = postprocess.legacy_profile(chi2, quantity.raw if quantity.raw is not None else quantity.values, legacy.get('delta_chisq', 1.0), log=quantity.log,
                                                   within=legacy.get('range'), nbin=legacy.get('nbin'), step=legacy.get('step'), smooth=legacy.get('smooth'))
    quantity._profile_of = chi2
    return quantity.profile


def template_rows(fit):
    """A row for every template of every component: its worth among the solutions that have it."""
    rows = []
    solutions = fit.solutions
    weights = solutions.weight
    for k, component in enumerate(fit.context.components):
        names = component.values()[0]
        # of every template: whether a solution has it, the lowest chi2 among those, and their share in the posterior
        number = int(component.info.ntpl)
        here = solutions.index[:, k]
        seen = np.bincount(here, minlength=number) > 0
        best = np.full(number, np.inf)
        finite = np.isfinite(solutions.chi2)
        np.minimum.at(best, here[finite], solutions.chi2[finite])
        share = np.bincount(here, weights=None if weights is None else np.asarray(weights, dtype=float), minlength=number)
        for t in range(number):
            row = {'component': component.name, 'index': t, 'fitted': bool(seen[t]), 'min_chi2': float(best[t]) if seen[t] else np.nan,
                   'delta_chi2': float(best[t] - fit.best_chi2) if seen[t] else np.nan, 'posterior': float(share[t])}
            row['parameters'] = ' '.join('%s=%s' % (name, _parameter_text(component, t, n)) for n, name in enumerate(names))
            rows.append(row)
    return rows


def _parameter_text(component, t, n):
    texts = component.values()[3]
    if texts and texts[t][n]:
        return texts[t][n]
    value = component.values()[2][t, n]
    return '%g' % value


def sample_columns(fit):
    """The `samples` table: one row for every solution (or draw) with its chi2, its weight, its coefficients, its templates and its quantities."""
    solutions = fit.solutions
    n = len(solutions)
    columns = [('chi2', solutions.chi2, 'f8', 'the chi2 at the best coefficients (the profile)')]
    if solutions.weight is not None:
        columns.append(('weight', np.asarray(solutions.weight, dtype=float), 'f8', 'the share in the posterior'))
    for k, component in enumerate(fit.context.components):
        columns.append(('a_%s' % component.name, solutions.coefficient[:, k], 'f8', 'the normalisation coefficient of %s' % component.name))
        columns.append(('index_%s' % component.name, solutions.index[:, k], 'i4', 'the template of %s, from 0' % component.name))
    for quantity in fit.quantities:
        columns.append((quantity.name, quantity.values, 'f8', ('log10 of ' if quantity.log else '') + (quantity.description or quantity.label) + ((' [%s]' % quantity.unit) if quantity.unit else '')))
    return columns


def _table(columns):
    """An astropy Table from columns of (name, values, kind, description)."""
    table = Table()
    taken = set()
    for name, values, kind, description in columns:
        from .adapters.base import column_name
        name = column_name(name, taken)
        taken.add(name)
        table[name] = list(values) if kind == 'str' else np.asarray(values)
        table[name].description = description
    return table


def write_tables(fit, directory, formats=('csv', 'fits'), run=None, text_samples_at_most=20000):
    """The new tables of a fit into `directory`, in every format asked for
    ('csv', 'ascii', 'fits'). `run` is the run of the core when the fit comes
    from one: its local minima are written then. The samples table is written
    as text (csv or ascii) only when it has at most `text_samples_at_most`
    rows. The files written, as a dictionary of the name of a table and the
    list of its files."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    written = {}

    def out(name, table, formats_here=None):
        files = []
        for fmt in (formats_here or formats):
            path = directory / ('%s.%s' % (name, {'csv': 'csv', 'ascii': 'txt'}.get(fmt, 'fits')))
            if fmt == 'ascii':
                _write_ipac(table, path)
            elif fmt == 'csv':
                write_csv(table, path)
            else:
                table.write(str(path), format='fits', overwrite=True)
            files.append(path)
        written[name] = files

    rows = parameter_rows(fit)
    out('parameters', _table([(key, [row[key] for row in rows], None, what) for key, what in PARAMETERS.items()]))
    out('templates', _table([(key, [row[key] for row in template_rows(fit)], None, what) for key, what in TEMPLATES.items()]))
    columns = sample_columns(fit)
    text = [fmt for fmt in ('csv', 'ascii') if fmt in formats] if len(fit.solutions) <= text_samples_at_most else []
    out('samples', _table(columns), [fmt for fmt in formats if fmt not in ('csv', 'ascii')] + text)
    if fit.channels:
        out('channels', _table([(column[0], column[1], column[2], column[3]) for column in fit.channels]))
    if run is not None and run.diagnostics.get('minima'):
        out('minima', _table([('chi2', [m['chi2'] for m in run.diagnostics['minima']], 'f8', 'the chi2 of the minimum'),
                              ('plateau', [m['plateau'] for m in run.diagnostics['minima']], 'i4', 'how many combinations of the same chi2, next to each other'),
                              ('indices', [' '.join(str(i) for i in m['indices']) for m in run.diagnostics['minima']], 'str', 'the templates of the components, in order')]))
    return written


def write_best_spectrum(fit, directory):
    """The model of the best solution of a SED fit as a spectrum, `best_fit_sed.csv` in `directory`: the wavelength in um (observed
    frame), the flux density of the model in mJy, then that of every component. The file."""
    wave, total, parts = get_adapter('sed').best_spectrum(fit)
    columns = [('wave_um', wave, 'f8', 'the wavelength, observed frame, um'), ('flux_mJy', total, 'f8', 'the flux density of the model, mJy')]
    columns += [('flux_%s_mJy' % component.name, part, 'f8', 'the flux density of %s, mJy' % component.name)
                for component, part in zip(fit.context.components, parts)]
    path = Path(directory) / 'best_fit_sed.csv'
    write_csv(_table(columns), path)
    return path


PARAMETERS = {
    'name': 'the name of the quantity, as in the tables of michi2 v05 where it had one',
    'component': 'the component it comes from; empty for a total',
    'description': 'what it is',
    'unit': 'the unit of the value before the logarithm, when log is true',
    'log': 'true: the value is the logarithm in base 10 of the quantity',
    'best': 'the value at the solution of the lowest chi2',
    'chi2': 'the lowest chi2 of the fit',
    'legacy_median': 'v05: the middle of the interval (not a median of a distribution)',
    'legacy_sigma': 'v05: half the width of the interval',
    'legacy_L68': 'v05: the low end of the interval, chi2_min + delta of the binned profile, one delta for the whole fit',
    'legacy_H68': 'v05: the high end of the interval',
    'legacy_best': 'v05: the mean of the quantity over the solutions within 1e-6 of the lowest chi2',
    'dchi2_1_lo': 'the lowest value with chi2 <= chi2_min + 1 (this quantity alone)',
    'dchi2_1_hi': 'the highest value with chi2 <= chi2_min + 1',
    'peaks': 'how many separate ranges of the value are within chi2_min + 1',
    'p025': 'the 2.5 per cent quantile under the posterior',
    'p16': 'the 16 per cent quantile under the posterior',
    'p50': 'the median under the posterior',
    'p84': 'the 84 per cent quantile under the posterior',
    'p975': 'the 97.5 per cent quantile under the posterior',
}

TEMPLATES = {
    'component': 'the component',
    'index': 'the template, from 0',
    'fitted': 'whether a fitted solution has this template',
    'min_chi2': 'the lowest chi2 among the solutions that have it',
    'delta_chi2': 'min_chi2 less the lowest chi2 of the fit',
    'posterior': 'the posterior of the template',
    'parameters': 'the parameters of the template, as the library gives them',
}
