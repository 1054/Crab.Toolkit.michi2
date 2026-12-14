"""Fitting many pixels (F5): a table of fluxes with a row a pixel, or cubes of fluxes and of
errors; every pixel a fit of one configuration, as many at a time as there are processes; what
every pixel came to, as a table and as maps.

    michi2 batch pixels.yaml --processes 8

A pixel is fitted when it has `batch.min_points` points with a flux and an error. Its points
are dealt with as the fit of one observation deals with them (`sed.prepare`, `sed.filters`).
Every pixel's fit is a run of the core of its own, in a directory of its own (left there only
with `batch.keep`); `batch.draws` draws of its posterior are kept for the intervals, or every
fitted solution when it is 0.

The run directory has:

    run.resolved.yaml   the configuration, and where it all came from
    pixels.txt          a row a pixel: its coordinates, its chi2, its evidence, how many points
    pixels.fits         it had, and for every quantity its value at the best solution, the lowest
                        and the highest value within chi2_min + 1 (_lo, _hi), and its 16, 50 and
                        84 per cent under the posterior (_p16, _p50, _p84)
    maps.fits           an image a column of that table, on the pixels (NaN where a pixel was
                        not fitted), with the header of the cube the pixels came from
"""

import copy
import multiprocessing
import re
import shutil
import time
from pathlib import Path

import numpy as np
from astropy.io import ascii as asciitable
from astropy.table import Table

from . import postprocess
from .adapters.base import Solutions, column_name, get_adapter, read_table, resolved, solutions_from_core
from .config import dump
from .core import CoreRun, locate, run as run_core, write_json

QUANTILES = (('p16', 0.16), ('p50', 0.50), ('p84', 0.84))
ENDED = {'_lo': 'the lowest value within chi2_min + 1', '_hi': 'the highest value within chi2_min + 1',
         '_p16': 'the 16 per cent quantile under the posterior', '_p50': 'the median under the posterior',
         '_p84': 'the 84 per cent quantile under the posterior'}

_STATE = {}  # what a worker process needs, set when it starts


# ---------------------------------------------------------------------------
# The pixels
# ---------------------------------------------------------------------------
def read_hdu(where, base='.'):
    """(the data, the header) of a FITS HDU: `FILE` (the first one with data), `FILE[2]` (by number), `FILE[NAME]` (by name)."""
    from astropy.io import fits
    where = str(where)
    found = re.fullmatch(r'(.*)\[([^\[\]]+)\]', where)
    path, which = (found.group(1), found.group(2)) if found else (where, None)
    with fits.open(resolved(path, base)) as hdus:
        if which is None:
            hdu = next((hdu for hdu in hdus if hdu.data is not None), hdus[0])
        elif which.isdigit():
            hdu = hdus[int(which)]
        else:
            hdu = hdus[which]
        return np.array(hdu.data, dtype=float), hdu.header.copy()


def spatial_header(header):
    """The header of the maps from the header of a cube (band, y, x): what says the third axis is left out."""
    from astropy.io import fits
    kept = fits.Header()
    for keyword, value in header.items():
        if not (re.fullmatch(r'[A-Z]+\d*3', keyword) or re.search(r'(_3|3_)', keyword)):
            kept[keyword] = value
    for keyword in ('NAXIS', 'NAXIS1', 'NAXIS2', 'NAXIS3', 'BITPIX', 'EXTEND'):
        kept.pop(keyword, None)  # those of the image the header is given to
    return kept


class Pixels:
    """The pixels of a batch: their coordinates (`x`, `y`); where each is in the maps (`row`, `col`,
    both None for a table that is not on a grid); the shape of the maps (None without maps); the
    header the maps take; and for every pixel its points as a table (the first three columns: x,
    value, error; None where there are none)."""

    def __init__(self, x, y, tables, row=None, col=None, shape=None, header=None, source=''):
        self.x, self.y, self.tables = list(x), list(y), list(tables)
        self.row, self.col, self.shape, self.header, self.source = row, col, shape, header, source

    def __len__(self):
        return len(self.tables)


def points_table(wave, flux, error, band=None):
    """The points of one pixel as a table: the rows where the x, the value and its error are numbers and the error is above 0
    (x, value, error, and the band when it is given); None where there is no such row."""
    wave, flux, error = (np.asarray(values, dtype=float) for values in (wave, flux, error))
    good = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(error) & (error > 0.0)
    if not good.any():
        return None
    names = ['x', 'value', 'error']
    columns = [wave[good], flux[good], error[good]]
    if band is not None:
        names.append('band')
        columns.append(np.asarray(band, dtype=object)[good])
    return Table(columns, names=names)


def read_pixels(spec, base='.'):
    """The pixels `batch` says: cubes of fluxes and of errors ((band, y, x) each), or a table with a row a pixel."""
    if spec['flux'] or spec['error']:
        if not (spec['flux'] and spec['error'] and spec['wave'] is not None):
            raise ValueError('batch: the cubes need flux, error and wave')
        flux, header = read_hdu(spec['flux'], base)
        error, _ = read_hdu(spec['error'], base)
        if flux.ndim != 3 or flux.shape != error.shape:
            raise ValueError('batch: the cubes of the fluxes and of the errors are to be (band, y, x) each and of one shape; '
                             'they are %s and %s' % ('x'.join(map(str, flux.shape)), 'x'.join(map(str, error.shape))))
        wave = spec['wave'] if isinstance(spec['wave'], list) else read_hdu(spec['wave'], base)[0]
        wave = np.asarray(wave, dtype=float)
        if wave.shape != (flux.shape[0],):
            raise ValueError('batch: %d wavelengths for the %d bands of the cubes' % (wave.size, flux.shape[0]))
        named = None
        if spec.get('band') is not None:  # the points of the cubes are without a band, so delta functions, unless the bands are named
            named = [str(name) for name in np.asarray(spec['band']).ravel()]
            if len(named) != flux.shape[0]:
                raise ValueError('batch: %d names of bands for the %d bands of the cubes' % (len(named), flux.shape[0]))
        _, ny, nx = flux.shape
        tables = [points_table(wave, flux[:, iy, ix], error[:, iy, ix], named) for iy in range(ny) for ix in range(nx)]
        return Pixels([ix for _ in range(ny) for ix in range(nx)], [iy for iy in range(ny) for _ in range(nx)], tables,
                      [iy for iy in range(ny) for _ in range(nx)], [ix for _ in range(ny) for ix in range(nx)], (ny, nx), header,
                      '%s (cubes of %s)' % (spec['flux'], 'x'.join(map(str, flux.shape))))
    if not (spec['file'] and spec['bands']):
        raise ValueError('batch: either a table (file, with its bands) or cubes (flux, error, wave)')
    table = read_table(resolved(spec['file'], base))
    for name in [spec['x'], spec['y']] + [band[key] for band in spec['bands'] for key in ('flux', 'error')]:
        if name not in table.colnames:
            raise ValueError('batch: the table %s has no column %s (it has %s)' % (spec['file'], name, ', '.join(table.colnames)))
    named = [band['band'] or '' for band in spec['bands']]
    tables = [points_table([band['wave'] for band in spec['bands']], [table[band['flux']][k] for band in spec['bands']],
                           [table[band['error']][k] for band in spec['bands']], None if not any(named) else named) for k in range(len(table))]
    x, y = [float(v) for v in table[spec['x']]], [float(v) for v in table[spec['y']]]
    # the maps: when the coordinates are the whole numbers of an image
    if (np.all(np.isfinite(x)) and np.all(np.isfinite(y)) and all(v == round(v) for v in x + y)
            and min(x) >= 0 and min(y) >= 0 and (max(x) + 1) * (max(y) + 1) <= 4e7):
        return Pixels(x, y, tables, [int(v) for v in y], [int(v) for v in x], (int(max(y)) + 1, int(max(x)) + 1), None, str(spec['file']))
    return Pixels(x, y, tables, source=str(spec['file']))


# ---------------------------------------------------------------------------
# One pixel
# ---------------------------------------------------------------------------
def _start(state):
    _STATE.update(state)


def best_solution(run, components):
    """The best solution of a run of the core as Solutions of one row (bestfit.json)."""
    best = run.bestfit
    npar = max((component.info.npar for component in components), default=0)
    parameter = np.full((1, len(components), npar), np.nan)
    for k, (component, found) in enumerate(zip(components, best['components'])):
        parameter[0, k, :component.info.npar] = [point['value'] for point in found['parameters']]
    return Solutions(np.array([float(best['chi2'])]), np.array([[found['index'] for found in best['components']]], dtype=int),
                     np.array([[found['coefficient'] for found in best['components']]], dtype=float), parameter, np.array([1.0]), True)


def summarize(run, context):
    """What a fit came to: its chi2, its evidence, and for every quantity its value at the best solution, the ends of its interval
    of chi2 + 1, and its quantiles under the posterior -- the last from the solutions the run kept."""
    adapter = get_adapter(context.fit_type)
    solutions = solutions_from_core(run, context.components)
    row = {'chi2': float(run.bestfit['chi2'])}
    if run.log_z is not None:
        row['log_evidence'] = float(run.log_z)
    weights = None if solutions.weight is None or solutions.equal_weights else solutions.weight
    for quantity in adapter.quantities(best_solution(run, context.components), context, varying=False):
        row[quantity.name] = float(quantity.values[0])
    if len(solutions):
        for quantity in adapter.quantities(solutions, context):
            low, high = postprocess.dchi2_interval(quantity.values, solutions.chi2, 1.0)
            row[quantity.name + '_lo'], row[quantity.name + '_hi'] = low, high
            for suffix, q in QUANTILES:
                row[quantity.name + '_' + suffix] = postprocess.weighted_quantile(quantity.values, weights, q)
    return row


def fit_one(task):
    """The fit of one pixel, in the directory of its number: what it came to, as a row of the table of the pixels. A pixel that
    could not be fitted has its `error` said; that is not the end of the batch."""
    number, x, y, table = task
    state = _STATE
    directory = Path(state['directory']) / ('%06d' % number)
    directory.mkdir(parents=True, exist_ok=True)
    row = {'x': x, 'y': y, 'n_points': int(len(table))}
    try:
        path, extra, _ = state['adapter'].points(state['config'], table, directory, state['base'], state['context'].components, [])
        spec = copy.deepcopy(state['spec'])
        spec['observation'].update(extra)
        spec['observation']['file'] = path
        spec['run']['output_dir'] = str(directory / 'core')
        write_json(spec, directory / 'run.json')
        run_core(['run', '--spec', str(directory / 'run.json')], cwd=str(directory), core=state['core'])
        row.update(summarize(CoreRun(directory / 'core'), state['context']))
    except Exception as error:  # noqa: BLE001 -- told in the row
        row['error'] = '%s: %s' % (type(error).__name__, error)
    if not state['keep']:
        shutil.rmtree(directory, ignore_errors=True)
    return row


# ---------------------------------------------------------------------------
# The batch
# ---------------------------------------------------------------------------
def fit_pixels(config, base='.', directory=None, core=None, log=print, processes=None, limit=None, say=None):
    """Fit every pixel of `batch` with one configuration. Returns (the table of the pixels, the
    Pixels -- every pixel, fitted or not --, and the directory). With `say` (a report.Terminal) the
    notes of the points are said before the fitting and the progress while it goes on."""
    config = copy.deepcopy(config)
    adapter = get_adapter(config['fit_type'])
    directory = Path(directory or config['run']['output_dir'] or ('run_' + config['run']['name']))
    if not directory.is_absolute():
        directory = Path(base) / directory
    directory.mkdir(parents=True, exist_ok=True)
    processes = int(processes or config['batch']['processes'])
    pixels = read_pixels(config['batch'], base)
    least = config['batch']['min_points']
    kept = [k for k, table in enumerate(pixels.tables) if table is not None and len(table) >= least]
    if limit is not None:
        kept = kept[:int(limit)]
    if not kept:
        raise ValueError('no pixel has %d points with a flux and an error' % least)
    log('%d pixels to fit (%d left out, with fewer than %d points), from %s.' % (len(kept), len(pixels) - len(kept), least, pixels.source))

    # the specification of a fit, made once from the first pixel's points; a pixel's changes the observation and the directory
    notes = []
    first = directory / 'input'
    first.mkdir(parents=True, exist_ok=True)
    components = adapter.components(config, base)
    path, extra, _ = adapter.points(config, pixels.tables[kept[0]], first, base, components, notes)
    if say is None:  # what is done with the points of a pixel, told once for all of them
        for note in notes:
            log('Note: ' + note)
    else:
        from . import report
        say.field('Mode', report.mode_text(config) + ', %d process%s' % (processes, 'es' if processes > 1 else ''))
        say.field('Data', 'the points of every pixel, prepared alike')
        for style, text, standing in report.said_notes(say, notes):
            say.bullet(text, *style, wrap=not standing[0])
    if config['solver']['type'] == 'legacy':
        raise ValueError('the search of michi2 v05 is for one observation (`michi2 fit --legacy`): batch goes through the other solvers '
                         '(solver.type)')
    given = copy.deepcopy(config)
    given['observation']['file'] = path
    given['sed']['prepare'] = False  # the points are prepared already
    preparation = adapter.prepare(given, first, base)
    spec = copy.deepcopy(preparation.spec)
    spec['observation'] = dict(extra, file=path, **{key: spec['observation'][key] for key in ('redshift', 'stretch') if key in spec['observation']})
    draws = config['batch']['draws']
    spec['solver']['enumerate']['keep_states'] = draws == 0
    spec['solver']['enumerate']['samples'] = draws
    spec['outputs'] = {'legacy_compat': False}
    if processes > 1 and spec['run']['threads'] == 0:
        spec['run']['threads'] = 1  # a pixel a process: the threads are not multiplied by the processes
    state = {'adapter': adapter, 'config': config, 'context': preparation.context, 'spec': spec, 'directory': str(directory / 'pixels'),
             'base': str(base), 'core': locate(core), 'keep': config['batch']['keep']}
    tasks = [(k, pixels.x[k], pixels.y[k], pixels.tables[k]) for k in kept]
    rows = []
    started = time.monotonic()
    if processes > 1:
        with multiprocessing.get_context('spawn').Pool(processes, _start, (state,)) as pool:
            for row in pool.imap_unordered(fit_one, tasks):
                rows.append(row)
                if say is not None:
                    say.progress(len(rows), len(tasks), time.monotonic() - started, '%d process%s' % (processes, 'es' if processes > 1 else ''))
                elif len(rows) % max(1, len(tasks) // 10) == 0:
                    log('  %d of %d pixels' % (len(rows), len(tasks)))
    else:
        _start(state)
        for task in tasks:
            rows.append(fit_one(task))
            if say is not None:
                say.progress(len(rows), len(tasks), time.monotonic() - started, '1 process')
    if say is not None:
        say.progress_end('%d pixels in %s.' % (len(rows), report.duration(time.monotonic() - started)))
    rows.sort(key=lambda row: (row['y'], row['x']))
    table = table_of(rows)
    fitted = Pixels([pixels.x[k] for k in kept], [pixels.y[k] for k in kept], [], None if pixels.row is None else [pixels.row[k] for k in kept],
                    None if pixels.col is None else [pixels.col[k] for k in kept], pixels.shape, pixels.header, pixels.source)
    written = write_results(table, fitted, directory, config['outputs']['tables'])
    failed = [row['error'].split(':')[0] for row in rows if 'error' in row]
    told = '%d pixels fitted and %d not (%s), with %d process%s.' % (
        len(rows) - len(failed), len(failed), ', '.join(sorted(set(failed))) or 'none', processes, 'es' if processes > 1 else '')
    notes.append(told)
    log(told)
    from .fit import provenance
    source = config['batch']['file'] or config['batch']['flux']
    files = [resolved(source, base)] if source else []
    dump(config, directory / 'run.resolved.yaml', provenance=provenance(files, state['core'], {'notes': notes}))
    for name, paths in written.items():
        log('  %s: %s' % (name, ', '.join(str(path) for path in paths)))
    return table, pixels, directory


def describe(key):
    """What a column of the table of the pixels is."""
    if key in ('x', 'y', 'n_points', 'chi2', 'log_evidence', 'error'):
        return {'x': 'the first coordinate of the pixel', 'y': 'the second coordinate of the pixel', 'n_points': 'how many points the pixel had',
                'chi2': 'the lowest chi2', 'log_evidence': 'the logarithm of the Bayesian evidence', 'error': 'why the pixel could not be fitted'}[key]
    for suffix, what in ENDED.items():
        if key.endswith(suffix):
            return '%s, of %s' % (what, key[:-len(suffix)])
    return 'the quantity %s at the best solution' % key


def table_of(rows):
    """The table of the pixels: a column a key; what a pixel has not is NaN (a number) or blank (a text)."""
    keys = []
    for row in rows:
        keys += [key for key in row if key not in keys]
    table, taken = Table(), set()
    for key in keys:
        values = [row.get(key) for row in rows]
        name = column_name(key, taken)
        taken.add(name)
        if any(isinstance(value, str) for value in values):
            table[name] = [str(value) if value is not None else '' for value in values]
        else:
            table[name] = np.array([np.nan if value is None else float(value) for value in values], dtype=float)
        table[name].description = describe(key)
    return table


def write_results(table, pixels, directory, formats=('csv', 'fits')):
    """The table of the pixels (csv, ASCII, FITS) and the maps (FITS) into the directory; the files written, by their names."""
    from astropy.io import fits
    directory = Path(directory)
    written = {'pixels': [], 'maps': []}
    if 'ascii' in formats:
        asciitable.write(table, str(directory / 'pixels.txt'), format='ipac', overwrite=True)
        written['pixels'].append(directory / 'pixels.txt')
    if 'csv' in formats:
        from .tables import write_csv
        write_csv(table, directory / 'pixels.csv')
        written['pixels'].append(directory / 'pixels.csv')
    if 'fits' in formats:
        table.write(str(directory / 'pixels.fits'), format='fits', overwrite=True)
        written['pixels'].append(directory / 'pixels.fits')
    if 'fits' in formats and pixels.shape is not None:
        maps = fits.HDUList()
        for name in table.colnames:
            if name in ('x', 'y', 'error'):
                continue
            values = np.asarray(table[name], dtype=float)
            image = np.full(pixels.shape, np.nan)
            image[pixels.row, pixels.col] = np.where(np.isfinite(values), values, np.nan)  # a quantity of 0 is -inf in a logarithm: no value on a map
            hdu = fits.ImageHDU(image, name=name.upper())
            if pixels.header is not None:
                hdu.header.update(spatial_header(pixels.header))
            hdu.header['BUNIT'] = table[name].description[:60]
            maps.append(hdu)
        maps.writeto(str(directory / 'maps.fits'), overwrite=True)
        written['maps'].append(directory / 'maps.fits')
    return written
