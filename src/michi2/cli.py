"""The command line.

    michi2 init (--sed | --lvg) [-o FILE]      a configuration to begin with
    michi2 sed fit [CONFIG] [options]          a SED fit: tables and plots
    michi2 lvg fit [CONFIG] [options]          a fit of line ladders (SLED)
    michi2 sed|lvg postprocess FIT_OUT [...]   the same, from a fit of michi2 v05
    michi2 batch CONFIG [options]            many pixels, one configuration: parameter maps
    michi2 lib deploy {SED,LVG} [NAMES ...]    the libraries of a checkout, unpacked
    michi2 lib info FILE ...                   what a library is
    michi2 lib check|convert ...               the library tools of the core
    michi2 makelib list                        the recipes of the package, and one's own
    michi2 makelib setup                       the third-party data the libraries are made of, put where they read it
    michi2 makelib lvg RECIPE [options]        a library of line ladders: RADEX over the grid of a recipe
    michi2 makelib sed RECIPE [options]        a library of SED templates: what BC03, FSPS, DL07 or Mullaney printed
    michi2 core ARGS ...                       the core itself

A configuration is a YAML file. Whatever it says can be changed on the
command line with `--set key=value`, as many times as needed
(`--set solver.type=mcmc --set components.0.library=other.SED`).
"""

import argparse
import os
import re
import textwrap
import sys
from pathlib import Path

from . import __version__

CONFIG_FILE = 'michi2.yaml'
SOLVERS = ('auto', 'enumerate', 'mcmc', 'nested')
PLACEHOLDER = '(from the .info of the table)'  # a library, an observation, that `postprocess` takes from the .info


def _parser():
    parser = argparse.ArgumentParser(prog='michi2', description='Fitting a sum of templates from libraries to an observation.',
                                     epilog=textwrap.dedent(__doc__[__doc__.index('\n\n'):]).strip(), formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version='michi2 ' + __version__)
    parser.add_argument('--core', metavar='PATH', help='the michi2-core executable, when it is not found by itself')
    parser.add_argument('--quiet', '-q', action='store_true', help='print errors only')
    parser.add_argument('--debug', action='store_true', help=argparse.SUPPRESS)  # a traceback for every error
    commands = parser.add_subparsers(dest='command', metavar='<command>', required=True)

    init = commands.add_parser('init', help='write a configuration to begin with', description='Write a configuration with every key, its default, and what it means.')
    kind = init.add_mutually_exclusive_group(required=True)
    kind.add_argument('--sed', dest='kind', action='store_const', const='SED', help='a SED fit')
    kind.add_argument('--lvg', dest='kind', action='store_const', const='LVG', help='a fit of molecular line ladders')
    init.add_argument('-o', '--output', metavar='FILE', help='where to write it (default: %s)' % CONFIG_FILE)
    init.add_argument('--force', action='store_true', help='write over a file that is there')
    init.set_defaults(function=_init)

    for fit_type in ('sed', 'lvg'):
        outer = commands.add_parser(fit_type, help='a %s fit' % ('SED' if fit_type == 'sed' else 'line ladder (LVG)'))
        inner = outer.add_subparsers(dest='what', metavar='<what>', required=True)
        fit = inner.add_parser('fit', help='fit, and write the tables and the plots')
        fit.add_argument('config', nargs='?', default=CONFIG_FILE, metavar='CONFIG', help='the YAML file (default: %(default)s; when there is none, only what --set says)')
        fit.add_argument('--out', metavar='DIR', help='where the run goes (default: run.output_dir of the configuration)')
        fit.add_argument('--threads', type=int, metavar='N', help='how many threads (0: every one)')
        fit.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed: --set solver.type=mcmc')
        fit.add_argument('--solver', choices=SOLVERS, help='how the combinations of templates are looked at (default: auto)')
        fit.add_argument('--evidence', action='store_true', help='the Bayesian evidence as well (nested sampling)')
        fit.add_argument('--budget', type=float, metavar='SECONDS', help='what the exact enumeration may cost before chains are run instead')
        fit.add_argument('--marginal', action='store_true', help='integrate the coefficients out over a flat prior (coefficients.mode: marginal)')
        fit.add_argument('--no-plots', action='store_true', help='tables only')
        fit.set_defaults(function=_fit, fit_type=fit_type)

        post = inner.add_parser('postprocess', help='the tables and the plots from a table of a fit that was made (michi2 v05, or the core)')
        post.add_argument('fit_out', metavar='FIT_OUT', help='the table of the fit (fit.out of michi2 v05, with its .info next to it)')
        post.add_argument('--config', metavar='YAML', help='a configuration: the components by name, and the rest')
        post.add_argument('--info', metavar='FILE', help='the .info of the table (default: FIT_OUT.info)')
        post.add_argument('--out', metavar='DIR', help='where the tables go (default: results_<name> next to the table)')
        post.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed')
        if fit_type == 'lvg':
            post.add_argument('--distance', type=float, metavar='MPC', help='the luminosity distance, for M_H2 and A_eff (lvg.distance_mpc)')
        else:
            post.add_argument('--redshift', type=float, metavar='Z', help='the redshift (observation.redshift)')
        post.add_argument('--no-plots', action='store_true', help='tables only')
        post.set_defaults(function=_postprocess, fit_type=fit_type)

    batch = commands.add_parser('batch', help='fit many pixels with one configuration (a table, or cubes): parameter maps and error maps')
    batch.add_argument('config', nargs='?', default=CONFIG_FILE, metavar='CONFIG', help='the YAML file, with its batch block (default: %(default)s)')
    batch.add_argument('--out', metavar='DIR', help='where the run goes (default: run.output_dir of the configuration)')
    batch.add_argument('--processes', type=int, metavar='N', help='how many pixels are fitted at a time')
    batch.add_argument('--limit', type=int, metavar='N', help=argparse.SUPPRESS)  # the first N pixels only: to try a configuration
    batch.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed')
    batch.set_defaults(function=_batch)

    lib = commands.add_parser('lib', help='the libraries')
    inner = lib.add_subparsers(dest='what', metavar='<what>', required=True)
    deploy = inner.add_parser('deploy', help='unpack the libraries a checkout has (its data/ directory)')
    deploy.add_argument('kind', choices=['SED', 'LVG', 'sed', 'lvg'])
    deploy.add_argument('names', nargs='*', metavar='NAME', help='the files (or the archives), by name; none: the five libraries of a SED fit')
    deploy.add_argument('--into', metavar='DIR', default='.', help='where (default: here)')
    deploy.set_defaults(function=_deploy)
    info = inner.add_parser('info', help='what a library is: its shape and its parameters')
    info.add_argument('files', nargs='+', metavar='FILE')
    info.set_defaults(function=_info)
    for verb in ('check', 'convert'):
        tool = inner.add_parser(verb, help='given to michi2-core lib %s' % verb)
        tool.add_argument('rest', nargs=argparse.REMAINDER, metavar='...')
        tool.set_defaults(function=_lib_core, verb=verb)

    makelib = commands.add_parser('makelib', help='make the libraries: from a recipe (YAML) and the models it names; `setup` brings the models')
    inner = makelib.add_subparsers(dest='what', metavar='<what>', required=True)
    listing = inner.add_parser('list', help="the recipes of the package, and one's own in a directory")
    listing.add_argument('directory', nargs='?', default='.', metavar='DIR', help='where to look for recipes besides those of the package (default: here)')
    listing.set_defaults(function=_makelib_list)
    lvg = inner.add_parser('lvg', help='a library of line ladders (LVG): RADEX over the grid of a recipe')
    lvg.add_argument('recipe', metavar='RECIPE', help='the YAML file, or the name of a recipe of the package (michi2 makelib list)')
    lvg.add_argument('--out', metavar='DIR', help='where the library goes (default: %(default)s)')
    lvg.add_argument('--processes', type=int, metavar='N', help='how many runs of RADEX at a time (default: what the recipe says)')
    lvg.add_argument('--radex', metavar='PATH', help='the RADEX executable (default: what the recipe says, else $MICHI2_RADEX, else the RADEX of the third-party data)')
    lvg.add_argument('--data-dir', metavar='PATH', help='the files of molecular data (default: what the recipe says, else $MICHI2_RADEX_DATA, else ../data next to RADEX, else the third-party data)')
    lvg.add_argument('--formats', metavar='LIST', help='comma-separated, in the place of what the recipe says: ascii, fits, fits.gz, hdf5')
    lvg.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the recipe, as many times as needed: --set redshift=0.05')
    lvg.add_argument('--keep', action='store_true', help='keep the directory RADEX ran in')
    lvg.set_defaults(function=_makelib_lvg, out='makelib_output')
    sed = inner.add_parser('sed', help='a library of SED templates: what the models printed, read as a recipe says')
    sed.add_argument('recipe', metavar='RECIPE', help='the YAML file, or the name of a recipe of the package (michi2 makelib list)')
    sed.add_argument('--out', metavar='DIR', help='where the library goes (default: %(default)s)')
    sed.add_argument('--models', metavar='DIR', help='the directory of the models the recipe reads (default: what the recipe says, else $MICHI2_SED_MODELS, else the third-party data)')
    sed.add_argument('--formats', metavar='LIST', help='comma-separated, in the place of what the recipe says: ascii, fits, fits.gz, hdf5')
    sed.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the recipe, as many times as needed: --set ebv.last=2.0')
    sed.set_defaults(function=_makelib_sed, out='makelib_output')
    from .makelib._third_party import DEFAULT_SOURCE, DEFAULT_FSPS, NAMES
    setup = inner.add_parser('setup', help='put the third-party data (RADEX, what BC03 and FSPS printed, ...) where the libraries read it')
    setup.add_argument('--from', dest='source', metavar='DIR', help='make.libs: only what the libraries read is copied of it, and it is not changed (default: %s)' % DEFAULT_SOURCE)
    setup.add_argument('--download', metavar='URL', help='instead of --from: the archive of the data at this link, unpacked after --sha256 is checked')
    setup.add_argument('--sha256', metavar='HEX', help='what the archive downloaded must hash to')
    setup.add_argument('--only', type=_names, metavar='LIST', help='comma-separated: only these data (%s); all by default' % ', '.join(NAMES))
    setup.add_argument('--with-programs', action='store_true', help='also the codes that made the models (BC03, FSPS), to run them again: not needed to make a library')
    setup.add_argument('--fsps', metavar='DIR', help='where FSPS is, for --with-programs (default: %s)' % DEFAULT_FSPS)
    setup.add_argument('--into', metavar='DIR', help='where the data go (default: data/third_party of the checkout, else ~/.michi2/third_party; $MICHI2_THIRD_PARTY for both)')
    setup.add_argument('--force', action='store_true', help='write over the data that is there')
    setup.set_defaults(function=_makelib_setup)

    core = commands.add_parser('core', help='michi2-core itself (its help: michi2 core help)')
    core.add_argument('rest', nargs=argparse.REMAINDER, metavar='...')
    core.set_defaults(function=_core)
    return parser


def _init(args, log):
    from . import templates
    path = Path(args.output or CONFIG_FILE)
    if path.exists() and not args.force:
        raise ValueError('%s is there: --force writes over it' % path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(getattr(templates, args.kind))
    log('Wrote %s: the configuration of a %s fit. Edit it, then `michi2 %s fit %s`.' % (path, {'SED': 'SED', 'LVG': 'line ladder'}[args.kind], args.kind.lower(), path))
    return 0


def _read(path):
    """The configuration as a YAML file gives it (not checked yet), and the
    file; ({}, None) when the file is not there."""
    import yaml
    from .config import ConfigError
    path = Path(path)
    if not path.is_file():
        return {}, None
    try:
        with open(path) as stream:
            given = yaml.safe_load(stream)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not YAML: %s' % (path, error)) from None
    if given is None:
        given = {}
    if not isinstance(given, dict):
        raise ConfigError('%s: the configuration is not a mapping' % path)
    return given, path


def _fit(args, log):
    from .config import apply_overrides, set_value, validate
    from .fit import run_fit
    given, path = _read(args.config)
    if path is None and not args.set:
        raise ValueError('there is no %s: write one (`michi2 init --sed` or `michi2 init --lvg`), or say everything with --set' % args.config)
    base = path.parent if path is not None else Path.cwd()
    apply_overrides(given, args.set)
    for key, value in (('run.threads', args.threads), ('solver.type', args.solver), ('solver.budget_seconds', args.budget),
                       ('solver.evidence', True if args.evidence else None), ('coefficients.mode', 'marginal' if args.marginal else None),
                       ('outputs.plots', False if args.no_plots else None)):
        if value is not None:
            set_value(given, key, value)
    config = validate(given, args.fit_type)
    if args.out is not None:
        config['run']['output_dir'] = str(Path(args.out).resolve())
    outcome = run_fit(config, base=str(base), core=args.core, log=log)
    _summary(outcome.fit, log)
    log('Done: %s' % outcome.directory)
    return 0


def _postprocess(args, log):
    """The configuration is optional here: the libraries and the observation
    are those the .info of the table names, and a configuration adds what it
    says (the names of the components, the distance, the redshift, ...)."""
    from .config import apply_overrides, set_value
    from .fit import postprocess_legacy
    given, path = _read(args.config or CONFIG_FILE)
    if path is None and args.config is not None:
        raise ValueError('there is no %s' % args.config)
    apply_overrides(given, args.set)
    for key, value in (('lvg.distance_mpc', getattr(args, 'distance', None)), ('observation.redshift', getattr(args, 'redshift', None)),
                       ('outputs.plots', False if args.no_plots else None)):
        if value is not None:
            set_value(given, key, value)
    # given as it is, unchecked: what only the .info of the table knows (the libraries, the observation) is put in there, and the
    # defaults filled in there are, from a table of v05, those of v05
    config = given or None
    info = args.info
    if info is None and not Path(str(args.fit_out) + '.info').is_file():
        for candidate in (str(args.fit_out) + '.out.info', Path(args.fit_out).with_suffix('.info')):  # fit.mac keeps its .info
            if Path(candidate).is_file():
                info = str(candidate)
                break
    outcome = postprocess_legacy(args.fit_type, args.fit_out, config, base=str(path.parent if path is not None else Path.cwd()), info_path=info, directory=args.out, log=log)
    _summary(outcome.fit, log)
    log('Done: %s' % outcome.directory)
    return 0


def _batch(args, log):
    import numpy as np
    from .batch import fit_pixels
    from .config import apply_overrides, set_value, validate
    given, path = _read(args.config)
    if path is None:
        raise ValueError('there is no %s: a batch needs a configuration, with its batch block' % args.config)
    apply_overrides(given, args.set)
    for key, value in (('batch.processes', args.processes), ('observation.file', PLACEHOLDER), ('outputs.plots', False), ('outputs.old_tables', False)):
        if value is not None:  # an option not given leaves what the configuration says
            set_value(given, key, value)
    config = validate(given, None)  # the file says whether it is a sed fit or a lvg fit
    if args.out is not None:
        config['run']['output_dir'] = str(Path(args.out).resolve())
    table, _, directory = fit_pixels(config, base=str(path.parent), core=args.core, log=log, limit=args.limit)
    if len(table):
        log('Over the %d pixels fitted, the middle value (and the 16 to 84 per cent range over the pixels) of:' % int(np.isfinite(table['chi2']).sum()))
        for name in table.colnames:
            if name in ('x', 'y', 'n_points', 'chi2', 'error') or re.search(r'_(lo|hi|p16|p50|p84)$', name):
                continue
            values = np.asarray(table[name], dtype=float)
            values = values[np.isfinite(values)]
            if values.size:
                log('  %-20s %12.4g   %12.4g to %-12.4g' % (name, np.median(values), np.percentile(values, 16), np.percentile(values, 84)))
    log('Done: %s' % directory)
    return 0


def _summary(fit, log):
    """What was found, in a few lines: the chi2, every quantity with its
    interval (chi2 + 1 around the best value, and the 16 to 84 per cent under
    the posterior), the evidence."""
    import numpy as np
    from . import postprocess
    solutions = fit.solutions
    if not len(solutions):
        log('No solution was fitted.')
        return
    rows = 'combinations, every one there is' if solutions.complete else 'draws' if solutions.equal_weights else 'solutions'
    log('chi2 = %.6g; %d %s%s.' % (fit.best_chi2, len(solutions), rows, ' from the fit of michi2 v05' if solutions.source == 'legacy' else ''))
    for note in fit.context.notes:
        log('Note: ' + note)
    weights = None if solutions.weight is None or not np.isfinite(solutions.weight).any() else solutions.weight
    log('%-16s %12s %18s %18s' % ('quantity', 'best', 'chi2+1 [-, +]', '16 to 84 per cent'))
    for quantity in fit.quantities:
        low, high = postprocess.dchi2_interval(quantity.values, solutions.chi2, 1.0)
        best = quantity.values[fit.best]
        interval = '%.4g, %.4g' % (low - best, high - best) if np.isfinite(low) and np.isfinite(best) else '-'
        spread = postprocess.posterior_interval(quantity.values, weights) if weights is not None else None
        middle = '%.4g, %.4g' % (spread['p16'], spread['p84']) if spread and not np.isnan(spread['p16']) else '-'
        log('%-16s %12.4g %18s %18s%s' % (quantity.name, best, interval, middle, '   (log10)' if quantity.log else ''))
    if fit.log_z is not None:
        log('log evidence = %.4f%s (%s)' % (fit.log_z, ' +/- %.4f' % fit.log_z_error if fit.log_z_error is not None else '', fit.solver))


def _deploy(args, log):
    from . import libraries
    written = libraries.deploy(args.kind, args.names, args.into)
    if len(written) > 12:
        log('  ...')
    for path in written[-11:] if len(written) > 12 else written:
        log('  %s' % path)
    log('%d %s written to %s' % (len(written), 'files' if len(written) > 1 else 'file', Path(args.into)))
    return 0


def _info(args, log):
    from .adapters.base import peek_library
    for path in args.files:
        info = peek_library(path)
        log('%s: %d templates, %d %s, %d parameters' % (path, info.ntpl, info.nchan, 'channels' if info.nchan > 1 else 'channel', info.npar))
        for n, name in enumerate(info.par_name):
            values = info.npar_values[n]
            log('    PAR%-2d %-20s %-10s %s' % (n + 1, name, '[%s]' % info.par_unit[n] if info.par_unit[n] else '', ('%s values' % values) if values else ''))
        log('    columns: %s' % ', '.join('%s [%s]' % (name, unit) if unit else name for name, unit in zip(info.column_name, info.column_unit)))
    return 0


def _makelib_list(args, log):
    from .makelib import recipes
    found = recipes()
    here = []
    for path in sorted(Path(args.directory).glob('*.yaml')):
        text = path.read_text()
        if path.stem not in [name for name, _, _, _ in found] and ('kind: lvg' in text or 'kind: sed.' in text):
            kind = 'sed' if 'kind: sed.' in text else 'lvg'
            here.append((path.stem, path, next((line for line in text.split('\n') if line.startswith('#')), ''), kind))
    for name, path, first, kind in found + here:
        log('%-28s %s  %s%s' % (name, kind, path, '   -- %s' % first.lstrip('#').strip() if first else ''))
    log('%d recipes: `michi2 makelib lvg <name>` or `michi2 makelib sed <name>` runs one of the package; a file of your own is given by its path.'
        % len(found + here))
    return 0


def _recipe_of_package(args, kind):
    """Where the recipe a name of the package names is, among the recipes of that kind; the name stays as it is when it is a
    file of one's own."""
    from .config import ConfigError
    from .makelib import recipes
    of_package = {name: path for name, path, _, what in recipes() if what == kind}
    if args.recipe in of_package:
        args.recipe = str(of_package[args.recipe])
    elif not Path(args.recipe).is_file():
        raise ConfigError('there is no recipe %s, and no recipe of the package is called so: `michi2 makelib list` has them' % args.recipe)
    return _formats_of(args)


def _names(text):
    """The comma-separated list --only gives: the names of the data."""
    from .makelib._third_party import NAMES
    found = [name.strip() for name in text.split(',')]
    if not all(found) or any(name not in NAMES for name in found):
        raise argparse.ArgumentTypeError('comma-separated, among %s; not %s' % (', '.join(NAMES), text))
    return found


def _formats_of(args):
    """The formats the command line asks for, or None: what the recipe says stands."""
    from .config import ConfigError
    if args.formats is None:
        return None
    found = [form.strip() for form in args.formats.split(',')]
    if not all(form in ('ascii', 'fits', 'fits.gz', 'hdf5') for form in found) or not found:
        raise ConfigError('--formats: ascii, fits, fits.gz, hdf5, comma-separated; not %s' % args.formats)
    return found


def _makelib_sed(args, log):
    from .makelib import load as load_recipe, make
    formats = _recipe_of_package(args, 'sed')
    recipe, path = load_recipe(args.recipe, args.set)
    if formats is not None:
        recipe.formats = formats
    made = make(recipe, args.out, log=log, models=args.models)
    for name, library in made['libraries']:
        log('%s: %d templates of %d wavelengths, %d parameters' % (name, library.ntpl, library.nchan, library.npar))
    for file in made['files']:
        log('Wrote %s' % file)
    log('Done: %s' % ', '.join(str(file) for file in made['files'][:2]))
    return 0


def _makelib_setup(args, log):
    from .makelib import _third_party as data
    if args.sha256 and not args.download:
        raise ValueError('--sha256 says what the archive of --download must hash to: give --download too')
    if args.download:
        data.download(args.download, root=args.into, sha256_of=args.sha256, log=log)
    else:
        data.copy_from(args.source or data.DEFAULT_SOURCE, root=args.into, only=args.only, force=args.force, programs=args.with_programs, fsps=args.fsps, log=log)
    root = data.root_to_fill(args.into)
    log('The third-party data, in %s:' % root)
    log('%-16s %-18s %-5s %7s %9s  %s' % ('data', 'for the kinds', 'there', 'files', 'size', 'what it is'))
    missing = []
    for group, there, files, size in data.status(root):
        log('%-16s %-18s %-5s %7d %9s  %s%s' % (group.name, group.kinds, 'yes' if there else 'no', files, data.size_text(size), group.text,
                                               ' -- not needed to make a library' if group in data.PROGRAMS else ''))
        if not there and group in data.GROUPS:
            missing.append(group.name)
    if missing:
        log('Not there: %s. `michi2 makelib setup --from DIR` takes them from make.libs where it is; `michi2 makelib setup --download URL` unpacks '
            'the archive of the data (docs/models.md).' % ', '.join(missing))
    return 1 if missing else 0


def _makelib_lvg(args, log):
    from .makelib import load as load_recipe, make
    formats = _recipe_of_package(args, 'lvg')
    recipe, path = load_recipe(args.recipe, args.set)
    if formats is not None:
        recipe.formats = formats
    if args.keep:
        recipe.run['keep_work'] = True
    made = make(recipe, args.out, log=log, radex=args.radex, data_dir=args.data_dir, processes=args.processes)
    library = made['library']
    for file in made['files']:
        log('Wrote %s%s' % (file, ': %d templates of %d lines, %d parameters' % (library.ntpl, library.nchan, library.npar) if file.suffix == '.lvg' else ''))
    log('The record of the runs: %s' % made['record'])
    if made['not_converged']:
        log('Note: %d runs of RADEX did not converge; their lines are in the library as RADEX left them, and they are listed in the header of '
            'the library and in the record of the runs. run.on_nonconvergence: stop writes no library then.' % len(made['not_converged']))
    if made['failed']:
        log('Note: %d runs of RADEX failed; the lines of those templates are NaN, as run.on_failure says.' % made['failed'])
    log('Done: %s' % made['files'][0])
    return 0


def _lib_core(args, log):
    from .core import run
    log(run(['lib', args.verb] + list(args.rest), core=args.core).rstrip())
    return 0


def _core(args, log):
    """michi2-core itself, and what it gives back; `michi2 core help` prints its usage (the core has no --help: asked, it prints
    the usage and exits with 2)."""
    import subprocess
    from .core import locate
    rest = [] if args.rest[:1] == ['help'] else list(args.rest)
    done = subprocess.run([str(locate(args.core))] + rest, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log(done.stdout.rstrip())
    return done.returncode if rest else 0


# what is wrong with what was given is told in a line, not in a traceback
GIVEN_WRONG = (ValueError, OSError, KeyError, ImportError, IndexError, TypeError, AttributeError)


def main(argv=None):
    """The command line; what the process gives back."""
    os.environ.setdefault('MPLBACKEND', 'Agg')  # the plots open no window
    args = _parser().parse_args(argv)

    def log(text=''):
        if text and not args.quiet:
            print(text, flush=True)

    try:
        return args.function(args, log) or 0
    except KeyboardInterrupt:
        print('michi2: interrupted', file=sys.stderr)
        return 130
    except GIVEN_WRONG as error:
        if args.debug:
            raise
        # a bug of michi2 shows its kind (an unhelpful message alone would hide it)
        inside = isinstance(error, (KeyError, IndexError, TypeError, AttributeError)) or (isinstance(error, RuntimeError) and type(error) is RuntimeError)
        print('michi2: %s%s' % ('%s: ' % type(error).__name__ if inside else '', error), file=sys.stderr)
        return getattr(error, 'code', None) or 1


if __name__ == '__main__':
    sys.exit(main())
