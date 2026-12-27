"""Running a fit: the configuration to the core, what the core found to
tables and plots; and the same tables and plots from a table of michi2 v05.

A run directory is laid out so (docs/refactor/design.md, section 4.5):

    run.resolved.yaml   the configuration as it was used, and where it all
                        came from: the version of michi2 and of the core, the
                        commit, the checksums of the libraries and of the
                        observation, the time
    run.json            the run specification the core was given
    core/               what the core wrote (its spec.json, bestfit.json,
                        posterior.json, samples.json and samples.bin,
                        evidence.json, diagnostics.json, and legacy/ on request)
    tables/             the tables: those of michi2 v05 by name, and the new
                        ones in ASCII and in FITS
    plots/              the SED or the line ladder, the corner of the
                        posterior as corner_grid (of the cells) and as
                        corner_density (smoothed), the chains, the chi2
                        distributions
    profile/            only when the coefficients are integrated out with
                        prior_max auto: the fit of the profile its
                        coefficients are taken from
"""

import copy
import datetime
import hashlib
import os
import platform
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import __version__
from .adapters import base as adapters_base
from .adapters.base import CoreRun, assigned, get_adapter
from .core import CoreNotFound, locate, run as run_core, write_spec
from .config import dump

PRIOR_MAX_TIMES = 10.0  # prior_max auto: so many times the best coefficients of the profile


@dataclass
class FitOutcome:
    """What a run left: the fit, its directory, and the run of the core when there is one."""
    fit: object
    directory: Path
    run: CoreRun = None
    files: dict = None


def _resolved(path, base):
    """A path of a configuration, absolute (relative to `base`: the directory of the configuration file)."""
    return Path(path) if Path(path).is_absolute() else (Path(base) / path).resolve()


def _checksum(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def _git(root):
    """The commit of the checkout `root` and whether it has changes not committed; (None, None) when that is not had."""
    try:
        commit = subprocess.run(['git', '-C', str(root), 'rev-parse', 'HEAD'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, timeout=20).stdout.strip()
        dirty = bool(subprocess.run(['git', '-C', str(root), 'status', '--porcelain'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, timeout=60).stdout.strip())
        return commit or None, dirty
    except (OSError, subprocess.SubprocessError):
        return None, None


def provenance(files, core=None, extra=None):
    """Where a run comes from: the versions, the core, the commit of the
    checkout when michi2 runs from one, and the SHA-256 of the files it read."""
    from .core import repository_root
    root = repository_root()
    commit, dirty = _git(root) if root is not None else (None, None)
    import astropy
    import yaml
    info = {
        'michi2_version': __version__,
        'time_utc': datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat(),
        'python': platform.python_version(),
        'platform': '%s %s %s' % (platform.system(), platform.release(), platform.machine()),
        'numpy': np.__version__,
        'astropy': astropy.__version__,
        'yaml': yaml.__version__,
    }
    if core is not None:
        info['core'] = str(core)
        info['core_sha256'] = _checksum(core)
    if commit is not None:
        info['git_commit'] = commit
        info['git_dirty'] = dirty
    if extra:
        info.update(extra)
    info['files'] = {str(path): _checksum(path) for path in files if Path(path).is_file()}
    return info


def chains_want_more(diagnostics, config, extensions):
    """The chains did not converge, and the configuration says they are to be made longer for it: true while there
    are extensions left (`solver.mcmc.auto_extend`, `solver.mcmc.retries`). A fit of anything other than chains,
    and chains that converged, want no more."""
    if diagnostics.get('solver') != 'mcmc' or diagnostics.get('converged', True):
        return False
    mcmc = config['solver']['mcmc']
    return bool(mcmc.get('auto_extend', True)) and extensions < mcmc.get('retries', 2)



def _fit_once(config, adapter, base, core, directory, log, want, say=None):
    """One call of the core with everything written around it. `want` says
    whether the tables and the plots are written. What is done is said in lines
    through `log`, or -- `say`, a report.Terminal -- in sections: the mode, the
    data and the libraries before the core runs, the time and the best solution after."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    preparation = adapter.prepare(config, directory / 'input', base)
    spec = copy.deepcopy(preparation.spec)
    spec['run']['output_dir'] = str(directory.resolve() / 'core')
    write_spec(spec, directory / 'run.json')
    core = locate(core)
    if say is not None:
        from . import report
        report.input_said(say, config, preparation.context, adapters_base.resolved(config['observation']['file'], base))
        say.field('Fitting', report.fitting_text(config, preparation.context) + ' ...')
    else:
        log('Running %s on %s ...' % (core.name, directory / 'run.json'))
    started = time.monotonic()
    # the core says of its progress on stderr, a line at most every half second; said on the terminal while it runs
    the_run = ['run', '--spec', str(directory / 'run.json')] + (['--progress', '0.5'] if say is not None else [])
    output = run_core(the_run, cwd=str(directory), core=core, watch=report.watcher(say) if say is not None else None)
    run = CoreRun(directory / 'core')
    # chains that did not converge are made 4 times longer and run again (solver.mcmc.auto_extend),
    # as many times as solver.mcmc.retries says, a seed of their own each time: what was asked for is
    # a posterior, and one the chains did not agree on is not it
    extensions = 0
    while chains_want_more(run.diagnostics, config, extensions):
        extensions += 1
        from . import report
        mcmc = config['solver']['mcmc']
        note = ('the chains have not converged: they are made 4 times longer (%s steps of draws, seed %d) and are run again'
                % (report.thousands(mcmc['draws'] * 4), spec['run']['seed'] + extensions))
        if say is not None:
            say.under(note, 'yellow')
        else:
            log('  ' + note)
        spec['solver']['mcmc']['draws'] *= 4
        spec['run']['seed'] += extensions
        write_spec(spec, directory / 'run.json')
        output = run_core(the_run, cwd=str(directory), core=core, watch=report.watcher(say) if say is not None else None)
        run = CoreRun(directory / 'core')
    seconds = time.monotonic() - started
    if say is not None:
        say.progress_end()
    if say is None:
        log('  ' + output.strip().splitlines()[-1] if output.strip() else '')
    fit = adapter.interpret(run, preparation)
    from . import report
    if say is not None:
        say.under('%s; %s' % (report.duration(seconds), report.best_text(fit, run)), 'bold')
    # chains that did not converge: said, for what they give is not the posterior (not written anywhere on its own before)
    warning = report.chains_text(run.diagnostics, adapters_base.combinations(preparation.context.components, preparation.context.constraints))
    if warning:
        if say is not None:
            say.under(warning, 'yellow')
        else:
            log('  ' + warning)
    files = {}
    read = [preparation.context.observation.get('file')] + [str(component.library) for component in preparation.context.components]
    # the configuration as it was used -- the constraints as the core reads them, the prior of the coefficients --, and where it all came from
    if want:
        from . import tables
        tables.say_left_out(fit, config)  # among the notes, which are written before the tables are
    dump(preparation.context.config, directory / 'run.resolved.yaml', provenance=provenance([path for path in read if path], core, {'notes': fit.context.notes}))
    if want:
        files = write_outputs(fit, directory, config, run, log, say)
    return FitOutcome(fit, directory, run, files)


def write_outputs(fit, directory, config, run=None, log=print, say=None):
    """The tables and the plots of a fit into its directory; what was written is said in lines through `log` (with `say` it is said
    once, by the caller, with where)."""
    from . import tables
    directory = Path(directory)
    formats = config['outputs']['tables']
    old = config['outputs']['old_tables']
    tables.say_left_out(fit, config)
    files = {}
    files['old_tables'] = tables.write_old_tables(fit, directory / 'tables', tables.chi2_tables_written(len(fit.solutions), old)) if old is not False else []
    files['tables'] = tables.write_tables(fit, directory / 'tables', formats, run)
    if config['fit_type'] == 'sed' and fit.best >= 0:
        files['tables']['best_fit_sed'] = [tables.write_best_spectrum(fit, directory / 'tables')]
    count = sum(len(paths) for paths in files['tables'].values()) + len(files['old_tables'])
    if say is None:
        log('  %d tables written to %s' % (count, directory / 'tables'))
    if config['outputs']['plots']:
        adapter = get_adapter(config['fit_type'])
        files['plots'] = adapter.plot(fit, directory / 'plots', config, (config['outputs']['plot_format'],))
        if say is None:
            log('  %d plots written to %s' % (len(files['plots']), directory / 'plots'))
    return files


def refined_libraries(previous, config, level, log):
    """The library of every component of a fit, made fine about the best of the run `previous`: the recipe
    read of the header of the library of the component, refined about the values of that component alone,
    and made again -- (the paths of the libraries, in the order of the components). The refinement is of
    the line ladders alone, the only kind the refine of the makelib says for now. The axes a constraint
    holds equal (the abundance ratios two clouds share) come out the same in the libraries of the
    components, made of the same values of the best: the equality holds."""
    import yaml
    from .makelib._refine import recipe_of_library, refine_recipe
    from .makelib import load, make
    directory = Path(previous.directory) / 'adaptive' / ('level_%d' % level)
    best = previous.run.bestfit
    libraries = []
    for k, component in enumerate(previous.fit.context.components):
        about = directory / ('library_%d' % k)
        recipe = recipe_of_library(component.library, about)
        refined, _ = refine_recipe(recipe, Path(previous.directory) / 'core' / 'bestfit.json',
                                   float(config['adaptive']['span']), float(config['adaptive']['step']),
                                   best['components'][k].get('name'), about, log=log)
        recipe_of_the_level, _ = load(refined)
        make(recipe_of_the_level, about, log=log)
        written = about / (recipe_of_the_level.name + '.lvg')
        if not written.is_file():
            raise FileNotFoundError('the refined library of %s is not at %s' % (best['components'][k].get('name'), written))
        libraries.append(str(written))
    return libraries


def adaptive(first, config, base, core, directory, log, say=None):
    """The levels of the grid: about the best of the last, the library of every component made fine
    (`makelib --refine`, in-process), the fit run again, as long as the chi2 falls by
    `adaptive.min_chi2_gain` or more and there are levels left (`adaptive.max_levels`). What the
    levels did is in `adaptive/level_n/` of the directory of the run; the fit that comes back is
    of the deepest level. The solver of the levels is the one of the configuration: the enumeration
    of every combination is the natural one here, for the refinement wants a best it can trust.
    The plots of the run gather the corners of the levels: every level's own corner copied here
    under the name of its level, and, of two levels and more, the corner of them all one over the
    other (`plotting.corner_density_levels`) -- the shape on the widest window, the position on the
    finest. The `solver.mcmc.start_combinations` of the configuration are the combinations of the
    FIRST grid alone: they are dropped from the levels, whose grids number their templates anew."""
    adapter = get_adapter(config['fit_type'])
    chi2, previous, level = first.fit.best_chi2, first, 1
    levels = [(1, first)]
    while level < int(config['adaptive']['max_levels']):
        level += 1
        note = 'the adaptive level %d of the grid: the library of every component made fine about the best of the last' % level
        (say.under(note, 'bold') if say is not None else log(note))
        libraries = refined_libraries(previous, config, level, log)
        level_config = copy.deepcopy(config)
        for k, library in enumerate(libraries):
            level_config['components'][k]['library'] = library
        starts = level_config.get('solver', {}).get('mcmc', {})
        if 'start_combinations' in starts:
            del starts['start_combinations']  # a number of combination of the grid before is a template of another in the grid of this level
        following = _fit_once(level_config, adapter, base, core, Path(directory) / 'adaptive' / ('level_%d' % level), log, True, say)
        levels.append((level, following))
        fallen = chi2 - following.fit.best_chi2
        note = 'the adaptive level %d: chi2 %.6g -> %.6g (%+.6g)' % (level, chi2, following.fit.best_chi2, -fallen)
        (say.under(note, 'bold') if say is not None else log('  ' + note))
        if fallen < float(config['adaptive']['min_chi2_gain']):
            log('  the chi2 falls by less than %g: the levels of the grid are at their end at %d'
                % (float(config['adaptive']['min_chi2_gain']), level))
            break
        chi2, previous = following.fit.best_chi2, following
    _corners_of_the_levels(levels, config, Path(directory), log)
    added = _archive_of_the_levels(Path(directory))
    if added:
        (log('  the %d files of the levels are in the provenance of run.resolved.yaml' % len(added)) if say is None
         else say.under('the %d files of the levels are in the provenance of run.resolved.yaml' % len(added), 'dim'))
    return levels[-1][1]


def _archive_of_the_levels(directory):
    """The refined recipes and the libraries of the levels of an adaptive run into the `provenance` of the
    `run.resolved.yaml` of the run, by their content -- of an audit afterwards, what the refinement made, without
    going through the directories of the levels (the SHAs of the libraries of the first fit are there already).
    What was added."""
    import yaml
    directory = Path(directory)
    refined = sorted(set(directory.glob('adaptive/**/recipe*.yaml')) | set(directory.glob('adaptive/**/library_*/*')))
    refined = [path for path in refined if path.is_file()]
    if not refined:
        return []
    resolved = directory / 'run.resolved.yaml'
    if not resolved.is_file():
        return []
    document = yaml.safe_load(resolved.read_text())
    files = document.get('provenance', {}).get('files', {})
    for path in refined:
        files[str(path.relative_to(directory))] = _checksum(path)
    document.setdefault('provenance', {})['files'] = files
    dump({key: value for key, value in document.items() if key != 'provenance'}, resolved, provenance=document['provenance'])
    return refined


def _corners_of_the_levels(levels, config, directory, log):
    """The corners of the levels of an adaptive fit, gathered in the plots of the run: the corner of
    every level (it stands in the plots of the level's own directory) copied here under the name of
    its level, and, of two levels and more, the corner of them all one over the other, every level
    the colour of its line and the finest with the density of it. What is written."""
    import shutil
    from . import plotting
    from .adapters.base import without_the_same_values
    plots = directory / 'plots'
    plots.mkdir(parents=True, exist_ok=True)
    fmt = config['outputs']['plot_format']
    groups, names, shown = [], None, None
    colours = ('tab:blue', 'tab:orange', 'tab:red', 'tab:green', 'tab:purple', 'tab:brown')
    for at, (level, outcome) in enumerate(levels):
        for style in ('corner_density', 'corner_grid'):
            source = outcome.directory / 'plots' / ('%s.%s' % (style, fmt))
            if source.is_file():
                shutil.copy(source, plots / ('%s_level_%d.%s' % (style, level, fmt)))
        if names is None:
            shown = without_the_same_values([q for q in outcome.fit.quantities if q.legacy and q.varied])
            names = [q.name for q in shown]
        weight = outcome.fit.solutions.weight
        if weight is not None and len(weight):
            values = np.column_stack([outcome.fit.quantity(name).values for name in names])
            groups.append(('level %d' % level, colours[at % len(colours)], values, weight))
    if len(groups) < 2 or not names:
        return []
    corner = plotting.corner_density_levels(groups, [q.label for q in shown],
                                            title='%s: the posterior of every level of the grid' % config['run']['name'])
    written = plotting.save(corner, plots / 'corner_levels', (fmt,))
    log('  the corners of the levels: %s' % ', '.join(path.name for path in
        [plots / ('%s_level_%d.%s' % (style, level, fmt)) for style in ('corner_density', 'corner_grid') for level, _ in levels]
        + list(written)))
    return written



def run_fit(config, base='.', core=None, log=print, solver=None, say=None):
    """Fit by a configuration (as `michi2.config.validate` gives it). The
    paths in it are taken relative to `base`; `solver` overrides the solver
    of the configuration. Returns a FitOutcome. What is done is said in lines
    through `log`, or in sections through `say` (a report.Terminal)."""
    config = copy.deepcopy(config)
    adapter = get_adapter(config['fit_type'])
    if solver is not None:
        config['solver']['type'] = solver
    directory = _resolved(config['run']['output_dir'] or ('run_' + config['run']['name']), base)
    if config['solver']['type'] == 'legacy':
        return _fit_legacy(config, adapter, base, core, directory, log, say)
    coefficients = config['coefficients']
    if coefficients['mode'] == 'marginal' and coefficients['prior_max'] == 'auto':
        # the prior of the coefficients: so many times the best coefficients of the profile
        if say is None:
            log('The coefficients are to be integrated out with prior_max auto: fitting the profile first.')
        first = copy.deepcopy(config)
        first['coefficients'] = dict(coefficients, mode='profile')
        first['run'] = dict(config['run'], output_dir=str(directory / 'profile'))
        outcome = _fit_once(first, adapter, base, core, directory / 'profile', log, False, say)
        best = outcome.fit.best
        if best < 0:
            raise RuntimeError('the profile fit found nothing: the prior of the coefficients cannot be set')
        tied = assigned(outcome.fit.context.constraints, 'norm')
        coefficients['prior_max'], largest = _prior_max(outcome.fit, tied)
        config['coefficients_auto'] = {'times': PRIOR_MAX_TIMES, 'profile_chi2': float(outcome.fit.solutions.chi2[best])}
        if largest:
            config['coefficients_auto']['from_the_largest_coefficient'] = largest
            for name, value in largest.items():
                said = 'The coefficient of %s is 0 in the best solution of the profile fit: its prior goes to %g, ten times its largest ' \
                      'coefficient over the solutions of that fit.' % (name, PRIOR_MAX_TIMES * value)
                if say is None:
                    log('  ' + said)
                else:
                    say.under(said, 'dim')
    first = _fit_once(config, adapter, base, core, directory, log, True, say)
    if int(config['adaptive']['max_levels']) > 1:
        if config['fit_type'] != 'lvg':
            from .config import ConfigError
            raise ConfigError('adaptive: the fits of the line ladders alone, the refine of the makelib says so for now')
        return adaptive(first, config, base, core, directory, log, say)
    return first


def _fit_legacy(config, adapter, base, core, directory, log, say=None):
    """A fit by the search of michi2 v05 and its Levenberg-Marquardt fit (`michi2-core legacy`): what is prepared for a run of the
    core is given to that instead, the table michi2 v05 wrote and its .info stay in the directory, and the table is read back as
    `postprocess` reads one. The coefficients are at the values of that fit, as michi2 v05 had them."""
    import os
    directory = Path(directory)
    if config['coefficients']['mode'] != 'profile':
        raise ValueError('the search of michi2 v05 fits the coefficients as michi2 v05 did: coefficients.mode marginal goes with the other '
                         'solvers (solver.type)')
    directory.mkdir(parents=True, exist_ok=True)
    preparation = adapter.prepare(config, directory / 'input', base)
    spec, legacy, run = preparation.spec, config['solver']['legacy'], config['run']
    command = ['legacy', '--obs', spec['observation']['file']]
    if spec['observation'].get('redshift') is not None:
        command += ['--redshift', str(spec['observation']['redshift'])]
    for component in spec['components']:
        command += ['--lib', component['library']]
    if spec['observation'].get('filters'):
        command += ['--filter', spec['observation']['filters']]
    for constraint in spec.get('constraints', []):
        command += ['--constraint', constraint]
    threads = run['threads'] or os.cpu_count() or 1
    table = directory / 'fit.out'
    command += ['--out', str(table), '--sampling', str(legacy['sampling']), '--seed', str(run['seed']),
                '--walkers', str(legacy['walkers'] or threads), '--threads', str(threads)]
    core = locate(core)
    if say is not None:
        from . import report
        report.input_said(say, config, preparation.context, adapters_base.resolved(config['observation']['file'], base))
        say.field('Fitting', report.fitting_text(config, preparation.context, threads, legacy=True) + ' ...')
    else:
        log('Running %s legacy (the search of michi2 v05) on the observation, the libraries and the constraints in %s ...'
            % (core.name, directory / 'input'))
    started = time.monotonic()
    output = run_core(command + (['--progress', '0.5'] if say is not None else []), cwd=str(directory), core=core,
                      watch=report.watcher(say) if say is not None else None)
    seconds = time.monotonic() - started
    if say is not None:
        from . import report
        say.progress_end()
    else:
        log('  ' + output.strip().splitlines()[-1] if output.strip() else '')
    fit = adapter.interpret_legacy(table, copy.deepcopy(config), str(table) + '.info', base)
    if say is not None:
        from . import report
        say.under('%s; %s' % (report.duration(seconds), report.best_text(fit)), 'bold')
    files = write_outputs(fit, directory, config, None, log, say)
    read = [str(component.library) for component in fit.context.components] + [preparation.context.observation.get('file')]
    dump(config, directory / 'run.resolved.yaml', provenance=provenance([path for path in read if path], core,
                                                            {'solver': 'legacy: the search of michi2 v05', 'notes': fit.context.notes}))
    return FitOutcome(fit, directory, None, files)


def _prior_max(fit, tied):
    """The upper limit of the flat prior of every coefficient from a fit of the profile (`prior_max: auto`): ten times the coefficient
    of the best solution; None for a tied coefficient. A coefficient that is 0 in the best solution -- the component is not needed
    there -- says nothing of the others: for it ten times the largest coefficient the fit has for the component, that the prior cuts
    no solution. Returns (the limits, {the name of such a component: that largest coefficient})."""
    coefficients = np.asarray(fit.solutions.coefficient, dtype=float)
    limits, largest = [], {}
    for k, component in enumerate(fit.context.components):
        at_best = coefficients[fit.best, k]
        if k in tied:
            limits.append(None)
        elif at_best > 0.0:
            limits.append(float(PRIOR_MAX_TIMES * at_best))
        else:
            anywhere = float(np.nanmax(coefficients[:, k]))
            if not anywhere > 0.0:
                raise RuntimeError('the coefficient of %s is 0 in every solution of the profile fit: the upper limit of its prior cannot '
                                   'be had from the fit (coefficients.prior_max)' % component.name)
            largest[component.name] = anywhere
            limits.append(float(PRIOR_MAX_TIMES * anywhere))
    return limits, largest


def postprocess_legacy(fit_type, fit_out, config=None, base='.', info_path=None, directory=None, log=print):
    """The tables and the plots of the new version from a fit made by michi2
    v05 (its fit.out, with the .info next to it), or from the legacy table
    the core writes. The output goes to `directory`, or to results_<name>
    next to the table."""
    adapter = get_adapter(fit_type)
    fit_out = Path(fit_out)
    fit = adapter.interpret_legacy(fit_out, config, info_path, base)
    directory = Path(directory) if directory else fit_out.parent / ('results_' + fit_out.name.replace('.out', '').replace('.mac', ''))
    directory.mkdir(parents=True, exist_ok=True)
    files = write_outputs(fit, directory, fit.context.config, None, log)
    read = [str(component.library) for component in fit.context.components] + [str(fit_out), fit.context.observation.get('file')]
    dump(fit.context.config, directory / 'run.resolved.yaml',
         provenance=provenance([path for path in read if path], None, {'source': 'a fit table of michi2 v05: %s' % fit_out, 'notes': fit.context.notes}))
    return FitOutcome(fit, directory, None, files)


def combinations_of(config, base='.'):
    """How many combinations of templates a configuration has: what decides
    between enumerating them and sampling."""
    adapter = get_adapter(config['fit_type'])
    preparation = adapter.prepare(config, Path(base) / '.michi2-look', base)
    return adapters_base.combinations(preparation.context.components, preparation.context.constraints)
