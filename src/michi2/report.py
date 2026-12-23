"""What michi2 says on the terminal: in sections, with a few colours when the terminal has them, every note in full with --verbose.

A run says, in this order: what is fitted and how (the title, the mode, the data, the libraries), what happens while the core runs
(the progress, when the core reports it), what was found (chi2 and the quantities), and what was written. The notes a fit collects --
what was done with the points, which bands were fitted through their curves -- are known before the fit begins, and are said
then: the alike together, the long lists folded. `--verbose` says each as it stands in run.resolved.yaml. What was not written is
not said on the terminal (it is in run.resolved.yaml): it makes one ask why.

The words are the same on a terminal, in a file and in a pipe; only the colours and the rewriting of the progress line need a
terminal (`--color always` paints anyway, `never` does not). No third-party module is needed.
"""

import math
import os
import re
import shutil
import sys
import textwrap
import time
from pathlib import Path

import numpy as np

from .core._run import PROGRESS

LABEL = 10  # the width the labels at the left have (Mode, Data, Fitting, Output)
STYLES = {'bold': '1', 'dim': '2', 'red': '31', 'green': '32', 'yellow': '33', 'blue': '34', 'cyan': '36'}
FITS = {'sed': 'SED fit', 'lvg': 'line-ladder fit'}
PAINTED = re.compile('\x1b\\[[0-9;]*m')


def has_colour(stream, color):
    """Whether to paint: said so; else a terminal that is not said to have no colour (NO_COLOR, TERM=dumb)."""
    if color == 'always':
        return True
    if color == 'never':
        return False
    try:
        tty = stream.isatty()
    except (AttributeError, ValueError):
        tty = False
    return bool(tty) and not os.environ.get('NO_COLOR') and os.environ.get('TERM') != 'dumb'


def visible(text):
    """A text without what paints it."""
    return PAINTED.sub('', text)


def thousands(number):
    """A number with a space every three digits from 10 000 on: 5576, 427 680, 1 200 000."""
    number = int(number)
    return '{:,}'.format(number).replace(',', ' ') if number >= 10000 else str(number)


def duration(seconds):
    if not seconds or seconds < 0.0:
        return '0.0 s'
    if seconds < 60.0:
        return '%.1f s' % seconds
    if seconds < 3600.0:
        return '%d min %02d s' % (seconds // 60, seconds % 60)
    return '%d h %02d min' % (seconds // 3600, seconds % 3600 // 60)


def short(path, base=None):
    """A path as it is short: relative to `base` (the working directory) when it is under it, absolute otherwise."""
    base = os.getcwd() if base is None else str(base)
    try:
        said = os.path.relpath(str(path), base)
    except ValueError:  # another drive
        return str(path)
    return str(path) if said.startswith(os.pardir) else said


class Terminal:
    """Where a run says what it does: a line a member of a section, the labels at the left, a progress line that rewrites itself
    on a terminal and is a line now and then elsewhere. Silent, nothing is said (`--quiet`)."""

    def __init__(self, stream=None, color='auto', verbose=False, silent=False, tick=0.5, file_tick=10.0):
        self.stream = sys.stdout if stream is None else stream
        self.verbose = verbose
        self.silent = silent
        self.colour = has_colour(self.stream, color)
        try:
            self.terminal = bool(self.stream.isatty())
        except (AttributeError, ValueError):
            self.terminal = False
        self.width = self._width()
        self.tick, self.file_tick = tick, file_tick  # how often the progress line is written: on a terminal; elsewhere
        self.drawn = False  # whether a progress line is on the stream now, not ended
        self.last = time.monotonic()  # when the progress line was last written (the first one waits its time too)
        self.chi2 = None  # the lowest chi2 so far, when the core says it
        self.said_notes = []  # the notes said before the fit began: those that come later are said with the result
        try:
            '\u2500\u2591\u2022'.encode(self.stream.encoding or 'ascii')
            self.signs = True
        except (UnicodeEncodeError, LookupError):
            self.signs = False  # a stream of ascii: the rule, the bar and the dot are had otherwise

    def _width(self):
        if not self.terminal:
            return 100
        try:
            return max(40, min(120, shutil.get_terminal_size(fallback=(100, 24)).columns))
        except (OSError, ValueError):
            return 100

    def rule(self):
        return self.paint('\u2500' * 64 if self.signs else '-' * 64, 'dim')

    def dot(self):
        return '\u2022' if self.signs else '*'

    def paint(self, text, *styles):
        if not self.colour or not styles:
            return text
        return '\x1b[%sm%s\x1b[0m' % (';'.join(STYLES[style] for style in styles), text)

    def _lines(self, indent, text, hang=None):
        """`text` in lines of the width there is, the following ones indented (`hang`, else as the first) -- cut by what is visible,
        not by what paints."""
        hang = indent if hang is None else hang
        out, line, length = [], ' ' * indent, indent
        for word in text.split(' '):
            if length + len(visible(word)) + 1 > self.width and length > indent:
                out.append(line)
                line, length = ' ' * hang, hang
            line += ('' if line == ' ' * indent else ' ') + word
            length += len(visible(word)) + 1
        out.append(line)
        return out

    def write(self, text=''):
        """A line, after the progress line is ended."""
        if self.silent:
            return
        self.progress_end()
        print(text, file=self.stream, flush=True)

    def field(self, label, text='', *styles):
        """A label at the left (bold) and its text, wrapped under itself; the text is painted with `styles`."""
        if self.silent:
            return
        self.progress_end()
        lines = self._lines(LABEL, text) if text else ['']
        self.stream.write(self.paint(label.ljust(LABEL) if text else label.rstrip(), 'bold') + self.paint(lines[0][LABEL:], *styles) + '\n')
        for line in lines[1:]:
            self.stream.write(self.paint(line, *styles) + '\n')
        self.stream.flush()

    def under(self, text, *styles, hang=None, wrap=True):
        """A line under a field, where its text is; not cut into lines when `wrap` is false (a note as it stands: the terminal
        cuts it itself)."""
        if self.silent:
            return
        self.progress_end()
        for line in (self._lines(LABEL, text, hang) if wrap else [' ' * LABEL + text]):
            self.stream.write(self.paint(line, *styles) + '\n')
        self.stream.flush()

    def bullet(self, text, *styles, wrap=True):
        self.under(self.dot() + ' ' + text, hang=LABEL + 2, *styles, wrap=wrap)

    def pieces(self, label, *parts):
        """A label at the left and a line of pieces, each painted as it is given -- ((a text, its styles), ...) --, not wrapped."""
        if self.silent:
            return
        self.progress_end()
        self.stream.write(self.paint(label.ljust(LABEL), 'bold') + ''.join(self.paint(text, *styles) for text, styles in parts) + '\n')
        self.stream.flush()

    def title(self, version, fit_type, name=None, redshift=None):
        head = FITS.get(fit_type, 'fit')
        detail = '  '.join(str(part) for part in (name, 'z = %g' % redshift if redshift is not None else None) if part)
        self.write(self.paint('michi2 ' + version, 'bold'))
        self.write(self.paint(head + ('  ' + detail if detail else ''), 'bold', 'cyan'))
        self.write(self.rule())

    # -- the progress line --
    def _bar(self, fraction, width=20):
        full = int(round(width * min(max(fraction, 0.0), 1.0)))
        if self.signs:
            return '\u2500' * full + '\u2591' * (width - full)
        return '[' + '#' * full + '.' * (width - full) + ']'

    def progress(self, done, total, seconds, extra='', force=False):
        """The progress: `done` of `total` in `seconds` (of the solver's clock: what is left is worked out from them) -- on a
        terminal one line rewritten at most every `tick` seconds, elsewhere a line at most every `file_tick` seconds; `force`
        writes it whatever time it is."""
        if self.silent or not total:
            return
        said = '%s %5.1f%%  %s / %s   %s' % (self._bar(done / float(total)), 100.0 * done / total, thousands(done), thousands(total), duration(seconds))
        if done and seconds >= 1.0:  # what is left, once there is a second to work it out from (the first report would say a wild guess)
            said += '   %s left' % duration(seconds / done * (total - done))
        self.progress_text(said, extra=extra, force=force)

    def progress_text(self, said, extra='', force=False):
        """A line of progress, `said` (with `extra` after it): on a terminal one line rewritten at most every `tick` seconds, with
        --verbose a line every time; elsewhere a line at most every `file_tick` seconds."""
        if self.silent:
            return
        now = time.monotonic()
        if not force and not self.verbose and now - self.last < (self.tick if self.terminal else self.file_tick):
            return
        self.last = now
        if self.terminal and not self.verbose:
            self.stream.write('\r\x1b[K' + self.paint((said + ('   ' + extra if extra else ''))[:self.width], 'green'))
            self.stream.flush()
            self.drawn = True
        else:
            self.stream.write(self.paint(' ' * LABEL + said + ('   ' + extra if extra else ''), 'green') + '\n')
            self.stream.flush()

    def progress_end(self, text=None):
        """The progress line is over: it leaves the terminal, and `text` (a line said in its place) is written."""
        if self.drawn:
            self.stream.write('\r\x1b[K')
            self.stream.flush()
            self.drawn = False
        if text is not None and not self.silent:
            print(text, file=self.stream, flush=True)


# ---------------------------------------------------------------------------
# The sections: the mode, the data (from the notes), the libraries, the result, what was written
# ---------------------------------------------------------------------------
def mode_text(config, total=None, threads=None):
    """What the `Mode` line says of a configuration."""
    solver = config['solver']
    kind = solver['type']
    if kind == 'enumerate':
        text = 'every combination fitted exactly'
    elif kind == 'auto':
        text = ('every combination fitted exactly when that costs less than %g s, otherwise Markov chains: '
                'a sampling of the combinations, not every one of them fitted' % solver['budget_seconds'])
    elif kind == 'mcmc':
        mcmc = solver['mcmc']
        text = ('Markov chains: %d chains of %s steps each, %s of burn-in; a sampling of the combinations, '
                'not every one of them fitted' % (mcmc['chains'], thousands(mcmc['burn_in'] + mcmc['draws']), thousands(mcmc['burn_in'])))
    elif kind == 'nested':
        nested = solver['nested']
        text = 'nested sampling: %d live points, %d run%s; the evidence%s' % (
            nested['live_points'], nested['runs'], 's' if nested['runs'] > 1 else '', ' with its error' if solver['evidence'] else '')
    elif kind == 'legacy':
        sampling = solver['legacy']['sampling']
        trials = '%.0f%% of the combinations' % (100.0 * sampling) if sampling < 1 else '%s trials' % thousands(sampling)
        walkers = solver['legacy']['walkers'] or threads
        text = 'the search of michi2 v05: %s, %s, seed %d' % (
            trials, '1 walker' if walkers == 1 else '%s walkers' % walkers if walkers else 'as many walkers as threads', config['run']['seed'])
    else:
        text = kind
    if kind != 'legacy':
        text += '; the coefficients ' + ('integrated out over a flat prior' if config['coefficients']['mode'] == 'marginal' else 'at their best values')
    return text


def fitting_text(config, context, threads=None, legacy=False):
    """What the `Fitting` line says before the core runs: how much there is to do, on how many threads."""
    solver = config['solver']
    kind = 'legacy' if legacy else solver['type']
    if threads is None:
        threads = config['run']['threads'] or os.cpu_count() or 1
    on = ' on %s thread%s' % (threads, 's' if threads != 1 else '')
    if kind in ('enumerate', 'auto'):
        from .adapters.base import combinations
        return '%s combinations%s' % (thousands(combinations(context.components, context.constraints)), on)
    if kind == 'mcmc':
        mcmc = solver['mcmc']
        return '%d chains of %s steps each%s' % (mcmc['chains'], thousands(mcmc['burn_in'] + mcmc['draws']), on)
    if kind == 'nested':
        nested = solver['nested']
        return 'nested sampling, %d run%s of %d live points%s' % (nested['runs'], 's' if nested['runs'] > 1 else '', nested['live_points'], on)
    if kind == 'legacy':
        sampling = solver['legacy']['sampling']
        trials = '%s trials' % thousands(sampling) if sampling >= 1 else '%.0f%% of the combinations' % (100.0 * sampling)
        walkers = solver['legacy']['walkers'] or threads
        return 'the search of michi2 v05: %s, %s' % (trials, '1 walker, as michi2 v05 on one thread' if walkers == 1 else '%s walkers%s' % (walkers, on))
    return kind + on


def chains_text(diagnostics, total=None):
    """What is wrong with chains that did not converge -- from the diagnostics of the core --, and what to do about it; '' when they
    converged (or there were no chains). Said on the terminal, for the table of a fit whose chains did not converge is not the
    posterior (the trial of 2026-12-15: 4 chains of 12 000 steps, ended in different clusters, and not a word of it)."""
    if diagnostics.get('solver', 'mcmc') != 'mcmc' or diagnostics.get('converged', True):
        return ''
    said = []
    if diagnostics.get('split'):
        said.append('the chains end in different clusters of solutions')
    wanted, least = diagnostics.get('rhat_max', 1.01), diagnostics.get('ess_min', 100.0)
    hats = [(entry['what']['rhat'], entry['component']) for entry in diagnostics.get('index', [])]
    if 'chi2' in diagnostics:
        hats.append((diagnostics['chi2']['rhat'], 'chi2'))
    large = [hat for hat in hats if hat[0] > wanted]
    if large:
        said.append('the largest R-hat is %.3f, of %s (%g at most wanted)' % (max(large)[0], max(large)[1], wanted))
    small = [(entry['what']['ess'], entry['component']) for entry in diagnostics.get('index', []) if entry['what']['ess'] < least]
    if small:
        said.append('the smallest effective sample size is %.0f, of %s (%g at least wanted)' % (min(small)[0], min(small)[1], least))
    text = 'the chains have not converged' + (': ' + '; '.join(said) if said else '') + '.'
    return text + (' Make them longer (solver.mcmc.draws) or start more of them (solver.mcmc.chains)%s' % (
        ', or fit every combination exactly: --solver enumerate, %s combinations here.' % thousands(total) if total else '.'))


def best_text(fit, run=None):
    """The best solution of a fit in a line: its chi2, and the template it takes from each library. With no solution
    in the samples, what the core still found of the best is said instead, and why the samples are empty -- of an
    enumeration over a space too wide to keep the chi2 of, nothing would be said of it otherwise (the best fit is in
    bestfit.json, yet the tables come out empty and not a word of why)."""
    if fit.best < 0:
        best = (run.bestfit if run is not None else None) or {}
        chi2 = best.get('chi2')
        if chi2 is None or not np.isfinite(chi2):
            return 'no solution was fitted'
        at = ' '.join(str(int(component.get('index', -1))) for component in best.get('components', []))
        said = 'the best chi2 %.6g at templates %s' % (chi2, at)
        drawn = (run.samples_head or {}).get('count', 1) if run is not None else 1
        if drawn == 0:
            total = (run.diagnostics or {}).get('combinations') if run is not None else None
            if total:
                return '%s; but no posterior was drawn: the space of %s combinations is over what the enumeration keeps ' \
                       'the chi2 of (two GiB of them, 536 870 912 at most), so the tables come out empty -- fit a narrower space' \
                       % (said, thousands(total))
            return '%s; but its samples are empty' % said
        return said
    at = ' '.join(str(int(index)) for index in fit.solutions.index[fit.best])
    return 'the best chi2 %.6g at templates %s' % (fit.best_chi2, at)


def input_said(say, config, context, source=None):
    """Before the fit begins: the mode, the data (the notes of the preparation), the libraries. `source`: the observation file as
    it was given (a SED fit prepares it into another file, which is not what was given)."""
    from .adapters.base import combinations
    total = combinations(context.components, context.constraints)
    threads = config['run']['threads'] or os.cpu_count() or 1
    say.field('Mode', mode_text(config, total, threads))
    observation = context.observation or {}
    where = short(source or observation.get('file')) if (source or observation.get('file')) else 'the observation'
    if observation.get('table') is not None:
        say.field('Data', '%s: %d points fitted' % (where, len(observation['table'])))
    elif context.fit_type == 'lvg' and observation.get('file'):
        from .adapters.lvg import read_observation
        lines = read_observation(source or observation['file'])
        say.field('Data', '%s: %d lines fitted' % (where, len(lines[0])))
    else:
        say.field('Data', where)
    for style, text, standing in said_notes(say, context.notes):
        say.bullet(text, *style, wrap=not standing[0])
    say.said_notes = list(context.notes)
    say.field('Libraries')
    names = [component.name for component in context.components]
    width = max([len(name) for name in names] or [0]) + 1
    for component in context.components:
        say.under('%-*s  %s  (%s templates)' % (width, component.name, component.library.name, thousands(component.info.ntpl)))
    said = '%s combinations of templates' % thousands(total)
    if context.constraints:
        said += ', %d constraint%s' % (len(context.constraints), 's' if len(context.constraints) > 1 else '')
    say.under(said, 'bold')


def said_notes(say, notes):
    """How notes are said under a field: every one in full with --verbose; else folded, the alike together, and a note as it stands
    -- [(its style, its text, (whether it stands as it is))]."""
    if say.verbose:
        return [(('dim',), 'note: ' + note, (True,)) for note in notes]
    # (fold gives a style as a word where there is one, and () where there is none: a tuple of styles either way)
    return [(((style,) if isinstance(style, str) else ()) or (('dim',) if standing else ()), text, (standing,)) for style, text, standing in fold(notes)]


def result_said(say, fit, notes=False):
    """What was found: the chi2, every quantity with its intervals, the evidence -- what `cli._summary` says, in the sections --
    and the notes that came with it (those not said before the fit began; all of them with `notes`, for a fit read back from a
    table, which has no section before its result)."""
    import numpy as np
    from . import postprocess
    solutions = fit.solutions
    if not len(solutions):
        say.write('No solution was fitted.')
        return
    say.rule()
    rows = 'combinations, every one there is' if solutions.complete else 'draws' if solutions.equal_weights else 'solutions'
    points, components = _points_of(fit), len(fit.context.components)
    reduced = fit.best_chi2 / (points - components) if points > components else float('nan')
    said = '; %s %s%s.' % (thousands(len(solutions)), rows, ' from the fit of michi2 v05' if solutions.source == 'legacy' else '')
    say.pieces('Result', ('chi2 = %.6g' % fit.best_chi2, ('bold',)), (said, ()))
    if points:
        say.under('chi2_r = %.4g: the chi2 over %d point%s less %d component%s' % (
            reduced, points, 's' if points != 1 else '', components, 's' if components != 1 else ''))
    weights = None if solutions.weight is None or not np.isfinite(solutions.weight).any() else solutions.weight
    say.under('%-16s %12s %18s %18s' % ('quantity', 'best', 'chi2+1 [-, +]', '16 to 84 per cent'), 'bold')
    for quantity in fit.quantities:
        low, high = postprocess.dchi2_interval(quantity.values, solutions.chi2, 1.0)
        best = quantity.values[fit.best]
        interval = '%.4g, %.4g' % (low - best, high - best) if np.isfinite(low) and np.isfinite(best) else '-'
        spread = postprocess.posterior_interval(quantity.values, weights) if weights is not None else None
        middle = '%.4g, %.4g' % (spread['p16'], spread['p84']) if spread and not np.isnan(spread['p16']) else '-'
        say.under('%-16s %12s %18s %18s%s' % (quantity.name, '%.4g' % best, interval, middle, '   (log10)' if quantity.log else ''))
    if fit.log_z is not None:
        say.under('log evidence = %.4f%s (%s)' % (fit.log_z, ' +/- %.4f' % fit.log_z_error if fit.log_z_error is not None else '', fit.solver), 'bold')
    fresh = list(fit.context.notes) if notes else [note for note in fit.context.notes if note not in say.said_notes]
    said = said_notes(say, fresh)
    if said:
        say.field('Notes')
        for style, text, standing in said:
            say.bullet(text, *style, wrap=not standing[0])
    say.said_notes = list(fit.context.notes)


def _points_of(fit):
    """How many points (a SED fit) or lines (a fit of line ladders) were fitted."""
    observation = fit.context.observation or {}
    if observation.get('table') is not None:
        return len(observation['table'])
    lines = observation.get('lines')
    return len(lines[0]) if lines else 0


def written_said(say, directory, files):
    """What was written: the directory, its folders and what is in them."""
    directory = Path(directory)
    say.field('Output', short(directory), 'bold')
    groups = {}
    for name, paths in (files.get('tables') or {}).items():
        forms = sorted({Path(path).suffix.lstrip('.') for path in paths})
        shown = '%s (%s)' % (name, ', '.join('ascii' if form == 'txt' else form for form in forms))
        groups.setdefault('tables/', []).append('best_fit_sed.csv' if name == 'best_fit_sed' else shown)
    old = files.get('old_tables') or []
    counts = {}
    for path in old:
        key = 'best-fit_param_*' if Path(path).name.startswith('best-fit_param') else 'chi-square_table_*'
        counts[key] = counts.get(key, 0) + 1
    for key, count in sorted(counts.items()):
        groups.setdefault('tables/', []).append('%s (%d files, the names of michi2 v05)' % (key, count))
    if files.get('plots'):
        groups['plots/'] = [Path(path).name for path in files['plots']]
    for folder in ('tables/', 'plots/'):
        if groups.get(folder):
            say.under('%s   %s' % (folder, ', '.join(groups[folder])))
    others = sorted(entry.name + ('/' if entry.is_dir() else '') for entry in directory.iterdir()
                    if entry.name not in ('tables', 'plots') and not entry.name.startswith('.')) if directory.is_dir() else []
    if others:
        say.under('also      %s' % ', '.join(others), 'dim')


# ---------------------------------------------------------------------------
# What the core says of its progress
# ---------------------------------------------------------------------------
UNITS = {'enumerate': 'combinations', 'mcmc': 'steps', 'legacy': 'trials'}


def watcher(say):
    """For `core.run(watch=…)`: what the core says of its progress (a line of core/include/michi2/progress.hpp), drawn by `say`."""
    def watch(line):
        words = line.split()
        if len(words) < 5 or ' '.join(words[:2]) != PROGRESS.strip():
            return
        kind, said = words[2], words[4:]
        best = ''
        if said and said[-1].startswith('best='):
            at = said.pop()[5:].replace(',', ' ')
            best = 'best so far: chi2 %.6g at %s' % (float(said.pop()[10:]), at) if said[-1].startswith('best_chi2=') else ''
        if said and said[0].startswith('iteration='):  # nested sampling: no end to count towards
            had = dict(word.split('=', 1) for word in said)
            # what the live points could still add to the evidence, as a share of it: nothing said of it while that is all there is
            # (the evidence of the run is -infinity at the start, and the share without a bound)
            left = float(had['left'])
            to_add = '   at most %.2f%% to add' % (100.0 * math.exp(left)) if -40.0 < left <= 0.0 else ''
            said = 'iteration %s   log Z = %s%s   %s evaluations' % (thousands(had['iteration']), had['logz'], to_add, thousands(had['evaluations']))
            say.progress_text(said, extra=best)
        elif len(said) >= 2:
            done, total = float(said[0]), float(said[1])
            say.progress(done, total, float(words[3]), extra=('(%s)' % UNITS[kind] if kind in UNITS else '') + ('  ' + best if best else ''))
    return watch


# ---------------------------------------------------------------------------
# The notes, the alike together and the long lists folded
# ---------------------------------------------------------------------------
POINT = re.compile(r'^(\d+) points? at ([\d.e+-]+) um averaged$')
LEFT = re.compile(r'^(\d+) points? under ([\d.]+) sigma left out in the (\w+)$')
UPPER = re.compile(r'^(\d+) upper limits? fitted as the flux \+ (\d) errors? in the (\w+)$')
NOERROR = re.compile(r'^(\d+) points? with no error given a third of the flux$')
SHARP = re.compile(r'^(\d+) points? of a signal-to-noise over ([\d.]+) given the error flux / ([\d.]+)$')
CURVE = re.compile(r'^(\d+) of (\d+) points fitted through the filter curve of their band \(([^)]*)\); the others as delta functions at their wavelength\.$')
REPEATED = re.compile(r'^The curve (.+) prints (\d+) of its wavelengths more than once: one row of each, the mean of their transmissions\.$')
NOCURVE = re.compile(r'^No curve of the band (.+) in (.+) that runs over the wavelength of its point: fitted at the tabulated wavelength\.$')
DELTA = re.compile(r'^Fitted at the tabulated wavelength, as a delta function: (.+)\.$')
UNLISTED = re.compile(r'^the band (.+), whose names are not in the list of the curves$')
NOBAND = re.compile(r'^(\d+) points that have no band$')
NOWHERE = re.compile(r'^No directory of filter curves was found .+: every point is a delta function at its wavelength\.$')
LAGN = re.compile(r'^L_AGN (as michi2 v05 computed it|by the Lbol of the own template of each solution)')
WEIGHTS = re.compile(r'^The weights are exp\(-chi2 / 2\) over the solutions of the table: the posterior over the templates with the coefficients '
                     r'at their best values\.(?: The table has ([\d,]+) of the ([\d,]+) combinations of the libraries \([^)]*\); what is not in it counts for nothing\.)?$')


def fold(notes):
    """The notes as the terminal says them: [(a style or (), the text, whether it is a note as it stands)] -- the alike together,
    a long list folded to its first names. A note of no form known here is said as it is, not cut into lines. What was not
    written (tables.LEFT_OUT) is not said."""
    from .tables import LEFT_OUT_START
    data, other, standing = [], [], []  # of the points; the rest; notes as they stand, in their order
    averaged, left, upper, noerror, sharp = [], [], [], 0, []
    curve, repeated, nocurve = None, [0, 0], []
    unlisted, noband = [], []
    for note in notes:
        if note.startswith(LEFT_OUT_START):
            continue
        found = POINT.match(note)
        if found:
            averaged.append((float(found.group(2)), int(found.group(1))))
            continue
        found = LEFT.match(note)
        if found:
            left.append('%s under %s sigma left out in the %s' % found.groups())
            continue
        found = UPPER.match(note)
        if found:
            count, errors, where = int(found.group(1)), found.group(2), found.group(3)
            left.append('%d upper limit%s in the %s: the flux + %s error%s' % (count, 's' if count > 1 else '', where, errors, 's' if errors != '1' else ''))
            continue
        found = NOERROR.match(note)
        if found:
            noerror += int(found.group(1))
            continue
        found = SHARP.match(note)
        if found:
            sharp.append('%s of a signal-to-noise over %s: the error set to the flux / %s' % found.groups())
            continue
        found = CURVE.match(note)
        if found:
            curve = (int(found.group(1)), int(found.group(2)))
            continue
        found = REPEATED.match(note)
        if found:
            repeated[0] += 1
            repeated[1] += int(found.group(2))
            continue
        found = NOCURVE.match(note)
        if found:
            nocurve += [band.strip() for band in found.group(1).split(',')]
            continue
        found = DELTA.match(note)
        if found:
            for part in found.group(1).split('; '):
                bands, none = UNLISTED.match(part), NOBAND.match(part)
                if bands:
                    unlisted += [band.strip() for band in bands.group(1).split(', ')]
                elif none:
                    noband.append(int(none.group(1)))
                else:
                    standing.append(note)
            continue
        if NOWHERE.match(note):
            other.append(('yellow', 'no directory of filter curves was found: every point at its wavelength'))
            continue
        found = LAGN.match(note)
        if found:
            other.append(('dim', 'L_AGN ' + found.group(1)))
            continue
        found = WEIGHTS.match(note)
        if found:
            other.append(('dim', 'the posterior is over the solutions of the table, the coefficients at their best values' + (
                '' if found.group(1) is None else ' (%s of the %s combinations of the libraries)' % (found.group(1), found.group(2)))))
            continue
        standing.append(note)
    if averaged:
        waves = sorted({wave for wave, _ in averaged})
        counts = sorted({count for _, count in averaged})
        said = '(%s um)' % ', '.join('%g' % wave for wave in waves) if len(waves) <= 6 else '(%s um, and %d more)' % (
            ', '.join('%g' % wave for wave in waves[:4]), len(waves) - 4)
        data.append(((), '%d wavelength%s measured %s times: averaged into one point %s' % (
            len(waves), 's' if len(waves) > 1 else '', counts[0] if len(counts) == 1 else '%s to %s' % (counts[0], counts[-1]), said)))
    data += [((), text) for text in left]
    if noerror:
        data.append(((), '%d with no error: the error is a third of the flux' % noerror))
    data += [((), text) for text in sharp]
    if curve:
        data.append(('blue', 'through the filter curve of their band: %d of %d points; the other %d at their wavelength' % (curve[0], curve[1], curve[1] - curve[0])))
    if unlisted:
        data.append(('dim', 'no curve for %d bands: %s' % (len(set(unlisted)), _listed(unlisted))))
    if sum(noband):
        data.append(('dim', '%s points that have no band' % sum(noband)))
    if nocurve:
        data.append(('dim', 'the curve of %d bands does not reach the wavelength of their point: %s' % (len(set(nocurve)), _listed(nocurve))))
    if repeated[0]:
        data.append(('dim', '%d curve%s print%s %d wavelengths more than once: one row of each' % (
            repeated[0], 's' if repeated[0] > 1 else '', '' if repeated[0] > 1 else 's', repeated[1])))
    # the notes that stand as they are, where the first of them came among the others
    lines = [(style, text, False) for style, text in data + other]
    lines += [(('yellow' if note.startswith(('The model of the core', 'No redshift')) else ()), note, True) for note in standing]
    return lines


def _listed(names, most=6):
    names = sorted(set(names))
    if len(names) <= most:
        return ', '.join(names)
    return '%s, ... %d more' % (', '.join(names[:most - 1]), len(names) - most + 1)
