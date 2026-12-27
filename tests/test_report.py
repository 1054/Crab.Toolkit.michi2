"""What michi2 says on the terminal (src/michi2/report.py), asked for on the trial of 2026-12-15: in sections -- the mode, the data,
the libraries before the fit; the result; what was written --, the notes folded and said before the fit begins (every one in full
with --verbose), colours only where there is a terminal (or --color always), a progress line that rewrites itself on a terminal and
is a line now and then elsewhere."""

import io
import time

import pytest

import yaml

import legacy_commands as L
import test_package_batch  # noqa: F401 (its fixtures)
from michi2 import report, tables
from michi2.cli import main
from test_package_sed import AS_V05, a_configuration

needs_libraries = pytest.mark.skipif(not L.sed_libs_available(), reason='the libraries of the Arp220 run are not in this checkout')


class Tty(io.StringIO):
    """A stream that says of itself that it is a terminal."""
    encoding = 'utf-8'

    def isatty(self):
        return True


class Pipe(io.StringIO):
    """A stream with an encoding, as the ones of a process have (StringIO alone has none writable)."""
    encoding = 'utf-8'


NOTES = [
    '2 points at 22.14 um averaged', '2 points at 71.8 um averaged', '3 points at 167 um averaged',
    '1 points under 3 sigma left out in the optical', '1 upper limit fitted as the flux + 1 error in the infrared',
    '2 upper limits fitted as the flux + 2 errors in the millimeter', '2 points with no error given a third of the flux',
    '72 points of a signal-to-noise over 10 given the error flux / 10',
    '25 of 88 points fitted through the filter curve of their band (sed.filters: auto); the others as delta functions at their wavelength.',
    'The curve /a/filter_curve_2MASS_J.dat prints 4 of its wavelengths more than once: one row of each, the mean of their transmissions.',
    'No curve of the band galex_fuv, galex_nuv in /a that runs over the wavelength of its point: fitted at the tabulated wavelength.',
    'Fitted at the tabulated wavelength, as a delta function: the band 1.1ghz(ata), 1.25mm, whose names are not in the list of the curves; '
    '4 points that have no band.',
    'L_AGN as michi2 v05 computed it: the Lbol of the type 2 of the Mullaney library for every type; sed.agn_luminosity: template takes '
    'the Lbol of the own template of each solution (the default of a new fit).',
    'The weights are exp(-chi2 / 2) over the solutions of the table: the posterior over the templates with the coefficients at their '
    'best values. The table has 3,001 of the 427,680 combinations of the libraries (a constraint, or the sampling of michi2 v05); '
    'what is not in it counts for nothing.',
    'No redshift and no distance: the stellar mass, the luminosities and the masses of dust are not computed (observation.redshift, or '
    'observation.distance_mpc).',
    'A note of a form nobody wrote a line for.',
    tables.LEFT_OUT % (40000, 20000),
]


def test_the_notes_folded():
    """The alike together, the long lists to their first names, what was not written not at all, a note of no known form as it is."""
    said = report.fold(NOTES)
    text = [line for _, line, _ in said]
    assert text[:8] == [
        '3 wavelengths measured 2 to 3 times: averaged into one point (22.14, 71.8, 167 um)',
        '1 under 3 sigma left out in the optical',
        '1 upper limit in the infrared: the flux + 1 error',
        '2 upper limits in the millimeter: the flux + 2 errors',
        '2 with no error: the error is a third of the flux',
        '72 of a signal-to-noise over 10: the error set to the flux / 10',
        'through the filter curve of their band: 25 of 88 points; the other 63 at their wavelength',
        'no curve for 2 bands: 1.1ghz(ata), 1.25mm',
    ]
    assert text[8:12] == ['4 points that have no band', 'the curve of 2 bands does not reach the wavelength of their point: galex_fuv, galex_nuv',
                          '1 curve prints 4 wavelengths more than once: one row of each', 'L_AGN as michi2 v05 computed it']
    assert text[12].startswith('the posterior is over the solutions of the table, the coefficients at their best values (3,001 of the 427,680')
    assert text[13].startswith('No redshift and no distance') and text[14] == 'A note of a form nobody wrote a line for.'
    assert not any('not written' in line for line in text)
    assert dict(zip(text, [style for style, _, _ in said]))[text[6]] == 'blue'  # the one about the curves stands out
    assert dict(zip(text, [style for style, _, _ in said]))[text[13]] == 'yellow'  # and what keeps quantities from being computed
    assert [standing for _, _, standing in said] == [False] * 13 + [True, True]  # the two last are notes as they stand
    assert report.fold([]) == []


def test_a_long_list_is_folded_to_its_first_names():
    bands = ['the band %s, whose names are not in the list of the curves' % ', '.join('b%d' % k for k in range(1, 13))]
    said, = [line for style, line, _ in report.fold(['Fitted at the tabulated wavelength, as a delta function: %s.' % ''.join(bands)])]
    assert said == 'no curve for 12 bands: b1, b10, b11, b12, b2, ... 7 more'
    assert report._listed(['c', 'a', 'b']) == 'a, b, c'


def test_numbers_and_durations():
    assert report.thousands(5576) == '5576' and report.thousands(427680) == '427 680' and report.thousands(1200000) == '1 200 000'
    assert report.duration(12.34) == '12.3 s' and report.duration(3725.0) == '1 h 02 min' and report.duration(65.0) == '1 min 05 s' and report.duration(0) == '0.0 s'


def test_no_colours_where_there_is_no_terminal(monkeypatch):
    """A file, a pipe: the same words with nothing that paints; --color always paints; NO_COLOR and --color never do not."""
    monkeypatch.delenv('NO_COLOR', raising=False)
    monkeypatch.setenv('TERM', 'xterm-256color')
    for stream, color, painted in ((Pipe(), 'auto', False), (Pipe(), 'always', True), (Tty(), 'auto', True), (Tty(), 'never', False)):
        say = report.Terminal(stream=stream, color=color)
        say.title('6.0.0.dev0', 'sed', 'Arp220', 0.018126)
        say.field('Mode', 'every combination fitted exactly')
        say.bullet('a point of the data')
        say.under('the best chi2 586.61', 'bold')
        assert ('\x1b[' in stream.getvalue()) is painted, (color, painted, stream.getvalue())
        plain = report.visible(stream.getvalue())
        assert plain.splitlines()[:4] == ['michi2 6.0.0.dev0', 'SED fit  Arp220  z = 0.018126', '\u2500' * 64, 'Mode      every combination fitted exactly']
        assert plain.splitlines()[4] == '          \u2022 a point of the data' and plain.splitlines()[5] == '          the best chi2 586.61'
    import os
    import pytest
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv('NO_COLOR', '1')
        assert not report.has_colour(Tty(), 'auto')
        patch.delenv('NO_COLOR')
        patch.setenv('TERM', 'dumb')
        assert not report.has_colour(Tty(), 'auto')


def test_the_progress_line_rewrites_itself_on_a_terminal_and_is_a_line_elsewhere():
    """On a terminal: one line, begun again, erased at the end. Elsewhere: a line at most every `file_tick` seconds, then."""
    import pytest
    tty = Tty()
    say = report.Terminal(stream=tty, verbose=False)
    assert say.terminal and say.signs
    say.progress(1, 4, 0.5)  # the first one waits its time
    say.progress(1, 4, 0.5, force=True)
    say.progress(2, 4, 15.0)  # too soon: nothing
    say.progress(2, 4, 15.0, force=True)
    assert tty.getvalue().startswith('\r\x1b[K') and tty.getvalue().count('\r\x1b[K') == 2 and '\n' not in tty.getvalue()
    assert say.drawn
    bar = report.visible(tty.getvalue()).split('\r\x1b[K')[2]
    assert bar.startswith(report.Terminal._bar(say, 0.5)) and ' 50.0%  2 / 4   15.0 s   15.0 s left' in bar
    say.progress_end('done in 15.0 s.')
    assert not say.drawn and tty.getvalue().endswith('\r\x1b[Kdone in 15.0 s.\n')
    pipe = Pipe()
    say = report.Terminal(stream=pipe, file_tick=0.0)
    say.progress(1, 4, 10.0)
    say.progress(2, 4, 15.0, extra='8 processes')
    say.progress_end()
    lines = pipe.getvalue().splitlines()
    assert len(lines) == 2 and lines[1].startswith(' ' * 10 + report.Terminal._bar(say, 0.5)) and lines[1].endswith('   8 processes')
    say = report.Terminal(stream=io.StringIO(), silent=True)
    say.progress(1, 4, 10.0, force=True)
    say.field('Mode', 'nothing is said')
    assert say.stream.getvalue() == ''


def test_a_line_is_cut_at_the_width_and_what_paints_is_not_counted(tmp_path):
    say = report.Terminal(stream=io.StringIO(), color='always')
    say.width = 40
    say.bullet(' '.join(['word'] * 12))
    lines = say.stream.getvalue().splitlines()
    assert all(len(report.visible(line)) <= 40 for line in lines) and len(lines) == 3
    assert all(report.visible(line).startswith(' ' * 12) for line in lines[1:])


def test_what_a_fit_says_in_its_sections(tmp_path, lvg_dir, capsys):
    """`michi2 fit`: the mode, the data and the libraries before the fit; what it took and the best solution; the result; what was
    written; then where. --verbose says every note in full."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    capsys.readouterr()
    assert main(['fit', str(path), '--solver', 'enumerate', '--no-plots', '--color', 'never']) == 0
    lines = capsys.readouterr().out.splitlines()
    assert [line.split()[0] for line in lines if line[:1] not in (' ', '\u2500') and line.strip()] == [
        'michi2', 'line-ladder', 'Mode', 'Data', 'Libraries', 'Fitting', 'Result', 'Output', 'Done:']
    assert lines[0] == 'michi2 ' + __import__('michi2').__version__ and lines[1] == 'line-ladder fit  z = 0'
    at = {line.split()[0]: k for k, line in enumerate(lines)}
    assert 'every combination fitted exactly; the coefficients at their best values' in lines[at['Mode']]
    said = ' '.join(line.strip() for line in lines[at['Data']:at['Libraries']])  # (the path is cut into lines, and where depends on
    # how long it is: the runner of ubuntu has a shorter temporary path than the one of macOS)
    assert 'lines.txt' in said and '4 lines fitted' in said
    assert 'lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg  (5576 templates)' in lines[at['Libraries'] + 1]
    assert lines[at['Libraries'] + 2].strip() == '5576 combinations of templates'
    assert lines[at['Fitting']].endswith('5576 combinations on %d thread%s ...' % (__import__('os').cpu_count(), 's' if __import__('os').cpu_count() != 1 else ''))
    assert 'the best chi2 52.3793 at templates 3620' in lines[at['Fitting'] + 1]
    assert lines[at['Result']] == 'Result    chi2 = 52.3793; 5576 combinations, every one there is.'
    assert lines[at['Result'] + 1] == '          chi2_r = 17.46: the chi2 over 4 points less 1 component'  # 52.3793 over 4 - 1
    assert lines[at['Output']].startswith('Output    ') and lines[-1].startswith('Done: ')
    said = ' '.join(line.strip() for line in lines[at['Output']:])  # (a long list is cut into lines)
    assert 'parameters (csv, fits)' in said and 'run.resolved.yaml' in said
    assert not any(line.startswith('Note:') for line in lines)
    capsys.readouterr()
    assert main(['sed', 'fit', str(path)]) == 1  # a configuration of line ladders is not a SED fit: nothing of a fit is said
    out = capsys.readouterr().out
    assert 'Fitting' not in out


def test_what_the_core_says_of_its_progress():
    """The lines of the core (core/include/michi2/progress.hpp) as the progress: how far, the time left worked out from the core's
    own clock once a second has gone, the best met so far; nested sampling by its iterations."""
    pipe = Pipe()
    say = report.Terminal(stream=pipe, file_tick=0.0)
    watch = report.watcher(say)
    for line in ['michi2-core progress enumerate 1.612 248000 427680 best_chi2=586.6098296 best=8,0,22,22,2',
                 'michi2-core progress mcmc 0.3 256 248000',
                 'michi2-core progress nested 4.012 iteration=2310 logz=-34.2318 left=-2.1 evaluations=6400 best_chi2=52.3793 best=3620',
                 'michi2-core progress nested 0.001 iteration=1 logz=-inf left=inf evaluations=2000',
                 'michi2-core run: enumerate on 12 thread(s), 1.1 s; written to /a/core']:
        watch(line)
    lines = pipe.getvalue().splitlines()
    assert len(lines) == 4  # the last line is not of the progress
    assert report.visible(lines[0]).endswith('58.0%  248 000 / 427 680   1.6 s   1.2 s left   (combinations)  best so far: chi2 586.61 at 8 0 22 22 2')
    assert report.visible(lines[0]).startswith(' ' * 10 + '\u2500' * 12 + '\u2591' * 8)
    assert report.visible(lines[1]).endswith('0.1%  256 / 248 000   0.3 s   (steps)')  # no second to work the time left from: none said
    assert 'iteration 2310   log Z = -34.2318   at most 12.25% to add   6400 evaluations   best so far: chi2 52.3793 at 3620' in lines[2]
    assert 'iteration 1   log Z = -inf   2000 evaluations' in lines[3] and 'to add' not in lines[3]  # at the start all of it is to add


def test_the_core_is_read_while_it_runs(lvg_dir):
    """`core.run` with a `watch`: stdout as without, the lines of stderr given to it as they come; a failure told as without."""
    import pytest
    from michi2.core import CoreError
    from michi2.core import run as run_core
    seen = []
    about = ['info', '--lib', str(lvg_dir / 'lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg')]
    plain, watched = run_core(about), run_core(about, watch=seen.append)
    assert 'templates' in plain and 'templates' in watched and seen == []  # (it says how long the reading took: not compared)
    assert [line for line in plain.splitlines() if 'read in' not in line] == [line for line in watched.splitlines() if 'read in' not in line]
    with pytest.raises(CoreError) as failed:
        run_core(['legacy'], watch=seen.append)  # nothing given: its usage, on stderr
    assert 'Usage' in str(failed.value) and failed.value.code == 2 and not seen


def test_a_fit_shows_the_progress_of_the_core(tmp_path, lvg_dir, capsys):
    """`michi2 fit --verbose`: a line of the core's progress is on the terminal between Fitting and the result."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    capsys.readouterr()
    assert main(['fit', str(path), '--solver', 'enumerate', '--no-plots', '--verbose']) == 0
    lines = capsys.readouterr().out.splitlines()
    first = next(k for k, line in enumerate(lines) if line.startswith('Fitting'))
    last = next(k for k, line in enumerate(lines) if line.startswith('Result'))
    between = lines[first + 1:last]
    assert any('/ 5576' in line and '(combinations)' in line for line in between)  # the core says at least once
    assert all(report.visible(line).startswith(' ' * 10) for line in between)
    assert 'the best chi2 52.3793 at templates 3620' in between[-1]  # (how long it took is not for the test to say)


@needs_libraries
def test_the_sections_painted_as_on_a_terminal(sed_dir, capsys):
    """With the colours on, as on a terminal (--color always): the style of every note reaches the painter as styles. The trial of
    2026-12-15 stopped at `KeyError: ()` right after the Data line -- a fit on a terminal was the one case no test had made (the
    others run through a pipe, where nothing is painted)."""
    a_configuration(sed_dir, sed=AS_V05, run={'output_dir': 'run'}, outputs={'tables': ['csv'], 'old_tables': False, 'plots': False},
                    solver={'type': 'enumerate'})
    capsys.readouterr()  # (the configuration written above said so)
    assert main(['sed', 'fit', str(sed_dir / 'michi2.yaml'), '--color', 'always']) == 0
    out = capsys.readouterr().out
    assert '\x1b[1;36m' in out and '\x1b[1m' in out and '\x1b[2m' in out  # the title, the labels, what is dim (the notes of these points)
    plain = report.visible(out)
    assert plain.splitlines()[1] == 'SED fit  z = 0.018126' and '88 points fitted' in plain  # (the configuration names no source)
    assert any(line.startswith('Result    chi2 = ') for line in plain.splitlines()) and any(line.startswith('Output    ') for line in plain.splitlines())


def test_chains_that_did_not_converge_are_said_to_be():
    """What is wrong with the chains, from the diagnostics of the core, and what to do; nothing when they converged, or when there
    were no chains (the trial of 2026-12-15: chains ended in different clusters, and the table looked like any other)."""
    had = {'solver': 'mcmc', 'converged': False, 'split': True, 'rhat_max': 1.01, 'ess_min': 100.0, 'chi2': {'rhat': 1.006, 'ess': 1062.7},
           'index': [{'component': 'stellar', 'what': {'rhat': 1.0100083, 'ess': 739.3}},
                     {'component': 'cold_dust', 'what': {'rhat': 1.0171, 'ess': 128.4}},
                     {'component': 'radio', 'what': {'rhat': 1.00136, 'ess': 2243.5}}]}
    assert report.chains_text(had, 332640) == (
        'the chains have not converged: the chains end in different clusters of solutions; the largest R-hat is 1.017, of cold_dust '
        '(1.01 at most wanted). Make them longer (solver.mcmc.draws) or start more of them (solver.mcmc.chains), or fit every combination '
        'exactly: --solver enumerate, 332 640 combinations here.')
    few = {'solver': 'mcmc', 'converged': False, 'split': False, 'rhat_max': 1.01, 'ess_min': 100.0,
           'index': [{'component': 'cloud', 'what': {'rhat': 1.2, 'ess': 7.9}}]}
    assert report.chains_text(few) == ('the chains have not converged: the largest R-hat is 1.200, of cloud (1.01 at most wanted); the smallest '
                                       'effective sample size is 8, of cloud (100 at least wanted). Make them longer (solver.mcmc.draws) or '
                                       'start more of them (solver.mcmc.chains).')
    assert report.chains_text({'solver': 'mcmc', 'converged': True}) == '' and report.chains_text({'solver': 'enumerate', 'converged': False}) == ''


def test_a_fit_by_chains_says_whether_they_converged(tmp_path, lvg_dir, capsys):
    """`michi2 fit --solver mcmc`: the chains did not converge -- said in yellow after the fitting, with what to do; converged, nothing
    is said. (Which it is comes from what the core recorded, not from here: a number may differ by a last bit between platforms.)
    The sampling is few draws, that the fits take seconds instead of the minutes the defaults take: forty draws do not converge however
    long the chains are made; of a fit that may pass, the fit says what the core recorded, whichever way it went -- the words of both
    branches are of `chains_text` alone, one test above this."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    capsys.readouterr()
    few = ['--set', 'solver.mcmc.chains=2', '--set', 'solver.mcmc.draws=40', '--set', 'solver.mcmc.burn_in=10']
    assert main(['fit', str(path), '--solver', 'mcmc', '--no-plots', '--color', 'always', '--set', 'outputs.old_tables=false'] + few) == 0
    out = capsys.readouterr().out
    import json
    converged = json.loads((tmp_path / 'lvg' / 'output' / 'core' / 'diagnostics.json').read_text())['converged']
    assert not converged, 'forty draws of two chains do not converge, extended or not'
    lines = report.visible(out).splitlines()
    before = ' '.join(line.strip() for line in lines[:next(k for k, line in enumerate(lines) if line.startswith('Result'))])  # (it is cut into lines)
    assert 'the chains have not converged' in before and 'the largest R-hat is' in before
    assert '--solver enumerate, 5576 combinations here' in before
    assert '\x1b[33m' in out  # in yellow
    assert main(['fit', str(path), '--solver', 'mcmc', '--no-plots', '--color', 'always', '--set', 'outputs.old_tables=false',
                 '--set', 'solver.mcmc.chains=2', '--set', 'solver.mcmc.draws=300', '--set', 'solver.mcmc.burn_in=30',
                 '--set', 'solver.mcmc.ess_min=1', '--set', 'solver.mcmc.rhat_max=50', '--set', 'solver.mcmc.auto_extend=false']) == 0
    out = capsys.readouterr().out
    converged = json.loads((tmp_path / 'lvg' / 'output' / 'core' / 'diagnostics.json').read_text())['converged']
    lines = report.visible(out).splitlines()
    before = ' '.join(line.strip() for line in lines[:next(k for k, line in enumerate(lines) if line.startswith('Result'))])
    assert ('the chains have not converged' in before) == (not converged), 'the fit says of the chains what the core recorded'
    assert ('\x1b[33m' in out) == (not converged)  # in yellow, or nothing said


def test_a_best_without_samples_is_said_to_be():
    """The best of an enumeration whose space was too wide to keep the chi2 of: the core found it and wrote it in bestfit.json,
    yet the samples are empty and the tables come out empty -- said, instead of a bare no solution (the run of the trial of
    2026-12-23: 305 270 784 combinations of two components, over the 2^27 the enumeration kept, and not a word of it)."""
    from types import SimpleNamespace

    import numpy as np
    from michi2.adapters.base import Solutions

    class A_fit_of_no_samples:
        def __init__(self):
            self.solutions = Solutions(np.array([]), np.empty((0, 2), dtype=int), np.empty((0, 2)), np.empty((0, 2, 1)))

        @property
        def best(self):
            return self.solutions.best

    fit = A_fit_of_no_samples()
    run = SimpleNamespace(bestfit={'chi2': 13.451908566830069, 'components': [{'index': 1470}, {'index': 29273}]},
                          samples_head={'count': 0}, diagnostics={'solver': 'enumerate', 'combinations': 305270784})
    assert report.best_text(fit, run) == ('the best chi2 13.4519 at templates 1470 29273; but no posterior was drawn: the space of '
                                          '305 270 784 combinations is over what the enumeration keeps the chi2 of (two GiB of them, '
                                          '536 870 912 at most), so the tables come out empty -- fit a narrower space')
    little = SimpleNamespace(bestfit={'chi2': 2.0, 'components': [{'index': 0}]}, samples_head={'count': 0}, diagnostics={})
    assert report.best_text(fit, little) == 'the best chi2 2 at templates 0; but its samples are empty'
    assert report.best_text(fit) == 'no solution was fitted'
    assert report.best_text(fit, SimpleNamespace(bestfit={}, samples_head={'count': 0}, diagnostics={})) == 'no solution was fitted'


def test_chains_that_do_not_converge_are_made_longer(tmp_path, lvg_dir, capsys):
    """`solver.mcmc.auto_extend` (the trial of 2026-12-23: the chains of a fit of two components of 282 475 249
    combinations ended in different clusters and the tables came out as if they were the posterior): the chains
    that did not converge are made 4 times longer and are run again, as many times as `solver.mcmc.retries` says,
    a seed of their own each time, said as it is done; `auto_extend: false` leaves them as they are."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    capsys.readouterr()
    assert main(['fit', str(path), '--solver', 'mcmc', '--no-plots', '--color', 'always', '--set', 'outputs.old_tables=false',
                 '--set', 'solver.mcmc.draws=300', '--set', 'solver.mcmc.burn_in=200', '--set', 'solver.mcmc.retries=1']) == 0
    out = capsys.readouterr().out
    import json
    diagnostics = json.loads((tmp_path / 'lvg' / 'output' / 'core' / 'diagnostics.json').read_text())
    spec = json.loads((tmp_path / 'lvg' / 'output' / 'core' / 'spec.json').read_text())
    converged = diagnostics['converged']
    assert ('the chains have not converged' in report.visible(out)) == (not converged)
    if diagnostics.get('solver') == 'mcmc' and not converged:
        assert spec['as_given']['solver']['mcmc']['draws'] == 1200  # the one extension the retries allowed
        assert spec['as_given']['run']['seed'] == 2  # a seed of its own, the one extension on
        assert 'made 4 times longer' in report.visible(out)
        assert 'a sampling' in report.visible(out)  # the Mode line says of the chains what they are
        assert 'not every one of them fitted' in ' '.join(report.visible(out).split())  # said whole, though the terminal folds it


def test_a_fit_of_chains_says_a_sampling_in_its_mode(tmp_path, lvg_dir, capsys):
    """The Mode line of a fit by chains says that it is a sampling of the combinations, not every one of them
    fitted -- of `mcmc` asked for and of `auto` fallen on chains alike (2026-12-23, the chains of the trial said
    nothing of what they were before the yellow of not converging came)."""
    from michi2 import report as the_report
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    config = yaml.safe_load(path.read_text())
    config['solver'] = {'type': 'mcmc', 'budget_seconds': 60.0, 'evidence': False,
                        'enumerate': {}, 'mcmc': {'chains': 4, 'burn_in': 2000, 'draws': 10000, 'thin': 1, 'jump': 0.1,
                                                  'target': 0.3, 'rhat_max': 1.01, 'ess_min': 100.0,
                                                  'auto_extend': True, 'retries': 2},
                        'nested': {}, 'legacy': {}}
    said = the_report.mode_text(config)
    assert 'a sampling of the combinations, not every one of them fitted' in said
    config['solver']['type'] = 'auto'
    assert 'otherwise Markov chains: a sampling of the combinations' in the_report.mode_text(config)
    config['solver']['type'] = 'enumerate'
    assert 'every combination fitted exactly' == the_report.mode_text(config).split(';')[0]


def test_the_chains_start_where_they_are_told(tmp_path, lvg_dir, capsys):
    """`solver.mcmc.start_combinations`: one number of a combination a chain, apart from one another
    (the minima of an enumeration say them) -- the chains start there, and what they started from is
    in the diagnostics (2026-12-23, the chains of the trial could not find the best of a space of
    282 475 249 of them: started apart in the right places, they have no need to find it)."""
    import json
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    capsys.readouterr()
    assert main(['fit', str(path), '--solver', 'mcmc', '--no-plots', '--set', 'outputs.old_tables=false',
                 '--set', 'run.output_dir=output_starts', '--set', 'solver.mcmc.draws=300', '--set', 'solver.mcmc.burn_in=200',
                 '--set', 'solver.mcmc.auto_extend=false', '--set', 'solver.mcmc.start_combinations=[100, 2000, 3000, 4000]']) == 0
    diagnostics = json.loads((tmp_path / 'lvg' / 'output_starts' / 'core' / 'diagnostics.json').read_text())
    assert [chain['start'] for chain in diagnostics['chains']] == [100, 2000, 3000, 4000]
