"""The C++ core: its own tests, run through CTest, and what it computes for the
states that michi2_v05 has on record (the frozen outputs of tests/baseline).
"""

import os
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

import legacy_commands as L
import table_utils as T

def test_cxx_tests(core_build):
    # The tests of the FITS and the HDF5 format print SKIPPED when the core was
    # built without the library they need; in the CI that is a failure.
    import subprocess
    from conftest import missing_format
    result = subprocess.run(['ctest', '--test-dir', str(core_build), '--output-on-failure'], cwd=str(L.REPO), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout)
    assert result.returncode == 0, result.stdout
    for line in result.stdout.splitlines():
        if 'Skipped' in line:
            missing_format('the core was built without a library: ' + line.strip())


def assert_printed_equal(exact, printed, slack=1e-9):
    """v05 prints numbers with 6 significant digits: the exact value must round
    to the printed one, i.e. differ by at most half a unit of its last digit.
    On a rounding boundary the Levenberg-Marquardt value of v05 and the exact
    one may fall on either side: `slack` is a relative allowance for that."""
    exact = np.asarray(exact, dtype=float)
    printed = np.asarray(printed, dtype=float)
    unit = 10.0 ** (np.floor(np.log10(np.abs(printed))) - 5)
    assert np.all(np.abs(exact - printed) <= 0.5 * unit + slack * np.abs(printed)), (
        'a value differs from what v05 printed (max %.6f units)' % np.max(np.abs(exact - printed) / unit))


def header_key(library, key):
    """An integer key of the header of an ASCII library, e.g. NVAR1 or NPAR."""
    with open(library, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if not line.startswith('#'):
                break
            found = re.search(r'\b%s\s*=\s*(\d+)' % key, line)
            if found:
                return int(found.group(1))
    raise ValueError('%s has no %s' % (library, key))


def read_matrix(path):
    """What michi2-core eval wrote with --matrix: the values of the templates at
    the channels (one block per state) and the parameters of the templates."""
    values, params, current = [], [], None
    with open(path) as stream:
        for line in stream:
            if line.startswith('# state'):
                current = []
                values.append(current)
            elif line.startswith('# params'):
                params.append([float(value) for value in line.split()[2:]])
            else:
                current.append([float(value) for value in line.split()])
    return np.array(values), np.array(params)


def read_observation(path):
    """(x, y, yerr) of an observation file: the first three columns of its data rows."""
    rows = []
    with open(path) as stream:
        for line in stream:
            if line.strip() and not line.startswith('#'):
                rows.append([float(value) for value in line.split()[:3]])
    return np.array(rows).T


def evaluate(core_build, tmp_path, libraries, obs, states, redshift=None, constraints=(), solver='nnls', matrix=False,
             filter_list=None):
    """chi2 and coefficients of the core for a list of states: an array with the
    columns (indices..., chi2, a1, a2, ...). With `matrix`: (that array, the
    output of read_matrix)."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    state_file = tmp_path / 'states.txt'
    state_file.write_text(''.join(' '.join(str(index) for index in state) + '\n' for state in states))
    command = [core_build / 'michi2-core', 'eval', '--obs', obs, '--states', state_file,
               '--out', tmp_path / 'eval.out', '--solver', solver]
    for library in libraries:
        command += ['--lib', library]
    for expression in constraints:
        command += ['--constraint', expression]
    if redshift is not None:
        command += ['--redshift', redshift]
    if matrix:
        command += ['--matrix', tmp_path / 'matrix.txt']
    if filter_list is not None:
        command += ['--filter', filter_list]
    L.run(command, tmp_path)
    result = np.array(T.numeric_rows(tmp_path / 'eval.out'))
    return (result, read_matrix(tmp_path / 'matrix.txt')) if matrix else result


def bvls_with_the_tie(values, params, y, sigma, lgltir):
    """A least squares with a >= 0 by scipy, with the fifth coefficient tied to
    the third and fourth as the radio-infrared constraint says: it is folded
    into their columns. `lgltir` are the positions of lgLTIR among the
    parameters of the dust libraries. Returns the five coefficients."""
    from scipy.optimize import lsq_linear
    factor = SED_FACTOR
    d3 = 10 ** params[:, lgltir[0]] * factor
    d4 = 10 ** params[:, lgltir[1]] * factor
    solution = np.empty((len(values), 5))
    for k in range(len(values)):
        design = values[k, :, :4].copy()
        design[:, 2] += d3[k] * values[k, :, 4]
        design[:, 3] += d4[k] * values[k, :, 4]
        weighted = design / sigma[:, None]
        length = np.sqrt(np.sum(weighted ** 2, axis=0))  # columns of unit length: the solver's tolerances do not depend on the units
        fitted = lsq_linear(weighted / length, y / sigma, bounds=(0, np.inf), method='bvls', tol=1e-14, max_iter=1000)
        solution[k, :4] = fitted.x / length
    solution[:, 4] = solution[:, 2] * d3 + solution[:, 3] * d4
    return solution


SED_FACTOR = 40.31970 / 3750 / 10 ** 2.4  # the constant of the radio-infrared constraint


def test_lvg_chi2_of_every_template_matches_v05(core_build, tmp_path, lvg_dir):
    """v05 has fitted every template of the LVG library: 5576 states, one component."""
    indices, coefficients, chi2 = T.fit_out_rows(L.BASELINE / 'lvg_demo' / 'fit.out')
    library = lvg_dir / L.LVG_LIB
    states = [index[0] // header_key(library, 'NVAR1') for index in indices]
    assert len(set(states)) == L.LVG_N_TEMPLATES

    got = evaluate(core_build, tmp_path, [library], lvg_dir / 'lines.txt', [[state] for state in states])

    np.testing.assert_array_equal(got[:, 0], states)
    assert_printed_equal(got[:, 1], chi2)
    assert_printed_equal(got[:, 2], np.array(coefficients)[:, 0], slack=1e-6)  # LM leaves the coefficient at this precision


def test_sed_the_frozen_rows_of_v05(core_build, tmp_path, sed_dir):
    """The Arp220 rows of v05: five components, the two constraints the wrapper
    adds by default, the radio coefficient tied to the dust ones.

    The Levenberg-Marquardt fit of v05 gives what v05 computed. The default
    solver is the constrained least squares itself: the same where no
    coefficient stands at 0, and a lower chi2 where one does. In this output
    526 of the 601 rows are of that kind: there v05 stopped short of the
    optimum, by up to 2.1 % (66.9 in chi2), 0.2 % typically -- clamping the
    negative coefficients is no way to solve a least squares with a >= 0. The
    solution of the core is checked against scipy's bounded least squares."""
    frozen = L.BASELINE / 'sed_arp220' / ('fit_5.%s.out' % L.platform_key())
    if not frozen.exists():
        pytest.skip('no frozen michi2_v05 output for this platform')
    indices, coefficients, chi2 = T.fit_out_rows(frozen)
    coefficients, chi2 = np.array(coefficients), np.array(chi2)
    libraries = [sed_dir / name for name in L.SED_LIBS]
    nvar1 = [header_key(library, 'NVAR1') for library in libraries]
    rows = [tuple(index // nvar1[j] for j, index in enumerate(row)) for row in indices]

    def run(solver, **options):
        return evaluate(core_build, tmp_path / solver, libraries, sed_dir / 'fit_5.in', rows,
                        redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS, solver=solver, **options)

    legacy = run('lm')
    exact, (values, params) = run('nnls', matrix=True)
    np.testing.assert_array_equal(exact[:, :5], np.array(rows))
    clamped = (coefficients[:, :4] <= 0.0).any(axis=1)  # v05 stopped with a coefficient at 0
    assert 0.8 * len(clamped) < clamped.sum() < len(clamped)

    # the fit of v05: chi2 as v05 computed it, to the six digits it prints, and
    # the same coefficients at 0. The path of a Levenberg-Marquardt fit depends
    # on rounding, so a relative allowance is added to the half unit.
    assert_printed_equal(legacy[:, 5], chi2, slack=1e-4)
    assert np.mean((legacy[:, 6:10] <= 0.0) == (coefficients[:, :4] <= 0.0)) > 0.98
    for j in range(4):
        assert_printed_equal(legacy[~clamped, 6 + j], coefficients[~clamped, j], slack=1e-4)
        positive = clamped & (coefficients[:, j] > 0.0)
        np.testing.assert_allclose(legacy[positive, 6 + j], coefficients[positive, j], rtol=1e-2)

    # the default solver is never worse than v05, and the same where the fit of
    # v05 did not stop short
    unit = 10.0 ** (np.floor(np.log10(chi2)) - 5)
    assert np.all(exact[:, 5] - chi2 <= 0.5 * unit + 1e-4 * chi2)
    assert_printed_equal(exact[~clamped, 5], chi2[~clamped], slack=1e-4)
    for j in range(4):
        assert_printed_equal(exact[~clamped, 6 + j], coefficients[~clamped, j], slack=1e-4)
    # ... and lower where it did
    assert np.mean(chi2[clamped] - exact[clamped, 5] > 1e-5 * chi2[clamped]) > 0.95
    assert np.max(chi2 / exact[:, 5] - 1.0) > 1e-2

    # the tied coefficient is what the constraint says:
    # a5 = (a3 * 10^lgLTIR3 + a4 * 10^lgLTIR4) * 40.31970 / 3750 / 10^2.4,
    # lgLTIR being the third parameter of each dust library. The value v05
    # printed is that too: it is the constraint that sets it at every point.
    npar = [header_key(library, 'NPAR') for library in libraries]
    lgltir = [sum(npar[:2]) + 2, sum(npar[:3]) + 2]
    tied = bvls_with_the_tie(values, params, *read_observation(sed_dir / 'fit_5.in')[1:], lgltir)
    np.testing.assert_allclose(exact[:, 6:11], tied, rtol=1e-9)
    table = T.numeric_rows(frozen)
    columns = [12 + sum(npar[:library]) + 2 for library in (2, 3)]  # of lgLTIR in the table of v05: 12 is its first parameter column
    v05_tied = (coefficients[:, 2] * 10 ** np.array([row[columns[0]] for row in table]) +
                coefficients[:, 3] * 10 ** np.array([row[columns[1]] for row in table])) * SED_FACTOR
    np.testing.assert_allclose(coefficients[:, 4], v05_tied, rtol=1e-4)

def run_legacy(core_build, cwd, libraries, obs, sampling, out, redshift=None, constraints=(), seed=None, filter_list=None,
               walkers=None, threads=None):
    """The table michi2-core legacy writes, in the format of v05. The files are
    named as they are under `cwd`, as the .info file records them."""
    cwd = Path(cwd).resolve()

    def name(file):  # as it is under the working directory
        file = Path(file)
        return (file if file.is_absolute() else cwd / file).resolve().relative_to(cwd)

    command = [core_build / 'michi2-core', 'legacy', '--obs', name(obs), '--sampling', str(sampling), '--out', out]
    for library in libraries:
        command += ['--lib', name(library)]
    if redshift is not None:
        command += ['--redshift', redshift]
    for expression in constraints:
        command += ['--constraint', expression]
    if seed is not None:
        command += ['--seed', str(seed)]
    if filter_list is not None:
        command += ['--filter', filter_list]
    if walkers is not None:
        command += ['--walkers', str(walkers)]
    if threads is not None:
        command += ['--threads', str(threads)]
    L.run(command, cwd)
    return np.array(T.numeric_rows(cwd / out))


def test_legacy_lvg_is_the_table_of_v05_and_feeds_the_old_plotting_script(core_build, lvg_dir):
    """The search of v05 made to visit every template: the table of v05, value
    for value, in another order (the draws are its own); and the old plotting
    script gives the same tables from it."""
    (lvg_dir / 'output').mkdir()
    library = lvg_dir / L.LVG_LIB
    rows = run_legacy(core_build, lvg_dir, [library], 'lines.txt', L.LVG_SAMPLING, 'output/fit.out')
    frozen = np.array(T.numeric_rows(L.BASELINE / 'lvg_demo' / 'fit.out'))
    assert rows.shape == frozen.shape == (L.LVG_N_TEMPLATES, 12 + 8)
    rows, frozen = rows[np.argsort(rows[:, 2])], frozen[np.argsort(frozen[:, 2])]
    np.testing.assert_array_equal(rows[:, 2], frozen[:, 2])  # the template
    assert_printed_equal(rows[:, 1], frozen[:, 1])  # chi2, to the six digits v05 prints
    assert_printed_equal(rows[:, 3], frozen[:, 3])  # the coefficient
    np.testing.assert_array_equal(rows[:, 4:], frozen[:, 4:])  # the parameters
    assert (lvg_dir / 'output' / 'fit.out.info').read_text() == (L.BASELINE / 'lvg_demo' / 'fit.out.info').read_text()
    # four walkers on the pool, four threads: the same rows between them
    many = run_legacy(core_build, lvg_dir, [library], 'lines.txt', L.LVG_SAMPLING, 'output/fit_walkers.out', walkers=4, threads=4)
    assert many.shape == rows.shape
    np.testing.assert_array_equal(many[np.argsort(many[:, 2])], rows)

    L.run(L.lvg_plot(), lvg_dir)
    T.assert_tables_equal(lvg_dir / 'output', L.BASELINE / 'lvg_demo' / 'plot', any_order=True)
    for name in ('fit.pdf', 'fit.chisq.pdf'):
        assert (lvg_dir / 'output' / name).stat().st_size > 0


def test_legacy_does_nothing_with_a_condition_on_a_norm(core_build, lvg_dir):
    """v05 neither filters the pool by a boolean condition on a norm nor checks
    it in the fit: the combinations are fitted all the same."""
    library = lvg_dir / L.LVG_LIB
    rows = run_legacy(core_build, lvg_dir, [library], 'lines.txt', 5, 'fit.out', constraints=('LIB1_NORM > 1',))
    assert rows.shape == (6, 12 + 8)
    assert len(set(rows[:, 2].tolist())) == 6


def test_legacy_sed_takes_the_trials_v05_takes(core_build, tmp_path, sed_dir):
    """600 trials of the search of v05 on the Arp220 configuration, fitted as
    v05 fits: as many rows as v05, each admissible and fitted to the same chi2
    the core computes for that combination, and sampled the way v05 samples.
    That way has a bias: the two dust libraries are tied by an index
    constraint, and v05 draws the tied one all the same, so the combination
    taken sits at one end of the range of the last library by which of the two
    drawn dust indices is the larger. Of the 601 rows of the frozen output of
    v05, 600 have the radio power law at the first or the last of its six
    values, and so have the rows here. The old plotting script reads it."""
    libraries = [sed_dir / name for name in L.SED_LIBS]
    rows = run_legacy(core_build, sed_dir, libraries, 'fit_5.in', L.SED_SAMPLING, L.SED_FIT_OUT,
                      redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS)
    assert rows.shape == (601, 12 + 19)
    nvar1 = [header_key(library, 'NVAR1') for library in libraries]
    indices, coefficients, chi2 = T.fit_out_rows(sed_dir / L.SED_FIT_OUT)
    indices, coefficients = np.array(indices), np.array(coefficients)
    states = indices // np.array(nvar1)
    # every combination once, every one admissible
    assert len(set(rows[:, 0].tolist())) == 601
    np.testing.assert_array_equal(states[:, 2], states[:, 3])
    # the fit of every row is what the core computes for that combination
    got = evaluate(core_build, tmp_path / 'rows', libraries, sed_dir / 'fit_5.in', [tuple(state) for state in states],
                   redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS, solver='lm')
    assert_printed_equal(got[:, 5], chi2, slack=1e-6)
    for j in range(5):
        positive = coefficients[:, j] > 0.0
        assert_printed_equal(got[positive, 6 + j], coefficients[positive, j], slack=1e-6)
    # the way v05 samples
    radio = np.bincount(states[:, 4], minlength=6)
    assert radio[0] > 240 and radio[5] > 240, radio
    assert radio[1:5].sum() < 15, radio
    # a seed of one's own gives another sample, the same seed the same
    again = run_legacy(core_build, sed_dir, libraries, 'fit_5.in', L.SED_SAMPLING, 'again.out',
                       redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS)
    np.testing.assert_array_equal(again, rows)
    other = run_legacy(core_build, sed_dir, libraries, 'fit_5.in', L.SED_SAMPLING, 'other.out',
                       redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS, seed=2)
    assert not np.array_equal(other[:601, 0], rows[:, 0])

    L.run(L.sed_plot(), sed_dir)
    tables = sorted(name for name in os.listdir(sed_dir / 'results_fit_5') if name.endswith('.txt'))
    frozen_plot = L.BASELINE / 'sed_arp220' / ('plot_%s' % L.platform_key())
    assert len(tables) == 36
    if frozen_plot.exists():  # the tables of v05 are frozen per platform
        assert tables == sorted(name for name in os.listdir(frozen_plot) if name.endswith('.txt'))

def test_legacy_walkers_take_from_one_pool_and_threads_only_fit(core_build, sed_dir):
    """--walkers W runs W searches of v05 on one pool, each with draws of its
    own, taking turns so that no combination is taken twice; --threads only
    fits the trials. The output depends on the seed, the walkers and the
    sampling, on the threads not at all; the rows are the trials in the order
    the walkers took them, so a longer run starts with a shorter one. The
    sample is made the way v05 makes it, whoever of the walkers takes."""
    libraries = [sed_dir / name for name in L.SED_LIBS]

    def run(out, walkers, threads, sampling=L.SED_SAMPLING):
        return run_legacy(core_build, sed_dir, libraries, 'fit_5.in', sampling, out, redshift=L.SED_REDSHIFT,
                          constraints=L.SED_CONSTRAINTS, walkers=walkers, threads=threads)

    one = run('one.out', 1, 1)
    np.testing.assert_array_equal(run('one_on_four_threads.out', 1, 4), one)
    four = run('four.out', 4, 4)
    np.testing.assert_array_equal(run('four_on_one_thread.out', 4, 1), four)
    np.testing.assert_array_equal(run('four_on_two_threads.out', 4, 2), four)
    # as many rows as v05 makes of it, every combination once and admissible,
    # sampled the way v05 samples (see the test above)
    nvar1 = [header_key(library, 'NVAR1') for library in libraries]
    for rows in (one, four):
        assert rows.shape == (601, 12 + 19)
        assert len(set(rows[:, 0].tolist())) == 601
        states = rows[:, [2, 4, 6, 8, 10]].astype(np.int64) // np.array(nvar1)
        np.testing.assert_array_equal(states[:, 2], states[:, 3])
        radio = np.bincount(states[:, 4], minlength=6)
        assert radio[0] > 240 and radio[5] > 240, radio
        assert radio[1:5].sum() < 15, radio
    # other walkers, other draws: another sample
    assert not np.array_equal(four[:, 0], one[:, 0])
    # the rows are in the order the trials were taken: 601 trials end after
    # the first walker of a round, 602 after the second, 603 with the round,
    # and each is the start of the next
    first = run('three_600.out', 3, 3)
    second = run('three_601.out', 3, 3, sampling=601)
    third = run('three_602.out', 3, 3, sampling=602)
    assert first.shape[0] == 601 and second.shape[0] == 602 and third.shape[0] == 603
    np.testing.assert_array_equal(second[:601], first)
    np.testing.assert_array_equal(third[:602], second)


def test_the_sed_rows_of_v05_by_the_core_feed_the_old_plotting_script(core_build, sed_dir):
    """The 601 rows of v05, in the order of v05, with the chi2 and the
    coefficients the core computes for them, written as v05 writes a table:
    the old SED plotting script gives the tables it gives from the output of
    v05, to every digit (the fit of the core differs from v05 by up to 5 units
    of the sixth digit in 51 of the rows, in none of the tables).
    """
    frozen = L.BASELINE / 'sed_arp220' / ('fit_5.%s.out' % L.platform_key())
    if not frozen.exists():
        pytest.skip('no frozen michi2_v05 output for this platform')
    libraries = [sed_dir / name for name in L.SED_LIBS]
    indices, _, _ = T.fit_out_rows(frozen)
    nvar1 = [header_key(library, 'NVAR1') for library in libraries]
    got = evaluate(core_build, sed_dir / 'eval', libraries, sed_dir / 'fit_5.in',
                   [tuple(index // step for index, step in zip(row, nvar1)) for row in indices],
                   redshift=L.SED_REDSHIFT, constraints=L.SED_CONSTRAINTS, solver='lm')
    lines = frozen.read_text().splitlines()
    header = [line for line in lines if line.startswith('#')]
    table = list(header)
    number = lambda value: '{:.6g}'.format(value)  # what a C++ stream prints by default
    for row, values in zip((line for line in lines if not line.startswith('#')), got):
        tokens = row.split()
        cells = ['%11s%15s' % (tokens[0], number(values[5]))]
        for j in range(5):
            cells.append('%10s%15s' % (tokens[2 + 2 * j], number(values[6 + j])))
        cells.extend('%15s' % token for token in tokens[12:])
        table.append(''.join(cells))
    (sed_dir / L.SED_FIT_OUT).write_text('\n'.join(table) + '\n')
    shutil.copy(str(frozen) + '.info', sed_dir / (L.SED_FIT_OUT + '.info'))
    L.run(L.sed_plot(), sed_dir)
    T.assert_tables_equal(sed_dir / 'results_fit_5', L.BASELINE / 'sed_arp220' / ('plot_%s' % L.platform_key()), rtol=0.0, atol=0.0)
    assert (sed_dir / 'results_fit_5' / 'fit_5.pdf').stat().st_size > 0

def write_text(path, lines):
    path.write_text(''.join(line + '\n' for line in lines))


def write_ascii_library(path, x, templates):
    """An ASCII library in the format of v05: one parameter with a value per template."""
    write_text(path, [
        '# NVAR = 2', '# TVAR1 = Wave', '# TVAR2 = Flux', '# CVAR1 = 1', '# CVAR2 = 2',
        '# NVAR1 = %d' % len(x), '# NVAR2 = %d' % len(templates), '# NPAR = 1', '# TPAR1 = P', '# NPAR1 = %d' % len(templates),
        '# CPAR1 = 3', '#',
    ] + ['%.17g %.17g %d' % (xi, yi, t) for t, y in enumerate(templates) for xi, yi in zip(x, y)])


def test_filter_curves_make_synthetic_photometry(core_build, tmp_path):
    """With --filter a point of the observation is the response-weighted mean
    of the template over the grid points under its curve -- the definition of
    v05 --, the curve a natural cubic spline through its rows: checked against
    scipy. The list is the list file of v05: one row per point of the
    observation, none where a point has no curve. A list of another length is
    refused: v05 fits on without the filters."""
    from scipy.interpolate import CubicSpline
    x = np.array([0.5, 0.75, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 3.5, 4.0, 4.6, 5.3, 6.2, 7.0])
    spectrum = x ** 2 * np.exp(-x)
    library = tmp_path / 'lib.dat'
    write_ascii_library(library, x, [spectrum])
    curve_x = np.linspace(1.2, 4.4, 33)
    curve = np.exp(-((curve_x - 2.8) / 0.7) ** 2)
    (tmp_path / 'filters').mkdir()
    write_text(tmp_path / 'filters' / 'curve.dat', ['%.17g %.17g' % (a, b) for a, b in zip(curve_x, curve)])
    write_text(tmp_path / 'obs.in', ['2.8 1 1', '2.8 1 1', '6.0 1 1'])
    write_text(tmp_path / 'filter.list', ['#      wavelength_um   filter_curve', '#', '2.8  filters/curve.dat', '2.8  none', '6.0  none'])
    write_text(tmp_path / 'short.list', ['2.8  filters/curve.dat'])

    # what is expected
    under = (x >= curve_x[0]) & (x <= curve_x[-1])
    response = CubicSpline(curve_x, curve, bc_type='natural')(x[under])
    photometry = np.sum(spectrum[under] * response) / np.sum(response)
    point = np.interp(2.8, x, spectrum)  # linearly between the grid points 2.5 and 3.0
    with_curve = [photometry, point, np.interp(6.0, x, spectrum)]

    got, (values, _) = evaluate(core_build, tmp_path / 'with', [library], tmp_path / 'obs.in', [[0]], matrix=True,
                                filter_list=tmp_path / 'filter.list')
    np.testing.assert_allclose(values[0, :, 0], with_curve, rtol=1e-11)
    # the fit on it: one template, so the coefficient and chi2 are in closed form
    chi2, a = got[0, 1], got[0, 2]
    expected_a = np.sum(np.array(with_curve) * 1.0) / np.sum(np.array(with_curve) ** 2)
    np.testing.assert_allclose(a, expected_a, rtol=1e-12)
    np.testing.assert_allclose(chi2, np.sum((expected_a * np.array(with_curve) - 1.0) ** 2), rtol=1e-12, atol=1e-25)
    # without a list the first point is taken like the second
    _, (plain, _) = evaluate(core_build, tmp_path / 'without', [library], tmp_path / 'obs.in', [[0]], matrix=True)
    np.testing.assert_allclose(plain[0, :, 0], [point, point, with_curve[2]], rtol=1e-12)
    # the legacy command takes the list too, and gives the same fit (one
    # template in the library: one trial, then the pool is empty)
    rows = run_legacy(core_build, tmp_path, [library], 'obs.in', 2, 'fit.out', filter_list='filter.list')
    assert rows.shape == (1, 5)  # i0, chi2, i1, a1, the parameter
    assert_printed_equal(rows[0, 1], [chi2], slack=1e-6)  # to the six digits v05 prints, within what its fit leaves
    assert_printed_equal(rows[0, 3], [a], slack=1e-6)
    # a list that has not one row per point
    with pytest.raises(RuntimeError, match='1 rows for 3 points'):
        evaluate(core_build, tmp_path / 'short', [library], tmp_path / 'obs.in', [[0]], filter_list=tmp_path / 'short.list')


def test_the_filter_list_of_the_standard_flow_never_applied(core_build, tmp_path):
    """michi2-run-SED-fitting-v5 fits with -filter filter.list, the list in
    data/deploy_SED/filter.list: 59 rows. The observation of Arp220 has 88
    points. michi2_v05 ignores a list that has not one row per point, without
    a word, so the fits made by the standard flow took every flux at its
    nominal wavelength, and the frozen outputs of v05 are of that kind. The
    core refuses the list."""
    listing = L.REPO / 'data' / 'deploy_SED' / 'filter.list'
    rows = [line for line in listing.read_text().splitlines() if line.strip() and not line.startswith('#')]
    points = [line for line in (L.BASELINE / 'sed_arp220' / 'inputs' / 'fit_5.in').read_text().splitlines()
              if line.strip() and not line.startswith('#')]
    assert len(rows) == 59 and len(points) == 88
    x = np.linspace(1.0, 2.0, 5)
    library = tmp_path / 'lib.dat'
    write_ascii_library(library, x, [np.ones(5)])
    shutil.copy(L.BASELINE / 'sed_arp220' / 'inputs' / 'fit_5.in', tmp_path / 'obs.in')
    shutil.copy(listing, tmp_path / 'filter.list')
    with pytest.raises(RuntimeError, match='59 rows for 88 points'):
        run_legacy(core_build, tmp_path, [library], 'obs.in', 1, 'fit.out', filter_list='filter.list')


def test_upper_limits_in_the_fit(core_build, tmp_path):
    """A point of the observation can be an upper limit -- written "<limit", or
    said so by a flag column named in a "# flag column N" line -- or one to
    leave out. The default solver pays nothing for a limit while the model is
    at or below it, and ((model - limit) / error)^2 above it; it is checked
    here against trying every set of limits with scipy. The fit of v05
    (--solver lm, and the legacy command) knows no upper limit: it takes the
    limit for a measurement."""
    import itertools
    from scipy.optimize import lsq_linear
    x = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    flat, falling = np.ones(6), 7.0 - x
    library_a, library_b = tmp_path / 'flat.dat', tmp_path / 'falling.dat'
    write_ascii_library(library_a, x, [flat])
    write_ascii_library(library_b, x, [falling])
    write_text(tmp_path / 'obs.in', [
        '# flag column 5',
        '# wavelength_um  flux_mJy  error_mJy  band  flag',
        '1  10.0  1.0  A  d',
        '2  6.0  0.5  B  u',
        '3  7.0  1.0  C  detection',
        '4  1.0  0.2  D  i',
        '5  <3.0  1.0  E  upper',
        '6  12.0  -1.0  F  ignored',
    ])
    columns = np.array([flat, falling]).T

    def same_as_scipy(row, fitted, slack):
        """The chi2 and the coefficients of a row of eval are those scipy found (a
        coefficient can be 0, which assert_printed_equal cannot look at)."""
        values = np.append(fitted.fun @ fitted.fun, fitted.x)
        np.testing.assert_allclose(row[2:], values, rtol=slack, atol=slack * np.max(np.abs(values)))

    def lowest(y, sigma, limits, ignored):
        """The lowest chi2 there is and its coefficients: every set of limits
        taken for detections in turn, each fit by scipy, and the true chi2 of each."""
        def chi2(a):
            model = columns @ a
            total = sum(((y[i] - model[i]) / sigma[i]) ** 2 for i in range(6) if i not in limits and i not in ignored)
            for i, limit in limits.items():
                if model[i] > limit:
                    total += ((model[i] - limit) / sigma[i]) ** 2
            return total

        best, counted = None, [i for i in range(6) if i not in limits and i not in ignored]
        for count in range(len(limits) + 1):
            for pinned in itertools.combinations(limits, count):
                rows = counted + list(pinned)
                fitted = lsq_linear(columns[rows] / sigma[rows, None], y[rows] / sigma[rows], bounds=(0, np.inf), method='bvls', tol=1e-14)
                if best is None or chi2(fitted.x) < best[0]:
                    best = (chi2(fitted.x), fitted.x)
        return best

    y = np.array([10.0, 6.0, 7.0, 1.0, 3.0, 12.0])
    sigma = np.array([1.0, 0.5, 1.0, 0.2, 1.0, -1.0])  # the error of an ignored point is not looked at
    best = lowest(y, sigma, {1: 6.0, 4: 3.0}, {3, 5})
    assert best[1][1] > 0 and best[0] > 0  # the falling component is what pays for the limits, and they cost something
    # a row of eval: the index of each library, then the chi2, then the coefficients
    got = evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'obs.in', [[0, 0]])[0]
    np.testing.assert_allclose(got[2], best[0], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(got[3:], best[1], rtol=1e-10, atol=0)

    # v05: every point a detection, the limit for a measurement and the ignored
    # point counted. (Its fit stops short of the optimum where it clamps a
    # coefficient to 0, so it is compared with itself on a file of detections only.)
    every_y, every_sigma = y, np.array([1.0, 0.5, 1.0, 0.2, 1.0, 1.0])
    plain = lsq_linear(columns / every_sigma[:, None], every_y / every_sigma, bounds=(0, np.inf), method='bvls', tol=1e-14)
    write_text(tmp_path / 'detections.in', ['1 10.0 1.0', '2 6.0 0.5', '3 7.0 1.0', '4 1.0 0.2', '5 3.0 1.0', '6 12.0 1.0'])
    lm_limited = evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'obs.in', [[0, 0]], solver='lm')[0]
    lm_detections = evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'detections.in', [[0, 0]], solver='lm')[0]
    np.testing.assert_array_equal(lm_limited, lm_detections)
    assert lm_detections[2] > best[0]  # and it is worse than the fit that knows the limits
    every = evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'detections.in', [[0, 0]])[0]
    same_as_scipy(every, plain, 1e-10)

    # "<limit" needs no flag column; without a flag column, and without a '<', the fourth column is free text
    write_text(tmp_path / 'plain.in', ['1 10.0 1.0 10.0', '2 6.0 0.5 2', '3 7.0 1.0 u', '4 1.0 0.2', '5 3.0 1.0 <', '6 12.0 1.0'])
    same_as_scipy(evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'plain.in', [[0, 0]])[0], plain, 1e-10)
    write_text(tmp_path / 'written.in', ['1 10.0 1.0', '2 <6.0 0.5', '3 7.0 1.0', '4 1.0 0.2', '5 3.0 1.0', '6 12.0 1.0'])
    one_limit = lowest(every_y, every_sigma, {1: 6.0}, {})
    got = evaluate(core_build, tmp_path, [library_a, library_b], tmp_path / 'written.in', [[0, 0]])[0]
    np.testing.assert_allclose(got[2], one_limit[0], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(got[3:], one_limit[1], rtol=1e-10, atol=0)

    # refused: a word that is not a flag, a row with nothing in the flag column,
    # a flag column among x, y and the error, a point without an error
    for bad, message in [
        (['# flag column 4', '1 10.0 1.0 x'], 'not a flag for a point'),
        (['# flag column 5', '1 10.0 1.0'], 'nothing in the flag column'),
        (['# flag column 3', '1 10.0 1.0'], 'the flag column comes after x, y and the error'),
        (['# flag column 4', '1 <10.0 1.0 d'], 'a point written as <limit is not a detection'),
        (['1 10.0 0.0', '2 1.0 1.0'], 'every error must be positive, row 1'),
        (['1 10.0 1.0', '2 1.0 -0.5'], 'every error must be positive, row 2'),
    ]:
        write_text(tmp_path / 'bad.in', bad)
        with pytest.raises(RuntimeError, match=message):
            evaluate(core_build, tmp_path, [library_a], tmp_path / 'bad.in', [[0]])
