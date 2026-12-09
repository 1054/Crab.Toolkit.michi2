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

@pytest.fixture(scope='session')
def core_build():
    """Configure and build the core once per session, in Release mode."""
    build = L.REPO / 'build'
    jobs = str(min(8, os.cpu_count() or 2))
    L.run(['cmake', '-S', L.REPO, '-B', build, '-DCMAKE_BUILD_TYPE=Release'], L.REPO)
    L.run(['cmake', '--build', build, '--parallel', jobs], L.REPO, timeout=1800)
    return build


def test_cxx_tests(core_build):
    L.run(['ctest', '--test-dir', core_build, '--output-on-failure'], L.REPO)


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


def evaluate(core_build, tmp_path, libraries, obs, states, redshift=None, constraints=(), solver='nnls', matrix=False):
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

def run_legacy(core_build, cwd, libraries, obs, sampling, out, redshift=None, constraints=(), seed=None):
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

    L.run(L.lvg_plot(), lvg_dir)
    T.assert_tables_equal(lvg_dir / 'output', L.BASELINE / 'lvg_demo' / 'plot', any_order=True)
    for name in ('fit.pdf', 'fit.chisq.pdf'):
        assert (lvg_dir / 'output' / name).stat().st_size > 0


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
