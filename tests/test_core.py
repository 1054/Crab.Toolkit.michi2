"""The C++ core: its own tests, run through CTest, and what it computes for the
states that michi2_v05 has on record (the frozen outputs of tests/baseline).
"""

import os
import re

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


def nvar1(library):
    """NVAR1 of an ASCII library: the number of rows per template."""
    with open(library, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if not line.startswith('#'):
                break
            found = re.search(r'\bNVAR1\s*=\s*(\d+)', line)
            if found:
                return int(found.group(1))
    raise ValueError('%s has no NVAR1' % library)


def evaluate(core_build, tmp_path, libraries, obs, states, redshift=None):
    """chi2 and coefficients of the core for a list of states: an array with the
    columns (indices..., chi2, a1, a2, ...)."""
    state_file = tmp_path / 'states.txt'
    state_file.write_text(''.join(' '.join(str(index) for index in state) + '\n' for state in states))
    command = [core_build / 'michi2-core', 'eval', '--obs', obs, '--states', state_file,
               '--out', tmp_path / 'eval.out']
    for library in libraries:
        command += ['--lib', library]
    if redshift is not None:
        command += ['--redshift', redshift]
    L.run(command, tmp_path)
    return np.array(T.numeric_rows(tmp_path / 'eval.out'))


def test_lvg_chi2_of_every_template_matches_v05(core_build, tmp_path, lvg_dir):
    """v05 has fitted every template of the LVG library: 5576 states, one component."""
    indices, coefficients, chi2 = T.fit_out_rows(L.BASELINE / 'lvg_demo' / 'fit.out')
    library = lvg_dir / L.LVG_LIB
    states = [index[0] // nvar1(library) for index in indices]
    assert len(set(states)) == L.LVG_N_TEMPLATES

    got = evaluate(core_build, tmp_path, [library], lvg_dir / 'lines.txt', [[state] for state in states])

    np.testing.assert_array_equal(got[:, 0], states)
    assert_printed_equal(got[:, 1], chi2)
    assert_printed_equal(got[:, 2], np.array(coefficients)[:, 0], slack=1e-6)  # LM leaves the coefficient at this precision
