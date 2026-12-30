"""The Python package (milestone M4): the configuration, the command line,
and a fit of line ladders (LVG) from one end to the other.

- on the table of a fit made by michi2 v05, the tables the package writes are
  the tables the old plotting script wrote, byte for byte;
- the same demo fitted by the new core with one command gives the same chi2,
  and its tables and plots are written;
- every physical quantity of a LVG fit is checked against a formula written
  here on its own (S2).
"""

import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

import legacy_commands as L
import table_utils
from michi2 import cli, config, templates
from michi2.adapters import lvg
from michi2.core import read_json
from michi2.fit import run_fit

FROZEN = L.BASELINE / 'lvg_demo'
OLD_TABLES = sorted(path.name for path in (FROZEN / 'plot').glob('*.txt'))
OBSERVATION = {'file': 'lines.txt'}


def a_configuration(directory, **more):
    """The configuration of the LVG demo as `michi2 init --lvg` writes it, with `more` over it, written to `directory`/michi2.yaml and validated."""
    path = Path(directory) / 'michi2.yaml'
    assert cli.main(['init', '--lvg', '-o', str(path), '--force']) == 0
    given, _ = cli._read(path)
    template_outputs, given['outputs'] = given['outputs'], {}
    given.update(more)
    # the tables as the tests read them -- IPAC, with those of v05 -- where `more` does not say else (the template has csv, without)
    given['outputs'] = dict({'tables': ['ascii', 'fits'], 'old_tables': 20000}, **given['outputs'])
    assert set(given['outputs']) <= set(template_outputs), given['outputs']
    with open(path, 'w') as stream:
        yaml.safe_dump(given, stream, sort_keys=False)
    return config.load(path, 'lvg')


def the_demo(directory):
    """A scratch copy of the LVG demo, with its fit.out and the .info of v05."""
    L.prepare_lvg_dir(directory)
    (Path(directory) / 'output').mkdir()
    for name in ('fit.out', 'fit.out.info'):
        shutil.copy(FROZEN / name, Path(directory) / 'output' / name)


# ---------------------------------------------------------------------------
# The configuration
# ---------------------------------------------------------------------------
def test_init_writes_both_configurations(tmp_path):
    for kind in ('sed', 'lvg'):
        path = tmp_path / ('%s.yaml' % kind)
        assert cli.main(['init', '--' + kind, '-o', str(path)]) == 0
        given = config.load(path, kind)
        assert given['fit_type'] == kind
        assert given['components'] and all(component['library'] for component in given['components'])
    path = tmp_path / 'lvg.yaml'
    assert cli.main(['init', '--lvg', '-o', str(path)]) == 1  # there already: not written over
    assert cli.main(['init', '--lvg', '-o', str(path), '--force']) == 0
    assert 'michi2 lvg fit' in templates.LVG and 'michi2 sed fit' in templates.SED
    assert config.load(path, 'lvg')['lvg']['distance_mpc'] == 450e-6  # what YAML reads as a text is a number here


def test_validate_fills_the_defaults_and_refuses_what_is_not_known():
    given = {'observation': OBSERVATION, 'components': [{'library': 'a.lvg'}]}
    full = config.validate(given, 'lvg')
    assert full['coefficients'] == {'non_negative': True, 'mode': 'profile', 'prior_max': 'auto'}
    assert full['solver']['type'] == 'auto' and full['run']['threads'] == 0 and full['lvg']['helium_factor'] == 1.36
    assert full['components'][0]['name'] == 'component1' and full['outputs']['plots'] is True
    assert 'solver' not in given  # what was given is not changed
    wrong = [
        ({}, 'is not given'),
        (dict(given, components=[]), 'at least one'),
        (dict(given, solver={'type': 'worse'}), 'not one of'),
        (dict(given, extra=1), '"extra", which is not known'),
        (dict(given, components=[{'name': 'a', 'library': 'x'}, {'name': 'a', 'library': 'y'}]), 'the same name'),
        (dict(given, components=[{'name': 'LIB1', 'library': 'a'}]), 'not a name'),
        (dict(given, components=[{'name': 'a', 'library': 'x'}, {'name': 'a_b', 'library': 'y'}]), 'begins with the name'),
        (dict(given, observation={'file': 'lines.txt', 'redshift': -0.5}), 'below'),
        (dict(given, components=[{'library': 'a'}, {'library': 'b'}], coefficients={'mode': 'marginal', 'prior_max': [1.0]}), 'per component'),
        (dict(given, coefficients={'mode': 'marginal', 'prior_max': -1.0}), 'not above 0'),
        (dict(given, coefficients={'mode': 'marginal', 'prior_max': 'big'}), 'auto, or one number'),
        (dict(given, constraints=['nobody_INDEX EQ 1']), 'is not a component'),
        (dict(given, constraints=['LIB2_INDEX EQ 1']), 'LIB2, but there are 1'),
        (dict(given, solver={'mcmc': {'jump': 1.0}}), 'not below 1'),
        (dict(given, sed={'prepare': {'optical': {'low': 'hide'}}}), 'not one of'),
    ]
    for bad, message in wrong:
        with pytest.raises(config.ConfigError, match=message):
            config.validate(bad, 'lvg')
    with pytest.raises(config.ConfigError, match='this is a lvg fit'):
        config.validate(dict(given, fit_type='sed'), 'lvg')
    with pytest.raises(config.ConfigError, match='fit_type is not given'):
        config.validate(given, None)


def test_prior_max_of_a_marginal_fit_is_one_number_or_one_per_component():
    given = {'observation': OBSERVATION, 'components': [{'library': 'a.lvg'}, {'library': 'b.lvg'}]}
    for prior, had in (('auto', 'auto'), (5.0, [5.0, 5.0]), ([5.0, None], [5.0, None]), ([2e3, 1.0], [2000.0, 1.0])):
        full = config.validate(dict(given, coefficients={'mode': 'marginal', 'prior_max': prior}), 'lvg')
        assert full['coefficients']['prior_max'] == had


def test_old_tables_is_true_false_or_the_most_solutions():
    """None by default (the parameters table has all that they have); a number: over it the chi-square tables of v05 are not written
    (they have a row a solution)."""
    given = {'observation': OBSERVATION, 'components': [{'library': 'a.lvg'}]}
    assert config.validate(given, 'lvg')['outputs']['old_tables'] is False
    assert config.validate(given, 'lvg')['outputs']['tables'] == ['csv', 'fits']
    for value in ('ipac', ['csv', 'txt'], [['fits']]):
        with pytest.raises(config.ConfigError, match='outputs.tables'):
            config.validate(dict(given, outputs={'tables': value}), 'lvg')
    assert config.validate(dict(given, outputs={'tables': ['ascii']}), 'lvg')['outputs']['tables'] == ['ascii']
    for value, had in ((True, True), (False, False), (20000, 20000), (2e4, 20000), (5.0, 5)):
        assert config.validate(dict(given, outputs={'old_tables': value}), 'lvg')['outputs']['old_tables'] == had
    for value in (0, -3, 2.5, 'many'):
        with pytest.raises(config.ConfigError, match='outputs.old_tables'):
            config.validate(dict(given, outputs={'old_tables': value}), 'lvg')


def test_what_a_constraint_assigns_as_the_core_reads_it():
    """EQ and a single = (and :=) assign: the component is not searched, it takes the value of the expression. == != < > <= >= are
    conditions. What the Python side counts of the combinations follows: a component whose INDEX is assigned is not counted."""
    from michi2.adapters.base import assigned, assignment, combinations
    assert assignment('LIB1_INDEX EQ 8') == 'LIB1_INDEX' and assignment('LIB3_INDEX = LIB4_INDEX') == 'LIB3_INDEX'
    assert assignment('lib3_index eq 22') == 'LIB3_INDEX' and assignment('LIB3_INDEX := 4') == 'LIB3_INDEX' and assignment('LIB3 I = 4') == 'LIB3_INDEX'
    assert assignment('LIB5_NORM = ((LIB3_NORM*(10^LIB3_PAR3))+(LIB4_NORM*(10^LIB4_PAR3)))*40.31970/3750/10^2.4') == 'LIB5_NORM'
    assert assignment('LIB5_NORMALIZATION EQ 2*LIB3_NORM') == 'LIB5_NORM'
    for condition in ('LIB3_INDEX == 4', 'LIB3_INDEX != 4', 'LIB3_INDEX GE 5', 'LIB3_INDEX <= 4', 'LIB3_INDEX >= 4', 'LIB3_INDEX < 4',
                      'LIB3_INDEX > 4', 'LIB1_NORM LE LIB2_NORM', 'LIB2_PAR1 GE LIB1_PAR1', 'z > 0.5'):
        assert assignment(condition) is None, condition
    assert assignment('2*LIB3_INDEX = 6') is None  # not a variable alone on the left: the core refuses it
    assert assigned(['LIB1_INDEX EQ 8', 'LIB3_INDEX = LIB4_INDEX'], 'index') == {0, 2}
    assert assigned(['LIB5_NORM = LIB3_NORM', 'LIB2_NORM LE 1'], 'norm') == {4} and assigned(['LIB5_NORM = LIB3_NORM'], 'index') == set()

    class Component:
        """What combinations counts of a component: how many templates it has."""

        def __init__(self, ntpl):
            self.info = type('Info', (), {'ntpl': ntpl})()
    libraries = [Component(60), Component(3), Component(396), Component(396), Component(6)]
    assert combinations(libraries, ['LIB3_INDEX = LIB4_INDEX', 'LIB1_INDEX EQ 8', 'LIB4_INDEX EQ 22']) == 3 * 6
    assert combinations(libraries, ['LIB3_INDEX = LIB4_INDEX', 'LIB1_INDEX EQ 8']) == 3 * 396 * 6
    assert combinations(libraries, ['LIB3_INDEX = LIB4_INDEX', 'LIB1_INDEX = 8', 'LIB3_INDEX EQ 22']) == 3 * 396 * 6  # what the core fits


def test_a_variable_assigned_twice_is_refused():
    """With 'warm_INDEX = cold_INDEX' and then 'warm_INDEX EQ 22' the core would keep the last assignment only: the warm dust fixed,
    the tie lost. Said here, with how to fix a tied component."""
    from michi2.adapters.base import assignment
    assert assignment('LIB3_INDEX = LIB4_INDEX') == 'LIB3_INDEX' and assignment('LIB3_INDEX EQ 22') == 'LIB3_INDEX'
    given = {'observation': OBSERVATION, 'components': [{'name': 'warm', 'library': 'a.lvg'}, {'name': 'cold', 'library': 'b.lvg'}]}
    with pytest.raises(config.ConfigError, match='LIB1_INDEX is assigned twice') as refused:
        config.validate(dict(given, constraints=['warm_INDEX = cold_INDEX', 'warm_INDEX EQ 22']), 'lvg')
    assert "'warm_INDEX = cold_INDEX' and by 'warm_INDEX EQ 22'" in str(refused.value) and 'b_INDEX EQ 22' in str(refused.value)
    assert config.validate(dict(given, constraints=['warm_INDEX = cold_INDEX', 'cold_INDEX EQ 22']), 'lvg')['constraints'] == [
        'LIB1_INDEX = LIB2_INDEX', 'LIB2_INDEX EQ 22']  # the tie kept: both at 22
    assert config.validate(dict(given, constraints=['warm_INDEX = cold_INDEX', 'warm_INDEX GE 5']), 'lvg')['constraints'][1] == 'LIB1_INDEX GE 5'
    with pytest.raises(config.ConfigError, match='LIB1_NORM is assigned twice'):
        config.validate(dict(given, constraints=['warm_NORM = cold_NORM*2', 'warm_NORM = 3']), 'lvg')


def test_set_changes_any_key_and_is_checked_afterwards(tmp_path):
    given = {'observation': dict(OBSERVATION), 'components': [{'library': 'a.lvg'}]}
    config.apply_overrides(given, ['lvg.distance_mpc=450e-6', 'components.0.name=cloud', 'solver.type=mcmc', 'sed.prepare.optical.low=keep',
                                   'run.threads=4', 'constraints=[cloud_PAR1 LE 300]', 'outputs.plots=false'])
    full = config.validate(given, 'lvg')
    assert full['lvg']['distance_mpc'] == 450e-6 and full['components'][0]['name'] == 'cloud' and full['solver']['type'] == 'mcmc'
    assert full['sed']['prepare']['optical']['low'] == 'keep' and full['run']['threads'] == 4 and full['outputs']['plots'] is False
    assert full['constraints'] == ['LIB1_PAR1 LE 300']
    with pytest.raises(config.ConfigError, match='a key, =, and a value'):
        config.apply_overrides({}, ['solver.type'])
    with pytest.raises(config.ConfigError, match='not one of'):
        config.validate(config.apply_overrides({'observation': dict(OBSERVATION), 'components': [{'library': 'a'}]}, ['solver.type=worse']), 'lvg')
    with pytest.raises(config.ConfigError, match='a list is entered by a number'):
        config.set_value({'a': [1]}, 'a.x', 2)
    bad = tmp_path / 'not-yaml.yaml'
    bad.write_text('a: [unclosed\n')
    with pytest.raises(config.ConfigError, match='not YAML'):
        config.load(bad, 'lvg')
    bad.write_text('- just\n- a list\n')
    with pytest.raises(config.ConfigError, match='not a mapping'):
        config.load(bad, 'lvg')


def test_constraints_by_name():
    names = ['stellar', 'agn', 'warm_dust', 'cold_dust', 'radio']
    parameters = [None, ['AGN_TYPE', 'Lbol'], ['Umin', 'qPAH', 'lgLTIR'], ['Umin', 'qPAH', 'lgLTIR', 'lgLFIR'], ['POWER_INDEX']]
    out = config.translate_constraints(
        ['warm_dust_INDEX = cold_dust_INDEX',
         'radio_NORM = ((warm_dust_NORM*(10^warm_dust_lgLTIR))+(cold_dust_NORM*(10^cold_dust_lgLTIR)))*40.31970/3750/10^2.4',
         'cold_dust_Umin GE 5', 'cold_dust_PAR4 EQ 1', 'LIB1_INDEX EQ 1', 'agn_NORM LE stellar_NORM'], names, parameters)
    assert out[0] == 'LIB3_INDEX = LIB4_INDEX'
    assert out[1] == 'LIB5_NORM = ((LIB3_NORM*(10^LIB3_PAR3))+(LIB4_NORM*(10^LIB4_PAR3)))*40.31970/3750/10^2.4'  # what michi2-run-SED-fitting-v5 writes
    assert out[2] == 'LIB4_PAR1 GE 5' and out[3] == 'LIB4_PAR4 EQ 1' and out[4] == 'LIB1_INDEX EQ 1' and out[5] == 'LIB2_NORM LE LIB1_NORM'
    with pytest.raises(config.ConfigError, match='is not a component'):
        config.translate_constraints(['nowhere_INDEX EQ 1'], names, parameters)
    with pytest.raises(config.ConfigError, match='is not a component'):
        config.translate_constraints(['warm_dust_nowhere GE 1'], names, parameters)  # a parameter the library has not
    # what validate cannot tell before the libraries are read is left to the adapter
    left = config.validate({'observation': OBSERVATION, 'components': [{'name': 'warm_dust', 'library': 'a'}], 'constraints': ['warm_dust_Umin GE 5']}, 'lvg')
    assert left['constraints'] == ['warm_dust_Umin GE 5']


def assert_same_solutions(ours, had, name):
    """The rows (chi2, quantity) of a chi-square table of the package and of the frozen table of v05 say the same: every chi2 is had
    (v05 prints six significant digits), and near the best solution the quantity goes with the same chi2. Farther down many solutions
    are tied -- the four lines do not tell every template apart --, and a quantity computed from a coefficient printed with six digits
    cannot be told from its neighbour's."""
    ours, had = np.asarray(ours, dtype=float), np.asarray(had, dtype=float)
    assert len(ours) == len(had), name
    np.testing.assert_allclose(np.sort(ours[:, 0]), np.sort(had[:, 0]), rtol=1e-5, err_msg=name)
    near = had[had[:, 0] <= had[:, 0].min() + 10.0]
    for chi2, value in near:
        same = np.abs(ours[:, 0] - chi2) <= 1e-5 * chi2
        assert np.any(same & (np.abs(ours[same, 1] - value) <= 1e-5 * abs(value))), (name, chi2, value)


# ---------------------------------------------------------------------------
# The tables of michi2 v05: made by the package from a table of v05, and by the old script
# ---------------------------------------------------------------------------
def test_the_old_tables_of_a_fit_of_v05_are_those_of_the_old_script(tmp_path):
    """The ten tables of the demo, from its fit.out: the same bytes as the frozen tables the old plotting script wrote."""
    the_demo(tmp_path)
    assert cli.main(['lvg', 'postprocess', str(tmp_path / 'output' / 'fit.out'), '--set', 'lvg.distance_mpc=450e-6', '--set', 'outputs.tables=[ascii,fits]', '--set', 'outputs.old_tables=true']) == 0
    tables = tmp_path / 'output' / 'results_fit' / 'tables'
    assert OLD_TABLES == sorted(path.name for path in tables.glob('best-fit_param_*.txt')) + sorted(path.name for path in tables.glob('chi-square_table_*.txt'))
    for name in OLD_TABLES:
        assert (tables / name).read_bytes() == (FROZEN / 'plot' / name).read_bytes(), name
    # the numbers, as the tests of the legacy pipeline count them
    table_utils.assert_tables_equal(tables, FROZEN / 'plot')
    # the rest of what a run leaves
    for name in ('parameters', 'templates', 'samples', 'channels'):
        assert (tables / (name + '.txt')).is_file() and (tables / (name + '.fits')).is_file(), name
    assert not (tables / 'minima.txt').exists()  # no run of the core: no local minima
    assert (tmp_path / 'output' / 'results_fit' / 'run.resolved.yaml').is_file()
    for name in ('sled', 'chisq_hist', 'chisq_grid'):
        assert (tmp_path / 'output' / 'results_fit' / 'plots' / (name + '.pdf')).stat().st_size > 1000
    assert not (tmp_path / 'output' / 'results_fit' / 'plots' / 'corner_grid.pdf').exists()  # the posterior is on a handful of solutions


def test_postprocess_without_a_configuration(tmp_path):
    """No configuration file: the libraries and the observation are those the .info names; the distance is an option."""
    the_demo(tmp_path)
    out = tmp_path / 'elsewhere'
    assert cli.main(['lvg', 'postprocess', str(tmp_path / 'output' / 'fit.out'), '--distance', '450e-6', '--out', str(out), '--set', 'outputs.tables=[ascii,fits]', '--set', 'outputs.old_tables=true']) == 0
    assert (out / 'tables' / 'best-fit_param_MH2.txt').read_bytes() == (FROZEN / 'plot' / 'best-fit_param_MH2.txt').read_bytes()
    assert (out / 'tables' / 'channels.txt').is_file() and (out / 'plots' / 'sled.pdf').is_file()
    # without the distance the mass is that of 10 Mpc, and it is said
    out = tmp_path / 'elsewhere2'
    assert cli.main(['lvg', 'postprocess', str(tmp_path / 'output' / 'fit.out'), '--out', str(out), '--no-plots', '--set', 'outputs.tables=[ascii,fits]', '--set', 'outputs.old_tables=true']) == 0
    assert not (out / 'plots').exists()
    resolved = yaml.safe_load((out / 'run.resolved.yaml').read_text())
    assert any('at which the LVG library is normalised' in note for note in resolved['provenance']['notes'])
    assert resolved['lvg']['distance_mpc'] is None and len(resolved['provenance']['files']) == 3  # the library, the table, the observation
    a = table_utils.numeric_rows(out / 'tables' / 'best-fit_param_MH2.txt')
    b = table_utils.numeric_rows(FROZEN / 'plot' / 'best-fit_param_MH2.txt')
    assert a[0][1] - b[0][1] == pytest.approx(2.0 * np.log10(10.0 / 450e-6), rel=1e-6)  # (dL / 10 Mpc)^2 is all that changes
    # a table that is not one of michi2 v05
    (tmp_path / 'empty.out').write_text('nothing\n')
    assert cli.main(['lvg', 'postprocess', str(tmp_path / 'empty.out')]) == 1


def test_what_is_wrong_is_told_in_a_line(tmp_path, capsys):
    assert cli.main(['lvg', 'fit', str(tmp_path / 'none.yaml')]) == 1
    assert 'there is no' in capsys.readouterr().err
    (tmp_path / 'bad.yaml').write_text('components: [{library: nope.lvg}]\nobservation: {file: lines.txt}\n')
    assert cli.main(['lvg', 'fit', str(tmp_path / 'bad.yaml')]) == 1
    assert 'nope.lvg' in capsys.readouterr().err
    with pytest.raises(FileNotFoundError):  # --debug: the traceback
        cli.main(['--debug', 'lvg', 'fit', str(tmp_path / 'bad.yaml')])
    with pytest.raises(SystemExit) as stopped:  # --version: argparse prints the version and stops
        cli.main(['--version'])
    assert stopped.value.code == 0 and 'michi2 ' in capsys.readouterr().out


# ---------------------------------------------------------------------------
# A fit by the new core, in one command
# ---------------------------------------------------------------------------
@pytest.fixture
def fitted(tmp_path):
    """The LVG demo fitted by the package."""
    L.prepare_lvg_dir(tmp_path)
    outcome = run_fit(a_configuration(tmp_path, **{'run': {'output_dir': 'run'}}), base=str(tmp_path), log=lambda *a: None)
    return outcome, tmp_path


def test_lvg_fit_one_command(fitted):
    outcome, directory = fitted
    fit = outcome.fit
    # the chi2, the template and the coefficient of the best solution: those of michi2 v05 (its table rounds them)
    best = min(table_utils.numeric_rows(FROZEN / 'fit.out'), key=lambda row: row[1])
    assert fit.best_chi2 == pytest.approx(best[1], rel=1e-6)
    assert fit.solutions.index[fit.best, 0] * fit.context.components[0].info.nchan == best[2]  # i1 of v05: the first row of the template
    assert fit.solutions.coefficient[fit.best, 0] == pytest.approx(best[3], rel=1e-6)
    assert len(fit.solutions) == L.LVG_N_TEMPLATES and fit.solutions.complete
    assert fit.quantity('Tkin').values[fit.best] == pytest.approx(199.054, rel=1e-5)
    n_h2 = fit.solutions.parameter[fit.best, 0, fit.context.components[0].info.par_name.index('N_{H_2}')]
    assert fit.quantity('MH2').values[fit.best] == pytest.approx(1.407858665, rel=1e-6)  # at the 450 pc of the configuration
    assert not any('differ' in note for note in fit.context.notes)  # the model made here is the core's
    # what the run left
    for name in ('run.json', 'run.resolved.yaml'):
        assert (outcome.directory / name).is_file()
    for name in ('spec.json', 'bestfit.json', 'posterior.json', 'samples.json', 'samples.bin', 'diagnostics.json', 'evidence.json'):
        assert (outcome.run.directory / name).is_file(), name
    written = sorted(path.name for paths in outcome.files['tables'].values() for path in paths) + sorted(path.name for path in outcome.files['old_tables'])
    for name in ('parameters.txt', 'parameters.fits', 'samples.txt', 'samples.fits', 'templates.fits', 'channels.txt', 'channels.fits', 'minima.txt', 'minima.fits',
                 'best-fit_param_Tkin.txt', 'chi-square_table_MH2.txt'):
        assert name in written, name
    assert [path.name for path in outcome.files['plots']] == ['sled.pdf', 'chisq_hist.pdf', 'chisq_grid.pdf']
    resolved = (outcome.directory / 'run.resolved.yaml').read_text()
    assert 'michi2_version:' in resolved and 'core_sha256:' in resolved and 'lines.txt' in resolved
    assert outcome.directory == directory / 'run'
    # the old tables: those of the old script, to the rounding of the table of v05 (its chi2 has six significant digits there)
    for name in OLD_TABLES:
        ours, had = table_utils.numeric_rows(outcome.directory / 'tables' / name), table_utils.numeric_rows(FROZEN / 'plot' / name)
        if name.startswith('best-fit'):
            np.testing.assert_allclose(ours, had, rtol=1e-6, atol=1e-9, err_msg=name)
            continue
        assert_same_solutions(ours, had, name)  # the rows in another order, and many solutions tied in chi2


def test_the_channels_table(fitted):
    fit = fitted[0].fit
    columns = {column[0]: np.asarray(column[1], dtype=float) if column[2] != 'str' else list(column[1]) for column in fit.channels}
    assert columns['line'] == ['CO(1-0)', 'CO(2-1)', 'CO(4-3)', 'C_atom(1-0)']
    assert list(columns['x']) == [101001000.0, 101002001.0, 101004003.0, 102001000.0]
    # the model is the best template of the library, times its coefficient, at the lines of the observation; chi2 is the sum of the squared residuals
    x, y = lvg.line_fluxes(fit.context.components[0], fit.solutions.index[fit.best, 0])
    at = [int(np.argmin(np.abs(x - code))) for code in columns['x']]
    np.testing.assert_allclose(columns['model'], fit.solutions.coefficient[fit.best, 0] * y[at], rtol=1e-12)
    assert np.sum(columns['residual'] ** 2) == pytest.approx(fit.best_chi2, rel=1e-6)
    assert 'T_ex' in columns and 'tau' in columns  # what the library says of every line


def test_lvg_fit_marginal(tmp_path):
    """The coefficients integrated out with prior_max auto: the profile is fitted first, and its best coefficients, times ten, are the prior."""
    L.prepare_lvg_dir(tmp_path)
    outcome = run_fit(a_configuration(tmp_path, **{'run': {'output_dir': 'run'}, 'coefficients': {'mode': 'marginal'}}), base=str(tmp_path), log=lambda *a: None)
    assert outcome.run.marginal and (outcome.directory / 'profile' / 'core' / 'bestfit.json').is_file()
    given = read_json(outcome.directory / 'run.json')  # the specification the core was given
    best = min(table_utils.numeric_rows(FROZEN / 'fit.out'), key=lambda row: row[1])
    assert given['coefficients'] == {'non_negative': True, 'mode': 'marginal', 'prior_max': [pytest.approx(10.0 * best[3], rel=1e-6)]}
    resolved = (outcome.directory / 'run.resolved.yaml').read_text()
    assert 'coefficients_auto' in resolved and 'times: 10.0' in resolved
    # the same combination is the best, the weights add up to 1, and there is an evidence
    fit = outcome.fit
    assert fit.quantity('Tkin').values[fit.best] == pytest.approx(199.054, rel=1e-5)
    assert np.sum(fit.solutions.weight) == pytest.approx(1.0)
    assert -60 < fit.log_z < -20
    assert (outcome.directory / 'tables' / 'parameters.txt').is_file()


def test_the_command_line_fits(tmp_path, capsys):
    L.prepare_lvg_dir(tmp_path)
    path = tmp_path / 'michi2.yaml'
    assert cli.main(['init', '--lvg', '-o', str(path)]) == 0
    assert cli.main(['lvg', 'fit', str(path), '--out', str(tmp_path / 'from-the-command-line'), '--solver', 'enumerate']) == 0
    out = capsys.readouterr().out
    assert 'chi2 = 52.3793' in out and '5576 combinations' in out and 'Tkin' in out
    assert (tmp_path / 'from-the-command-line' / 'tables' / 'parameters.csv').is_file()
    assert cli.main(['--quiet', 'lvg', 'fit', str(path), '--out', str(tmp_path / 'quiet'), '--no-plots']) == 0
    assert capsys.readouterr().out == '' and not (tmp_path / 'quiet' / 'plots').exists()


# ---------------------------------------------------------------------------
# The physical quantities of a LVG fit: each against a formula of its own
# ---------------------------------------------------------------------------
def test_mass_of_h2():
    """M_H2 = a N_H2 (dL / 10 Mpc)^2 / (1 + z) * 1.602e-14 * 1.36. The constant is 1 kpc^2 in cm^2 times the mass of an H2 molecule in
    solar masses: 1.602e-14 is what the LVG script of michi2 v05 has, the library being normalised to 1 kpc^2 at 10 Mpc."""
    from astropy import units as u
    kpc2 = (1.0 * u.kpc ** 2).to(u.cm ** 2).value
    molecule = (2.0 * 1.00794 * u.u).to(u.M_sun).value
    assert lvg.M_H2_FACTOR == pytest.approx(kpc2 * molecule, rel=0.01)
    a, n_h2, dL, z = 179.9, 3.2e21, 450e-6, 0.0
    # on its own: the distance in kpc with astropy, the area it makes of the 1 kpc^2 the library is normalised to, in cm^2,
    # times the column, times the mass of a molecule; helium counted
    dL_kpc = (dL * 1e6 * u.pc).to(u.kpc).value
    area_kpc2 = a * (dL_kpc / 10000.0) ** 2
    mass = area_kpc2 * kpc2 * n_h2 * molecule * 1.36
    assert lvg.molecular_mass(a, n_h2, dL, z) == pytest.approx(mass, rel=0.01)
    assert lvg.molecular_mass(a, n_h2, dL, z, helium_factor=1.0) == pytest.approx(mass / 1.36, rel=0.01)
    assert lvg.molecular_mass(a, n_h2, dL, 0.5) == pytest.approx(lvg.molecular_mass(a, n_h2, dL, 0.0) / 1.5, rel=1e-12)
    assert lvg.molecular_mass(a, n_h2, 2.0 * dL) == pytest.approx(4.0 * lvg.molecular_mass(a, n_h2, dL), rel=1e-12)
    # the best solution of the demo: log10 M_H2 = 1.40786, as the table of v05 has it
    assert np.log10(lvg.molecular_mass(179.919, 3.22222e21, 450e-6)) == pytest.approx(1.40786, abs=2e-5)


def test_effective_area():
    """A_eff = a (dL / 10 Mpc)^2 / (1 + z) in kpc^2: the library is normalised to 1 kpc^2 at 10 Mpc."""
    a, dL = 179.9, 450e-6
    assert lvg.effective_area(a, dL) == pytest.approx(a * (dL / 10.0) ** 2, rel=1e-12)
    assert np.log10(lvg.effective_area(a, dL)) == pytest.approx(np.log10(a) + 2.0 * np.log10(4.5e-5), rel=1e-12)
    assert lvg.effective_area(a, dL, 1.0) == pytest.approx(0.5 * lvg.effective_area(a, dL), rel=1e-12)
    assert lvg.DEFAULT_DISTANCE_MPC == 10.0


def test_the_quantities_of_a_fit(fitted):
    fit = fitted[0].fit
    solutions = fit.solutions
    component = fit.context.components[0]
    names = component.info.par_name
    dL = fit.context.distance_mpc
    assert dL == 450e-6  # what the configuration says (lvg.distance_mpc)
    assert not any('10 Mpc' in note for note in fit.context.notes)
    n_h2 = solutions.parameter[:, 0, names.index('N_{H_2}')]
    mass = fit.quantity('MH2')
    np.testing.assert_allclose(mass.raw, lvg.molecular_mass(solutions.coefficient[:, 0], n_h2, dL), rtol=1e-12)
    np.testing.assert_allclose(mass.values, np.log10(mass.raw), rtol=1e-12)
    area = fit.quantity('Aeff')
    np.testing.assert_allclose(area.raw, lvg.effective_area(solutions.coefficient[:, 0], dL), rtol=1e-12)
    # a parameter of the library is the quantity, as the table of v05 has it
    for name, parameter, log, within, label, unit in lvg.LEGACY:
        if parameter is None or parameter not in names:  # the demo library has neither CS, HCN nor HCO+
            continue
        quantity = fit.quantity(name)
        assert quantity.legacy == {'delta_chisq': lvg.LVG_DELTA, 'range': within}
        np.testing.assert_allclose(quantity.raw if log else quantity.values, solutions.parameter[:, 0, names.index(parameter)], rtol=1e-12)
        assert quantity.log is log
    # what is a property of a line, not of a template, is not a quantity
    assert fit.quantity('tau') is None and fit.quantity('T_ex') is None and fit.quantity('J_upper') is None


def test_two_clouds(tmp_path):
    """Two components of the demo library: every quantity has the number of its cloud, the mass of H2 has a total, and a constraint by
    the names of the components holds. (A parameter whose name is not an identifier -- T_{kin} -- is named PAR<number>.)"""
    L.prepare_lvg_dir(tmp_path)
    full = a_configuration(tmp_path, **{'components': [{'name': 'warm', 'library': L.LVG_LIB}, {'name': 'cold', 'library': L.LVG_LIB}],
                                        'constraints': ['cold_PAR1 LE warm_PAR1'], 'run': {'output_dir': 'run'},
                                        'solver': {'type': 'mcmc', 'mcmc': {'chains': 2, 'burn_in': 200, 'draws': 500}}})
    assert full['constraints'] == ['LIB2_PAR1 LE LIB1_PAR1']
    outcome = run_fit(full, base=str(tmp_path), log=lambda *a: None)
    fit = outcome.fit
    assert [component.name for component in fit.context.components] == ['warm', 'cold']
    for suffix in ('_1', '_2'):
        assert fit.quantity('Tkin' + suffix) is not None and fit.quantity('MH2' + suffix) is not None and fit.quantity('Aeff' + suffix) is not None
    assert fit.quantity('MH2') is None  # of two clouds: no quantity without its number
    total = fit.quantity('MH2_total')
    np.testing.assert_allclose(total.raw, fit.quantity('MH2_1').raw + fit.quantity('MH2_2').raw, rtol=1e-12)
    assert np.all(fit.solutions.parameter[:, 1, 0] <= fit.solutions.parameter[:, 0, 0] + 1e-9)  # the constraint holds
    assert fit.solutions.equal_weights and (outcome.directory / 'tables' / 'samples.fits').is_file()
    assert [path.name for path in outcome.files['plots']] == ['sled.pdf', 'chisq_hist.pdf', 'chisq_grid.pdf', 'corner_grid.pdf', 'corner_density.pdf', 'chains.pdf']
    # a constraint on a parameter the library has not is refused when the library is read
    with pytest.raises(config.ConfigError, match='no parameter|is not a component'):
        run_fit(a_configuration(tmp_path, **{'run': {'output_dir': 'run2'}, 'constraints': ['warm_nowhere GE 1']}), base=str(tmp_path), log=lambda *a: None)


def test_library_deploy_and_info(tmp_path, capsys):
    """`michi2 lib deploy` unpacks the libraries a checkout has; `michi2 lib info` says what a library is."""
    from michi2 import libraries
    if libraries.data_directory() is None:
        pytest.skip('not in a checkout')
    into = tmp_path / 'lvg'
    assert cli.main(['lib', 'deploy', 'LVG', L.LVG_LIB, '--into', str(into)]) == 0
    import zipfile
    with zipfile.ZipFile(L.LVG_DEMO / (L.LVG_LIB + '.zip')) as archive:
        assert (into / L.LVG_LIB).read_bytes() == archive.read(L.LVG_LIB)
    assert not list(into.glob('__MACOSX'))
    assert cli.main(['lib', 'info', str(into / L.LVG_LIB)]) == 0
    out = capsys.readouterr().out
    assert '5576 templates' in out and 'T_{kin}' in out and 'PAR1' in out
    assert cli.main(['lib', 'deploy', 'LVG', 'no-such-library']) == 1
    assert 'no-such-library' in capsys.readouterr().err


def test_the_corner_says_a_shared_abundance_once():
    """Of components a constraint holds to the same values (the abundance ratios two clouds share), the corner and
    the maps of chi2 say one of them: the second says nothing the first does not. Of the tables they are both."""
    import numpy as np
    from michi2.adapters.base import Quantity, without_the_same_values
    values = np.array([1.0, 2.0, 2.0])
    two = [Quantity('X_1', 'X', '', values, 'a', False, {}), Quantity('X_2', 'X', '', values.copy(), 'b', False, {})]
    assert [one.name for one in without_the_same_values(two)] == ['X_1']
    different = two + [Quantity('Y_1', 'Y', '', np.array([3.0, 1.0, 1.0]), 'b', False, {})]
    assert [one.name for one in without_the_same_values(different)] == ['X_1', 'Y_1']
