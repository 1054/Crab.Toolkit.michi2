"""michi2-core run: a fit by a run specification, with the three solvers --
the exact enumeration, Markov chain Monte Carlo and nested sampling -- and
the files of the run. The samplers against the exact enumeration; what is
found again with another number of threads; what the diagnostics say of
chains that do not agree; the old plotting script on the old table; what is
refused in a specification."""

import json
import subprocess

import numpy as np
import pytest

import legacy_commands as L
import table_utils as T
from test_core import assert_printed_equal, evaluate, header_key, write_ascii_library, write_text


def run_core(core_build, cwd, spec, threads=None, out=None, check=True):
    """michi2-core run on the specification `spec`, written as spec.json into
    `cwd`. The output of the command; a RuntimeError when it failed and
    `check`."""
    (cwd / 'spec.json').write_text(json.dumps(spec, indent=2) + '\n')
    command = [core_build / 'michi2-core', 'run', '--spec', 'spec.json']
    if threads is not None:
        command += ['--threads', str(threads)]
    if out is not None:
        command += ['--out', str(out)]
    result = subprocess.run([str(part) for part in command], cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if check and result.returncode != 0:
        raise RuntimeError('command failed in %s:\n%s\n%s' % (cwd, ' '.join(str(c) for c in command), result.stdout))
    return result


def specification(obs, components, redshift=None, **rest):
    """A run specification of version 1: the observation file (with its
    redshift when there is one), the components as (name, library), and
    whatever else -- constraints, solver, outputs."""
    observation = {'file': str(obs)}
    if redshift is not None:
        observation['redshift'] = redshift
    spec = {'michifmt': 'MICHI2-RUN', 'version': 1, 'observation': observation,
            'components': [{'name': name, 'library': str(library)} for name, library in components]}
    spec.update(rest)
    return spec


def read_json(directory, name):
    with open(directory / name) as stream:
        return json.load(stream)


def read_samples(directory):
    """What samples.bin holds: the head of it, and the records as numpy reads them."""
    head = read_json(directory, 'samples.json')
    dtype = eval(head['numpy_dtype'], {'np': np})  # the text the core writes for numpy
    records = np.fromfile(directory / 'samples.bin', dtype=dtype)
    assert records.shape == (head['count'],)
    return head, records


def template_posteriors(posterior):
    """Of every component, the posterior of every template: a list of arrays."""
    return [np.array(component['posterior']) for component in posterior['components']]


# ---------------------------------------------------------------------------
# A model of three libraries of smooth shapes, and data made of one template
# of each (with a wave of 0.03 in them, which is not noise and moves the best
# fit a step away from the truth): 120 combinations. The exact enumeration is
# quick, and what it says is written here, to have it fixed.
SMOOTH_TRUTH = (2, 1, 2)
SMOOTH_BEST = (1, 1, 2)
SMOOTH_LOG_Z = -3.959637
SMOOTH_INFORMATION = 3.176625


def smooth_templates():
    x = np.arange(1.0, 9.0)
    return x, (np.array([np.exp(-x / (2.0 + 2.0 * t)) for t in range(6)]), np.array([np.exp(-((x - 1.0 - t) ** 2) / 4.0) for t in range(5)]),
               np.array([x ** (t - 1.5) for t in range(4)]))


def least_squares(templates, y, error):
    """The coefficients of the weighted least squares of the data on the templates, as numpy has them."""
    design = np.array(templates).T / error[:, None]
    return np.linalg.lstsq(design, y / error, rcond=None)[0]


def smooth_model(directory):
    """The files of the model: the observation (and the same without the wave, as obs_clean.in), and the three libraries
    (the parameter of a template is its number)."""
    x, (falling, bumps, powers) = smooth_templates()
    made = 1.2 * falling[2] + 0.8 * bumps[1] + 0.5 * powers[2]
    lines = ['# wavelength  flux  error'] + ['%.17g %.17g %.17g' % (xi, yi, 0.05) for xi, yi in zip(x, made + 0.03 * np.sin(x))]
    write_text(directory / 'obs.in', lines)
    write_text(directory / 'obs_clean.in', ['# wavelength  flux  error'] + ['%.17g %.17g %.17g' % (xi, yi, 0.05) for xi, yi in zip(x, made)])
    for name, templates in (('falling', falling), ('bumps', bumps), ('powers', powers)):
        write_ascii_library(directory / (name + '.lib'), x, templates)
    return [(name, directory / (name + '.lib')) for name in ('falling', 'bumps', 'powers')]


def test_enumeration_finds_what_is_known_and_writes_the_files(core_build, tmp_path):
    components = smooth_model(tmp_path)
    spec = specification(tmp_path / 'obs.in', components, run={'name': 'smooth', 'threads': 3},
                         solver={'type': 'enumerate', 'enumerate': {'samples': 5000, 'keep_states': True}})
    run_core(core_build, tmp_path, spec)
    out = tmp_path / 'run_smooth'
    for name in ('spec.json', 'bestfit.json', 'posterior.json', 'samples.json', 'samples.bin', 'evidence.json', 'diagnostics.json'):
        assert (out / name).is_file(), name
    assert not (out / 'legacy').exists()

    best = read_json(out, 'bestfit.json')
    assert [component['index'] for component in best['components']] == list(SMOOTH_BEST)
    assert best['number'] == 1 * 5 * 4 + 1 * 4 + 2
    # the coefficients are the least squares on the templates of that combination, as numpy has them
    _, libraries = smooth_templates()
    _, y, error = observation(tmp_path / 'obs.in')
    fitted = least_squares([libraries[j][i] for j, i in enumerate(SMOOTH_BEST)], y, error)
    np.testing.assert_allclose([component['coefficient'] for component in best['components']], fitted, rtol=1e-9)
    assert [component['name'] for component in best['components']] == ['falling', 'bumps', 'powers']
    assert best['components'][0]['parameters'][0] == {'name': 'P', 'value': float(SMOOTH_BEST[0])}  # the parameter of the library is the number of the template
    # the model is the fit of the observation: every point, with its residual
    points = best['points']
    assert len(points['x']) == 8 and points['kind'] == ['detection'] * 8
    assert np.sum(np.array(points['residual']) ** 2) == pytest.approx(best['chi2'], rel=1e-12)
    # the same combination by eval
    got = evaluate(core_build, tmp_path / 'eval', [library for _, library in components], tmp_path / 'obs.in', [list(SMOOTH_BEST)])[0]
    assert got[3] == best['chi2']
    np.testing.assert_array_equal(got[4:], [component['coefficient'] for component in best['components']])

    evidence = read_json(out, 'evidence.json')
    assert evidence['solver'] == 'enumerate'
    assert evidence['log_z'] == pytest.approx(SMOOTH_LOG_Z, abs=2e-6)
    assert evidence['information'] == pytest.approx(SMOOTH_INFORMATION, abs=2e-6)
    assert evidence['log_z_error'] == 0 and evidence['log_allowed'] == 0

    posterior = read_json(out, 'posterior.json')
    for component in posterior['components']:
        probabilities = np.array(component['posterior'])
        assert len(probabilities) == component['templates'] and probabilities.sum() == pytest.approx(1.0, abs=1e-12)
        assert min(v for v in component['min_chi2'] if v is not None) == pytest.approx(best['chi2'])
        parameter = component['parameters'][0]
        assert parameter['name'] == 'P' and parameter['values'] == list(range(len(probabilities)))
        np.testing.assert_allclose(parameter['posterior'], probabilities, rtol=0, atol=1e-15)
        quantiles = parameter['quantiles']
        assert quantiles['0.025'] <= quantiles['0.16'] <= quantiles['0.5'] <= quantiles['0.84'] <= quantiles['0.975']
    # the template with the most posterior is the best one; in the first library the data cannot tell it from the truth
    by_template = template_posteriors(posterior)
    for j in range(3):
        assert np.argmax(by_template[j]) == SMOOTH_BEST[j]
    assert by_template[0][SMOOTH_TRUTH[0]] + by_template[0][SMOOTH_BEST[0]] > 0.6

    # every combination that is fitted is in samples.bin, weighted with its posterior
    head, records = read_samples(out)
    assert head['count'] == 120 and head['weighted'] and head['chains'] == 1
    assert records['weight'].sum() == pytest.approx(1.0)
    numbers = records['index'][:, 0] * 20 + records['index'][:, 1] * 4 + records['index'][:, 2]
    assert sorted(numbers.tolist()) == list(range(120))
    assert records['chi2'].min() == best['chi2']
    # and the posterior of the files is what the weights say
    for j in range(3):
        by_hand = np.array([records['weight'][records['index'][:, j] == t].sum() for t in range(len(by_template[j]))])
        np.testing.assert_allclose(by_hand, by_template[j], rtol=1e-12, atol=1e-15)

    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['solver'] == 'enumerate' and diagnostics['fitted'] == 120 and diagnostics['rejected'] == 0
    assert diagnostics['threads'] == 3 and diagnostics['seed'] == 1
    assert diagnostics['seconds']['solve'] > 0 and diagnostics['local_minima'] >= 1
    assert diagnostics['minima'][0]['indices'] == list(SMOOTH_BEST)
    # the specification, as it was and with every file where it is
    kept = read_json(out, 'spec.json')
    assert kept['as_given'] == spec and kept['resolved']['threads'] == 3
    assert kept['resolved']['libraries'] == [str(library) for _, library in components]


def observation(obs):
    """The (x, y, error) of an observation file: its first three columns."""
    return np.array(T.numeric_rows(obs))[:, :3].T


def test_without_the_wave_the_fit_is_the_truth(core_build, tmp_path):
    """Data made of the templates with nothing on top: the best combination is the truth, and the coefficients are those it was made with."""
    components = smooth_model(tmp_path)
    run_core(core_build, tmp_path, specification(tmp_path / 'obs_clean.in', components, run={'name': 'clean'}, solver={'type': 'enumerate'}), out='clean')
    best = read_json(tmp_path / 'clean', 'bestfit.json')
    assert [component['index'] for component in best['components']] == list(SMOOTH_TRUTH)
    np.testing.assert_allclose([component['coefficient'] for component in best['components']], [1.2, 0.8, 0.5], rtol=1e-9, atol=0)
    assert best['chi2'] == pytest.approx(0.0, abs=1e-20)
    # (the templates next to the truth fit these data nearly as well: what says the truth is the lowest chi2)
    by_template = template_posteriors(read_json(tmp_path / 'clean', 'posterior.json'))
    for j in range(3):
        assert np.argmax(by_template[j]) == SMOOTH_TRUTH[j]


def test_auto_takes_the_enumeration_when_it_costs_less_than_the_budget(core_build, tmp_path):
    components = smooth_model(tmp_path)
    # next to nothing for the budget: not the enumeration; the chains, or nested sampling when the evidence is asked for
    tiny = {'type': 'auto', 'budget_seconds': 1e-9}
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'a'}, solver=tiny), out='a')
    diagnostics = read_json(tmp_path / 'a', 'diagnostics.json')
    assert diagnostics['asked_for'] == 'auto' and diagnostics['solver'] == 'mcmc'
    assert diagnostics['choice']['chosen'] == 'mcmc' and diagnostics['choice']['budget_seconds'] == 1e-9
    assert diagnostics['choice']['combinations'] == 120 and diagnostics['choice']['seconds_a_combination'] > 0
    assert read_json(tmp_path / 'a', 'evidence.json')['log_z'] is None
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'b'}, solver=dict(tiny, evidence=True)), out='b')
    assert read_json(tmp_path / 'b', 'diagnostics.json')['solver'] == 'nested'
    assert read_json(tmp_path / 'b', 'evidence.json')['log_z'] is not None
    # the budget by default: the enumeration
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'c'}, solver={'type': 'auto'}), out='c')
    diagnostics = read_json(tmp_path / 'c', 'diagnostics.json')
    assert diagnostics['solver'] == 'enumerate' and diagnostics['choice']['chosen'] == 'enumerate'
    assert diagnostics['choice']['budget_seconds'] == 60


def test_mcmc_and_nested_against_the_enumeration(core_build, tmp_path):
    components = smooth_model(tmp_path)
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'exact', 'seed': 5}, solver={'type': 'enumerate'}))
    wanted = template_posteriors(read_json(tmp_path / 'run_exact', 'posterior.json'))
    best_chi2 = read_json(tmp_path / 'run_exact', 'bestfit.json')['chi2']

    # the chains: the posterior of every template within 0.03 of the exact one; no evidence from chains
    spec = specification(tmp_path / 'obs.in', components, run={'name': 'chains', 'seed': 11},
                         solver={'type': 'mcmc', 'mcmc': {'chains': 4, 'burn_in': 3000, 'draws': 20000}})
    run_core(core_build, tmp_path, spec)
    out = tmp_path / 'run_chains'
    for found, truth in zip(template_posteriors(read_json(out, 'posterior.json')), wanted):
        np.testing.assert_allclose(found, truth, rtol=0, atol=0.03)
    evidence = read_json(out, 'evidence.json')
    assert evidence['log_z'] is None and 'no evidence' in evidence['note']
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['solver'] == 'mcmc' and diagnostics['converged'] and not diagnostics['split']
    assert diagnostics['chi2']['rhat'] < 1.01 and diagnostics['chi2']['ess'] > 400
    assert len(diagnostics['chains']) == 4
    for chain in diagnostics['chains']:
        assert 0.1 < chain['acceptance'] < 0.7 and chain['kept'] == 20000
    head, records = read_samples(out)
    assert head['count'] == 4 * 20000 and head['chains'] == 4 and not head['weighted']
    assert sorted(np.unique(records['chain']).tolist()) == [0, 1, 2, 3]
    assert read_json(out, 'bestfit.json')['chi2'] == best_chi2

    # nested sampling: the evidence within its error of the exact one; the posterior as good
    spec = specification(tmp_path / 'obs.in', components, run={'name': 'nested', 'seed': 11},
                         solver={'type': 'nested', 'nested': {'live_points': 1000, 'runs': 4, 'samples': 10000}})
    run_core(core_build, tmp_path, spec)
    out = tmp_path / 'run_nested'
    evidence = read_json(out, 'evidence.json')
    assert evidence['solver'] == 'nested' and len(evidence['log_z_runs']) == 4
    assert abs(evidence['log_z'] - SMOOTH_LOG_Z) < 4 * evidence['log_z_error']
    assert evidence['information'] == pytest.approx(SMOOTH_INFORMATION, abs=0.4)
    for found, truth in zip(template_posteriors(read_json(out, 'posterior.json')), wanted):
        np.testing.assert_allclose(found, truth, rtol=0, atol=0.08)
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['solver'] == 'nested' and diagnostics['stopped'] and diagnostics['live_points'] == 1000
    head, records = read_samples(out)
    assert head['count'] == 10000 and sorted(np.unique(records['chain']).tolist()) == [0, 1, 2, 3]
    assert read_json(out, 'bestfit.json')['chi2'] == best_chi2


def test_the_same_run_whatever_the_threads(core_build, tmp_path):
    components = smooth_model(tmp_path)
    for solver in ({'type': 'enumerate', 'enumerate': {'samples': 2000}}, {'type': 'mcmc', 'mcmc': {'chains': 6, 'burn_in': 500, 'draws': 800}},
                   {'type': 'nested', 'nested': {'live_points': 300, 'runs': 5, 'samples': 1500}}):
        for coefficients in ({}, INTEGRATED):
            spec = specification(tmp_path / 'obs.in', components, run={'name': 'x', 'seed': 9}, solver=solver, coefficients=coefficients)
            run_core(core_build, tmp_path, spec, threads=1, out='one')
            run_core(core_build, tmp_path, spec, threads=4, out='four')
            for name in ('bestfit.json', 'posterior.json', 'evidence.json', 'samples.json', 'samples.bin'):
                assert (tmp_path / 'one' / name).read_bytes() == (tmp_path / 'four' / name).read_bytes(), (name, coefficients)
            one, four = read_json(tmp_path / 'one', 'diagnostics.json'), read_json(tmp_path / 'four', 'diagnostics.json')
            for what in (one, four):
                del what['seconds'], what['threads']
            assert one == four
            # and again is again, to the byte, with the same seed; another seed, other draws
            run_core(core_build, tmp_path, spec, threads=4, out='again')
            assert (tmp_path / 'again' / 'samples.bin').read_bytes() == (tmp_path / 'four' / 'samples.bin').read_bytes()
            run_core(core_build, tmp_path, dict(spec, run={'name': 'x', 'seed': 10}), out='other')
            assert (tmp_path / 'other' / 'samples.bin').read_bytes() != (tmp_path / 'four' / 'samples.bin').read_bytes()


def two_modes_model(directory):
    """Two libraries of 30 templates, each on the points of one half of the
    observation, the parameter of a template its number; the data are 10 at
    the points 5, 25, 35 and 55. Only (5, 25) and (25, 5) fit all four; two
    conditions keep the corners (5, 5) and (25, 25) out. The two combinations
    are not next to each other, and every way between them is far worse:
    chains that start in one stay in it. (The model of core/tests/test_mcmc.cpp.)"""
    write_text(directory / 'obs.in', ['# x y error'] + ['%d %s 1' % (i, '10' if i in (5, 25, 35, 55) else '0') for i in range(60)])
    x = np.arange(60.0)
    first, second = np.zeros((30, 60)), np.zeros((30, 60))
    for t in range(30):
        first[t, t] = 1.0
        second[t, 30 + t] = 1.0
    write_ascii_library(directory / 'first.lib', x, first)
    write_ascii_library(directory / 'second.lib', x, second)
    return [('first', directory / 'first.lib'), ('second', directory / 'second.lib')]


def test_the_diagnostics_tell_of_chains_that_do_not_agree(core_build, tmp_path):
    components = two_modes_model(tmp_path)
    split_seen = 0
    for seed in range(1, 13):
        spec = specification(tmp_path / 'obs.in', components, run={'name': 'modes', 'seed': seed, 'threads': 2},
                             constraints=['(LIB1_PAR1 == 5) * (LIB2_PAR1 == 5) == 0', '(LIB1_PAR1 == 25) * (LIB2_PAR1 == 25) == 0'],
                             solver={'type': 'mcmc', 'mcmc': {'chains': 4, 'burn_in': 2000, 'draws': 3000}})
        run_core(core_build, tmp_path, spec, out='run')
        out = tmp_path / 'run'
        head, records = read_samples(out)
        where = []  # the mode every chain is in
        for chain in range(4):
            mine = records[records['chain'] == chain]['index']
            assert len(mine) == 3000 and len({(int(a), int(b)) for a, b in mine}) == 1  # a chain that found a mode is at it
            where.append((int(mine[0][0]), int(mine[0][1])))
        assert set(where) <= {(5, 25), (25, 5)}
        diagnostics = read_json(out, 'diagnostics.json')
        if len(set(where)) == 2:
            split_seen += 1
            assert diagnostics['split'] and not diagnostics['converged']
            for index in diagnostics['index']:  # the chains do not agree on the index: Rhat far from 1, or not finite at all
                what = index['what']
                assert (what['rhat'] is not None and what['rhat'] > 1.01) or what['rhat_infinite']
            assert diagnostics['chi2']['constant']  # the chi2 is the same in both: it alone would not tell
            assert len(diagnostics['clusters']) == 2
            for chain in range(4):
                assert max(diagnostics['clusters'][0]['share_by_chain'][chain], diagnostics['clusters'][1]['share_by_chain'][chain]) > 0.99
        else:
            assert not diagnostics['split'] and diagnostics['converged']
    assert split_seen >= 3  # four chains, each in either mode: apart in most of twelve runs


def test_constraints_and_upper_limits_go_through_the_run(core_build, tmp_path):
    components = smooth_model(tmp_path)
    obs = tmp_path / 'obs.in'
    # the third point an upper limit, the fourth left out
    rows = [line.split() for line in obs.read_text().splitlines() if not line.startswith('#')]
    write_text(obs, ['# flag column 4'] + [r[0] + ' ' + ('<1.0' if i == 2 else r[1]) + ' ' + r[2] + ' ' + ('u' if i == 2 else 'i' if i == 3 else 'd') for i, r in enumerate(rows)])
    # the first template of the first library is out, and its index has to be at least that of the second library
    spec = specification(obs, components, run={'name': 'limited'}, constraints=['LIB1_PAR1 GE 1', 'LIB1_PAR1 GE LIB2_PAR1'],
                         solver={'type': 'enumerate', 'enumerate': {'samples': 1000, 'keep_states': True}})
    run_core(core_build, tmp_path, spec)
    out = tmp_path / 'run_limited'
    assert template_posteriors(read_json(out, 'posterior.json'))[0][0] == 0
    head, records = read_samples(out)
    # 6 x 5 x 4 = 120 combinations, less the 20 with the first template, less the 24 with the first index under the second
    assert len(records) == 76
    assert all(a >= 1 and a >= b for a, b in records['index'][:, :2])
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['combinations'] == 120 and diagnostics['fitted'] == 76 and diagnostics['rejected'] == 44
    assert read_json(out, 'evidence.json')['log_allowed'] == pytest.approx(np.log(76 / 120), abs=1e-12)
    best = read_json(out, 'bestfit.json')
    assert best['points']['kind'] == ['detection', 'detection', 'upper limit', 'ignored'] + ['detection'] * 4
    # the chi2 of the best is what eval makes of it with the same observation
    indices = [component['index'] for component in best['components']]
    got = evaluate(core_build, tmp_path / 'eval', [library for _, library in components], obs, [indices])[0]
    assert got[3] == best['chi2']


def test_lvg_demo_and_the_old_table(core_build, lvg_dir):
    """The LVG demo, by the run: the best fit is the one v05 found; the old
    table of the run feeds the old plotting script, with the tables v05's
    table gave."""
    library = lvg_dir / L.LVG_LIB
    spec = specification(lvg_dir / 'lines.txt', [('cloud', library)], run={'name': 'lvg', 'seed': 42}, solver={'type': 'auto'},
                         outputs={'legacy_compat': True})
    run_core(core_build, lvg_dir, spec)
    out = lvg_dir / 'run_lvg'
    indices, coefficients, chi2 = T.fit_out_rows(L.BASELINE / 'lvg_demo' / 'fit.out')
    indices, chi2 = np.array(indices), np.array(chi2)
    best = read_json(out, 'bestfit.json')
    assert_printed_equal(best['chi2'], [chi2.min()])  # v05 has the best fit to the six digits it prints
    assert best['components'][0]['index'] == indices[chi2.argmin()] // header_key(library, 'NVAR1')
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['solver'] == 'enumerate' and diagnostics['fitted'] == L.LVG_N_TEMPLATES
    # the old table: every template once, the lowest chi2 first
    table = out / 'legacy' / 'fit.out'
    rows = np.array(T.numeric_rows(table))
    assert rows.shape[0] == L.LVG_N_TEMPLATES and np.all(np.diff(rows[:, 1]) >= 0)
    assert sorted((rows[:, 2] // header_key(library, 'NVAR1')).tolist()) == list(range(L.LVG_N_TEMPLATES))
    assert table.with_suffix('.out.info').read_text().splitlines()[0] == 'OBS = ' + str(lvg_dir / 'lines.txt')
    # the chi2 of the exact fit is never above that of the fit of v05, which stops short of the optimum where it
    # clamps a coefficient to 0: here within 4e-6 of it (in the sixth digit it prints), in every template
    frozen = np.array(T.numeric_rows(L.BASELINE / 'lvg_demo' / 'fit.out'))
    by_template = {int(row[2]): row for row in rows}
    worst = 0.0
    for row in frozen:
        mine = by_template[int(row[2])]
        assert mine[1] <= row[1] + 5e-7 * row[1]  # (to the six digits v05 prints: within half a unit of the last)
        worst = max(worst, (row[1] - mine[1]) / row[1])
    assert worst < 4e-6
    # the tables the old script makes of it are those it made of the table of v05, as close as the chi2 are
    L.run(L.lvg_plot(str(table)), lvg_dir)
    T.assert_tables_equal(out / 'legacy', L.BASELINE / 'lvg_demo' / 'plot', any_order=True, rtol=1e-5, atol=1e-9)


SED_CONSTRAINTS = (
    'LIB3_INDEX = LIB4_INDEX',
    'LIB5_NORM = ((LIB3_NORM*(10^LIB3_PAR3))+(LIB4_NORM*(10^LIB4_PAR3)))*40.31970/3750/10^2.4',
)


def test_sed_arp220_the_whole_space(core_build, sed_dir):
    """The configuration of the 2019 Arp220 run: every combination of it is
    gone through in seconds. The best of it is far below the best that the
    600 trials of v05 came near (chi2 1841); it is the fit eval makes of the
    same combination."""
    components = list(zip(('stellar', 'agn', 'warm_dust', 'cold_dust', 'radio'), [sed_dir / name for name in L.SED_LIBS]))
    spec = specification(sed_dir / 'fit_5.in', components, redshift=float(L.SED_REDSHIFT), run={'name': 'arp220', 'seed': 1, 'threads': 2},
                         constraints=list(SED_CONSTRAINTS), solver={'type': 'enumerate', 'enumerate': {'samples': 2000}})
    run_core(core_build, sed_dir, spec)
    out = sed_dir / 'run_arp220'
    best = read_json(out, 'bestfit.json')
    assert [component['index'] for component in best['components']] == [8, 2, 22, 22, 2]
    assert best['chi2'] == pytest.approx(587.4494541190669, rel=1e-12)
    frozen = np.array(T.numeric_rows(L.BASELINE / 'sed_arp220' / 'fit_5.mac.out'))
    assert best['chi2'] < frozen[:, 1].min() - 1000
    # the fit of the combination is the one eval makes of it: the coefficients, the radio one by its constraint
    got = evaluate(core_build, sed_dir / 'eval', [sed_dir / name for name in L.SED_LIBS], sed_dir / 'fit_5.in', [[8, 2, 22, 22, 2]],
                   redshift=L.SED_REDSHIFT, constraints=SED_CONSTRAINTS)[0]
    assert got[5] == best['chi2']
    np.testing.assert_array_equal(got[6:], [component['coefficient'] for component in best['components']])
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['fitted'] == 427680 and diagnostics['rejected'] == 0
    assert diagnostics['minima'][0]['indices'] == [8, 2, 22, 22, 2] and diagnostics['local_minima'] == 66
    posterior = read_json(out, 'posterior.json')
    by_template = template_posteriors(posterior)
    assert np.argmax(by_template[0]) == 8 and np.argmax(by_template[4]) == 2
    # the dust libraries share one grid point: the same posterior, as the constraint says
    np.testing.assert_allclose(by_template[2], by_template[3], rtol=1e-12, atol=0)
    # the units of the parameters are those the header says, under the names they stand under
    warm = posterior['components'][2]
    assert [p['name'] for p in warm['parameters']] == ['Umin', 'qPAH', 'lgLTIR', 'lgLFIR', 'fGDR']
    assert 'unit' not in warm['parameters'][0] and warm['parameters'][2]['unit'] == 'mJy*GHz'


def log_weight_by_hand(templates, y, error, prior_max):
    """The logarithm of the integral over [0, prior_max] of exp(-chi2(a)/2) da, less that of the prior's volume, as numpy and scipy have
    it: the likelihood is Gaussian in the coefficients (about their unconstrained weighted least squares, with its covariance), and
    what is left is the chance that they lie within the prior -- the distribution function of a correlated normal variable within a
    box, which scipy has by the method of Genz (another way than the core's)."""
    import scipy.stats
    design = np.array(templates).T / error[:, None]
    at = np.linalg.lstsq(design, y / error, rcond=None)[0]
    chi2 = np.sum((y / error - design @ at) ** 2)
    covariance = np.linalg.inv(design.T @ design)
    scale = np.sqrt(np.diag(covariance))
    chance = scipy.stats.multivariate_normal.cdf((np.array(prior_max) - at) / scale, mean=np.zeros(len(at)), cov=covariance / np.outer(scale, scale),
                                                lower_limit=-at / scale, abseps=1e-9, releps=1e-8, maxpts=2000000 * len(at), rng=np.random.default_rng(1))
    return -0.5 * chi2 + 0.5 * len(at) * np.log(2.0 * np.pi) + 0.5 * np.log(np.linalg.det(covariance)) - np.sum(np.log(prior_max)) + np.log(chance)


INTEGRATED = {'mode': 'marginal', 'prior_max': [4.0, 3.0, 2.0]}


def test_the_coefficients_integrated_out(core_build, tmp_path):
    """The coefficients are integrated out over a flat prior: every combination's weight is the integral of exp(-chi2(a)/2) over it,
    as numpy and scipy have it on their own; the posterior, the evidence and the best follow from these weights; the profile is written
    next to them, and is what it is without the integration."""
    components = smooth_model(tmp_path)
    spec = specification(tmp_path / 'obs.in', components, run={'name': 'integrated', 'threads': 3}, coefficients=INTEGRATED,
                         solver={'type': 'enumerate', 'enumerate': {'samples': 4000, 'keep_states': True}}, outputs={'legacy_compat': True})
    run_core(core_build, tmp_path, spec)
    out = tmp_path / 'run_integrated'
    head, records = read_samples(out)
    assert head['count'] == 120 and head['weighted'] and 'profile_chi2' in records.dtype.names
    _, libraries = smooth_templates()
    _, y, error = observation(tmp_path / 'obs.in')
    diagnostics = read_json(out, 'diagnostics.json')
    # every combination is fitted; those whose weight cannot come near the best one's are left at the bound of it
    integrated = records['weight'] > 0
    assert diagnostics['fitted'] == 120 and diagnostics['not_integrated'] == 120 - diagnostics['coefficients']['integrated']
    assert diagnostics['coefficients']['mode'] == 'marginal' and 0 < diagnostics['coefficients']['integrated'] <= 120
    assert np.all(records['weight'][~integrated] == 0) and diagnostics['not_integrated'] > 50
    # the weight of every combination that has any: the integral over the prior of the coefficients
    for record in records[integrated]:
        templates = [libraries[j][i] for j, i in enumerate(record['index'])]
        wanted = log_weight_by_hand(templates, y, error, INTEGRATED['prior_max'])
        assert -0.5 * record['chi2'] == pytest.approx(wanted, abs=5e-4), record['index']
    # the posterior, the evidence and the best from them
    least = records['chi2'][integrated].min()
    weight = np.where(integrated, np.exp(-0.5 * (records['chi2'].astype(float) - least)), 0.0)  # the others count as nothing
    np.testing.assert_allclose(weight / weight.sum(), records['weight'], rtol=1e-10, atol=1e-15)
    evidence = read_json(out, 'evidence.json')
    assert evidence['log_z'] == pytest.approx(-0.5 * least + np.log(weight.sum()) - np.log(120), rel=1e-12)
    assert 'integrated out' in evidence['note']
    posterior = read_json(out, 'posterior.json')
    assert posterior['coefficients'].startswith('integrated out')
    best = read_json(out, 'bestfit.json')
    assert best['marginal']['log_weight'] == -0.5 * least and best['marginal']['integrated']
    numbers = records['index'][:, 0] * 20 + records['index'][:, 1] * 4 + records['index'][:, 2]
    assert best['number'] == numbers[records['chi2'].argmin()]
    # chi2 is the profile's at the best combination, with the coefficients: the fit of the points
    assert best['chi2'] == records['profile_chi2'][records['chi2'].argmin()]
    assert np.sum(np.array(best['points']['residual']) ** 2) == pytest.approx(best['chi2'], rel=1e-12)
    # the profile of every combination is what it is without the integration, and the table of v05 is made of it
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'plain'},
                                                solver={'type': 'enumerate', 'enumerate': {'keep_states': True}}))
    _, plain = read_samples(tmp_path / 'run_plain')
    np.testing.assert_array_equal(records['profile_chi2'], plain['chi2'])
    assert least > records['profile_chi2'].min()  # -2 ln of a weight is not the profile's chi2: the prior's volume and the Occam factor are in it
    plain_posterior = read_json(tmp_path / 'run_plain', 'posterior.json')
    for component, plain in zip(posterior['components'], plain_posterior['components']):
        assert component['min_chi2'] == plain['min_chi2']  # the profile's, as without the integration
        assert min(v for v in component['delta_from_best'] if v is not None) == pytest.approx(0.0, abs=1e-12)
        for parameter, had in zip(component['parameters'], plain['parameters']):
            assert parameter['min_chi2'] == had['min_chi2']
            assert min(v for v in parameter['delta_from_best'] if v is not None) == pytest.approx(0.0, abs=1e-12)
    assert min(v for v in plain_posterior['components'][0]['delta_from_best'] if v is not None) == pytest.approx(0.0, abs=1e-12)  # in the profile: the chi2 over the best
    rows = np.array(T.numeric_rows(out / 'legacy' / 'fit.out'))
    assert np.all(np.diff(rows[:, 1]) >= 0) and np.isclose(rows[:, 1].min(), records['profile_chi2'].min())
    # the weights are not the profile's: what the two say of the templates is not the same, and both are had
    integrated_by_template, profile_by_template = template_posteriors(posterior), template_posteriors(read_json(tmp_path / 'run_plain', 'posterior.json'))
    assert not np.allclose(integrated_by_template[0], profile_by_template[0], rtol=0, atol=1e-4)

    # a prior twice as wide: of a combination whose likelihood lies well inside the narrower one, the weight is 2^-3 of what it was
    # (the prior's density is that much smaller); and no combination weighs less than it did, for the wider prior holds the narrower
    wider = dict(INTEGRATED, prior_max=[2.0 * limit for limit in INTEGRATED['prior_max']])
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'wider'}, coefficients=wider,
                                                solver={'type': 'enumerate', 'enumerate': {'keep_states': True}}))
    _, wide = read_samples(tmp_path / 'run_wider')
    matter = weight > 1e-3 * weight.max()
    np.testing.assert_allclose(0.5 * (wide['chi2'][matter] - records['chi2'][matter]), 3.0 * np.log(2.0), rtol=1e-12, atol=1e-12)
    wider_log_z = read_json(tmp_path / 'run_wider', 'evidence.json')['log_z']
    assert evidence['log_z'] - 3.0 * np.log(2.0) - 1e-12 <= wider_log_z <= evidence['log_z'] - 3.0 * np.log(2.0) + 0.5

    # the chains and the nested sampling on the same weights: the posterior and the evidence of the exact one
    exact = template_posteriors(posterior)
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'chains', 'seed': 11}, coefficients=INTEGRATED,
                                                solver={'type': 'mcmc', 'mcmc': {'chains': 4, 'burn_in': 2000, 'draws': 10000}}))
    out = tmp_path / 'run_chains'
    for found, truth in zip(template_posteriors(read_json(out, 'posterior.json')), exact):
        np.testing.assert_allclose(found, truth, rtol=0, atol=0.03)
    diagnostics = read_json(out, 'diagnostics.json')
    assert diagnostics['converged'] and diagnostics['coefficients']['integrated'] > 0 and diagnostics['coefficients']['bounded'] > 0
    assert read_json(out, 'bestfit.json')['marginal']['log_weight'] == -0.5 * least
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'nested', 'seed': 11}, coefficients=INTEGRATED,
                                                solver={'type': 'nested', 'nested': {'live_points': 1000, 'runs': 4, 'samples': 10000}}))
    out = tmp_path / 'run_nested'
    found = read_json(out, 'evidence.json')
    assert abs(found['log_z'] - evidence['log_z']) < 4 * found['log_z_error']
    for had, truth in zip(template_posteriors(read_json(out, 'posterior.json')), exact):
        np.testing.assert_allclose(had, truth, rtol=0, atol=0.08)

    # by the automatic choice: the bounds of every combination first, then the enumeration (it costs little here)
    run_core(core_build, tmp_path, specification(tmp_path / 'obs.in', components, run={'name': 'auto'}, coefficients=INTEGRATED))
    diagnostics = read_json(tmp_path / 'run_auto', 'diagnostics.json')
    assert diagnostics['solver'] == 'enumerate' and diagnostics['choice']['chosen'] == 'enumerate'
    bounds = diagnostics['choice']['bounds']
    # (what would be integrated by its bound: one that turns out to be worth exactly nothing is left out all the same)
    assert bounds['fitted'] == 120 and diagnostics['coefficients']['integrated'] <= sum(bounds['to_integrate']) <= diagnostics['coefficients']['integrated'] + 5
    assert bounds['floor'] == pytest.approx(least + 60.0, rel=1e-12)
    assert read_json(tmp_path / 'run_auto', 'evidence.json')['log_z'] == pytest.approx(evidence['log_z'], rel=1e-12)


def test_the_coefficients_integrated_out_with_constraints(core_build, tmp_path):
    """With conditions among the combinations and a coefficient tied to another: the weight is the integral over the free coefficients,
    the tied one following them."""
    components = smooth_model(tmp_path)
    prior = [4.0, 3.0, 2.0]
    spec = specification(tmp_path / 'obs.in', components, run={'name': 'tied'}, constraints=['LIB3_INDEX = LIB2_INDEX', 'LIB3_NORM = 2 * LIB2_NORM', 'LIB1_PAR1 GE 1'],
                         coefficients={'mode': 'marginal', 'prior_max': prior}, solver={'type': 'enumerate', 'enumerate': {'keep_states': True}})
    run_core(core_build, tmp_path, spec)
    head, records = read_samples(tmp_path / 'run_tied')
    assert head['count'] == 20  # 5 x 4: the first template of the first library is out, and the third library follows the second (4 templates)
    _, libraries = smooth_templates()
    _, y, error = observation(tmp_path / 'obs.in')
    for record in records:
        assert record['index'][1] == record['index'][2] and record['coefficient'][2] == pytest.approx(2.0 * record['coefficient'][1], rel=1e-12)
        # one coefficient less: the third library's column is twice the second's, by the tie
        if record['weight'] > 0:  # (the others are left at the bound of their weight)
            templates = [libraries[0][record['index'][0]], libraries[1][record['index'][1]] + 2.0 * libraries[2][record['index'][2]]]
            wanted = log_weight_by_hand(templates, y, error, [prior[0], prior[1]])
            assert -0.5 * record['chi2'] == pytest.approx(wanted, abs=5e-4), record['index']
    # with an upper limit among the points the likelihood is not Gaussian in the coefficients: refused
    obs = tmp_path / 'limited.in'
    rows = [line.split() for line in (tmp_path / 'obs.in').read_text().splitlines() if not line.startswith('#')]
    write_text(obs, [r[0] + ' <' + r[1] + ' ' + r[2] + ' u' for r in rows[:1]] + [' '.join(r) + ' d' for r in rows[1:]])
    result = run_core(core_build, tmp_path, dict(spec, observation={'file': str(obs)}), out='no', check=False)
    assert result.returncode == 1 and 'upper limits among the points' in result.stdout


def test_what_is_refused_in_a_specification(core_build, tmp_path):
    components = smooth_model(tmp_path)
    obs = tmp_path / 'obs.in'
    good = specification(obs, components)
    run_core(core_build, tmp_path, good, out='ok')
    library = str(components[0][1])
    bad = [
        ({}, 'has no "michifmt"'),
        (dict(good, michifmt='MICHI2-LIB'), 'michifmt is not "MICHI2-RUN"'),
        (dict(good, version=2), 'version is not 1'),
        (dict(good, something_else=1), 'which is not known'),
        (dict(good, run={'seed': -1}), 'seed is 0 up to 4294967295'),
        (dict(good, run={'threads': -2}), 'threads is 0'),
        (dict(good, observation={'file': str(obs), 'stretch': 0}), 'stretch is above 0'),
        (dict(good, observation={'file': str(obs), 'redshift': -1}), 'redshift is above -1'),
        (dict(good, observation={'stretch': 1.0}), 'has no "file"'),
        (dict(good, components=[{'name': 'a', 'library': library}, {'name': 'a', 'library': library}]), 'has the name of another one'),
        (dict(good, components=[]), 'at least one'),
        (dict(good, constraints='LIB1_PAR1 GE 1'), 'constraints is a list'),
        (dict(good, coefficients={'non_negative': False}), 'not made yet'),
        (dict(good, coefficients={'mode': 'guess'}), 'is not one of profile, marginal'),
        (dict(good, coefficients={'mode': 'marginal'}), 'it needs prior_max'),
        (dict(good, coefficients={'mode': 'marginal', 'prior_max': [1.0]}), 'one number for every component'),
        (dict(good, coefficients={'mode': 'marginal', 'prior_max': [1.0, 2.0, 'three']}), 'is not above 0 for component powers'),
        (dict(good, coefficients={'mode': 'marginal', 'prior_max': [1.0, 0.0, 1.0]}), 'is not above 0 for component bumps'),
        (dict(good, coefficients={'mode': 'profile', 'prior_max': [1.0, 1.0, 1.0]}), 'prior_max goes with the mode marginal'),
        (dict(good, coefficients={'mode': 'marginal', 'prior_max': 2.0}), 'a list of one number for every component'),
        (dict(good, solver={'type': 'guess'}), 'is not one of auto, enumerate, mcmc, nested'),
        (dict(good, solver={'budget_seconds': 0}), 'budget_seconds is above 0'),
        (dict(good, solver={'mcmc': {'chains': 0}}), 'chains, draws and thin are 1 or more'),
        (dict(good, solver={'mcmc': {'jump': 1}}), 'jump is 0 up to less than 1'),
        (dict(good, solver={'nested': {'live_points': 1}}), 'live_points are 2 or more'),
        (dict(good, solver={'nested': {'tolerance': -1}}), 'tolerance is 0 or more'),
        (dict(good, outputs={'legacy_compat': 'yes'}), 'legacy_compat is not true or false'),
        (dict(good, solver={'nested': {'max_iterations': 5}}), 'not known'),
        (dict(good, run={'seed': 'one'}), 'seed is not a whole number'),
        # two constraints that assign one index or norm: the second would replace the first, and a tie be lost (v05 went on)
        (dict(good, constraints=['LIB1_INDEX = LIB2_INDEX', 'LIB1_INDEX EQ 2']),
         '"LIB1_INDEX EQ 2" assigns LIB1_INDEX, which constraint "LIB1_INDEX = LIB2_INDEX" assigns too'),
        (dict(good, constraints=['LIB1_NORM = LIB2_NORM', 'LIB1_NORM = 3']), '"LIB1_NORM = 3" assigns LIB1_NORM, which constraint "LIB1_NORM = LIB2_NORM"'),
    ]
    for spec, message in bad:
        result = run_core(core_build, tmp_path, spec, check=False)
        assert result.returncode == 1, (spec, result.stdout)
        assert message in result.stdout, (message, result.stdout)
    # a tie, and a condition on the tied index: nothing is assigned twice, and the fit goes on
    run_core(core_build, tmp_path, dict(good, constraints=['LIB2_INDEX = LIB3_INDEX', 'LIB2_INDEX GE 1']), out='tied')
    # not JSON at all, and a file that is not there
    (tmp_path / 'broken.json').write_text('{"michifmt": "MICHI2-RUN",')
    core = [str(core_build / 'michi2-core'), 'run']
    result = subprocess.run(core + ['--spec', 'broken.json'], cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode == 1 and 'is not JSON' in result.stdout
    result = subprocess.run(core + ['--spec', 'nowhere.json'], cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode == 1 and 'cannot read' in result.stdout
    # the command line
    result = subprocess.run(core, cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode == 2
    result = subprocess.run(core + ['--spec', 'spec.json', '--what', 'x'], cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode == 2 and 'not an option of run' in result.stdout
    result = subprocess.run(core + ['--spec', 'spec.json', '--threads', 'two'], cwd=str(tmp_path), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    assert result.returncode == 2 and '--threads needs a number' in result.stdout
