"""The grid of a recipe made fine about the best fit of a run (`michi2 makelib lvg --refine`): the window of the
old step about the values of the best components, the values clamped to the old range, an axis no component
carries left as it is, and what is wrong said."""

import json

import pytest
import yaml

from michi2.makelib._expression import RecipeError
from michi2.makelib._refine import refine_recipe

# A recipe of the shape the line ladders have: three axes of the grid, one of the parameters of the
# templates an axis (the text of the header says which), the values of the axis of the temperature
# by first, last and step, the others one by one.
RECIPE = {
    'kind': 'lvg',
    'name': 'toy',
    'radex': None,
    'data_dir': None,
    'formats': ['ascii'],
    'redshift': 0.0,
    'distance_mpc': 10.0,
    'grid': {
        'X_CICO': [1.0e-5, 1.0e-3, 1.0e-1],
        'log_n_H2': [2.0, 3.0, 4.0, 5.0],
        'log_T_kin': {'first': 0.7, 'last': 3.0, 'step': 0.2},
    },
    'model': {'T_kin': '10**log_T_kin', 'n_H2': '10**log_n_H2', 'tkc': '2.0*1.380658e-16/2.99792458e10/2.99792458e10',
              'line_width': 5.0, 'T_background': '2.73*(1+z)', 'column_H2': 'sig(line_width*n_H2*1e18, 10)', 'area_kpc2': 1.0},
    'partners': [{'name': 'o-H2', 'density': '0.75*n_H2'}, {'name': 'p-H2', 'density': '0.25*n_H2'}],
    'species': [{'name': 'CO', 'id': 101, 'data': 'co.dat', 'abundance': 8e-05,
                 'column': 'sig(column_H2*abundance, 10)', 'frequency': [100, 1900]}],
    'derived': {'omega': 'area_kpc2*1e6/(distance_mpc*1e6)**2',
                'S_species': 'T_RJ*tkc*(frequency*1e9)**2*1.0645*line_width*1e23*omega*(1+z)'},
    'library': {
        'channel': {'name': 'X_species', 'value': 'id*1e6 + J_upper*1e3 + J_low', 'format': '%-12.0f'},
        'template': {'name': 'S_species', 'value': 'S_species', 'format': '%15.6e'},
        'parameters': [
            {'name': 'T_Kin', 'value': 'T_kin', 'format': '%10g', 'text': 'T_{kin}', 'grid': 'log_T_kin'},
            {'name': 'n_H_2', 'value': 'n_H2', 'format': '%15.6e', 'text': 'n_{H_2}', 'grid': 'log_n_H2'},
            {'name': 'X_CICO', 'value': 'X_CICO', 'format': '%12.3e', 'text': 'X_{CICO}', 'grid': 'X_CICO'},
            {'name': 'ID_species', 'value': 'id', 'format': '%12d', 'text': 'ID_{species}'},
        ],
    },
    'run': {'on_failure': 'stop', 'on_nonconvergence': 'keep'},
}


def a_bestfit(*components):
    """The bestfit.json of a fit of the library of the recipe above: the values of the parameters of the
    grid are on the grid, the rest of the parameters of the template with them."""
    return {'components': [{'name': name, 'index': 0, 'coefficient': 1.0, 'parameters': [
        {'name': 'T_{kin}', 'value': values[0]}, {'name': 'n_{H_2}', 'value': values[1]}, {'name': 'X_{CICO}', 'value': values[2]},
        {'name': 'ID_{species}', 'value': 101.0}]} for name, values in components]}


@pytest.fixture
def recipe(tmp_path):
    path = tmp_path / 'toy.yaml'
    path.write_text(yaml.safe_dump(RECIPE, sort_keys=False))  # the order of the grid, as a recipe of one's own has it
    return path


def bestfit_of(tmp_path, *components):
    tmp_path.mkdir(parents=True, exist_ok=True)
    path = tmp_path / 'bestfit.json'
    path.write_text(json.dumps(a_bestfit(*components)))
    return path


def the_grid(path):
    return yaml.safe_load(path.read_text())['grid']


def test_the_window_and_the_count(recipe, tmp_path):
    """The window of 1.5 of the old step about the best, seven values of the old step divided by 4; a range
    axis and a list axis alike."""
    bestfit = bestfit_of(tmp_path, ('cloud', (10.0, 1000.0, 1.0e-3)))
    path, made = refine_recipe(recipe, bestfit, 1.5, 4, None, tmp_path, log=lambda text: None)
    grid = the_grid(path)
    assert made == ['X_CICO', 'log_n_H2', 'log_T_kin']  # the axes made fine, in the order of the grid
    # T: the best 10 K is nearest of the grid at 10**0.9 = 7.94 K, the axis 0.9, the step 0.2: 0.9 -/+ 0.15
    assert grid['log_T_kin'][0] == pytest.approx(0.75) and grid['log_T_kin'][-1] == pytest.approx(1.05)
    assert len(grid['log_T_kin']) == 7
    assert all(a < b for a, b in zip(grid['log_T_kin'], grid['log_T_kin'][1:]))
    # n: the best 1000 is log10 = 3.0, the old step 1.0: 3.0 -/+ 0.75
    assert grid['log_n_H2'][0] == pytest.approx(2.25) and grid['log_n_H2'][-1] == pytest.approx(3.75)
    assert len(grid['log_n_H2']) == 7
    # X: the best 1e-3, on a line of a ratio of 100 one to the next: -3.0 -/+ 0.75 of the step of 2.0 dex
    assert grid['X_CICO'][0] == pytest.approx(10.0 ** -4.5) and grid['X_CICO'][-1] == pytest.approx(10.0 ** -1.5)
    assert len(grid['X_CICO']) == 7
    assert all(a < b for a, b in zip(grid['X_CICO'], grid['X_CICO'][1:]))


def test_the_window_is_clamped_and_the_edge_is_said(recipe, tmp_path, capsys):
    """A best at an end of the old range: the window clamps into the range, and it is said, for the fit
    may want the range of the axis wider."""
    bestfit = bestfit_of(tmp_path, ('cloud', (100.0, 10.0, 1.0e-5)))  # T of 100 K nearest of the grid at 10**1.9 = 79.4 K; n of 10 cm-3 nearest of the grid at 10**2.0, the low end; X at the low end
    said = []
    path, _ = refine_recipe(recipe, bestfit, 1.5, 4, None, tmp_path, log=said.append)
    grid = the_grid(path)
    assert grid['X_CICO'][0] == 1.0e-5  # clamped to the old low end
    assert grid['log_T_kin'][0] == pytest.approx(1.75) and grid['log_T_kin'][-1] == pytest.approx(2.05)  # of the axis 1.9, unclamped
    assert grid['log_n_H2'][0] == pytest.approx(2.0) and grid['log_n_H2'][-1] == pytest.approx(2.75)  # the window of the low end, clamped
    assert any('stands at the low end' in line and 'grid.X_CICO' in line for line in said)
    assert any('stands at the low end' in line and 'grid.log_n_H2' in line for line in said)
    assert grid['log_n_H2'] == sorted(grid['log_n_H2']) and grid['X_CICO'] == sorted(grid['X_CICO'])
    # a value of no template of the recipe: said of, and the window about the nearest all the same
    said = []
    bestfit = bestfit_of(tmp_path, ('cloud', (1.0e6, 1000.0, 1.0e-3)))
    refine_recipe(recipe, bestfit, 1.5, 4, None, tmp_path, log=said.append)
    assert any('is not on this axis of the recipe' in line and 'grid.log_T_kin' in line for line in said)


def test_an_axis_no_component_carries_is_left(recipe, tmp_path):
    """The axis of the density, when the best fit says nothing of it (a name of a parameter the recipe has no
    grid: for is not one): what is not of the grid stays."""
    bestfit = tmp_path / 'only_t.json'
    bestfit.write_text(json.dumps({'components': [{'name': 'cloud', 'index': 0, 'coefficient': 1.0,
                                                   'parameters': [{'name': 'T_{kin}', 'value': 10.0}]}]}))
    path, made = refine_recipe(recipe, bestfit, 1.5, 4, None, tmp_path, log=lambda text: None)
    grid = the_grid(path)
    assert made == ['log_T_kin']
    assert grid['log_n_H2'] == [2.0, 3.0, 4.0, 5.0] and grid['X_CICO'] == [1.0e-5, 1.0e-3, 1.0e-1]
    assert grid['log_T_kin'][0] == pytest.approx(0.75) and grid['log_T_kin'][-1] == pytest.approx(1.05)


def test_about_one_component_of_two_that_sit_far_apart(recipe, tmp_path):
    """Two clouds that sit far apart: about one of them alone the window is narrow; about both it takes the
    both of them in. The values the constraints hold equal come out the same, a component at a time."""
    for name, components in [('both', [('cloud_a', (10.0, 100.0, 1.0e-5)), ('cloud_b', (400.0, 100000.0, 1.0e-5))]),
                             ('of_a', [('cloud_a', (10.0, 100.0, 1.0e-5))]), ('of_b', [('cloud_b', (400.0, 100000.0, 1.0e-5))])]:
        bestfit_of(tmp_path / name, *components)
    wide, _ = refine_recipe(recipe, tmp_path / 'both' / 'bestfit.json', 1.5, 4, None, tmp_path / 'wide', log=lambda text: None)
    of_a, _ = refine_recipe(recipe, tmp_path / 'of_a' / 'bestfit.json', 1.5, 4, 'cloud_a', tmp_path / 'wide' / 'of_a', log=lambda text: None)
    of_b, _ = refine_recipe(recipe, tmp_path / 'of_b' / 'bestfit.json', 1.5, 4, 'cloud_b', tmp_path / 'wide' / 'of_b', log=lambda text: None)
    grid_wide, grid_a, grid_b = the_grid(wide), the_grid(of_a), the_grid(of_b)
    assert len(grid_wide['log_T_kin']) == len(grid_a['log_T_kin']) == len(grid_b['log_T_kin']) == 7
    assert grid_a['log_T_kin'][-1] < grid_b['log_T_kin'][0]  # the two windows do not meet, though one wide does
    assert grid_a['X_CICO'] == grid_b['X_CICO']  # the abundance the two share: the same values, bit for bit
    assert grid_a['log_n_H2'] != grid_b['log_n_H2']


def test_the_recipe_written_is_read_again(recipe, tmp_path):
    """What is written is a recipe of the kind again: it is read, and its grid is of lines that climb."""
    from michi2.makelib import load
    bestfit = bestfit_of(tmp_path, ('cloud', (10.0, 1000.0, 1.0e-3)))
    path, _ = refine_recipe(recipe, bestfit, 1.5, 4, None, tmp_path, log=lambda text: None)
    loaded, _ = load(path)
    assert loaded.name == 'toy' and [values for _, values in loaded.axes][0][0] > 0


def test_what_is_wrong_is_said(recipe, tmp_path):
    """No bestfit.json, one that is not JSON, a component that is not there, a recipe of no library.parameters,
    a best whose parameters are none of the grid: said, not a traceback."""
    with pytest.raises(RecipeError, match='there is no bestfit'):
        refine_recipe(recipe, tmp_path / 'nothing', log=lambda text: None)
    other = tmp_path / 'other.json'
    other.write_text('not json at all')
    with pytest.raises(RecipeError, match='not JSON'):
        refine_recipe(recipe, other, log=lambda text: None)
    with pytest.raises(RecipeError, match='no component called'):
        refine_recipe(recipe, bestfit_of(tmp_path, ('cloud', (10.0, 1000.0, 1.0e-3))), 1.5, 4, 'no_such_cloud', tmp_path,
                      log=lambda text: None)
    bare = tmp_path / 'bare.yaml'
    bare.write_text(yaml.safe_dump({'kind': 'lvg', 'name': 'bare', 'grid': {'T_kin': [5.0, 20.0]}}))
    with pytest.raises(RecipeError, match='library.parameters'):
        refine_recipe(bare, bestfit_of(tmp_path, ('cloud', (10.0, 1000.0, 1.0e-3))), log=lambda text: None)
    nobody = {'components': [{'name': 'cloud', 'index': 0, 'coefficient': 1.0, 'parameters': [{'name': 'no such one', 'value': 1.0}]}]}
    path = tmp_path / 'nobody.json'
    path.write_text(json.dumps(nobody))
    with pytest.raises(RecipeError, match='none of the parameters'):
        refine_recipe(recipe, path, log=lambda text: None)


def test_the_command_line_makes_the_fine_library(tmp_path, monkeypatch):
    """`michi2 makelib lvg --recipe ... --refine ...`: the recipe is refined into the directory of the library,
    and the library is made of the fine grid (a RADEX made for the tests, as the tests of makelib have)."""
    import sys
    from pathlib import Path

    from michi2.cli import main

    REPO = Path(__file__).resolve().parents[1]
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (REPO / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('co.dat', 'catom.dat'):
        (data / name).write_text('!MOLECULE\n%s\n' % name)
    recipe = tmp_path / 'toy.yaml'
    recipe.write_text(yaml.safe_dump(RECIPE, sort_keys=False))
    bestfit = bestfit_of(tmp_path, ('cloud', (10.0, 1000.0, 1.0e-3)))
    out = tmp_path / 'fine'
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--refine', str(bestfit), '--refine-span', '1.5',
                 '--refine-step', '4', '--out', str(out), '--radex', str(executable), '--data-dir', str(data)]) == 0
    written = out / 'recipe.refined.yaml'
    assert written.is_file()
    grid = the_grid(written)
    assert len(grid['log_T_kin']) == len(grid['log_n_H2']) == len(grid['X_CICO']) == 7
    library = out / 'toy.lvg'
    assert library.is_file()
    header = library.read_text()
    assert 'NVAR2 = 343' in header  # 7 x 7 x 7 templates, of the fine grid


def test_the_fit_refines_its_libraries_by_itself(tmp_path, monkeypatch):
    """`adaptive` (the levels of the grid, of the trial of 2026-12-23): the fit makes the library of every
    component fine about the best of the last and fits again, while the chi2 falls by the gain said --
    of an observation the library fits as it is, the chi2 cannot fall: one level of the grid, and the
    fit stands. What the level did is in adaptive/level_2/ of the run."""
    import sys
    from pathlib import Path

    import yaml
    from michi2.cli import main

    REPO = Path(__file__).resolve().parents[1]
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (REPO / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('co.dat', 'catom.dat'):
        (data / name).write_text('!MOLECULE\n%s\n' % name)
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    recipe = tmp_path / 'toy.yaml'
    recipe.write_text(yaml.safe_dump(RECIPE, sort_keys=False))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'coarse'), '--formats', 'ascii']) == 0
    library = next((tmp_path / 'coarse').glob('*.lvg'))
    lines = [line for line in library.read_text().splitlines() if line and line[0].isdigit()]
    out = tmp_path / 'lines.txt'
    factors = [0.93, 1.11, 1.05]  # not a template as it is: the chi2 of the fit is above 0, its intervals have a width to them
    with open(out, 'w') as stream:
        stream.write('# code  flux  err  name\n')
        for k, row in enumerate(lines[:3]):
            words = row.split()
            stream.write('%s  %s  %s  LINE\n' % (words[0], float(words[1]) * factors[k], abs(float(words[1]) * factors[k]) / 10))
    config = tmp_path / 'fit.yaml'
    config.write_text(yaml.safe_dump({
        'fit_type': 'lvg', 'run': {'name': 'adaptive', 'output_dir': 'output', 'seed': 1, 'threads': 0},
        'observation': {'file': str(out), 'redshift': 0.0},
        'components': [{'name': 'cloud', 'library': str(library)}], 'constraints': [],
        'coefficients': {'non_negative': True, 'mode': 'profile'},
        'solver': {'type': 'enumerate', 'budget_seconds': 60.0},
        'adaptive': {'max_levels': 3, 'min_chi2_gain': 0.1, 'span': 2.0, 'step': 4.0},
        'outputs': {'tables': ['csv'], 'plots': True, 'legacy_compat': False, 'old_tables': False},
        'lvg': {'distance_mpc': 10.0, 'helium_factor': 1.36}, 'batch': {},
    }, sort_keys=False))
    assert main(['lvg', 'fit', str(config)]) == 0
    level_2 = tmp_path / 'output' / 'adaptive' / 'level_2'
    assert (level_2 / 'core' / 'bestfit.json').is_file()
    assert list((level_2 / 'library_0').glob('*.lvg')), 'the refined library of the level is there'
    assert not (tmp_path / 'output' / 'adaptive' / 'level_4').exists(), 'no more levels than adaptive.max_levels says'
    said = (tmp_path / 'output' / 'run.resolved.yaml').read_text()
    assert 'adaptive' in said  # what the levels did is said in the configuration as it was used
    plots = tmp_path / 'output' / 'plots'
    for level in (1, 2, 3):  # the corner of every level, gathered in the plots of the run
        assert (plots / ('corner_density_level_%d.pdf' % level)).is_file()
    assert (plots / 'corner_levels.pdf').is_file(), 'the levels one over the other'


def test_the_chains_refine_and_drop_the_starts_of_the_grid_before(tmp_path, monkeypatch):
    """A fit by chains on the levels of the grid: the chains run at every level, and the combinations
    the configuration gave them for a start are of the FIRST grid alone -- they are dropped from the
    refined levels, whose grids number their templates anew (a number of a grid before is a template
    of another in the grid of this level). The corners of the levels stand in the plots of the run."""
    import sys
    from pathlib import Path

    import yaml
    from michi2.cli import main

    REPO = Path(__file__).resolve().parents[1]
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (REPO / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('co.dat', 'catom.dat'):
        (data / name).write_text('!MOLECULE\n%s\n' % name)
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    recipe = tmp_path / 'toy.yaml'
    recipe.write_text(yaml.safe_dump(RECIPE, sort_keys=False))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'coarse'), '--formats', 'ascii']) == 0
    library = next((tmp_path / 'coarse').glob('*.lvg'))
    lines = [line for line in library.read_text().splitlines() if line and line[0].isdigit()]
    out = tmp_path / 'lines.txt'
    with open(out, 'w') as stream:
        stream.write('# code  flux  err  name\n')
        for k, row in enumerate(lines[:3]):
            words = row.split()
            stream.write('%s  %s  %s  LINE\n' % (words[0], float(words[1]) * 0.98, abs(float(words[1]) * 0.98) / 10))
    config = tmp_path / 'fit.yaml'
    config.write_text(yaml.safe_dump({
        'fit_type': 'lvg', 'run': {'name': 'adaptive_chains', 'output_dir': 'output', 'seed': 1, 'threads': 0},
        'observation': {'file': str(out), 'redshift': 0.0},
        'components': [{'name': 'cloud', 'library': str(library)}], 'constraints': [],
        'coefficients': {'non_negative': True, 'mode': 'profile'},
        'solver': {'type': 'mcmc', 'mcmc': {'chains': 2, 'burn_in': 100, 'draws': 300, 'start_combinations': [10, 100]}},
        'adaptive': {'max_levels': 2, 'min_chi2_gain': 0.1, 'span': 2.0, 'step': 4.0},
        'outputs': {'tables': ['csv'], 'plots': True, 'legacy_compat': False, 'old_tables': False},
        'lvg': {'distance_mpc': 10.0, 'helium_factor': 1.36}, 'batch': {},
    }, sort_keys=False))
    assert main(['lvg', 'fit', str(config)]) == 0
    level_2 = tmp_path / 'output' / 'adaptive' / 'level_2'
    assert (level_2 / 'core' / 'bestfit.json').is_file()
    said = (level_2 / 'run.resolved.yaml').read_text()
    assert 'start_combinations' not in said, 'the starts of the grid before are not the starts of this grid'
    plots = tmp_path / 'output' / 'plots'
    assert (plots / 'corner_levels.pdf').is_file(), 'the corners of the levels, one over the other'
    assert (plots / 'corner_density_level_1.pdf').is_file() and (plots / 'corner_density_level_2.pdf').is_file()


def test_the_files_of_the_levels_are_in_the_provenance(tmp_path, monkeypatch):
    """An adaptive run says in the provenance of its run.resolved.yaml what the levels made -- the refined
    recipes and the libraries of every level, by their content --, that an audit afterwards does not go
    through the directories of the levels."""
    import sys
    from pathlib import Path

    from michi2.cli import main
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (Path(__file__).resolve().parents[1] / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    data = tmp_path / 'data'
    data.mkdir()
    for name in ('co.dat', 'catom.dat'):
        (data / name).write_text('!MOLECULE\n%s\n' % name)
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    recipe = tmp_path / 'toy.yaml'
    recipe.write_text(yaml.safe_dump(RECIPE, sort_keys=False))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'coarse'), '--formats', 'ascii']) == 0
    library = next((tmp_path / 'coarse').glob('*.lvg'))
    lines = [line for line in library.read_text().splitlines() if line and line[0].isdigit()]
    out = tmp_path / 'lines.txt'
    with open(out, 'w') as stream:
        stream.write('# code  flux  err  name\n')
        for k, row in enumerate(lines[:3]):
            words = row.split()
            stream.write('%s  %s  %s  LINE\n' % (words[0], float(words[1]) * 0.98, abs(float(words[1]) * 0.98) / 10))
    config = tmp_path / 'fit.yaml'
    config.write_text(yaml.safe_dump({
        'fit_type': 'lvg', 'run': {'name': 'archive', 'output_dir': 'output', 'seed': 1, 'threads': 0},
        'observation': {'file': str(out), 'redshift': 0.0},
        'components': [{'name': 'cloud', 'library': str(library)}], 'constraints': [],
        'coefficients': {'non_negative': True, 'mode': 'profile'},
        'solver': {'type': 'enumerate', 'budget_seconds': 60.0},
        'adaptive': {'max_levels': 2, 'min_chi2_gain': 0.1, 'span': 2.0, 'step': 4.0},
        'outputs': {'tables': ['csv'], 'plots': True, 'legacy_compat': False, 'old_tables': False},
        'lvg': {'distance_mpc': 10.0, 'helium_factor': 1.36}, 'batch': {},
    }, sort_keys=False))
    assert main(['lvg', 'fit', str(config)]) == 0
    resolved = yaml.safe_load((tmp_path / 'output' / 'run.resolved.yaml').read_text())
    files = list(resolved['provenance']['files'])
    assert any('recipe.refined' in name for name in files), 'the refined recipes, by their content'
    assert any('/library_0/' in name for name in files), 'the libraries of the levels'
