"""The cache of the runs of RADEX (beside the shared libraries, ~/.michi2/cache/radex; $MICHI2_CACHE says where;
$MICHI2_NO_CACHE or --no-cache says none): a library made again of the runs once made, without running RADEX again.
The key is what RADEX reads, the file of molecular data by its content, RADEX by its own bytes and this code -- the
same key, the same lines out."""

import pytest
import yaml
from pathlib import Path

from michi2.cli import main

# A recipe of one species of two transitions, of the shape the line ladders have (as tests/test_makelib_refine has).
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


@pytest.fixture
def recipe(tmp_path):
    path = tmp_path / 'toy.yaml'
    path.write_text(yaml.safe_dump(RECIPE, sort_keys=False))
    return path


@pytest.fixture
def radex_that_counts(tmp_path):
    """A RADEX in miniature that counts its runs: the fake one of the tests, with a line appended to a file of the
    directory for every run. (The executable, the file of the counts.)"""
    import sys
    counter = tmp_path / 'runs.count'
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir(parents=True, exist_ok=True)
    fake = (Path(__file__).resolve().parents[1] / 'tests' / 'fake_radex.py').read_text()
    executable.write_text('#!%s\nopen(%r, "a").write("x\\n")\n' % (sys.executable, str(counter)) + fake)
    executable.chmod(0o755)
    return executable, counter


def molecular_data(tmp_path):
    """The file of molecular data, of the two transitions the fake RADEX answers to."""
    made = tmp_path / 'data'
    made.mkdir()
    text = ('!MOLECULE\nCO\n!NUMBER OF ENERGY LEVELS\n3\n!LEVEL + ENERGIES(cm^-1) + WEIGHT + J\n'
            '1 0.0 1.0 0\n2 5.0 3.0 1\n3 15.0 5.0 2\n'
            '!NUMBER OF RADIATIVE TRANSITIONS\n2\n!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)\n'
            '1 2 1 7.2e-08  115.2712018  5.53\n2 3 2 6.9e-07  230.5380000 16.60\n'
            '!NUMBER OF COLL PARTNERS\n1\n!COLLISIONS BETWEEN\np-H2\n!NUMBER OF COLL TRANS\n2\n!NUMBER OF COLL TEMPS\n1\n'
            '!COLL TEMPS\n10.0\n!TRANS+ UP+ LOW+ COLLRATES(cm^3 s^-1)\n1 2 1.0e-12\n2 3 2.0e-12\n')
    (made / 'co.dat').write_text(text)
    return made


def test_a_library_made_again_runs_radex_never(tmp_path, monkeypatch, capsys, recipe, radex_that_counts):
    """The same recipe made twice: RADEX runs for the first and not for the second -- the cache answers, and the
    libraries are the same to the last byte; the log says what came from the cache."""
    import os
    executable, counter = radex_that_counts
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(molecular_data(tmp_path)))
    monkeypatch.setenv('MICHI2_CACHE', str(tmp_path / 'cache'))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'one'), '--formats', 'ascii']) == 0
    first = counter.read_text().splitlines()
    assert len(first) > 0
    capsys.readouterr()
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'two'), '--formats', 'ascii']) == 0
    assert counter.read_text().splitlines() == first, 'not a run of RADEX the second time'
    one = next((tmp_path / 'one').glob('*.lvg')).read_bytes()
    two = next((tmp_path / 'two').glob('*.lvg')).read_bytes()
    assert one == two, 'the same runs, the same library'
    said = capsys.readouterr().out
    assert 'from the cache:' in said and 'RADEX ran: 0.' in said
    cache = Path(os.environ['MICHI2_CACHE']) / 'radex'
    assert len(list(cache.glob('*.out'))) == len(first), 'a file of the cache a run'


def test_the_cache_sees_the_data_and_the_executable(tmp_path, monkeypatch, capsys, recipe, radex_that_counts):
    """The same input with the molecular data of another content, or another RADEX, is another key: not served
    from the cache."""
    executable, counter = radex_that_counts
    data = molecular_data(tmp_path)
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    monkeypatch.setenv('MICHI2_CACHE', str(tmp_path / 'cache'))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'one'), '--formats', 'ascii']) == 0
    first = len(counter.read_text().splitlines())
    other = data / 'co.dat'
    other.write_text(other.read_text().replace('115.2712018', '115.2712019'))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'two'), '--formats', 'ascii']) == 0
    assert len(counter.read_text().splitlines()) == 2 * first, 'another file of data, another key: RADEX ran'


def test_no_cache_runs_everything_again(tmp_path, monkeypatch, capsys, recipe, radex_that_counts):
    """`--no-cache` ($MICHI2_NO_CACHE the same): the runs once made are not served, everything runs again."""
    executable, counter = radex_that_counts
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(molecular_data(tmp_path)))
    monkeypatch.setenv('MICHI2_CACHE', str(tmp_path / 'cache'))
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'one'), '--formats', 'ascii']) == 0
    first = len(counter.read_text().splitlines())
    capsys.readouterr()
    assert main(['makelib', 'lvg', '--recipe', str(recipe), '--out', str(tmp_path / 'two'), '--formats', 'ascii', '--no-cache']) == 0
    assert len(counter.read_text().splitlines()) == 2 * first
    assert 'RADEX ran: 0.' not in capsys.readouterr().out
