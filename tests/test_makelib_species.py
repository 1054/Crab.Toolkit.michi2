"""The species of a library of line ladders named on the command line: the recipe composed of them
(`michi2 makelib lvg --species CO,HCN,CS,HCO+`, and `michi2 init --lvg --species`). No table of species is
kept: the order the user gives is the order of the codes, the file of molecular data is the name in small
letters and .dat (hco+.dat, of HCO+; of HCOP, hcop.dat after hco+.dat; of the carbon, catom.dat of CI after
ci.dat, as RADEX ships it), the ladder is what the file has."""

import pytest
import yaml
from pathlib import Path

from michi2.makelib import _species

# A file of LAMDA molecular data with the two transitions given (the frequencies in GHz), a section of
# collision rates after it -- which the frequencies are not to be read from.
LAMDA = """!MOLECULE
%s
!NUMBER OF ENERGY LEVELS
3
!LEVEL + ENERGIES(cm^-1) + WEIGHT + J
1    0.0   1.0   0
2    5.0   3.0   1
3   15.0   5.0   2
!NUMBER OF RADIATIVE TRANSITIONS
2
!TRANS + UP + LOW + EINSTEINA(s^-1) + FREQ(GHz) + E_u(K)
1   2   1   7.2e-08   %10.6f   5.5
2   3   2   6.9e-07   %10.6f  16.6
!NUMBER OF COLL PARTNERS
1
!COLLISIONS BETWEEN
p-H2
!NUMBER OF COLL TRANS
2
!NUMBER OF COLL TEMPS
1
!COLL TEMPS
10.0
!TRANS+ UP+ LOW+ COLLRATES(cm^3 s^-1)
1   2   1.0e-12
2   3   2.0e-12
"""


@pytest.fixture()
def data(tmp_path):
    """A directory of molecular data with the files of CO, HCN, CS and HCO+, each of two transitions, at the
    frequencies its species has (CO 115, HCN 88, CS 49, HCOP 89 and 178), and the neutral carbon as RADEX ships
    it, catom.dat (492 and 809, the lines of C I)."""
    made = tmp_path / 'data'
    made.mkdir()
    for name, low, high in (('CO', 115.27, 230.54), ('HCN', 88.63, 177.26), ('CS', 48.99, 97.98),
                            ('HCO+', 89.19, 178.37)):
        (made / (name.lower() + '.dat')).write_text(LAMDA % (name, low, high))
    (made / 'catom.dat').write_text(LAMDA % ('CI', 492.15, 809.32))
    return made


def test_the_names_taken_apart_and_said_as_the_recipe_has_them():
    assert _species.parse('CO,HCN,CS,HCO+') == ['CO', 'HCN', 'CS', 'HCOP']
    assert _species.parse(' co , hcn ') == ['CO', 'HCN']
    for bad in ('', 'CO,,HCN', 'CO,HCN,CO', 'C O', 'CO;HCN'):
        with pytest.raises(ValueError):
            _species.parse(bad)


def test_the_species_numbered_in_the_order_given(data):
    made = _species.recipe(_species.parse('CO,HCN,CS,HCO+'), 0.0, data)
    assert [(one['name'], one['id'], one['data']) for one in made['species']] == [
        ('CO', 101, 'co.dat'), ('HCN', 102, 'hcn.dat'), ('CS', 103, 'cs.dat'), ('HCOP', 104, 'hco+.dat')]
    assert [one['abundance'] for one in made['species']] == [
        'X_CO', 'sig(X_CO*X_HCNCO, 10)', 'sig(X_CO*X_CSCO, 10)', 'sig(X_CO*X_HCOPCO, 10)']
    assert list(made['grid']) == ['X_HCNCO', 'X_CSCO', 'X_HCOPCO', 'log_n_H2', 'log_T_kin']
    assert made['name'] == 'lib_z_0.000_with_CO_HCN_CS_HCOP'


def test_the_first_species_carries_the_abundance_whatever_it_is(data):
    made = _species.recipe(_species.parse('CS,CO'), 0.0, data)
    assert [(one['name'], one['id'], one['abundance']) for one in made['species']] == [
        ('CS', 101, 'X_CS'), ('CO', 102, 'sig(X_CS*X_COCS, 10)')]
    assert list(made['grid']) == ['X_COCS', 'log_n_H2', 'log_T_kin']
    assert 'X_CS' in made['model'] and 'X_CO' not in made['model']


def test_one_species_alone_has_no_ratio(data):
    made = _species.recipe(_species.parse('CS'), 0.0, data)
    assert list(made['grid']) == ['log_n_H2', 'log_T_kin']
    assert made['species'][0]['abundance'] == 'X_CS'


def test_the_ladder_is_what_the_file_of_the_data_has(data):
    made = _species.recipe(_species.parse('CO,HCN'), 0.0, data)
    assert [one['frequency'] for one in made['species']] == [[115, 231], [88, 178]]   # the highest of each, up


def test_of_hcop_spelled_out_the_file_with_the_plus_comes_first(tmp_path):
    both = tmp_path / 'data'
    both.mkdir()
    (both / 'hco+.dat').write_text(LAMDA % ('HCO+', 89.19, 178.37))
    made = _species.recipe(['HCOP'], 0.0, both)
    assert made['species'][0]['data'] == 'hco+.dat'


def test_of_ci_the_carbon_file_radex_ships_serves_when_the_file_of_the_name_is_not_there(data):
    """The neutral carbon of `--species CO,CI`: catom.dat, as RADEX and LAMDA name the file and the presets of
    CO and C I have it, taken when ci.dat of the name is not in the data."""
    made = _species.recipe(_species.parse('CO,CI'), 0.0, data)
    assert made['species'][1]['data'] == 'catom.dat'
    assert [one['frequency'] for one in made['species']] == [[115, 231], [492, 810]], 'the ladder of the file, read as ever'


def test_of_ci_a_file_of_the_name_the_user_has_put_there_comes_first(tmp_path):
    both = tmp_path / 'data'
    both.mkdir()
    for name in ('ci', 'catom'):
        (both / ('%s.dat' % name)).write_text(LAMDA % ('CI', 492.15, 809.32))
    made = _species.recipe(['CI'], 0.0, both)
    assert made['species'][0]['data'] == 'ci.dat'


def test_of_cii_the_file_with_the_plus_serves(tmp_path):
    one = tmp_path / 'data'
    one.mkdir()
    (one / 'c+.dat').write_text(LAMDA % ('C+', 1900.54, 3800.00))
    made = _species.recipe(['CII'], 0.0, one)
    assert made['species'][0]['data'] == 'c+.dat'


def test_the_data_missing_is_an_error_that_says_what_was_tried(tmp_path):
    empty = tmp_path / 'empty'
    empty.mkdir()
    with pytest.raises(ValueError) as error:
        _species.recipe(_species.parse('HCO+'), 0.0, empty)
    assert 'hco+.dat' in str(error.value) and 'hcop.dat' in str(error.value)
    with pytest.raises(ValueError) as error:
        _species.recipe(['CI'], 0.0, empty)
    assert 'ci.dat' in str(error.value) and 'catom.dat' in str(error.value)


def test_the_recipe_written_is_one_the_kind_reads(tmp_path, data):
    from michi2.makelib import read
    path, made = _species.write(_species.parse('CO,HCN'), tmp_path / 'recipe.yaml', 0.0, data)
    given, _, _ = read(path)
    assert given['kind'] == 'lvg' and given['name'] == made['name']
    assert [one['id'] for one in given['species']] == [101, 102]
    text = path.read_text()
    assert text.startswith('#') and 'CO, HCN' in text, 'a word above it, of how it was made'


def test_init_with_the_species_said_writes_the_recipe_and_says_the_command(tmp_path, monkeypatch, capsys, data):
    """`init --lvg --species` outside a terminal: the recipe of the species written, the configuration naming the
    library it makes, the command that makes it said (nothing made: outside a terminal nothing runs for long)."""
    import os
    from michi2.cli import main
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    monkeypatch.chdir(tmp_path)
    assert main(['init', '--lvg', '--species', 'CO,HCN,CS,HCO+']) == 0
    made = tmp_path / 'lvg_recipe.yaml'
    assert made.is_file() and [one['id'] for one in yaml.safe_load(made.read_text())['species']] == [101, 102, 103, 104]
    config = (tmp_path / 'michi2.yaml').read_text()
    assert 'lib_z_0.000_with_CO_HCN_CS_HCOP.lvg' in config
    said = capsys.readouterr().out
    assert 'makelib lvg --recipe' in said and 'lvg_recipe.yaml' in said
    assert not (tmp_path / 'lib_z_0.000_with_CO_HCN_CS_HCOP.lvg').exists()


def test_init_asks_the_species_and_whether_to_make_the_library(tmp_path, monkeypatch, capsys, data):
    """On a terminal: the species asked when not said (Enter: the library of the demo), and, of species named, the
    library asked after -- Enter would make it now; here n, so that only the command is said."""
    import io
    from michi2 import begin
    from michi2.cli import main
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    monkeypatch.setattr(begin, 'terminal', lambda: True)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr('sys.stdin', io.StringIO('lines.txt\n0.0\nCO,HCN\nn\n10.0\n\n\n'))
    assert main(['init', '--lvg']) == 0
    said = capsys.readouterr().out
    assert 'The species of the ladders' in said and 'Make the library of them now' in said
    assert (tmp_path / 'lvg_recipe.yaml').is_file()
    assert 'lib_z_0.000_with_CO_HCN.lvg' in (tmp_path / 'michi2.yaml').read_text()
    assert 'makelib lvg --recipe' in said


def test_init_builds_the_library_when_the_answer_is_yes(tmp_path, monkeypatch, capsys, data):
    """Answered y (or --build): the library made of the recipe, next to the configuration; here of a makelib in
    miniature, the making itself standing in, for the making is the makelib command's and has its tests."""
    import io
    import michi2.makelib as makelib
    from michi2 import begin
    from michi2.cli import main
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    monkeypatch.setattr(begin, 'terminal', lambda: True)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr('sys.stdin', io.StringIO('lines.txt\n0.0\nCO,HCN\ny\n10.0\n\n\n'))
    made = []
    monkeypatch.setattr(makelib, 'prepare', lambda *given, **rest: ('the recipe', None, None))
    monkeypatch.setattr(makelib, 'make', lambda recipe, directory, log=lambda text: None, **rest: made.append(directory) or 'made')
    monkeypatch.setattr(makelib, 'said', lambda what, log: log('made: %s' % what))
    assert main(['init', '--lvg']) == 0
    assert made == [Path('.')]
    assert 'made: made' in capsys.readouterr().out


def test_makelib_of_the_species_builds_the_library(tmp_path, monkeypatch, data):
    """`makelib lvg --species CO,HCN`: the recipe composed, written next to the library, and the library made of it
    -- by a RADEX in miniature here --, its species in the order given."""
    import sys
    from michi2.cli import main
    executable = tmp_path / 'bin' / 'radex'
    executable.parent.mkdir()
    executable.write_text('#!%s\n%s' % (sys.executable, (Path(__file__).resolve().parents[1] / 'tests' / 'fake_radex.py').read_text()))
    executable.chmod(0o755)
    monkeypatch.setenv('MICHI2_RADEX', str(executable))
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    out = tmp_path / 'made'
    assert main(['makelib', 'lvg', '--species', 'CO,HCN', '--out', str(out), '--formats', 'ascii',
                 '--set', 'grid.log_n_H2=2.5,3.5,0.5', '--set', 'grid.log_T_kin=1.0,1.5,0.25', '--set', 'grid.X_HCNCO=[0.001,0.01]']) == 0
    assert (out / 'recipe.of.the.species.yaml').is_file()
    library = next(out.glob('*.lvg'))
    text = library.read_text()
    assert '101001000' in text and '102001000' in text, 'the codes of the species, in the order given'


def test_the_default_ranges_of_the_axes(data):
    """The axes the composition takes when nothing is said: the temperature to 200 K (the warm dust of a starburst
    heats the gas past 100), the density of the dense gas, a step of 0.25 dex, the ratios from 5e-4 to 1e-2."""
    made = _species.recipe(_species.parse('CO,HCN'), 0.0, data)
    assert made['grid']['log_T_kin'] == {'first': 'log10(5.0)', 'last': 'log10(200.0)', 'step': 0.25}
    assert made['grid']['log_n_H2'] == {'first': 2.5, 'last': 6.0, 'step': 0.25}
    assert made['grid']['X_HCNCO'] == [1e-5, 1e-4, 1e-3, 1e-2]


def test_the_sets_change_the_recipe_as_makelib_takes_them(tmp_path, data):
    """`--set` on the written recipe: a line of an axis as `first,last,step`, values one by one, any other key of
    the recipe as YAML; a name that is no parameter of the kind is an error that says so."""
    path, made = _species.write(_species.parse('CO,HCN'), tmp_path / 'recipe.yaml', 0.0, data,
                                sets=('grid.log_T_kin=1.0,2.0,0.5', 'grid.X_HCNCO=[0.001,0.01]',
                                      'model.line_width=42.47', 'redshift=0.0038'))
    assert made['grid']['log_T_kin'] == {'first': 1.0, 'last': 2.0, 'step': 0.5}
    assert made['grid']['X_HCNCO'] == [0.001, 0.01]
    assert made['model']['line_width'] == 42.47 and made['redshift'] == 0.0038
    given = yaml.safe_load(path.read_text())
    assert given['model']['line_width'] == 42.47 and given['grid']['X_HCNCO'] == [0.001, 0.01]
    assert '42.47' in path.read_text() and '0.0038' in path.read_text(), 'the file says what will be made'
    with pytest.raises(ValueError):
        _species.write(_species.parse('CO'), tmp_path / 'other.yaml', 0.0, data, sets=('no_such.param=1',))


def test_init_with_the_species_and_sets_writes_both_in(tmp_path, monkeypatch, capsys, data):
    """`init --lvg --species --set`: the set values in the recipe written, not only in the fit that follows."""
    from michi2.cli import main
    monkeypatch.setenv('MICHI2_RADEX_DATA', str(data))
    monkeypatch.chdir(tmp_path)
    assert main(['init', '--lvg', '--species', 'CO,HCN', '--set', 'grid.log_T_kin=1.0,2.0,0.5',
                 '--set', 'model.line_width=42.47']) == 0
    made = yaml.safe_load((tmp_path / 'lvg_recipe.yaml').read_text())
    assert made['grid']['log_T_kin'] == {'first': 1.0, 'last': 2.0, 'step': 0.5}
    assert made['model']['line_width'] == 42.47


def test_the_ratios_of_the_tracers_and_of_the_carbon(data):
    """The range of [X]/[CO] as the user gave it: the dense-gas tracers 1e-5 to 1e-2, the neutral carbon of its own
    scale (0.05 to 5) -- the one exception there is."""
    made = _species.recipe(_species.parse('CO,HCN,CS'), 0.0, data)
    assert made['grid']['X_HCNCO'] == [1e-5, 1e-4, 1e-3, 1e-2]
    assert made['grid']['X_CSCO'] == [1e-5, 1e-4, 1e-3, 1e-2]
    assert 'X_{HCNCO}' in [one.get('text') for one in made['library']['parameters']], \
        'the library names a ratio as the libraries of v05 name one, X_{HCNCO} of X_HCNCO'
    made = _species.recipe(_species.parse('CO,CI,HCN'), 0.0, data)
    assert made['grid']['X_CICO'] == [0.05, 0.5, 5.0]
    assert made['grid']['X_HCNCO'] == [1e-5, 1e-4, 1e-3, 1e-2]
    made = _species.recipe(_species.parse('CO,C'), 0.0, data)
    assert made['grid']['X_CCO'] == [0.05, 0.5, 5.0], 'the carbon said bare, of the scale of the neutral one as well'
