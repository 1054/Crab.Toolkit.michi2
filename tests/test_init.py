"""`michi2 init` (2026-12-13): what a configuration needs is given on the command line or asked for on a terminal, and
the libraries it names are unpacked next to it, so that the fit runs at once. Outside a terminal nothing is asked and
nothing is unpacked: the template as it was. A test feeds the answers as lines and says that the input is a terminal."""

import io
import shutil

import pytest

import legacy_commands as L
from michi2 import begin, templates
from michi2.cli import main

PHOTOMETRY = L.REPO / 'demo' / 'SED_fitting_michi2' / 'Arp220' / 'datatable_photometry.txt'
LIBRARIES = ('lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED', 'lib.MullaneyAGN.SED',
             'lib.DL07.2010.03.18.spec.2.0.HiExCom.SED', 'lib.DL07.2010.03.18.spec.2.0.LoExCom.SED', 'lib.RadioPowerlaw.Varied.Slope.SED')
QUESTIONS = ('The file of the observation [datatable_photometry.txt]: ', 'Redshift [0.018126]: ', 'The name of the source, for the figure [none]: ',
             'Library of stars, its number or the file [1]: ', 'Fit an AGN? [Y/n]: ', 'Fit dust, warm and cold sharing one grid point? [Y/n]: ',
             'Fit the radio continuum, tied to the infrared with qIR = 2.4? [Y/n]: ', 'Unpack the libraries next to the configuration? [Y/n]: ')


def libraries():
    if not L.sed_libs_available():
        pytest.skip('the libraries of the demo are not in data/lib_SED')


def terminal(monkeypatch, typed):
    """The input is a terminal, on which `typed` was typed: a line an answer."""
    monkeypatch.setattr(begin, 'terminal', lambda: True)
    monkeypatch.setattr('sys.stdin', io.StringIO(typed))


def asked_in_order(printed):
    """Whether the questions were printed one after the other, each after the answer before it."""
    at = 0
    for question in QUESTIONS:
        at = printed.find(question, at)
        if at < 0:
            return False
        at += len(question)
    return True


def test_the_templates_with_what_is_given_are_the_templates_when_nothing_is():
    """`templates.sed` and `templates.lvg` put what is given into a template: given what the template has, they give its text."""
    assert templates.sed(file='datatable_photometry.txt', redshift='0.018126', stellar=1, agn=True, dust=True, radio=True) == templates.SED
    assert templates.lvg(file='lines.txt', redshift='0.0', library=templates.LVG_LIBRARY, distance='4.5e-4') == templates.LVG


def test_outside_a_terminal_nothing_is_asked_and_nothing_is_unpacked(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr('sys.stdin', io.StringIO('mygal.txt\n0.05\nMyGal\n3\nn\nn\nn\ny\n'))  # typed, but not read
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    assert path.read_text() == templates.SED
    assert sorted(path.name for path in tmp_path.iterdir()) == ['michi2.yaml']
    assert main(['init', '--lvg', '-o', str(tmp_path / 'lvg.yaml')]) == 0 and (tmp_path / 'lvg.yaml').read_text() == templates.LVG
    printed = capsys.readouterr().out
    assert 'Wrote %s: the configuration of a SED fit. Edit it, then `michi2 sed fit %s`.' % (path, path) in printed
    assert '[' not in printed.replace('[Lsun', '') and 'Unpacked' not in printed  # no question, nothing unpacked


def test_given_on_the_command_line_then_the_fit_runs(tmp_path, capsys):
    libraries()
    shutil.copy(PHOTOMETRY, tmp_path / 'mygal.txt')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.018126', '--name', 'MyGal', '--stellar', '2',
                 '--deploy']) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.018126\n' in text and '  name: MyGal' in text
    assert '- {name: stellar,    library: %s}' % LIBRARIES[0] in text and 'lib.FSPS.CSP.tau.1Gyr' not in text
    assert all((tmp_path / name).is_file() for name in LIBRARIES) and not (tmp_path / 'lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED').exists()
    printed = capsys.readouterr().out
    assert 'Unpacked next to the configuration: %s.' % ', '.join(LIBRARIES) in printed
    assert main(['sed', 'fit', str(path), '--out', str(tmp_path / 'run'), '--no-plots', '--set', 'outputs.old_tables=false']) == 0
    assert 'chi2 = ' in capsys.readouterr().out


def test_without_a_component_its_constraint_goes_too(tmp_path):
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.5', '--no-dust']) == 0
    text = path.read_text()
    assert '- {name: warm_dust' not in text and '- {name: stellar,' in text and '- {name: agn,' in text and '- {name: radio,' in text
    assert text.count("  - '") == 0 and 'constraints: []' in text  # the radio has no infrared to follow: it is free
    assert "  # - 'warm_dust_Umin GE 0.1'" in text  # the examples kept in the comment
    assert main(['init', '--sed', '-o', str(path), '--force', '--observation', 'mygal.txt', '--redshift', '0.5', '--no-radio']) == 0
    text = path.read_text()
    assert text.count("  - '") == 1 and "'warm_dust_INDEX = cold_dust_INDEX' " in text and "'radio_NORM" not in text.replace("  # - '", '')
    assert 'constraints: []' not in text and '- {name: warm_dust' in text


def test_asked_on_a_terminal(tmp_path, monkeypatch, capsys):
    libraries()
    terminal(monkeypatch, 'mygal.txt\n0.05\nMyGal\n3\nn\n\ny\ny\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.05\n' in text and '  name: MyGal' in text
    assert '- {name: stellar,    library: %s}' % templates.STELLAR[2] in text and '- {name: agn,' not in text
    assert '- {name: warm_dust,' in text and '- {name: cold_dust,' in text and '- {name: radio,' in text
    assert text.count("  - '") == 2 and "'radio_NORM" in text.split("constraints:")[1].split("  # - '")[0]
    printed = capsys.readouterr().out
    assert asked_in_order(printed) and '  3  %s' % templates.STELLAR[2] in printed
    assert 'Unpacked next to the configuration: %s.' % ', '.join([templates.STELLAR[2], templates.WARM, templates.COLD, templates.RADIO]) in printed
    assert all((tmp_path / name).is_file() for name in (templates.STELLAR[2], templates.WARM, templates.COLD, templates.RADIO))
    assert not (tmp_path / templates.AGN).exists()


def test_only_what_the_command_line_did_not_say_is_asked(tmp_path, monkeypatch, capsys):
    terminal(monkeypatch, 'mygal.txt\n\n\n\nn\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--redshift', '0.3', '--no-agn', '--no-deploy']) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.3\n' in text and '- {name: agn,' not in text and '- {name: radio,' not in text
    printed = capsys.readouterr().out
    assert 'The file of the observation [datatable_photometry.txt]: ' in printed and 'Redshift [' not in printed
    assert 'Fit an AGN?' not in printed and 'Unpack the libraries' not in printed
    assert sorted(path.name for path in tmp_path.iterdir()) == ['michi2.yaml']


def test_a_wrong_answer_is_asked_again(tmp_path, monkeypatch, capsys):
    terminal(monkeypatch, 'mygal.txt\nabc\n-1\n0.2\n\n9\n5\nx\ny\n\n\n\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--no-deploy']) == 0
    text = path.read_text()
    assert '\n  redshift: 0.2\n' in text and '- {name: stellar,    library: %s}' % templates.STELLAR[4] in text and '- {name: agn,' in text
    printed = capsys.readouterr().out
    assert printed.count('the redshift: a number from 0 up, not \'abc\'.') == 1 and printed.count('the redshift: a number from 0 up, not \'-1\'.') == 1
    assert 'the library of stars: 1 to 5, not 9.' in printed and printed.count('the library of stars: 1 to 5') == 1
    assert "yes or no, not 'x'." in printed and printed.count('Fit dust, warm and cold') == 1
    assert sorted(path.name for path in tmp_path.iterdir()) == ['michi2.yaml']  # the last question had no answer: not unpacked
    assert printed.count('Redshift [0.018126]: ') == 3 and printed.count('Fit an AGN? [Y/n]: ') == 2


def test_the_end_of_the_input_is_enter(tmp_path, monkeypatch, capsys):
    terminal(monkeypatch, 'mygal.txt\n0.05\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.05\n' in text and '- {name: agn,' in text and '# name: Arp220' in text
    assert sorted(path.name for path in tmp_path.iterdir()) == ['michi2.yaml']  # the question of the unpacking had no answer: none


def test_what_the_command_line_says_is_checked_as_an_answer(tmp_path, capsys):
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--redshift', 'abc']) == 1
    assert 'the redshift: a number from 0 up, not \'abc\'' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(path), '--stellar', '9']) == 1
    assert 'the library of stars: 1 to 5, not 9' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(path), '--stellar', '0']) == 1 and '1 to 5, not 0' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(path), '--stellar', 'lib.Mine.SED']) == 0  # a file of one's own is taken as it is
    assert '- {name: stellar,    library: lib.Mine.SED}' in path.read_text()
    path.unlink()
    assert main(['init', '--lvg', '-o', str(path), '--distance', '0', '--force']) == 1
    assert 'the distance in Mpc: a number above 0, not \'0\'' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(path), '--redshift', '0.5', '--deploy', '--no-deploy']) == 1
    assert 'one of --deploy and --no-deploy' in capsys.readouterr().err
    assert not path.exists()


def test_what_is_next_to_the_configuration_is_not_unpacked_again(tmp_path, capsys):
    libraries()
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--deploy']) == 0
    assert main(['init', '--sed', '-o', str(path), '--force', '--observation', 'mygal.txt', '--deploy']) == 0
    printed = capsys.readouterr().out
    assert printed.count('Unpacked next to the configuration') == 1
    assert 'The libraries are next to the configuration already: %s.' % ', '.join([templates.STELLAR[0]] + list(LIBRARIES[1:])) in printed
    assert main(['init', '--sed', '-o', str(path), '--force', '--observation', 'mygal.txt', '--stellar', 'lib.FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.EBV.SED',
                 '--deploy']) == 0
    assert 'Unpacked next to the configuration: lib.FSPS.CSP.const.50Myr.Padova.BaSeL.Z0.0096.EBV.SED.' in capsys.readouterr().out


def test_without_a_checkout_the_libraries_are_not_to_be_unpacked(tmp_path, monkeypatch, capsys):
    import michi2.libraries
    monkeypatch.setattr(michi2.libraries, 'repository_root', lambda: None)
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--deploy']) == 1
    printed = capsys.readouterr()
    five = [templates.STELLAR[0]] + list(LIBRARIES[1:])
    assert path.is_file() and 'michi2 does not run from one here' in printed.err
    assert 'put %s and %s next' % (', '.join(five[:-1]), five[-1]) in printed.err
    terminal(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n')  # asked for, but not whether to unpack: that could not be done
    assert main(['init', '--sed', '-o', str(tmp_path / 'b.yaml'), '--force']) == 0
    assert 'Unpack the libraries' not in capsys.readouterr().out


def test_a_fit_of_line_ladders(tmp_path, monkeypatch, capsys):
    shutil.copy(L.LVG_DEMO / 'lines.txt', tmp_path)
    path = tmp_path / 'michi2.yaml'
    said = ['init', '--lvg', '-o', str(path), '--observation', 'lines.txt', '--library', L.LVG_LIB, '--distance', '450e-6', '--deploy']
    assert main(said) == 0
    assert '- {name: cloud, library: %s}' % L.LVG_LIB in path.read_text() and '\n  redshift: 0.0 ' in path.read_text()
    assert '  distance_mpc: 450e-6' in path.read_text() and (tmp_path / L.LVG_LIB).is_file()
    assert 'Unpacked next to the configuration: %s.' % L.LVG_LIB in capsys.readouterr().out
    assert main(['lvg', 'fit', str(path), '--out', str(tmp_path / 'run'), '--no-plots', '--set', 'outputs.old_tables=false']) == 0
    assert 'chi2 = 52.3793' in capsys.readouterr().out
    terminal(monkeypatch, '0.1\n\n80\n')
    assert main(['init', '--lvg', '-o', str(tmp_path / 'asked.yaml'), '--observation', 'lines.txt', '--deploy']) == 0
    text = (tmp_path / 'asked.yaml').read_text()
    assert '\n  redshift: 0.1 ' in text and '  distance_mpc: 80' in text and '- {name: cloud, library: %s}' % L.LVG_LIB in text
    printed = capsys.readouterr().out
    questions = ('Redshift [0.0]: ', 'The library, a file next to the configuration',
                 'The distance in Mpc [4.5e-4]: ')  # whether to unpack was said on the command line: not asked
    at = 0
    for question in questions:
        at = printed.find(question, at) + 1
        assert at > 0
