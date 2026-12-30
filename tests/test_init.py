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
             'Fit the radio continuum, tied to the infrared with qIR = 2.4? [Y/n]: ', 'The tables of the fit, 1 or 2 [1]: ',
             'The libraries for this fit, 1 or 2 [1]: ')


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
    assert 'Wrote %s: the configuration of a SED fit. Edit it, then `michi2 fit %s`.' % (path, path) in printed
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
    terminal(monkeypatch, 'mygal.txt\n0.05\nMyGal\n3\nn\n\ny\n\ny\n')  # the tables: Enter (csv and FITS)
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.05\n' in text and '  name: MyGal' in text
    assert '- {name: stellar,    library: %s}' % templates.STELLAR[2] in text and '- {name: agn,' not in text
    assert '- {name: warm_dust,' in text and '- {name: cold_dust,' in text and '- {name: radio,' in text
    assert text.count("  - '") == 2 and "'radio_NORM" in text.split("constraints:")[1].split("  # - '")[0]
    printed = capsys.readouterr().out
    assert asked_in_order(printed) and '  3  %s' % templates.STELLAR[2] in printed
    assert '\noutputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}' in text
    assert 'Unpacked next to the configuration: %s.' % ', '.join([templates.STELLAR[2], templates.WARM, templates.COLD, templates.RADIO]) in printed
    assert all((tmp_path / name).is_file() for name in (templates.STELLAR[2], templates.WARM, templates.COLD, templates.RADIO))
    assert not (tmp_path / templates.AGN).exists()


def test_only_what_the_command_line_did_not_say_is_asked(tmp_path, monkeypatch, capsys):
    libraries()
    terminal(monkeypatch, 'mygal.txt\n\n\n\nn\n\n\n')  # the last two Enters: the tables as the template has them; the libraries, a copy next to the configuration
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--redshift', '0.3', '--no-agn']) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.3\n' in text and '- {name: agn,' not in text and '- {name: radio,' not in text
    printed = capsys.readouterr().out
    assert 'The file of the observation [datatable_photometry.txt]: ' in printed and 'Redshift [' not in printed
    assert 'Fit an AGN?' not in printed and 'The libraries for this fit, 1 or 2 [1]: ' in printed
    three = [templates.STELLAR[0], templates.WARM, templates.COLD]  # no AGN (the command line) and no radio (answered n): not unpacked
    assert 'Unpacked next to the configuration: %s.' % ', '.join(three) in printed and all((tmp_path / name).is_file() for name in three)
    assert not (tmp_path / templates.AGN).exists() and not (tmp_path / templates.RADIO).exists()


def test_a_wrong_answer_is_asked_again(tmp_path, monkeypatch, capsys):
    libraries()
    terminal(monkeypatch, 'mygal.txt\nabc\n-1\n0.2\n\n9\n5\nx\ny\n\n\nx\n\nx\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    text = path.read_text()
    assert '\n  redshift: 0.2\n' in text and '- {name: stellar,    library: %s}' % templates.STELLAR[4] in text and '- {name: agn,' in text
    printed = capsys.readouterr().out
    assert printed.count('the redshift: a number from 0 up, not \'abc\'.') == 1 and printed.count('the redshift: a number from 0 up, not \'-1\'.') == 1
    assert 'the library of stars: 1 to 5, not 9.' in printed and printed.count('the library of stars: 1 to 5') == 1
    assert "yes or no, not 'x'." in printed and printed.count('Fit dust, warm and cold') == 1
    assert "1 or 2, not 'x'." in printed and printed.count('The tables of the fit, 1 or 2 [1]: ') == 2
    assert printed.count('The libraries for this fit, 1 or 2 [1]: ') == 2
    assert all((tmp_path / name).is_file() for name in [templates.STELLAR[4]] + list(FIVE[1:]))  # the input ended at the last question: that is Enter, the libraries next to the configuration
    assert printed.count('Redshift [0.018126]: ') == 3 and printed.count('Fit an AGN? [Y/n]: ') == 2


def test_the_end_of_the_input_is_enter(tmp_path, monkeypatch, capsys):
    libraries()
    terminal(monkeypatch, 'mygal.txt\n0.05\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    text = path.read_text()
    assert '  file: mygal.txt' in text and '\n  redshift: 0.05\n' in text and '- {name: agn,' in text and '# name: Arp220' in text
    assert all((tmp_path / name).is_file() for name in FIVE)  # Enter, to the last question too: the libraries next to the configuration
    assert '\noutputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}' in text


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
    assert 'The libraries for this fit' not in capsys.readouterr().out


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
    terminal(monkeypatch, '0.1\n\n\n80\n')
    assert main(['init', '--lvg', '-o', str(tmp_path / 'asked.yaml'), '--observation', 'lines.txt', '--deploy']) == 0
    text = (tmp_path / 'asked.yaml').read_text()
    assert '\n  redshift: 0.1 ' in text and '  distance_mpc: 80' in text and '- {name: cloud, library: %s}' % L.LVG_LIB in text
    printed = capsys.readouterr().out
    questions = ('Redshift [0.0]: ', 'The library, a file next to the configuration',
                 'The distance in Mpc [4.5e-4]: ')  # where the libraries are to be was said on the command line: not asked
    at = 0
    for question in questions:
        at = printed.find(question, at) + 1
        assert at > 0


FIVE = (templates.STELLAR[0], templates.AGN, templates.WARM, templates.COLD, templates.RADIO)


@pytest.fixture(autouse=True)
def one_for_everywhere(monkeypatch, tmp_path):
    """One copy of the libraries for every working directory is, in a test, under the temporary directory -- never in the
    home directory of whoever runs the tests."""
    import michi2.libraries
    shared = tmp_path / 'elsewhere' / 'libraries'
    monkeypatch.setattr(michi2.libraries, 'shared_directory', lambda: shared)
    return shared


def test_one_copy_for_every_working_directory(tmp_path, monkeypatch, capsys, one_for_everywhere):
    libraries()
    shared = one_for_everywhere
    for working in ('a', 'b'):
        (tmp_path / working).mkdir()
        shutil.copy(PHOTOMETRY, tmp_path / working / 'mygal.txt')
    said = ['init', '--sed', '--observation', 'mygal.txt', '--redshift', '0.05', '--no-deploy']
    assert main(said + ['-o', str(tmp_path / 'a' / 'michi2.yaml')]) == 0
    text = (tmp_path / 'a' / 'michi2.yaml').read_text()
    assert 'library: %s}' % (shared / 'SED' / FIVE[0]) in text and 'library: %s}' % (shared / 'SED' / templates.AGN) in text
    assert all((shared / 'SED' / name).is_file() for name in FIVE) and (shared / 'SED' / 'filters').is_dir()
    assert sorted(path.name for path in (tmp_path / 'a').iterdir()) == ['michi2.yaml', 'mygal.txt']  # no copy here
    printed = capsys.readouterr().out
    assert printed.count('Unpacked for every working directory, in %s: %s.' % (shared, ', '.join(FIVE))) == 1
    assert main(said + ['-o', str(tmp_path / 'b' / 'michi2.yaml')]) == 0
    assert 'The libraries are for every working directory, in %s already: %s.' % (shared, ', '.join(FIVE)) in capsys.readouterr().out
    # the fit runs from the second working directory, which has no library of its own
    assert main(['sed', 'fit', str(tmp_path / 'b' / 'michi2.yaml'), '--out', str(tmp_path / 'b' / 'run'), '--no-plots',
                 '--set', 'outputs.old_tables=false']) == 0
    assert 'chi2 = ' in capsys.readouterr().out
    # asked for, and answered 2
    terminal(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n\n\n2\n')
    assert main(['init', '--sed', '-o', str(tmp_path / 'b' / 'asked.yaml')]) == 0
    printed = capsys.readouterr().out
    assert 'or one copy for every working directory, in %s, which the configuration names by its full path (2).' % shared in printed
    asked = (tmp_path / 'b' / 'asked.yaml').read_text()
    assert asked.count(str(shared / 'SED')) == 5 and '- {name: agn,' in asked


def test_what_is_next_to_the_configuration_stays_as_it_is(tmp_path, capsys, one_for_everywhere):
    libraries()
    shared = one_for_everywhere
    (tmp_path / 'lib.Mine.SED').write_text('a library of one\'s own, next to the configuration\n')
    said = ['init', '--sed', '-o', str(tmp_path / 'michi2.yaml'), '--observation', 'mygal.txt', '--no-deploy', '--stellar', 'lib.Mine.SED']
    assert main(said) == 0
    text = (tmp_path / 'michi2.yaml').read_text()
    assert '- {name: stellar,    library: lib.Mine.SED}' in text and 'library: lib.Mine.SED.readme' not in text  # next to the configuration: as it is
    assert '- {name: agn,        library: %s}' % (shared / 'SED' / templates.AGN) in text and '- {name: radio,      library: %s}' % (shared / 'SED' / templates.RADIO) in text
    assert not (shared / 'SED' / 'lib.Mine.SED').exists() and all((shared / 'SED' / name).is_file() for name in FIVE[1:])
    printed = capsys.readouterr().out
    assert 'Unpacked for every working directory, in %s: %s.' % (shared, ', '.join(FIVE[1:])) in printed and 'Not among the libraries' not in printed


def test_one_copy_needs_the_checkout_once(tmp_path, monkeypatch, capsys, one_for_everywhere):
    libraries()
    shared = one_for_everywhere
    shutil.copy(PHOTOMETRY, tmp_path / 'mygal.txt')
    import michi2.libraries
    of_the_checkout = michi2.libraries.repository_root
    monkeypatch.setattr(michi2.libraries, 'repository_root', lambda: None)  # the package installed, no checkout, nothing in the one copy yet
    said = ['init', '--sed', '-o', str(tmp_path / 'michi2.yaml'), '--observation', 'mygal.txt', '--no-deploy']
    assert main(said) == 1
    printed = capsys.readouterr()
    assert 'put %s and %s for every working directory, in %s yourself' % (', '.join(FIVE[:-1]), FIVE[-1], shared) in printed.err
    assert '- {name: agn,        library: %s}' % (shared / 'SED' / templates.AGN) in (tmp_path / 'michi2.yaml').read_text()
    assert not shared.exists()
    monkeypatch.setattr(michi2.libraries, 'repository_root', of_the_checkout)
    assert main(said + ['--force', '--stellar', '2']) == 0
    monkeypatch.setattr(michi2.libraries, 'repository_root', lambda: None)  # the copy is there now: no checkout is needed to use it
    assert main(said + ['--force', '--stellar', '2']) == 0
    monkeypatch.setattr(michi2.libraries, 'repository_root', of_the_checkout)  # the core is found through the checkout
    assert main(['sed', 'fit', str(tmp_path / 'michi2.yaml'), '--out', str(tmp_path / 'run'), '--no-plots', '--set', 'outputs.old_tables=false']) == 0
    monkeypatch.setattr(michi2.libraries, 'repository_root', lambda: None)
    assert main(said + ['--force']) == 1  # another library of stars, not in the one copy, and no checkout to take it from
    assert 'put %s for every working directory, in %s yourself' % (FIVE[0], shared) in capsys.readouterr().err


def test_a_line_ladder_from_the_one_copy(tmp_path, capsys, one_for_everywhere):
    shared = one_for_everywhere
    shutil.copy(L.LVG_DEMO / 'lines.txt', tmp_path)
    said = ['init', '--lvg', '-o', str(tmp_path / 'michi2.yaml'), '--observation', 'lines.txt', '--no-deploy']
    assert main(said) == 0
    assert '- {name: cloud, library: %s}' % (shared / 'LVG' / L.LVG_LIB) in (tmp_path / 'michi2.yaml').read_text()
    assert (shared / 'LVG' / L.LVG_LIB).is_file() and not (tmp_path / L.LVG_LIB).exists()
    assert main(['lvg', 'fit', str(tmp_path / 'michi2.yaml'), '--out', str(tmp_path / 'run'), '--no-plots', '--set', 'outputs.old_tables=false']) == 0
    assert 'chi2 = 52.3793' in capsys.readouterr().out
    (tmp_path / 'mine').mkdir()
    shutil.copy(L.LVG_DEMO / 'lines.txt', tmp_path / 'mine')
    shutil.copy(shared / 'LVG' / L.LVG_LIB, tmp_path / 'mine' / 'mine.lvg')
    said = ['init', '--lvg', '-o', str(tmp_path / 'mine' / 'michi2.yaml'), '--observation', 'lines.txt', '--no-deploy']
    assert main(said + ['--library', 'mine.lvg']) == 0
    assert '- {name: cloud, library: mine.lvg}' in (tmp_path / 'mine' / 'michi2.yaml').read_text()  # next to the configuration: as it is
    assert main(said + ['--library', '../mine/mine.lvg', '--force']) == 0
    assert '- {name: cloud, library: ../mine/mine.lvg}' in (tmp_path / 'mine' / 'michi2.yaml').read_text()  # a path is as given


def test_the_bounds_of_the_dust_and_of_the_stars(tmp_path, capsys):
    """`init --sed --umin/--qpah/--minebv`: the constraints in the section, by the names the libraries give their
    parameters (Umin and qPAH of the DL07, EBV of the BC03) -- and the fit takes them."""
    libraries()
    shutil.copy(PHOTOMETRY, tmp_path / 'mygal.txt')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.018126', '--deploy',
                 '--umin', '0.1', '--qpah', '4', '--minebv', '0.1']) == 0
    text = path.read_text()
    assert "  - 'warm_dust_Umin GE 0.1'" in text and "  - 'warm_dust_qPAH LE 4.0'" in text and "  - 'stellar_EBV GE 0.1'" in text
    assert main(['sed', 'fit', str(path), '--out', str(tmp_path / 'run'), '--no-plots', '--set', 'outputs.old_tables=false']) == 0
    assert 'chi2 = ' in capsys.readouterr().out


def test_the_bounds_never_without_their_component(tmp_path, capsys):
    """Umin and qPAH are of the dust, EBV of the stars of a SED fit: said of another kind, or without the component,
    the error says so."""
    assert main(['init', '--sed', '-o', str(tmp_path / 'a.yaml'), '--no-dust', '--umin', '0.1']) == 1
    assert 'do not say --no-dust with --umin' in capsys.readouterr().err
    assert main(['init', '--lvg', '--umin', '0.1', '-o', str(tmp_path / 'b.yaml')]) == 1
    assert 'are of a SED fit' in capsys.readouterr().err


def test_the_sets_said_are_baked_into_the_configuration(tmp_path):
    """`init --sed --set`: the keys stand in a block at the end, the sections they belong to complete -- the YAML
    reader takes the whole last of duplicate keys --, the rest of the template as it was."""
    import yaml
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.018126',
                 '--set', 'redshift=0.05', '--set', 'solver.mcmc.draws=20000', '--set', 'sed.prepare.infrared.snr=5.0']) == 0
    text = path.read_text()
    assert '# -- what `init --set` said' in text
    made = yaml.safe_load(text)
    assert made['redshift'] == 0.05 and made['solver']['mcmc']['draws'] == 20000
    assert made['sed']['prepare']['infrared'] == {'snr': 5.0, 'low': 'upper_limit'}, 'the branch complete'
    assert made['sed']['prepare']['optical'] == {'snr': 3.0, 'low': 'drop'} and made['sed']['filters'] == 'auto'
    assert made['components'][0]['library'].startswith('lib.FSPS')


def test_the_radio_tied_freed_or_scaled(tmp_path):
    """The three states of the radio: tied to the infrared (the template, qIR = 2.4), freed of it (--free-radio: its
    normalization searched, the component still there), and tied at another power (--qir)."""
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.5']) == 0
    text = path.read_text()
    assert "'radio_NORM" in text and '10^2.4' in text
    assert main(['init', '--sed', '-o', str(path), '--force', '--observation', 'mygal.txt', '--redshift', '0.5', '--free-radio']) == 0
    text = path.read_text()
    assert "'radio_NORM" not in text and '- {name: radio,' in text and "'warm_dust_INDEX = cold_dust_INDEX'" in text
    assert main(['init', '--sed', '-o', str(path), '--force', '--observation', 'mygal.txt', '--redshift', '0.5', '--qir', '2.6']) == 0
    text = path.read_text()
    assert '10^2.6' in text and 'qIR = 2.6' in text


def test_the_radio_states_never_without_the_radio(tmp_path, capsys):
    """Said of no radio (--no-radio), of one and the same fit (--free-radio with --qir), of a fit without the dust
    (--qir follows the infrared), or of line ladders: the error says so."""
    assert main(['init', '--sed', '-o', str(tmp_path / 'a.yaml'), '--no-radio', '--free-radio']) == 1
    assert 'there is no radio to free' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(tmp_path / 'b.yaml'), '--no-radio', '--qir', '2.6']) == 1
    assert 'do not say --no-radio' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(tmp_path / 'c.yaml'), '--free-radio', '--qir', '2.6']) == 1
    assert 'one or the other' in capsys.readouterr().err
    assert main(['init', '--sed', '-o', str(tmp_path / 'd.yaml'), '--no-dust', '--qir', '2.6']) == 1
    assert 'do not say --no-dust with --qir' in capsys.readouterr().err
    assert main(['init', '--lvg', '--free-radio', '-o', str(tmp_path / 'e.yaml')]) == 1
    assert 'are of a SED fit' in capsys.readouterr().err


# What init asked it keeps, in init.answers.yaml next to the configuration, and offers again the next init here.


def test_what_is_answered_is_kept_as_it_is_given(tmp_path, monkeypatch):
    """A question answered is in the file of the answers at once: init interrupted in the middle of asking leaves what
    was answered, and no configuration."""
    import yaml
    import michi2.begin as begin
    libraries()
    lines = ['mygal.txt\n']

    def killed_at_the_next_question(prompt):
        if lines:
            return lines.pop(0).strip()   # as a line typed is read: what the line was, its ends off
        raise KeyboardInterrupt

    monkeypatch.setattr(begin, '_typed', killed_at_the_next_question)
    monkeypatch.setattr(begin, 'terminal', lambda: True)
    assert main(['init', '--sed', '-o', str(tmp_path / 'michi2.yaml')]) == 130
    kept = yaml.safe_load((tmp_path / 'init.answers.yaml').read_text())
    assert kept == {'kind': 'SED', 'answers': {'file': 'mygal.txt'}}
    assert not (tmp_path / 'michi2.yaml').exists()


def test_the_answers_of_the_last_time_are_offered_again(tmp_path, monkeypatch, capsys):
    """The next init in the same directory asks again with what was answered in the brackets: Enter takes it, the
    configuration comes out as the last one; the michi2.yaml there is asked about once, and written over."""
    import yaml
    libraries()
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'mygal.txt\n0.05\nMyGal\n3\nn\n\ny\n\ny\n')
    assert main(['init', '--sed', '-o', str(path)]) == 0
    first = path.read_text()
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, 'y\n' + '\n' * 9)   # y: write over it; Enter for every question
    assert main(['init', '--sed', '-o', str(path)]) == 0
    printed = capsys.readouterr().out
    assert 'answer again and write over it? [Y/n]: ' in printed
    assert 'The file of the observation [mygal.txt]: ' in printed and 'Redshift [0.05]: ' in printed
    assert 'The name of the source, for the figure [MyGal]: ' in printed
    assert 'Library of stars, its number or the file [%s]: ' % templates.STELLAR[2] in printed
    assert 'Fit an AGN? [y/N]: ' in printed and 'Fit dust, warm and cold sharing one grid point? [Y/n]: ' in printed
    assert 'The tables of the fit, 1 or 2 [1]: ' in printed and 'The libraries for this fit, 1 or 2 [1]: ' in printed
    assert path.read_text() == first
    kept = yaml.safe_load((tmp_path / 'init.answers.yaml').read_text())
    assert kept['kind'] == 'SED' and kept['answers']['redshift'] == '0.05' and kept['answers']['agn'] is False


def test_what_the_command_line_says_is_not_the_remembered(tmp_path, monkeypatch, capsys):
    """What the command line says is still not asked for, remembered or not; the rest is."""
    libraries()
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'mygal.txt\n0.05\nMyGal\n3\nn\n\ny\n\ny\n')
    assert main(['init', '--sed', '-o', str(path)]) == 0
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, 'y\n' + '\n' * 8)
    assert main(['init', '--sed', '-o', str(path), '--redshift', '0.3']) == 0
    printed = capsys.readouterr().out
    assert 'Redshift [' not in printed and 'The file of the observation [mygal.txt]: ' in printed
    assert '\n  redshift: 0.3\n' in path.read_text()


def test_fresh_asks_from_the_start(tmp_path, monkeypatch, capsys):
    """`--fresh`: the questions as ever they were, what was answered not read (michi2.yaml there wants --force as
    before); what this run answers is written in the place of what was in the file."""
    import yaml
    libraries()
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'mygal.txt\n0.05\nMyGal\n3\nn\n\ny\n\ny\n')
    assert main(['init', '--sed', '-o', str(path)]) == 0
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, '\n' * 9)
    assert main(['init', '--sed', '-o', str(path), '--fresh', '--force']) == 0
    printed = capsys.readouterr().out
    assert 'The file of the observation [datatable_photometry.txt]: ' in printed and 'Redshift [0.018126]: ' in printed
    assert '[mygal.txt]' not in printed and 'write over it' not in printed
    assert path.read_text() == templates.SED
    kept = yaml.safe_load((tmp_path / 'init.answers.yaml').read_text())
    assert kept['kind'] == 'SED' and kept['answers'] == {'tables': ['csv', 'fits'], 'old_tables': False, 'deploy': True}


def test_of_another_kind_the_answers_are_let_be(tmp_path, monkeypatch, capsys):
    """What init answered of line ladders is not what a SED fit asks: --sed after them asks from the start, and the
    file of the answers says the kind of this run."""
    import yaml
    libraries()
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'lines.txt\n0.1\n\n\n80\n\n\n')   # the species: Enter, the library that comes with michi2
    assert main(['init', '--lvg', '-o', str(path)]) == 0
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, 'y\n' + '\n' * 9)
    assert main(['init', '--sed', '-o', str(path)]) == 0
    printed = capsys.readouterr().out
    assert 'The file of the observation [datatable_photometry.txt]: ' in printed
    assert '[lines.txt]' not in printed and '[0.1]' not in printed
    kept = yaml.safe_load((tmp_path / 'init.answers.yaml').read_text())
    assert kept['kind'] == 'SED' and kept['answers'] == {'tables': ['csv', 'fits'], 'old_tables': False, 'deploy': True}


def test_the_species_answered_are_offered_again(tmp_path, monkeypatch, capsys):
    """Of line ladders: the species of the last init in the brackets, and the question of making the library after
    them as it was answered."""
    libraries()
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'lines.txt\n0.0\nCO,CI\nn\n80\n\n\n')
    assert main(['init', '--lvg', '-o', str(path)]) == 0
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, 'y\n' + '\n' * 7)
    assert main(['init', '--lvg', '-o', str(path)]) == 0
    printed = capsys.readouterr().out
    assert 'e.g. CO,HCN,CS,HCO+ [CO, CI]: ' in printed
    assert 'Make the library of them now, with RADEX, next to the configuration? [y/N]: ' in printed
    assert 'The distance in Mpc [80]: ' in printed
    import yaml
    assert yaml.safe_load((tmp_path / 'lvg_recipe.yaml').read_text())['name'] == 'lib_z_0.000_with_CO_CI'


def test_an_answers_file_that_cannot_be_read(tmp_path, monkeypatch, capsys):
    """A file of the answers that is not of the answers, or that cannot be read: said, and the questions from the
    start; what this run answers is written in its place."""
    import yaml
    libraries()
    (tmp_path / 'init.answers.yaml').write_text(':\n\t- [')
    terminal(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n\n\n\n')
    assert main(['init', '--sed', '-o', str(tmp_path / 'michi2.yaml')]) == 0
    printed = capsys.readouterr().out
    assert 'cannot be read' in printed and 'The file of the observation [datatable_photometry.txt]: ' in printed
    assert yaml.safe_load((tmp_path / 'init.answers.yaml').read_text())['kind'] == 'SED'


def test_outside_a_terminal_nothing_is_kept_and_nothing_is_read(tmp_path, monkeypatch):
    """Outside a terminal nothing is asked: nothing is kept, and what is in the file of the answers stays as it is."""
    (tmp_path / 'init.answers.yaml').write_text('# of another time\nkind: SED\nanswers:\n  file: mygal.txt\n')
    monkeypatch.setattr('sys.stdin', io.StringIO('typed but not read\n'))
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path)]) == 0
    assert path.read_text() == templates.SED
    assert 'answers:\n  file: mygal.txt' in (tmp_path / 'init.answers.yaml').read_text()


def test_the_other_of_the_copies_and_of_the_tables_remembered(tmp_path, monkeypatch, capsys, one_for_everywhere):
    """1 or 2 answered 2 is offered again as 2 -- of the tables, and of the copy of the libraries."""
    libraries()
    shared = one_for_everywhere
    path = tmp_path / 'michi2.yaml'
    terminal(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n\n2\n2\n')
    assert main(['init', '--sed', '-o', str(path)]) == 0
    assert (tmp_path / 'michi2.yaml').read_text().count(str(shared / 'SED')) == 5
    capsys.readouterr()   # what the first init said is not of this
    terminal(monkeypatch, 'y\n' + '\n' * 9)
    assert main(['init', '--sed', '-o', str(path)]) == 0
    printed = capsys.readouterr().out
    assert 'The tables of the fit, 1 or 2 [2]: ' in printed and 'The libraries for this fit, 1 or 2 [2]: ' in printed
    assert (tmp_path / 'michi2.yaml').read_text().count(str(shared / 'SED')) == 5


def test_the_configuration_there_and_what_is_said_of_it(tmp_path, monkeypatch, capsys):
    """A michi2.yaml there: asked about when the answers of the last init are kept (n leaves it, a strange answer is
    asked again), refused otherwise -- with a word of --fresh when they are kept, without when they are not."""
    libraries()
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '--sed', '-o', str(path), '--observation', 'mygal.txt']) == 0   # flags only: no answers kept
    assert main(['init', '--sed', '-o', str(path)]) == 1
    assert '--force writes over it\n' in capsys.readouterr().err, 'no word of --fresh: there are no answers kept'
    terminal(monkeypatch, 'lines.txt\n0.1\n\n\n80\n\n\n')
    assert main(['init', '--lvg', '-o', str(tmp_path / 'other.yaml')]) == 0   # this init keeps its answers in the same directory
    monkeypatch.setattr(begin, 'terminal', lambda: False)   # the input is no terminal again
    assert main(['init', '--sed', '-o', str(path)]) == 1   # outside a terminal, the answers are not read: refused as ever
    assert '--force writes over it (--fresh answers the questions from the start again)' in capsys.readouterr().err
    terminal(monkeypatch, 'n\n')
    assert main(['init', '--sed', '-o', str(path)]) == 1
    assert '%s is left as it is: --force writes over it without asking' % path in capsys.readouterr().err
    assert path.read_text() != templates.SED, 'what was there, as it was'
    terminal(monkeypatch, 'x\ny\n\n\n\n\n\n\n\n\n')
    assert main(['init', '--sed', '-o', str(path)]) == 0   # a strange answer at the question of writing over it, then y: asked again
    assert "yes or no, not 'x'." in capsys.readouterr().out
