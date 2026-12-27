"""What was asked for on the trial of 2026-12-14: `lib deploy` takes the libraries a configuration names; `michi2 init` need not be
told --sed or --lvg (on a terminal it asks first); the tables of a fit are csv and FITS by default, with those of michi2 v05 by name as
an option; the best-fit SED is a table too; `michi2 fit` is of the kind its configuration says; and `--legacy` is the search of michi2
v05, with its tables. The trial went on (2026-12-15): `--output` is `--out`; a configuration runs into `output`; what was not written
is not said on the terminal."""

import io
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import ascii as asciitable
from astropy.table import Table

import legacy_commands as L
import test_package_batch
from michi2 import begin, libraries, tables, templates
from michi2.batch import fit_pixels
from michi2.cli import main
from test_package_sed import AS_V05, a_configuration, read_yaml

needs_libraries = pytest.mark.skipif(not L.sed_libs_available(), reason='the libraries of the Arp220 run are not in this checkout')
FIVE = (templates.STELLAR[0], templates.AGN, templates.WARM, templates.COLD, templates.RADIO)
KIND = 'A SED fit, or a fit of molecular line ladders? [sed]: '


def asked(monkeypatch, typed):
    """The input is a terminal, on which `typed` was typed: a line an answer."""
    monkeypatch.setattr(begin, 'terminal', lambda: True)
    monkeypatch.setattr('sys.stdin', io.StringIO(typed))


@pytest.fixture(autouse=True)
def one_for_everywhere(monkeypatch, tmp_path):
    """One copy of the libraries for every working directory is, in a test, under the temporary directory -- never in the home
    directory of whoever runs the tests."""
    import michi2.libraries
    shared = tmp_path / 'elsewhere' / 'libraries'
    monkeypatch.setattr(michi2.libraries, 'shared_directory', lambda: shared)
    return shared


# ---------------------------------------------------------------------------
# The libraries a configuration names
# ---------------------------------------------------------------------------
@needs_libraries
def test_deploy_takes_the_libraries_a_configuration_names(tmp_path, capsys):
    here = tmp_path / 'here'
    here.mkdir()
    (here / 'michi2.yaml').write_text(templates.sed(stellar='2', agn=False))  # BC03.MultiAge, no AGN
    assert main(['lib', 'deploy', 'SED', '--into', str(here)]) == 0
    four = (templates.STELLAR[1], templates.WARM, templates.COLD, templates.RADIO)
    printed = capsys.readouterr().out
    assert 'michi2.yaml names 4 libraries: %s' % ', '.join(four) in printed
    assert all((here / name).is_file() for name in four) and (here / 'filters').is_dir()  # the filter curves come with a SED fit
    assert not (here / templates.AGN).exists() and not (here / templates.STELLAR[0]).exists()
    # with no configuration there: the five of a SED fit by default; a name is taken as it is
    (tmp_path / 'bare').mkdir()
    assert main(['lib', 'deploy', 'SED', '--into', str(tmp_path / 'bare')]) == 0
    assert all((tmp_path / 'bare' / name).is_file() for name in libraries.SED_DEFAULT)
    assert main(['lib', 'deploy', 'SED', templates.AGN, '--into', str(here)]) == 0 and (here / templates.AGN).is_file()
    assert 'names' not in capsys.readouterr().out
    # a configuration elsewhere (--config), of a line ladder: without one there is no default
    (tmp_path / 'lvg').mkdir()
    (tmp_path / 'none').mkdir()
    (tmp_path / 'elsewhere.yaml').write_text(templates.lvg())
    assert main(['lib', 'deploy', 'LVG', '--into', str(tmp_path / 'lvg'), '--config', str(tmp_path / 'elsewhere.yaml')]) == 0
    assert (tmp_path / 'lvg' / L.LVG_LIB).is_file() and not (tmp_path / 'lvg' / 'michi2.yaml').exists()
    assert main(['lib', 'deploy', 'LVG', '--into', str(tmp_path / 'none')]) == 1
    assert 'there is no default, and no michi2.yaml here names one' in capsys.readouterr().err
    assert main(['lib', 'deploy', 'LVG', '--into', str(here)]) == 1  # the configuration there is of a SED fit
    assert 'is the configuration of a sed fit, not of LVG libraries' in capsys.readouterr().err


def test_what_a_configuration_names(tmp_path):
    assert libraries.named_in(tmp_path / 'none.yaml', 'SED') == []  # no such file
    for text in ('fit_type: sed\ncomponents: []\n', 'components: notalist\n', 'components:\n- {name: a}\n- b\n', '- a list\n'):
        (tmp_path / 'c.yaml').write_text(text)
        assert libraries.named_in(tmp_path / 'c.yaml', 'SED') == []
    (tmp_path / 'c.yaml').write_text('components:\n- {name: a, library: /one/copy/for/all/lib.A.SED}\n- {library: sub/lib.B.lvg}\n')
    assert libraries.named_in(tmp_path / 'c.yaml', 'SED') == ['lib.A.SED', 'lib.B.lvg']  # by the names of their files, wherever they are
    (tmp_path / 'c.yaml').write_text('fit_type: lvg\ncomponents: [{library: a.lvg}]\n')
    with pytest.raises(ValueError, match='is the configuration of a lvg fit, not of SED libraries'):
        libraries.named_in(tmp_path / 'c.yaml', 'SED')
    (tmp_path / 'c.yaml').write_text('components: [unclosed\n')
    with pytest.raises(ValueError, match='is not YAML'):
        libraries.named_in(tmp_path / 'c.yaml', 'SED')


# ---------------------------------------------------------------------------
# What michi2 init asks
# ---------------------------------------------------------------------------
def test_init_asks_its_kind_first(tmp_path, monkeypatch, capsys):
    asked(monkeypatch, 'lvg\nlines.txt\n0.1\n\n\n80\n\n\n')
    path = tmp_path / 'michi2.yaml'
    assert main(['init', '-o', str(path)]) == 0
    text = path.read_text()
    assert 'fit_type: lvg ' in text and '\n  redshift: 0.1 ' in text and '  distance_mpc: 80' in text
    printed = capsys.readouterr().out
    assert printed.count(KIND) == 1
    assert printed.index(KIND) < printed.index('The file of the observation [lines.txt]: ') < printed.index('Redshift [0.0]: ')
    assert printed.index('The tables of the fit, 1 or 2 [1]: ') < printed.index('The libraries for this fit, 1 or 2 [1]: ')
    assert (tmp_path / L.LVG_LIB).is_file()  # Enter to the last question: the library next to the configuration
    asked(monkeypatch, 'x\ns\nmygal.txt\n0.05\n\n\n\n\n\n\n')
    assert main(['init', '-o', str(tmp_path / 'sed.yaml')]) == 0
    printed = capsys.readouterr().out
    assert "sed or lvg, not 'x'." in printed and printed.count(KIND) == 2
    assert 'fit_type: sed ' in (tmp_path / 'sed.yaml').read_text() and printed.count('Redshift [0.018126]: ') == 1
    asked(monkeypatch, '2\nmygal.txt\n0.05\n')
    assert main(['init', '-o', str(tmp_path / 'lvg.yaml')]) == 0 and 'fit_type: lvg ' in (tmp_path / 'lvg.yaml').read_text()
    capsys.readouterr()
    # said on the command line: not asked
    asked(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n\n\n')
    assert main(['init', '--sed', '-o', str(path), '--force']) == 0
    assert KIND not in capsys.readouterr().out
    # the input ending at the first question is Enter there too: a SED fit
    asked(monkeypatch, '')
    assert main(['init', '-o', str(tmp_path / 'enter.yaml'), '--no-deploy']) == 0 and 'fit_type: sed ' in (tmp_path / 'enter.yaml').read_text()
    # outside a terminal the kind is to be said
    monkeypatch.setattr(begin, 'terminal', lambda: False)
    monkeypatch.setattr('sys.stdin', io.StringIO(''))
    assert main(['init', '-o', str(tmp_path / 'bare.yaml')]) == 1
    assert 'a SED fit (--sed) or a fit of line ladders (--lvg): on a terminal michi2 init asks which' in capsys.readouterr().err
    assert not (tmp_path / 'bare.yaml').exists()


def test_the_tables_of_the_fit_csv_by_default_ascii_with_those_of_v05_on_request(tmp_path, monkeypatch, capsys):
    path = tmp_path / 'michi2.yaml'
    said = ['init', '--sed', '-o', str(path), '--observation', 'mygal.txt', '--redshift', '0.5']
    assert main(said) == 0
    assert '\noutputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}' in path.read_text()
    assert main(said + ['--force', '--tables', 'ascii,fits', '--old-tables']) == 0
    assert '\noutputs: {tables: [ascii, fits], plots: true, legacy_compat: false, old_tables: true}' in path.read_text()
    assert main(said + ['--force', '--tables', 'csv', '--no-old-tables', '--no-deploy']) == 0
    assert '\noutputs: {tables: [csv], plots: true, legacy_compat: false, old_tables: false}' in path.read_text()
    assert main(said + ['--force', '--tables', 'txt']) == 1
    assert 'the formats of the tables: csv, ascii, fits, comma-separated, not \'txt\'' in capsys.readouterr().err
    assert main(said + ['--force', '--old-tables', '--no-old-tables']) == 1
    assert 'one of --old-tables and --no-old-tables: they say the opposite' in capsys.readouterr().err
    assert '\noutputs: {tables: [csv], plots: true, legacy_compat: false, old_tables: false}' in path.read_text()  # nothing written by what was refused


@needs_libraries
def test_asked_for_the_tables_of_the_fit(tmp_path, monkeypatch, capsys):
    asked(monkeypatch, 'sed\nmygal.txt\n0.05\n\n\n\n\n\n2\n\n')  # the tables: 2, ascii (IPAC) and FITS with the tables of v05
    path = tmp_path / 'asked.yaml'
    assert main(['init', '-o', str(path)]) == 0
    text = path.read_text()
    assert '\noutputs: {tables: [ascii, fits], plots: true, legacy_compat: false, old_tables: true}' in text
    printed = capsys.readouterr().out
    assert printed.count('The tables of the fit: in csv and in FITS (1), or in ascii (IPAC) and in FITS with the tables of michi2 v05 by name,') == 1
    assert printed.count('The tables of the fit, 1 or 2 [1]: ') == 1 and all((tmp_path / name).is_file() for name in FIVE)
    asked(monkeypatch, 'sed\nmygal.txt\n0.05\n\n\n\n\n\nx\n\n')  # not 1 or 2: asked again
    assert main(['init', '-o', str(path), '--force']) == 0
    printed = capsys.readouterr().out
    assert "1 or 2, not 'x'." in printed and printed.count('The tables of the fit, 1 or 2 [1]: ') == 2
    assert '\noutputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}' in path.read_text()
    # said on the command line: not asked
    asked(monkeypatch, 'mygal.txt\n0.05\n\n\n\n\n\n')
    assert main(['init', '--sed', '-o', str(path), '--force', '--tables', 'ascii', '--no-deploy']) == 0
    printed = capsys.readouterr().out
    assert 'The tables of the fit' not in printed
    assert '\noutputs: {tables: [ascii], plots: true, legacy_compat: false, old_tables: false}' in path.read_text()


# ---------------------------------------------------------------------------
# The tables of a fit
# ---------------------------------------------------------------------------
@needs_libraries
def test_the_tables_of_a_fit_are_csv_and_fits(sed_dir):
    a_configuration(sed_dir, sed=AS_V05, run={'output_dir': 'run'}, outputs={'old_tables': False, 'plots': False, 'tables': ['csv', 'fits']},
                    solver={'type': 'enumerate'})
    from michi2.config import load
    from michi2.fit import run_fit
    run_fit(load(sed_dir / 'michi2.yaml', 'sed'), base=str(sed_dir), log=lambda *a: None)
    tables = sed_dir / 'run' / 'tables'
    assert sorted(path.name for path in tables.iterdir()) == ['best_fit_sed.csv', 'channels.csv', 'channels.fits', 'minima.csv', 'minima.fits',
                                                              'parameters.csv', 'parameters.fits', 'samples.fits', 'templates.csv', 'templates.fits']
    for name in ('parameters', 'channels', 'templates', 'minima'):
        csv, fits = asciitable.read(str(tables / (name + '.csv')), format='csv'), Table.read(str(tables / (name + '.fits')))
        assert csv.colnames == fits.colnames and len(csv) == len(fits), name
        for column in csv.colnames:
            if csv[column].dtype.kind in 'fiu':
                assert np.array_equal(np.asarray(csv[column], dtype=float), np.asarray(fits[column], dtype=float), equal_nan=True), (name, column)
            else:
                assert [str(value).strip() for value in csv[column]] == [str(value).strip() for value in fits[column]], (name, column)
    with open(tables / 'parameters.csv') as stream:
        first = stream.readline()
    assert first.startswith('name,component,description,unit,log,best,chi2,legacy_median,') and '"the ' in open(tables / 'parameters.csv').read()
    parameters = asciitable.read(str(tables / 'parameters.csv'), format='csv')
    assert np.isnan(parameters['legacy_sigma']).any()  # a number that is not a number is nan in the file, and read back so


def test_csv_is_one_way_to_write_a_table(tmp_path):
    from astropy.table import Table
    from michi2 import tables
    table = Table(rows=[[1.5, 'nan', True, 'a, b', 3], [float('nan'), '-inf', False, 'plain', float('inf')]], names=['a', 'b', 'c', 'd', 'e'])
    table['b'] = table['b'].astype(float)
    tables.write_csv(table, tmp_path / 't.csv')
    assert open(tmp_path / 't.csv', newline='').read() == 'a,b,c,d,e\n1.5,nan,True,"a, b",3.0\nnan,-inf,False,plain,inf\n'
    read = asciitable.read(str(tmp_path / 't.csv'), format='csv')
    assert read['b'][1] == -np.inf and read['e'][1] == np.inf and np.isnan(read['a'][1]) and list(read['d']) == ['a, b', 'plain']
    masked = Table({'x': [1], 'y': [2.5]}, masked=True)
    masked['y'].mask = [True]
    tables.write_csv(masked, tmp_path / 'm.csv')
    assert open(tmp_path / 'm.csv', newline='').read() == 'x,y\n1,\n'


@needs_libraries
def test_the_best_fit_sed_is_a_table_too(sed_dir):
    a_configuration(sed_dir, sed=AS_V05, run={'output_dir': 'run'}, outputs={'old_tables': False, 'plots': False, 'tables': ['csv']},
                    solver={'type': 'enumerate'})
    from michi2.config import load
    from michi2.fit import run_fit
    run_fit(load(sed_dir / 'michi2.yaml', 'sed'), base=str(sed_dir), log=lambda *a: None)
    tables = sed_dir / 'run' / 'tables'
    with open(tables / 'best_fit_sed.csv') as stream:
        assert stream.readline().strip() == 'wave_um,flux_mJy,flux_stellar_mJy,flux_agn_mJy,flux_warm_dust_mJy,flux_cold_dust_mJy,flux_radio_mJy'
    best = np.loadtxt(tables / 'best_fit_sed.csv', delimiter=',', skiprows=1)
    assert best.shape[1] == 7 and len(best) > 1000 and np.all(np.diff(best[:, 0]) > 0) and best[:, 0].min() < 0.1 and best[:, 0].max() > 1e5
    assert np.allclose(best[:, 1], best[:, 2:].sum(axis=1), rtol=1e-12, atol=0.0)  # the flux is the sum of its components
    channels = asciitable.read(str(tables / 'channels.csv'), format='csv')
    np.testing.assert_allclose(channels['model'], np.interp(np.asarray(channels['wave_um'], dtype=float), best[:, 0], best[:, 1]), rtol=1e-9)
    assert best[:, 1].max() >= np.max(channels['model'])  # the spectrum runs between the points too


# ---------------------------------------------------------------------------
# michi2 fit
# ---------------------------------------------------------------------------
def test_michi2_fit_takes_its_kind_from_the_configuration(tmp_path, lvg_dir, capsys):
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    assert main(['fit', str(path), '--out', str(tmp_path / 'run'), '--solver', 'enumerate']) == 0
    out = capsys.readouterr().out
    assert 'chi2 = 52.3793' in out and '5576 combinations' in out and 'Tkin' in out
    assert (tmp_path / 'run' / 'tables' / 'parameters.csv').is_file() and not (tmp_path / 'run' / 'tables' / 'best_fit_sed.csv').exists()
    assert not list((tmp_path / 'run' / 'tables').glob('best-fit_param_*'))
    given = yaml.safe_load(path.read_text())
    del given['fit_type']
    (tmp_path / 'none.yaml').write_text(yaml.safe_dump(given))
    assert main(['fit', str(tmp_path / 'none.yaml')]) == 1
    assert 'none.yaml does not say fit_type, sed or lvg' in capsys.readouterr().err
    assert main(['sed', 'fit', str(path)]) == 1  # a configuration of line ladders is not a SED fit
    assert "says fit_type 'lvg', but this is a sed fit" in capsys.readouterr().err
    assert main(['fit']) == 1  # no configuration at all
    assert 'there is no michi2.yaml: write one (`michi2 init`)' in capsys.readouterr().err


def test_the_output_directory_by_its_two_names_and_relative_to_where_one_is(tmp_path, lvg_dir, capsys, monkeypatch):
    """`--output` is `--out` under another name: the run goes to that directory, made when it is not there (its parents too); a
    relative path is from the working directory, not from the configuration's (asked for on the trial, 2026-12-15)."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    assert 'output_dir: output,' in path.read_text()  # the directory a configuration names: `output`, next to it
    where = tmp_path / 'somewhere' / 'else'
    where.mkdir(parents=True)
    monkeypatch.chdir(where)
    for name in ('--output', '--out'):
        assert main(['fit', str(path), name, 'fits/first/run', '--solver', 'enumerate', '--no-plots']) == 0
        run = where / 'fits' / 'first' / 'run'
        assert capsys.readouterr().out.rstrip().endswith('Done: %s' % run)  # said absolute
        assert (run / 'tables' / 'parameters.csv').is_file()
        shutil.rmtree(where / 'fits')  # the other name makes it again
    assert not (tmp_path / 'lvg' / 'output').exists()  # the directory itself, not a parent that a run_<name> goes in


def test_what_was_not_written_is_not_said_on_the_terminal(tmp_path, lvg_dir, capsys):
    """outputs.old_tables a number under the number of solutions: the chi-square tables of v05 are not written, and the terminal
    does not say so -- what was not written makes one ask why (the trial, 2026-12-15) --; run.resolved.yaml says it, with the
    other notes."""
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    assert main(['fit', str(path), '--set', 'outputs.old_tables=10', '--solver', 'enumerate', '--no-plots']) == 0
    out = capsys.readouterr().out
    assert '5576 combinations' in out and 'chi-square_table' not in out and 'not written' not in out
    written = sorted(file.name for file in (tmp_path / 'lvg' / 'output' / 'tables').iterdir())
    assert 'best-fit_param_Tkin.txt' in written and not any(name.startswith('chi-square_table') for name in written)
    said = [note for note in read_yaml(tmp_path / 'lvg' / 'output' / 'run.resolved.yaml')['provenance']['notes']
            if note.startswith('chi-square_table_*.txt are not written')]
    assert said == [tables.LEFT_OUT % (5576, 10)]


# ---------------------------------------------------------------------------
# --legacy: the search of michi2 v05 and its fit
# ---------------------------------------------------------------------------
@needs_libraries
def test_legacy_is_the_way_michi2_v05_fitted(sed_dir, capsys):
    a_configuration(sed_dir, sed=AS_V05, run={'output_dir': 'run'}, outputs={'tables': ['csv'], 'old_tables': False, 'plots': False},
                    solver={'type': 'enumerate'})
    command = ['fit', str(sed_dir / 'michi2.yaml'), '--legacy', '--set', 'solver.legacy.sampling=30']
    assert main(command) == 0
    out = capsys.readouterr().out
    assert 'the search of michi2 v05' in out and 'chi2 = ' in out and '31 solutions' in out  # the mode is said first
    run = sed_dir / 'run'
    table = (run / 'fit.out').read_text()
    assert table.startswith('#        i0           chi2') and len(table.splitlines()) == 33  # 30 trials, the one michi2 v05 always adds, two of header
    info = (run / 'fit.out.info').read_text()
    assert 'NLIB = 5' in info and 'LIB1 = %s' % (sed_dir / L.SED_LIBS[0]) in info and 'REDSHIFT = %s' % L.SED_REDSHIFT in info
    names = sorted(path.name for path in (run / 'tables').iterdir())
    for name in ('parameters.txt', 'parameters.fits', 'samples.txt', 'samples.fits', 'templates.txt', 'templates.fits', 'best_fit_sed.csv',
                 'best-fit_param_Mstar.txt', 'chi-square_table_Mstar.txt'):
        assert name in names, name
    assert [name for name in names if name.startswith('best-fit_param')] and not [name for name in names if name.endswith('.csv') and name != 'best_fit_sed.csv']
    assert len(read_yaml(run / 'run.resolved.yaml')['solver']) == 7 and read_yaml(run / 'run.resolved.yaml')['solver']['type'] == 'legacy'
    # the search can be repeated: the same seed, the same table; other walkers, another table
    assert main(command + ['--out', str(sed_dir / 'again')]) == 0 and (sed_dir / 'again' / 'fit.out').read_bytes() == (run / 'fit.out').read_bytes()
    assert main(command + ['--set', 'solver.legacy.walkers=2', '--out', str(sed_dir / 'walkers')]) == 0
    other = (sed_dir / 'walkers' / 'fit.out').read_bytes()
    assert len(other.splitlines()) == 33 and other != (run / 'fit.out').read_bytes()
    # --set goes on top of --legacy
    assert main(command + ['--set', 'outputs.old_tables=false', '--out', str(sed_dir / 'set')]) == 0
    assert not list((sed_dir / 'set' / 'tables').glob('best-fit_param_*')) and (sed_dir / 'set' / 'fit.out').is_file()
    # what is refused
    assert main(['fit', str(sed_dir / 'michi2.yaml'), '--legacy', '--solver', 'enumerate']) == 1
    assert 'one of --legacy and --solver' in capsys.readouterr().err
    assert main(['fit', str(sed_dir / 'michi2.yaml'), '--legacy', '--marginal']) == 1
    assert 'the search of michi2 v05 fits the coefficients as michi2 v05 did' in capsys.readouterr().err
    # through the filter curves too
    a_configuration(sed_dir, run={'output_dir': 'curves'}, outputs={'old_tables': False, 'plots': False})
    assert main(['fit', str(sed_dir / 'michi2.yaml'), '--legacy', '--set', 'solver.legacy.sampling=30']) == 0
    assert len((sed_dir / 'curves' / 'fit.out').read_text().splitlines()) == 33


def test_a_line_ladder_the_way_michi2_v05_fitted(tmp_path, lvg_dir, capsys):
    path = tmp_path / 'lvg' / 'michi2.yaml'
    assert main(['init', '--lvg', '-o', str(path), '--observation', 'lines.txt']) == 0
    assert main(['fit', str(path), '--legacy', '--set', 'solver.legacy.sampling=200', '--no-plots']) == 0
    out = capsys.readouterr().out
    assert '201 solutions' in out and 'Tkin' in out
    run = tmp_path / 'lvg' / 'output'  # the directory the configuration names: `output`, next to it
    assert len((run / 'fit.out').read_text().splitlines()) == 203 and (run / 'fit.out.info').is_file()
    assert (run / 'tables' / 'best-fit_param_Tkin.txt').is_file() and (run / 'tables' / 'parameters.txt').is_file()
    assert not list((run / 'tables').glob('*.csv'))
    # every template once, as michi2_v05 with -sampling not less than their number: the chi2 it found at the best of them
    assert main(['fit', str(path), '--legacy', '--set', 'solver.legacy.sampling=6000', '--out', str(tmp_path / 'all'), '--no-plots']) == 0
    assert 'chi2 = 52.3793' in capsys.readouterr().out


def test_a_batch_does_not_go_the_way_of_michi2_v05(tmp_path):
    full = test_package_batch.a_lvg_batch(tmp_path)
    full['solver']['type'] = 'legacy'
    with pytest.raises(ValueError, match='the search of michi2 v05 is for one observation'):
        fit_pixels(full, base=str(tmp_path), directory=tmp_path / 'batch', log=lambda *a: None)
