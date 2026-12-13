"""michi2-run-SED-fitting-v5 fits by the new michi2 (2026-12-13): it unpacks the libraries with `michi2 lib deploy SED`
and makes the search of michi2_v05 with `michi2 core legacy`, which writes the table michi2_v05 wrote and the .info next
to it; the old plotting script reads that table as before. michi2_v05 itself is not run, so the old script works on a
machine that has no binary of it. The options are as they were, and there is -seed."""

import shutil

import pytest

import legacy_commands as L

WRAPPER = L.BIN / 'michi2-run-SED-fitting-v5'
PHOTOMETRY = L.REPO / 'demo' / 'SED_fitting_michi2' / 'Arp220' / 'datatable_photometry.txt'
STELLAR = 'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED'  # the default of the wrapper
COMMAND = ('-flux', 'datatable_photometry.txt', '-redshift', '0.018126', '-obj-name', 'Trial', '-sampling', '30', '-parallel', '2',
           '-overwrite')


def fitted(work, *more, michi2='command'):
    """The wrapper run in `work` on the Arp220 photometry: what it printed. With `michi2`: a directory with the command
    on the PATH, as an installed package gives; with None: nothing of the kind, so the wrapper finds the package of the
    checkout itself."""
    if not L.sed_libs_available():
        pytest.skip('the libraries of the demo are not in data/lib_SED')
    shutil.copy(PHOTOMETRY, work)
    if michi2 == 'command':
        michi2 = L.michi2_command(work / 'command')
    return L.run(['bash', WRAPPER] + list(COMMAND) + list(more), work, env=dict(L.environment(michi2), MICHI2_NO_TEX='1'), timeout=900).stdout


def test_the_wrapper_fits_by_the_new_michi2(tmp_path):
    said = fitted(tmp_path)
    assert 'Running michi2 lib deploy SED %s lib.MullaneyAGN.SED' % STELLAR in said and 'All libraries found.' not in said
    assert 'Running michi2 core legacy (the search of michi2_v05)' in said and 'michi2_v05 -obs' not in said
    assert 'michi2 core legacy --obs fit_5.in --redshift 0.018126 --lib %s' % STELLAR in said
    assert '--sampling 30 --walkers 2 --threads 2 --seed 1' in said  # -parallel is as many walkers; the seed is 1 unless said
    assert '--constraint LIB3_INDEX' in said and '--constraint LIB5_NORM' in said  # the warm and the cold dust share a point; the radio follows the infrared
    assert 'filter.list has 59 rows for 88 points of fit_5.in: fitted at the tabulated wavelengths, as michi2_v05 did.' in said
    table = (tmp_path / 'fit_5.out').read_text()
    assert table.startswith('#        i0           chi2') and len(table.splitlines()) > 3
    info = (tmp_path / 'fit_5.out.info').read_text()
    assert 'NLIB = 5' in info and 'LIB1 = %s' % STELLAR in info and 'LIB5 = lib.RadioPowerlaw.Single.SED' in info and 'REDSHIFT = 0.018126' in info
    # the old plotting script reads the table as before
    assert (tmp_path / 'results_fit_5' / 'best-fit_param_Mstar.txt').stat().st_size > 0
    assert (tmp_path / 'results_fit_5' / 'fit_5.pdf').is_file() and (tmp_path / 'results_fit_5' / 'best-fit_SED_Trial.txt').is_file()
    assert 'michi2 sed postprocess fit_5.out' in said  # where the tables and the plots of the new michi2 come from


def test_without_the_command_installed_the_wrapper_finds_the_checkout(tmp_path):
    said = fitted(tmp_path, '-seed', '7', '-no-agn', michi2=None)
    assert '--seed 7' in said and 'NoAGN=1' in said
    assert 'LIB2 = lib.DL07.2010.03.18.spec.2.0.HiExCom.SED' in (tmp_path / 'fit_5.out.info').read_text()  # the AGN left out: the dust is LIB2 and LIB3
    # the constraints by the numbers of the components: the dust shares a point, the radio follows the infrared of LIB2 and LIB3
    # (the command line is printed as the shell quotes it, so only what comes before the first space is looked for)
    assert '--constraint LIB2_INDEX' in said and '--constraint LIB4_NORM' in said and '--constraint LIB5_NORM' not in said
    assert (tmp_path / 'results_fit_5' / 'best-fit_param_Mstar.txt').stat().st_size > 0
