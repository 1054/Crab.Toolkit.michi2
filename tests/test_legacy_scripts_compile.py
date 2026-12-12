"""Every tracked Python script of the legacy toolkit compiles with the current Python.

The exceptions are two Python 2 scripts that Python 3 could never compile, and
a stub of three lines that was left unfinished in make.libs and is kept as it
is with the old scripts of makelib/. Update the list when one is fixed or removed.
"""

import subprocess
import warnings

import legacy_commands as L

DO_NOT_COMPILE = {
    'bin/bin_magphys/catalog_flux_go_fits.py',
    'bin/obsolete_20180111/michi2_extract_flux_from_fits_table (obsolete 20180112).py',
    'makelib/make_lib_SED/02_Make_Lib_SED/BC03_Constant_SFH_at_multiple_ages/a_dzliu_code_plot_BC03_single_SED.py',  # never finished
}


def test_tracked_python_scripts_compile():
    listing = subprocess.run(['git', 'ls-files', '-z', '*.py'], cwd=L.REPO, check=True,
                             capture_output=True).stdout
    files = sorted(name for name in listing.decode().split('\0') if name)
    assert len(files) > 50  # the listing must not be empty

    failures = {}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', SyntaxWarning)  # old backup scripts write '\c' in strings
        for name in files:
            try:
                compile((L.REPO / name).read_text(encoding='utf-8', errors='replace'), name, 'exec')
            except SyntaxError as error:
                failures[name] = 'line %s: %s' % (error.lineno, error.msg)
    assert sorted(failures) == sorted(DO_NOT_COMPILE), failures


# Scripts that have a shebang but are modules, backups or one-off helpers, and
# are not run directly.
NOT_RUN_DIRECTLY = {
    'bin/michi2_plot_SED_fitting_results (backup 20180202 00h00m).py',
    'data/deploy_SED/filters/HST/02_format_hst_filters.py',
    'data/deploy_SED/filters/JWST/02_format_miri_filters.py',
    'data/deploy_SED/filters/JWST/02_format_nircam_filters.py',
    'lib/python/crabbin/CrabBin.py',
    'lib/python/crabplot/CrabPlot.py',
    'lib/python/crabplot/CrabPlot_backup_20181004a.py',
    'lib/python/crabplot/CrabPlot_backup_20190104a.py',
}


def test_tracked_scripts_with_a_shebang_are_executable_in_git():
    """What a clone gets is the mode recorded in the index.

    The wrappers run some Python scripts directly; michi2-run-SED-fitting-v5
    failed with "Permission denied" when the bit of michi2_filter_flux.py was
    lost. The repository is used with core.fileMode = false on some machines,
    so a lost bit in the working tree is not noticed by git status.
    """
    listing = subprocess.run(['git', 'ls-files', '-s', '-z'], cwd=L.REPO, check=True,
                             capture_output=True).stdout
    not_executable = []
    checked = 0
    for entry in listing.decode().split('\0'):
        if not entry:
            continue
        meta, name = entry.split('\t', 1)
        with open(L.REPO / name, 'rb') as stream:
            has_shebang = stream.read(2) == b'#!'
        if not has_shebang:
            continue
        checked += 1
        if meta.split()[0] != '100755':
            not_executable.append(name)
    assert checked > 100
    assert sorted(not_executable) == sorted(NOT_RUN_DIRECTLY), not_executable
