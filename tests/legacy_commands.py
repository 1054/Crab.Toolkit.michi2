"""Commands of the legacy pipeline: michi2_v05, the wrappers and the old plotting scripts.

The regression tests and tests/baseline/make_baseline.py both use this module, so
that the frozen reference outputs and the tests run exactly the same commands.
"""

import os
import platform
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BIN = REPO / 'bin'
BASELINE = Path(__file__).resolve().parent / 'baseline'

# The prebuilt binaries shipped with the toolkit.
_V05 = {
    'Darwin': 'bin_mac/michi2_v05_mac',  # x86_64; needs Rosetta 2 on Apple Silicon
    'Linux': 'bin_linux_glibc_2_22/michi2_v05_linux_x86_64',
}


def platform_key():
    """Short name of the platform, used to tell platform-specific baselines apart."""
    return {'Darwin': 'mac', 'Linux': 'linux'}.get(platform.system(), platform.system().lower())


def v05_binary():
    """Path of the michi2_v05 binary of this platform, or None."""
    relative = _V05.get(platform.system())
    path = BIN / relative if relative else None
    return path if path is not None and path.exists() else None


def run(command, cwd, timeout=1800, env=None):
    """Run a command in `cwd`; raise with its output when it fails."""
    try:
        return subprocess.run([str(part) for part in command], cwd=str(cwd), check=True, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                              timeout=timeout)
    except subprocess.CalledProcessError as error:
        raise RuntimeError('command failed in %s:\n%s\n%s' % (cwd, ' '.join(str(c) for c in command), error.output)) from None


# ---------------------------------------------------------------------------
# LVG demo: demo/LVG_fitting_michi2/lvg_demo
# ---------------------------------------------------------------------------
LVG_DEMO = REPO / 'demo' / 'LVG_fitting_michi2' / 'lvg_demo'
LVG_LIB = 'lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg'
LVG_N_TEMPLATES = 5576
LVG_DISTANCE_MPC = '450e-6'  # 450 pc; it enters M_H2 only
# With -sampling not less than the number of templates, michi2_v05 visits every
# template.
LVG_SAMPLING = '20000'


def prepare_lvg_dir(dest):
    """Copy the LVG demo into `dest`, with the library unzipped."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copy(LVG_DEMO / 'lines.txt', dest)
    with zipfile.ZipFile(LVG_DEMO / (LVG_LIB + '.zip')) as archive:
        archive.extractall(dest)


def v05_lvg_fit(out='output/fit.out', sampling=LVG_SAMPLING, threads=1):
    """michi2_v05 on the LVG demo. Run it inside a directory made by prepare_lvg_dir."""
    return [v05_binary(), '-obs', 'lines.txt', '-lib', LVG_LIB, '-out', out,
            '-sampling', str(sampling), '-parallel', str(threads)]


def lvg_plot(fit_out='output/fit.out'):
    return [sys.executable, BIN / 'michi2_plot_LVG_fitting_results.py', fit_out,
            '-distance', LVG_DISTANCE_MPC]


# ---------------------------------------------------------------------------
# SED: the Arp220 photometry with the configuration of its 2019 run
# ---------------------------------------------------------------------------
# The inputs of that run are kept in tests/baseline/sed_arp220/inputs (the demo
# directory holds the photometry only); the libraries are unzipped from
# data/lib_SED, where they are the same files.
SED_INPUTS = BASELINE / 'sed_arp220' / 'inputs'
SED_LIB_ZIPS = REPO / 'data' / 'lib_SED'
SED_LIBS = (
    'lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED',  # stellar
    'lib.MullaneyAGN.SED',                                 # AGN
    'lib.DL07.2010.03.18.spec.2.0.HiExCom.SED',            # warm dust
    'lib.DL07.2010.03.18.spec.2.0.LoExCom.SED',            # cold dust
    'lib.RadioPowerlaw.Varied.Slope.SED',                  # radio
)
SED_INPUT_FILES = ('fit_5.in', 'filter.list', 'datatable_photometry.txt')
SED_REDSHIFT = '0.018126'
# The two constraints that michi2-run-SED-fitting-v5 adds by default: the warm and
# the cold dust share one grid point, and the radio normalisation follows the IR
# luminosity with qIR = 2.4.
SED_CONSTRAINTS = (
    'LIB3_INDEX = LIB4_INDEX',
    'LIB5_NORM = ((LIB3_NORM*(10^LIB3_PAR3))+(LIB4_NORM*(10^LIB4_PAR3)))*40.31970/3750/10^2.4',
)
SED_SAMPLING = '600'  # about 600 trials x 0.16 s with one thread
SED_FIT_OUT = 'fit_5.out'


def sed_libs_available():
    return all((SED_LIB_ZIPS / (name + '.zip')).exists() for name in SED_LIBS)


def prepare_sed_dir(dest):
    """Put the inputs of the 2019 Arp220 run and the unzipped libraries into `dest`."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    for name in SED_INPUT_FILES:
        shutil.copy(SED_INPUTS / name, dest)
    shutil.copytree(SED_INPUTS / 'filters', dest / 'filters')
    for name in SED_LIBS:
        with zipfile.ZipFile(SED_LIB_ZIPS / (name + '.zip')) as archive:
            archive.extract(name, dest)  # the zips also hold a readme file


def v05_sed_fit(sampling=SED_SAMPLING, threads=1):
    """michi2_v05 on Arp220. Run it inside a directory made by prepare_sed_dir."""
    command = [v05_binary(), '-obs', 'fit_5.in', '-redshift', SED_REDSHIFT]
    for name in SED_LIBS:
        command += ['-lib', name]
    command += ['-filter', 'filter.list']
    for constraint in SED_CONSTRAINTS:
        command += ['-constraint', constraint]
    return command + ['-out', SED_FIT_OUT, '-sampling', str(sampling), '-parallel', str(threads)]


def sed_plot():
    """The SED plotting script, as michi2-run-SED-fitting-v5 calls it."""
    return [sys.executable, BIN / 'michi2_plot_SED_fitting_results_for_michi2_v05.py', SED_FIT_OUT,
            '-out', 'results_fit_5/fit_5.pdf', '-flux', 'datatable_photometry.txt', '-source', 'Arp220']


# ---------------------------------------------------------------------------
# The demos: each is run by its script, as its README says
# ---------------------------------------------------------------------------
DEMOS = (
    # directory under demo/, script, a file that the run must produce (relative
    # to the directory the script is run from)
    ('SED_fitting_michi2/GN20', 'run_demo.bash', 'run_GN20/results_fit_5/best-fit_param_Mstar.txt'),
    ('SED_fitting_michi2/Arp220', 'run_demo.bash', 'run_Arp220/results_fit_5/best-fit_param_Mstar.txt'),
    ('SED_fitting_michi2/ID_628146', 'run_demo.bash', 'run_ID_628146/results_fit_5/best-fit_param_Mstar.txt'),
    ('LVG_fitting_michi2/lvg_demo', 'run_lvg_fitting_michi2.sh', 'run_lvg/output/fit.out'),
)


def michi2_command(where):
    """A directory with a `michi2` command: the package of this checkout, run by the Python of the tests -- what the
    installed package puts on the PATH."""
    where = Path(where)
    where.mkdir(parents=True, exist_ok=True)
    command = where / 'michi2'
    command.write_text('#!/bin/bash\nexec "%s" -m michi2.cli "$@"\n' % sys.executable)
    command.chmod(0o755)
    return where


def environment(michi2=None):
    """The environment for a script of the old pipeline: the package of this checkout importable, and `michi2` on the
    PATH when a directory with the command is given (none: the scripts find the package of the checkout themselves)."""
    variables = dict(os.environ)
    variables['PYTHONPATH'] = str(REPO / 'src') + (os.pathsep + variables['PYTHONPATH'] if variables.get('PYTHONPATH') else '')
    if michi2 is not None:
        variables['PATH'] = str(michi2) + os.pathsep + variables['PATH']
    return variables


def run_demo(demo_dir, script, cwd, sampling=30, threads=2, michi2='command'):
    """Run a demo script with SETUP.bash sourced and a small number of trials.

    The script is started in `cwd`, as the READMEs say; the working directory
    it creates (run_<name>/) is relative to `cwd`. The SED demos go through
    michi2-run-SED-fitting-v5, which fits by the new michi2 since 2026-12-13:
    `michi2` is put on the PATH ('command': a directory with it is made under
    `cwd`; None: the wrapper finds the package of the checkout itself).
    """
    variables = dict(environment(None if michi2 is None else michi2_command(Path(cwd) / 'michi2-command')),
                     SAMPLING=str(sampling), PARALLEL=str(threads), MICHI2_NO_TEX=os.environ.get('MICHI2_NO_TEX', ''))
    shell = 'source "$1" > /dev/null 2>&1; exec bash "$2/$3"'
    return run(['bash', '-c', shell, 'bash', REPO / 'SETUP.bash', demo_dir, script], cwd, env=variables)
