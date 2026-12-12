"""The package installs (milestone M4): `pip wheel` builds it with the compiled
core in it, and installed in a clean environment the `michi2` command runs
outside the checkout, with the core the package carries.
"""

import os
import subprocess
import sys
import venv
import zipfile
from pathlib import Path

import legacy_commands as L

REPO = L.REPO


def run(command, cwd, timeout=1800):
    done = subprocess.run([str(part) for part in command], cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)
    assert done.returncode == 0, '%s:\n%s' % (' '.join(str(part) for part in command), done.stdout[-3000:])
    return done.stdout


def test_the_wheel_installs_and_the_command_runs_outside_the_checkout(tmp_path):
    dist = tmp_path / 'dist'
    run([sys.executable, '-m', 'pip', 'wheel', REPO, '--no-deps', '--no-build-isolation', '-w', dist], tmp_path)
    wheel = next(dist.glob('michi2-*.whl'))
    assert wheel.is_file()
    in_wheel = zipfile.ZipFile(wheel).namelist()
    assert not [name for name in in_wheel if name.startswith('makelib/')]  # the old scripts of makelib/ are not a package
    assert 'michi2/makelib/recipes/sed/radio_powerlaw.yaml' in in_wheel

    home = tmp_path / 'venv'
    venv.EnvBuilder(with_pip=True, system_site_packages=True).create(home)
    python = home / ('Scripts' if os.name == 'nt' else 'bin') / 'python'
    run([python, '-m', 'pip', 'install', '--no-deps', '--no-index', wheel], tmp_path)
    michi2 = python.parent / 'michi2'

    # outside the checkout: no checkout to find the core in, so the one the package carries
    said = run([python, '-c', 'from michi2.core import locate, repository_root; print(locate()); print(repository_root())'], tmp_path)
    assert said.strip().splitlines()[-1] == 'None' and '_core_bin' in said
    assert 'michi2 1.' in run([michi2, '--version'], tmp_path)
    usage = run([michi2, 'core', 'help'], tmp_path)
    assert 'Usage:' in usage and 'michi2-core run --spec' in usage
    assert 'michi2 sed fit' in run([michi2, '--help'], tmp_path)
    listed = run([michi2, 'makelib', 'list'], tmp_path)  # the recipes of the package travel with it
    assert 'co_ci ' in listed and 'co_ci_varying_abundance ' in listed and 'radio_powerlaw_single ' in listed and '15 recipes' in listed
    # a library of SED templates from a recipe of the package, one that reads no model (M5)
    made = run([michi2, 'makelib', 'sed', 'radio_powerlaw_single', '--out', 'made', '--formats', 'fits'], tmp_path)
    assert 'Wrote made/lib.RadioPowerlaw.Single.fits' in made and (tmp_path / 'made' / 'lib.RadioPowerlaw.Single.fits').is_file()
    assert 'Usage:' in run([michi2, 'core'], tmp_path)

    # a fit, with the core the package carries
    work = tmp_path / 'lvg'
    L.prepare_lvg_dir(work)
    run([michi2, 'init', '--lvg', '-o', 'michi2.yaml'], work)
    out = run([michi2, 'lvg', 'fit', 'michi2.yaml', '--out', 'run', '--set', 'outputs.old_tables=false'], work)
    assert 'chi2 = 52.3793' in out and '5576 combinations' in out
    assert (work / 'run' / 'tables' / 'parameters.txt').is_file() and (work / 'run' / 'plots' / 'sled.pdf').is_file()
    # what is wrong is told in a line, and the exit code says it
    done = subprocess.run([str(michi2), 'sed', 'fit', str(work / 'michi2.yaml')], cwd=str(work), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert done.returncode == 1 and 'michi2:' in done.stderr
