"""The package installs (milestone M4): `pip wheel` builds it with the compiled
core in it, and installed in a clean environment the `michi2` command runs
outside the checkout, with the core the package carries.
"""

import os
import subprocess
import sys
import venv
import zipfile

from michi2 import __version__

import legacy_commands as L
from test_makelib_sed import write_mullaney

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

    home = tmp_path / 'venv'
    venv.EnvBuilder(with_pip=True, system_site_packages=True).create(home)
    python = home / ('Scripts' if os.name == 'nt' else 'bin') / 'python'
    run([python, '-m', 'pip', 'install', '--no-deps', '--no-index', wheel], tmp_path)
    michi2 = python.parent / 'michi2'

    # outside the checkout: no checkout to find the core in, so the one the package carries
    said = run([python, '-c', 'from michi2.core import locate, repository_root; print(locate()); print(repository_root())'], tmp_path)
    assert said.strip().splitlines()[-1] == 'None' and '_core_bin' in said
    assert run([michi2, '--version'], tmp_path).strip() == 'michi2 %s' % __version__
    assert 'version = "%s"' % __version__ in (REPO / 'pyproject.toml').read_text()  # the one a release has: 6.0.0, after v05
    usage = run([michi2, 'core', 'help'], tmp_path)
    assert 'Usage:' in usage and 'michi2-core run --spec' in usage
    assert 'michi2 sed fit' in run([michi2, '--help'], tmp_path)
    listed = run([michi2, 'makelib', 'list'], tmp_path)  # the kinds and their presets travel with it
    assert 'co_ci_varying_abundance *, co_ci' in listed and 'varied_slope *, single' in listed and 'fir_thick_dust' in listed and 'radio_mm_fir_lines' in listed and '13 kinds' in listed
    # a library of SED templates from a preset of the package, one that reads no model (M5)
    made = run([michi2, 'makelib', 'radio_powerlaw', '--preset', 'single', '--out', 'made', '--formats', 'fits'], tmp_path)
    assert 'Wrote made/lib.RadioPowerlaw.Single.fits' in made and (tmp_path / 'made' / 'lib.RadioPowerlaw.Single.fits').is_file()
    assert 'Usage:' in run([michi2, 'core'], tmp_path)

    # the third-party data are not in the wheel: `setup` puts them where the recipes read them, by $MICHI2_THIRD_PARTY here
    with zipfile.ZipFile(wheel) as archive:
        assert not [name for name in archive.namelist() if name.startswith('data/')]
        assert 'michi2/pdbi.py' in archive.namelist()  # CrabPdBI travels with the package
        assert any(name.endswith('/LICENSE') for name in archive.namelist())  # and the licence
    said = run([python, '-c', 'from michi2 import pdbi; print(pdbi.calc_radio_line_frequencies("CO(1-0)"), round(float(pdbi.convert_flux2lsun(1.0, 115.2712018, 2.0, 100.0)), 4))'], tmp_path)
    assert '115.2712018 397.2852' in said  # 1.0339577e-3 * 100 Mpc^2 * 115.27 GHz / (1 + 2)
    table = tmp_path / 'table'
    write_mullaney(table)
    little = tmp_path / 'make.libs/make_lib_SED/01_SED_Models/MullaneyAGNspec'
    little.mkdir(parents=True)
    (little / 'Mullaney_AGN_table3.txt').write_bytes((table / 'mullaney/Mullaney_AGN_table3.txt').read_bytes())
    environment = dict(os.environ, MICHI2_THIRD_PARTY=str(tmp_path / 'data'))

    def said(command):  # what the command prints, with the exit code
        done = subprocess.run([str(part) for part in command], cwd=str(tmp_path), env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        return done.returncode, done.stdout

    code, printed = said([michi2, 'makelib', 'setup', '--from', tmp_path / 'make.libs'])
    assert code == 1 and '\nmullaney         mullaney_agn       yes' in printed and 'Not there: radex, bc03, fsps, dl07, dl14, siebenmorgen, hfls3.' in printed
    assert (tmp_path / 'data' / 'mullaney' / 'Mullaney_AGN_table3.txt').is_file() and sorted(path.name for path in (tmp_path / 'data').iterdir()) == ['mullaney']
    code, printed = said([michi2, 'makelib', 'mullaney_agn', '--out', 'made', '--formats', 'ascii'])  # read there, nothing said
    assert code == 0 and 'Wrote made/lib.MullaneyAGN.SED' in printed

    # a fit, with the core the package carries
    work = tmp_path / 'lvg'
    L.prepare_lvg_dir(work)
    run([michi2, 'init', '--lvg', '-o', 'michi2.yaml'], work)
    out = run([michi2, 'lvg', 'fit', 'michi2.yaml', '--out', 'run', '--set', 'outputs.old_tables=false'], work)
    assert 'chi2 = 52.3793' in out and '5576 combinations' in out
    assert (work / 'run' / 'tables' / 'parameters.csv').is_file() and (work / 'run' / 'plots' / 'sled.pdf').is_file()
    # what is wrong is told in a line, and the exit code says it
    done = subprocess.run([str(michi2), 'sed', 'fit', str(work / 'michi2.yaml')], cwd=str(work), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    assert done.returncode == 1 and 'michi2:' in done.stderr


def test_what_the_package_imports_is_what_it_says_it_needs():
    """Every module the package imports that is not Python's own is among the dependencies pyproject.toml declares, or in
    the extra of HDF5. Found the other way round on 2026-12-13: scipy was not declared, and in an empty environment
    `sed fit` stopped at "No module named 'scipy.integrate'" -- the cosmology of astropy, which gives the luminosity
    distance, integrates with scipy -- while every environment the tests ran in had scipy for other reasons."""
    import ast
    import re
    import sys
    imported = set()
    for path in (REPO / 'src' / 'michi2').rglob('*.py'):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node, ast.Import):
                imported |= {alias.name.split('.')[0] for alias in node.names}
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                imported.add(node.module.split('.')[0])
    imported -= set(sys.stdlib_module_names) | {'michi2'}
    text = (REPO / 'pyproject.toml').read_text()

    def block(after, before):
        return text.split(after, 1)[1].split(before, 1)[0]

    said = r'"([A-Za-z0-9_.\-]+)\s*(?:[<>=!~][^"]*)?"'
    declared = set(re.findall(said, block('dependencies = [', ']')))
    extras = set(re.findall(said, block('[project.optional-dependencies]', '[project.scripts]')))
    called = {'pyyaml': 'yaml'}  # a distribution by the name its modules are imported under
    assert imported - {'h5py'} <= {called.get(package.lower(), package.lower()) for package in declared}
    assert 'h5py' not in imported or 'h5py' in extras
    assert 'scipy' in imported and 'scipy' in declared
