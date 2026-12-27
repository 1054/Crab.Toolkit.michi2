"""The libraries the toolkit ships: the `data/` directory of a checkout. They
are not installed with the package (they are large), so `michi2 lib deploy`
unpacks them from the checkout into a working directory."""

import os
from pathlib import Path
import shutil
import zipfile

import yaml

from .core import repository_root

# the five components of a SED fit by default: the file of each, as `michi2 lib deploy SED` (with no names) unpacks them
SED_DEFAULT = (
    'lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED',
    'lib.MullaneyAGN.SED',
    'lib.DL07.2010.03.18.spec.2.0.HiExCom.SED',
    'lib.DL07.2010.03.18.spec.2.0.LoExCom.SED',
    'lib.RadioPowerlaw.Varied.Slope.SED',
)

# where the archives of a kind of library are, in a checkout: under data/, and for LVG the demo has one of its own
DIRECTORIES = {'SED': ('data/lib_SED',), 'LVG': ('data/lib_LVG', 'demo/LVG_fitting_michi2/lvg_demo')}


def data_directory():
    """The `data/` directory of the checkout, or None when michi2 does not run from one."""
    root = repository_root()
    return root / 'data' if root is not None else None


def shared_directory():
    """Where one copy of the libraries for every working directory is, when `michi2 init` puts it there (the option
    2 of its question, `--no-deploy`): what $MICHI2_LIBRARIES names, else ~/.michi2/libraries. It need not be there yet."""
    said = os.environ.get('MICHI2_LIBRARIES')
    return Path(said).expanduser() if said else Path.home() / '.michi2' / 'libraries'


def cache_directory():
    """Where the runs of RADEX once made are kept, that a library is made again without running them again: beside
    the shared libraries, ~/.michi2/cache/radex (what $MICHI2_CACHE names, when it is said). It need not be there yet."""
    said = os.environ.get('MICHI2_CACHE')
    if said:
        return Path(said).expanduser() / 'radex'
    return Path(shared_directory()).parent / 'cache' / 'radex'


def archives(kind):
    """Every archive of a kind of library: {the name of a file in it: the archive}, and {the name of the archive: the archive}."""
    root = repository_root()
    if root is None:
        return {}
    found = {}
    paths = [path for directory in DIRECTORIES[kind.upper()] for path in sorted((root / directory).glob('*.zip'))]
    for archive in paths:
        if archive.name.startswith('ZZ.'):
            continue
        found[archive.name[:-4]] = archive
        with zipfile.ZipFile(archive) as zipped:
            for name in zipped.namelist():
                if not name.endswith('/'):
                    found.setdefault(name, archive)
    return found


def named_in(configuration, kind):
    """The libraries a configuration names, by the names of their files: [] when there is no such file, or it names none. ValueError
    when it is not YAML, or is a configuration of the other kind of fit."""
    path = Path(configuration)
    if not path.is_file():
        return []
    try:
        given = yaml.safe_load(path.read_text())
    except yaml.YAMLError as error:
        raise ValueError('%s is not YAML: %s' % (path, error)) from None
    if not isinstance(given, dict) or not isinstance(given.get('components'), list):
        return []
    said = given.get('fit_type')
    if said is not None and said != kind.lower():
        raise ValueError('%s is the configuration of a %s fit, not of %s libraries' % (path, said, kind.upper()))
    return [Path(component['library']).name for component in given['components'] if isinstance(component, dict) and component.get('library')]


def deploy(kind, names, directory='.', config=None):
    """Unpack the libraries `names` (files, or archives, by name) into `directory`; a SED fit gets the filter curves too. With no
    names, those that the configuration in `directory` names (`config`: another file; none there: the five of `SED_DEFAULT` for a SED
    fit, and an error for a fit of line ladders). The files written."""
    if kind.upper() not in DIRECTORIES:
        raise ValueError('%r: SED or LVG' % kind)
    directory = Path(directory)
    if not names:
        names = named_in(config or directory / 'michi2.yaml', kind.upper())
    if repository_root() is None:
        raise RuntimeError('the libraries are in a checkout of Crab.Toolkit.michi2, and michi2 does not run from one here')
    data = data_directory()
    directory.mkdir(parents=True, exist_ok=True)
    known = archives(kind)
    if not names:
        if kind.upper() != 'SED':
            raise ValueError('michi2 lib deploy %s <the file or the archive>: there is no default, and no michi2.yaml here names one'
                             % kind.upper())
        names = list(SED_DEFAULT)
    wanted = []
    for name in names:
        key = name[:-4] if name.endswith('.zip') else name
        if key not in known:
            raise ValueError('there is no %s among the libraries of the checkout (%s)' % (name, ', '.join(sorted(set(known)))))
        archive = known[key]
        if archive not in wanted:
            wanted.append(archive)
    written = []
    for archive in wanted:
        with zipfile.ZipFile(archive) as zipped:
            for name in zipped.namelist():
                if name.endswith('/') or '__MACOSX' in name or name.startswith('.'):
                    continue
                zipped.extract(name, directory)
                written.append(directory / name)
    if kind.upper() == 'SED':
        shipped = data / 'deploy_SED'
        if (shipped / 'filters').is_dir():
            shutil.copytree(shipped / 'filters', directory / 'filters', dirs_exist_ok=True)
            written.append(directory / 'filters')
        if not (directory / 'filter.list').exists() and (shipped / 'filter.list').is_file():
            shutil.copy2(shipped / 'filter.list', directory / 'filter.list')
            written.append(directory / 'filter.list')
    return written
