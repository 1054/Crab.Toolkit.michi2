import os
import shutil
from pathlib import Path

BINARY = 'michi2-core' + ('.exe' if os.name == 'nt' else '')


class CoreNotFound(RuntimeError):
    """michi2-core was not found anywhere it is looked for."""


def repository_root():
    """The root of the checkout the package runs from -- the directory that
    has `core/` and `src/` --, or None when the package is not run from one."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / 'core' / 'CMakeLists.txt').is_file() and (parent / 'src' / 'michi2').is_dir():
            return parent
    return None


def locate(explicit=None):
    """The path of the michi2-core executable.

    `explicit` when given; else what the environment variable MICHI2_CORE
    says; else, in a checkout, `build/michi2-core` (what is being worked on);
    else the executable the installed package carries next to its modules;
    else one found on the PATH. CoreNotFound when there is none.
    """
    candidates = []
    if explicit:
        candidates.append(('as given', Path(explicit)))
    if os.environ.get('MICHI2_CORE'):
        candidates.append(('as MICHI2_CORE says', Path(os.environ['MICHI2_CORE'])))
    root = repository_root()
    if root is not None:
        candidates.append(('built in the checkout', root / 'build' / BINARY))
    candidates.append(('carried by the package', Path(__file__).resolve().parents[1] / '_core_bin' / BINARY))
    on_path = shutil.which(BINARY)
    if on_path:
        candidates.append(('on the PATH', Path(on_path)))
    missing = []
    for where, candidate in candidates:
        if candidate.is_file() and os.access(str(candidate), os.X_OK):
            return candidate
        missing.append('%s (%s)' % (candidate, where))
    raise CoreNotFound(
        'michi2-core was not found. Looked for: %s. Build it in a checkout (cmake -S . -B build && cmake --build build), '
        'or pip install michi2, or say where it is with the environment variable MICHI2_CORE or --core.' % '; '.join(missing))
