"""Libraries of SED templates from a recipe: reading the recipe of a preset or of one's own, and making the
libraries in a directory. What is computed is in `_kernel.py`, what reads the models in `_readers.py`, how a library
is put together in `_assemble.py`, and the kinds of library -- the classes a recipe of each kind is read by -- in
`_kinds/`.

A recipe is a YAML file. It says what to read -- the outputs of BC03, FSPS, Draine & Li (2007) or Mullaney et al.
(2011), which are the third-party data (`_third_party`) -- and the grid the library is made on. Every library is made
as the ASCII format prints it (docs/library_format.md), so that the FITS and the HDF5 library hold the same numbers;
and its header says how it was made: the recipe, and every file that was read by its SHA-256.
"""

import os
from pathlib import Path

from ..lib import difference, header_problems, read_library, write_library
from ._assemble import EXTENSION, RecipeError
from ._kinds import BUILDERS

__all__ = ['BUILDERS', 'load', 'make', 'of']


# ---- reading a recipe, making the libraries
# ---------------------------------------------------------------------------

def load(path, overrides=()):
    """The recipe a YAML file gives, with the `--set key=value` texts of `overrides` on it; (recipe, path)."""
    from . import read
    return of(*read(path), overrides)


def of(given, text, path, overrides=(), applied=()):
    """The recipe of a mapping as `michi2.makelib.read` gives one -- a preset, a file of one's own, what was changed on
    either --, checked, with the `--set key=value` texts of `overrides` on it; (recipe, path). The texts of `applied`
    were put on the mapping already (a parameter of the kind, read as its form says): both are said in the record."""
    from ..config import ConfigError, apply_overrides
    path = Path(path)
    apply_overrides(given, overrides)
    kind = given.get('kind')
    if not isinstance(kind, str) or not kind.startswith('sed.') or kind[4:] not in [name[4:] for name in BUILDERS if name != 'lvg']:
        raise ConfigError('%s: kind is one of %s; not %r' % (path, ', '.join(name for name in BUILDERS if name != 'lvg'), kind))
    recipe = BUILDERS[kind](given, text=text, base=path.parent)
    recipe.overrides = [str(option) for option in list(applied) + list(overrides)]  # what --set changed: said in the record of the library
    return recipe, path


def make(recipe, directory, log=lambda text: None, models=None):
    """Make the libraries of the recipe in `directory`. The models are read in `models`, or where the recipe says
    (`models:`), or in $MICHI2_SED_MODELS, or where `michi2 makelib setup` put the third-party data (`_third_party`);
    a file of the models, when relative, is relative to that directory, and that directory itself, when relative, to
    where it is given: the recipe, or the directory one is in. A recipe that reads nothing needs none. Returns what
    was made: the files, and the libraries with their names."""
    directory = Path(directory)
    if models is not None:
        said, here = models, Path.cwd()
    elif recipe.models is not None:
        said, here = recipe.models, Path(os.path.expanduser(str(recipe.base)))
    else:
        from ._third_party import third_party_root
        said, here = os.environ.get('MICHI2_SED_MODELS') or third_party_root(), Path.cwd()
    recipe.root = None
    if said is not None:
        said = Path(os.path.expanduser(str(said)))
        recipe.root = Path(os.path.abspath(said if said.is_absolute() else here / said))
        if not recipe.root.is_dir():
            raise RecipeError('there is no directory of the models at %s' % recipe.root)
    built = recipe.build()
    directory.mkdir(parents=True, exist_ok=True)
    written, libraries = [], []
    for name, library, rows, space in built:
        problems = header_problems(library)
        if problems:
            raise RecipeError('%s: the header of the library says %s, which is not what the library is' % (name, problems[0]))
        for form in recipe.formats:
            path = directory / (name + '.' + EXTENSION[form])
            if form == 'ascii':
                with open(path, 'w', encoding='utf-8', newline='') as stream:
                    for line in library.header_lines:
                        stream.write('# ' + line + '\n')  # a '#' and a blank: michi2 v05 reads no header line that has not the blank
                    stream.write('\n'.join(rows) + '\n')
                read = read_library(path)
                differs = difference(library, read)
                if differs:
                    os.remove(path)
                    raise RecipeError('%s: read back, it is not the library that was made: %s' % (path, differs))
            else:
                write_library(library, path)
            written.append(path)
        libraries.append((name, library))
    return {'files': written, 'libraries': libraries}
