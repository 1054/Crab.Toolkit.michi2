"""Making the libraries: from a recipe (YAML) and the models it names, to the files a fit reads.

`michi2 makelib lvg RECIPE` runs RADEX over the grid of a recipe of line
ladders (large-velocity-gradient libraries) and gathers what RADEX printed
into a library. `michi2 makelib sed RECIPE` reads what BC03, FSPS, Draine &
Li or Mullaney et al. printed, as a recipe of SED templates says, and makes
the library -- what the IDL and SuperMongo scripts of make.libs did. The
recipes of the package are in `michi2/makelib/recipes/`. RADEX and what the
models printed are the third-party data, which `michi2 makelib setup` puts
where the recipes read them (`_third_party`). Every library says in its
header how it was made: the program, the date, the recipe, and the files
that were read by their SHA-256.
"""

from pathlib import Path

from ._expression import RecipeError

__all__ = ['RecipeError', 'lumdist', 'load', 'make', 'recipes']


def _kind(path):
    """What kind the recipe in a file says it is; None when it cannot be said."""
    import yaml
    try:
        given = yaml.safe_load(Path(path).read_text())
    except (OSError, yaml.YAMLError):
        return None
    return given.get('kind') if isinstance(given, dict) else None


def load(path, overrides=()):
    """The recipe a YAML file gives -- of line ladders or of SED templates --, checked, with the `--set key=value` texts
    of `overrides` on it; (recipe, path)."""
    from ._lvg import load as load_lvg
    from ._sed import load as load_sed
    kind = _kind(path)
    if isinstance(kind, str) and kind.startswith('sed.'):
        return load_sed(path, overrides)
    return load_lvg(path, overrides)


def make(recipe, directory, log=lambda text: None, **given):
    """Make the library, or the libraries, of the recipe in `directory` (see `_lvg.make` and `_sed.make`)."""
    from ._lvg import make as make_lvg
    from ._sed import make as make_sed
    if getattr(recipe, 'kind', 'lvg') == 'lvg':
        return make_lvg(recipe, directory, log=log, **given)
    return make_sed(recipe, directory, log=log, models=given.get('models'))


def recipes():
    """The recipes of the package: (name, path, the first line of comment above them, 'lvg' or 'sed')."""
    from ._lvg import recipes as of_lvg
    from ._sed import recipes as of_sed
    return [(name, path, first, 'lvg') for name, path, first in of_lvg()] + [(name, path, first, 'sed') for name, path, first in of_sed()]


def lumdist(redshift):
    """The luminosity distance as the SuperMongo macro calc_lumdist gave it."""
    from ._lvg import lumdist as of_table
    return of_table(redshift)
