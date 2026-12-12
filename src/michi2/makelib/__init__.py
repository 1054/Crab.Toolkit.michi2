"""Making the libraries: from a recipe (YAML) and the models it names, to the files a fit reads.

`michi2 makelib lvg RECIPE` runs RADEX over the grid of a recipe of line
ladders (large-velocity-gradient libraries) and gathers what RADEX printed
into a library. The recipes of the package are in `michi2/makelib/recipes/`.
Every library says in its header how it was made: the program, the date, the
recipe, and RADEX and its input files by their SHA-256.
"""

from ._expression import RecipeError

__all__ = ['RecipeError', 'lumdist', 'load', 'make', 'recipes']


def load(path, overrides=()):
    """The recipe a YAML file gives, checked, with the `--set key=value` texts of `overrides` on it."""
    from ._lvg import load as load_lvg
    return load_lvg(path, overrides)


def make(recipe, directory, log=lambda text: None, **given):
    """Make the library of the recipe in `directory` (see `_lvg.make`)."""
    from ._lvg import make as make_lvg
    return make_lvg(recipe, directory, log=log, **given)


def recipes():
    """The recipes of the package: (name, path, the first line of comment above them)."""
    from ._lvg import recipes as recipes_of_lvg
    return recipes_of_lvg()


def lumdist(redshift):
    """The luminosity distance as the SuperMongo macro calc_lumdist gave it."""
    from ._lvg import lumdist as of_table
    return of_table(redshift)
