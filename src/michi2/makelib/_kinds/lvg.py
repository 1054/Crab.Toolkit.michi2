"""The kind of library lvg: line ladders -- RADEX (van der Tak et al. 2007) run on every point of a grid, for each
molecule --, read and made by `_lvg`."""

from .._kind import Kind, Setting
from .._lvg import GEOMETRIES, KEYS, Recipe


def _settings(given):
    """The parameters of a recipe of line ladders that --set may change: the axes of the grid (a line of values each, or
    an expression), the constants of the model of a point of the grid, the redshift and the distance."""
    found = [Setting('grid.' + name, 'a parameter of the grid, the slowest first' if n == 0 else 'a parameter of the grid')
             for n, name in enumerate(given.get('grid', {}))]
    found += [Setting('model.' + name, 'a constant of the model of a point of the grid', form='one') for name, value in given.get('model', {}).items()
              if isinstance(value, (int, float)) and not isinstance(value, bool)]
    return found + [Setting('redshift', 'the redshift the library is for', form='one', default=0.0),
                    Setting('distance_mpc', 'the luminosity distance the fluxes are for: in Mpc, or calc_lumdist for the table of the redshift '
                            'above 0.0025 and 10 Mpc below', 'Mpc', form='one'),
                    Setting('geometry', 'what RADEX computes with: lvg, the large velocity gradient (an expanding sphere), or uniform_sphere, '
                            'a sphere of one density and one temperature', form='one', among=GEOMETRIES, default='lvg')]


SECOND_A_RUN = 0.045  # what a run of RADEX takes of a processor: the library of the demo is 5520 runs in 31 s with 8 at a time


def _count(recipe):
    """How many templates the grid has, how many runs of RADEX they are, and about how long they take."""
    from .._lvg import _jobs, _points
    points = _points(recipe)
    runs, at_a_time = len(_jobs(recipe, points)[0]), recipe.processes()
    return '%d points of the grid, %d runs of RADEX -- about %.0f s with %d at a time' % (len(points), runs, runs * SECOND_A_RUN / at_a_time, at_a_time)


KIND = Kind('lvg', 'Line ladders: RADEX run on every point of a grid, for each molecule, in the large velocity gradient approximation or '
            'for a uniform sphere',
            Recipe, ('radex',), settings=_settings, default='co_ci_varying_abundance', count=_count, keys=KEYS)
