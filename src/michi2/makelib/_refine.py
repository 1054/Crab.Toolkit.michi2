"""The grid of a recipe made fine around the best fit of a run: `michi2 makelib lvg --refine`.

A fit of a library on a grid of a coarse step says where the best templates are; the library made
again on the grid made fine around them says the fit better. `refine_recipe` reads a recipe of the
line ladders and the bestfit.json of a fit of a library of that recipe, and writes the recipe again
with the values of every axis of the grid made fine around the values the components of the best
fit have on it: the window of `span` of the old step about them, `count` values in the window (of
`step` the old step divided: 1.5 and 4 make seven), the window clamped to the old range of the axis.
An axis the values of which climb by a ratio is made fine by the same ratio (the abundance ratios of
a recipe stand on a line of one to the next), an axis of even steps by the step. An axis no component
of the best fit carries is left as it is. `--refine-component NAME` makes the window about the values
of that component alone: of a fit of two clouds that sit far apart, one library about the two of them
would be vast, one about each is fine -- and the values a constraint holds equal (the abundance ratios
two components share) come out the same in both.
"""

import json
from pathlib import Path

import yaml

from ._expression import RecipeError

SAME = 1e-9  # how near two numbers are read as the same (the values of a recipe are of twelve digits)


def _axis_values(spec, what):
    """The values of an axis of the grid, as the recipe reads them: given one by one, or from `first`
    to `last` by `step`, an expression read as the recipe reads one."""
    from ._lvg import _axis
    return _axis(spec, what)


def _parameters_of_grid(given):
    """What a name of a template parameter is of the grid: the entries of `library.parameters` that
    have a `grid:`, by the text of the header (TPARn) and by their name, each to (the axis, the name
    of the entry)."""
    found = {}
    parameters = given.get('library', {}).get('parameters')
    if not isinstance(parameters, list):
        raise RecipeError('refine: the recipe has no library.parameters: what a parameter of the templates is cannot be told')
    for entry in parameters:
        if isinstance(entry, dict) and entry.get('grid') is not None:
            name = str(entry.get('name', '')).strip()
            for key in ('text', 'name'):
                if entry.get(key):
                    found.setdefault(str(entry[key]).strip(), (entry['grid'], name))
    if not found:
        raise RecipeError('refine: no entry of library.parameters says a grid:, so no axis of the grid is a parameter of the templates')
    return found


def _best_values(bestfit, component=None):
    """The values of the parameters of the grid that the best fit has, one list of them a name: of
    every component of the fit, or of the one whose name is said."""
    found = {}
    who = [c for c in bestfit.get('components', []) if component is None or c.get('name') == component]
    if component is not None and not who:
        raise RecipeError('refine: no component called %r in the best fit: %s'
                          % (component, ', '.join(str(c.get('name')) for c in bestfit.get('components', [])) or 'none'))
    for c in who:
        for parameter in c.get('parameters', []):
            value = parameter.get('value')
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                found.setdefault(str(parameter.get('name', '')).strip(), []).append(float(value))
    return found


def _spread(numbers):
    """The scatter of numbers about their mean, as a fraction of the mean: how uneven their steps are."""
    mean = sum(numbers) / len(numbers)
    if not mean:
        return 1.0
    return (sum((number - mean) ** 2 for number in numbers) / len(numbers)) ** 0.5 / abs(mean)


def _of_axis(given, axis, name):
    """The values of the parameter of the templates `name` at every value of the axis `axis` of the grid:
    what the entry of library.parameters says (a number, or an expression of the values of the model). The
    other axes stand at their first values, for what a parameter of one axis is does not say of them."""
    from ._expression import number_or_expression
    from ._lvg import _axis, _evaluate, _mapping
    grid = _mapping(given.get('grid'), 'grid')
    values = _axis(grid[axis], 'grid.%s' % axis)
    fixed = {}
    for other, spec in grid.items():
        if other != axis:
            fixed[other] = _axis(spec, 'grid.%s' % other)[0]
    model = [(what, number_or_expression(expression, 'model.%s' % what))
             for what, expression in _mapping(given.get('model'), 'model').items()]
    given_value = None
    for entry in given.get('library', {}).get('parameters', []):
        if isinstance(entry, dict) and entry.get('grid') == axis and str(entry.get('name', '')).strip() == name:
            given_value = entry.get('value')
    if given_value is None:
        return values, None
    expression = number_or_expression(given_value, 'library.parameters')
    as_parameters = []
    for value in values:
        scope = dict(fixed)
        scope[axis] = value
        scope['z'] = given.get('redshift', 0.0)
        scope['distance_mpc'] = given.get('distance_mpc')
        for what, one in model:
            try:
                scope[what] = _evaluate(one, scope)
            except Exception:
                pass  # of another axis this one says, and of this alone it is not said
        as_parameters.append(_evaluate(expression, scope))
    return values, as_parameters


def _made_fine(values, around, span, step, what, log):
    """The values of an axis made fine: the window of `span` of the old step about the values of
    `around`, `count` of them in the window, the window clamped to the old range. An axis the values
    of which climb by a ratio (of three or more, of a ratio more even than the difference) is made
    fine by that ratio; one of even steps by the step. What stands at an end of the old range, and
    what is off the old values altogether, is said, for there the fit may want the range wider."""
    lo_old, hi_old = values[0], values[-1]
    count = max(2, int(round(span * step)) + 1)
    clamped = []
    geometric = False
    if len(values) > 2 and all(value > 0 for value in values):
        ratios = [values[i + 1] / values[i] for i in range(len(values) - 1)]
        diffs = [values[i + 1] - values[i] for i in range(len(values) - 1)]
        geometric = _spread(ratios) < _spread(diffs)
    if geometric:
        ratio = ratios[len(ratios) // 2]
        lo, hi = min(around) * ratio ** (-0.5 * span), max(around) * ratio ** (0.5 * span)
        if lo < lo_old:
            lo, clamped = lo_old, ['low']
        if hi > hi_old:
            hi, clamped = hi_old, clamped + ['high']
        if hi <= lo:  # the window fell outside the range altogether: half of it at the end within
            if hi <= lo_old:
                lo, hi = lo_old, min(hi_old, lo_old * ratio ** (0.5 * span))
            else:
                lo, hi = max(lo_old, hi_old / ratio ** (0.5 * span)), hi_old
        made = [lo * (hi / lo) ** (k / (count - 1)) for k in range(count)]
    else:
        step_old = (hi_old - lo_old) / (len(values) - 1) if len(values) > 1 else 1.0
        lo, hi = min(around) - 0.5 * span * step_old, max(around) + 0.5 * span * step_old
        if lo < lo_old:
            lo, clamped = lo_old, ['low']
        if hi > hi_old:
            hi, clamped = hi_old, clamped + ['high']
        if hi <= lo:  # the window fell outside the range altogether: half of it at the end within
            if hi <= lo_old:
                lo, hi = lo_old, min(hi_old, lo_old + 0.5 * span * step_old)
            else:
                lo, hi = max(lo_old, hi_old - 0.5 * span * step_old), hi_old
        made = [lo + (hi - lo) * k / (count - 1) for k in range(count)]
    for value in around:
        if not any(abs(value - old) <= SAME * 100 * max(1.0, abs(old)) for old in values):
            log('refine: %s: the best value %g is not on the axis (%g to %g): is the best fit of a library of this recipe?'
                % (what, value, lo_old, hi_old))
        for end, edge in ((lo_old, 'the low end'), (hi_old, 'the high end')):
            if abs(value - end) <= SAME * 100 * max(1.0, abs(end)):
                log('refine: %s: the best value %g stands at %s of the axis; the window was clamped, '
                    'and the fit may want the range of the axis wider' % (what, value, edge))
    return [float('%.12g' % value) for value in made], clamped


def refine_recipe(recipe_path, bestfit_path, span=2.0, step=4.0, component=None, out_dir='.', log=lambda text: None):
    """The recipe of `recipe_path` with its grid made fine around the best fit of `bestfit_path` -- the
    bestfit.json of a fit, or the directory of the run of a fit, that has it under core/ -- written as
    YAML in `out_dir`; (the path of what was written, the axes that were made fine, of the grid in the
    order of it). `span` is the window of the old step about the best, `step` the old step divided by
    it in the window, `component` the one component the window is about (all of them when none is said)."""
    recipe_path, bestfit_path, out_dir = Path(recipe_path), Path(bestfit_path), Path(out_dir)
    if not recipe_path.is_file():
        raise RecipeError('refine: there is no recipe at %s' % recipe_path)
    if bestfit_path.is_dir():
        bestfit_path = bestfit_path / 'core' / 'bestfit.json' if (bestfit_path / 'core' / 'bestfit.json').is_file() else bestfit_path / 'bestfit.json'
    if not bestfit_path.is_file():
        raise RecipeError('refine: there is no bestfit.json at %s (a bestfit.json, or the directory of the run of a fit)' % bestfit_path)
    from . import read  # late: the package reads its kinds, which read this not
    given, _, _ = read(recipe_path)
    if given.get('kind') != 'lvg':
        raise RecipeError('refine: the kind of the recipe is %r: of the line ladders alone it is said for now' % given.get('kind'))
    try:
        bestfit = json.loads(Path(bestfit_path).read_text())
    except ValueError as error:
        raise RecipeError('refine: %s is not JSON: %s' % (bestfit_path, error)) from None
    if not isinstance(bestfit, dict) or 'components' not in bestfit:
        raise RecipeError('refine: %s has no components in it: a bestfit.json of a fit is wanted' % bestfit_path)

    of_grid = _parameters_of_grid(given)
    values = _best_values(bestfit, component)
    by_axis = {}
    for name, found in values.items():
        if name not in of_grid:
            continue
        axis, entry_name = of_grid[name]
        on_axis, as_parameters = _of_axis(given, axis, entry_name)
        for value in found:
            if as_parameters is None:  # of no expression the parameter is: the value as it is, and said
                log('refine: grid.%s: the values of %s are not of an expression of the axis: taken as they are'
                    % (axis, name))
                by_axis.setdefault(axis, []).append(value)
            else:  # the value of the best fit is of the parameter (in K, in cm-3); the axis is of its own units (a log, say)
                nearest = min(range(len(as_parameters)), key=lambda i: abs(as_parameters[i] - value))
                here = abs(as_parameters[nearest] - value) / max(abs(value), 1e-300)
                if here > 0.05:
                    log('refine: grid.%s: the best value %g of %s is not on this axis of the recipe (the nearest %g is %.1f per cent away): '
                        'is the best fit of a library of this recipe?' % (axis, value, name, as_parameters[nearest], 100 * here))
                by_axis.setdefault(axis, []).append(on_axis[nearest])
    if not by_axis:
        raise RecipeError('refine: none of the parameters of the best fit (%s) is a parameter of the grid of the recipe (%s)'
                          % (', '.join(sorted(values)) or 'none', ', '.join(sorted(set(of_grid)))))

    grid = given.get('grid')
    if not isinstance(grid, dict):
        raise RecipeError('refine: the recipe has no grid:')
    made = {}
    new_grid = {}
    for name, spec in grid.items():
        if name in by_axis:
            values_old = _axis_values(spec, 'grid.%s' % name)
            fine, _ = _made_fine(values_old, by_axis[name], float(span), float(step), 'grid.%s' % name, log)
            new_grid[name] = fine
            made[name] = (values_old[0], values_old[-1], fine[0], fine[-1], len(fine))
        else:
            new_grid[name] = spec
    given['grid'] = new_grid

    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / 'recipe.refined.yaml'
    said = 'refined from %s about the best fit of %s%s: the window %g of the old step, the old step divided by %g' \
           % (recipe_path.name, bestfit_path.name, ' about the component %s' % component if component else '', float(span), float(step))
    text = yaml.safe_dump(given, sort_keys=False, default_flow_style=False, width=100)
    path.write_text('# %s\n# made by michi2 makelib --refine\n\n%s' % (said, text))
    for name, (lo_old, hi_old, lo, hi, count) in made.items():
        log('refine: grid.%s: %g to %g made %g to %g, %d values' % (name, lo_old, hi_old, lo, hi, count))
    log('refine: %s written' % path)
    return path, list(made)


def recipe_of_library(library, work_dir):
    """The recipe a library was made of, of the RECIPE> lines of the header of its ASCII file: written
    as YAML in `work_dir`, that it may be refined (`refine_recipe`); (the path of what was written)."""
    library, work_dir = Path(library), Path(work_dir)
    if not library.is_file():
        raise RecipeError('refine: there is no library at %s' % library)
    lines = [line[len('# RECIPE> '):].rstrip('\n') if line.startswith('# RECIPE> ') else ''
             for line in library.read_text().splitlines(True) if line.startswith('# RECIPE>')]
    if not lines:
        raise RecipeError('refine: %s says no RECIPE> in its header: a library of `michi2 makelib` is wanted' % library)
    text = '\n'.join(lines)
    import yaml
    try:
        yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise RecipeError('refine: the recipe of %s is not YAML again: %s' % (library, error)) from None
    work_dir.mkdir(parents=True, exist_ok=True)
    path = work_dir / 'recipe.of.the.library.yaml'
    path.write_text(text)
    return path
