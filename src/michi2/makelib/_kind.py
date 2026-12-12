"""A kind of library as it is declared, and the parameters of it that `--set` and the wizard change.

One kind is one declaration, in `_kinds/<kind>.py`: what the library is; its presets -- a preset is a recipe of the
kind, a YAML file in presets/<kind>/ --; the parameters a user changes from the command line or in the wizard (a
Setting); the third-party data it reads; and the class that makes the library from a recipe.

A parameter is given to --set as `NAME=first,last,step` (a line of values: three) or `NAME=a,b,c` (the values one by
one); one that is a single value takes one. A value written as YAML -- starting with [ or { -- is taken as a recipe
would have it, so that three values one by one are `[a, b, c]`. Any other key of a recipe is set as it was before,
the value read as YAML: `--set ebv.last=2.0`.
"""

from ._expression import RecipeError

FORMS = ('range', 'list', 'one', 'flag')


def parts(text):
    """What stands between the commas of the value of a --set that are not within ( ), [ ] or { }."""
    found, depth, here = [], 0, ''
    for character in text:
        if character in '([{':
            depth += 1
        elif character in ')]}':
            depth -= 1
        if character == ',' and depth == 0:
            found.append(here.strip())
            here = ''
        else:
            here += character
    if depth > 0:
        raise RecipeError('%s: a bracket is opened in it that is not closed' % text)
    if depth < 0:
        raise RecipeError('%s: a bracket is closed in it that was not opened' % text)
    found.append(here.strip())
    if not all(found):
        raise RecipeError('%s: nothing between two commas of it, or at an end of it' % text)
    return found


def _short(value):
    """A value as --set writes it: a number shortly, a text as it is."""
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, (int, float)):
        return '%.10g' % value
    return str(value)


def _one(value, what, form):
    if isinstance(value, (list, dict)):
        raise RecipeError('%s: %s, not %s' % (what, 'true or false' if form == 'flag' else 'one value', _short(value)))
    if form == 'flag':
        if value in (True, False):
            return bool(value)
        raise RecipeError('%s: true or false, not %s' % (what, _short(value)))
    return value


class Setting:
    """A parameter of a kind that `--set` and the wizard change. `name` is how they name it; `text` says what it is
    and `unit` in what. `form` is how a text gives the value: 'range', a line from first to last by step (three
    values) or the values one by one; 'list', the values one by one; 'one', one value; 'flag', true or false.
    `among` are the values there are, when there are but some. `gives` makes of the value what goes into the recipe
    -- {a key of the recipe: its value} -- when that is not the value at `name`: when a parameter names files, or
    two keys of the recipe at once. `default` is what a recipe has that does not say it; `found` reads the value a
    recipe has where it is not at `name` -- when `gives` puts it elsewhere."""

    def __init__(self, name, text, unit='', form='range', among=None, gives=None, default=None, found=None):
        if form not in FORMS:
            raise ValueError('form: %s; not %r' % (', '.join(FORMS), form))
        self.name, self.text, self.unit, self.form = name, text, unit, form
        self.among, self.gives, self.default, self.found = None if among is None else list(among), gives, default, found

    def __repr__(self):
        return 'Setting(%r)' % self.name

    def parse(self, text):
        """{a key of the recipe: its value}: what the text of a --set says, as the recipe takes it."""
        from ..config import parse_value
        found = parts(text)
        if self.form in ('flag', 'one'):
            value = _one(parse_value(found[0]) if len(found) == 1 else found, self.name, self.form)
        else:
            values = [parse_value(each) for each in found]
            value = dict(zip(('first', 'last', 'step'), values)) if self.form == 'range' and len(values) == 3 else values
        if self.among is not None:
            value = self._among(value)
        return self.gives(value) if self.gives else {self.name: value}

    def _among(self, value):
        """The values as those there are: a number by the name it has among them."""
        one = lambda item: item if not isinstance(item, (int, float)) or isinstance(item, bool) else next(
            (name for name in self.among if float(name) == item), item)
        for item in value if isinstance(value, list) else [value]:
            if one(item) not in self.among:
                raise RecipeError('%s: %s is not one of those there are: %s' % (self.name, _short(item), ', '.join(_short(name) for name in self.among)))
        return [one(item) for item in value] if isinstance(value, list) else one(value)

    def value_of(self, given):
        """What a recipe has for the parameter: at `name`, or where `found` reads it, or the default; None when it says nothing."""
        if self.found is not None:
            return self.found(given)
        here = given
        for part in self.name.split('.'):
            if not isinstance(here, dict) or part not in here:
                return self.default
            here = here[part]
        return here

    def shown(self, value):
        """The value as --set writes it, to show what a preset has."""
        if isinstance(value, dict) and self.form == 'range' and set(value) == {'first', 'last', 'step'}:
            return ','.join(_short(value[key]) for key in ('first', 'last', 'step'))
        if isinstance(value, list):
            return '[' + ', '.join(_short(item) for item in value) + ']' if self.form == 'range' and len(value) == 3 else ','.join(_short(item) for item in value)
        return _short(value)


class Kind:
    """One kind of library. `name` is what the command line calls it; `text` says in a line what the library is;
    `builder` is the class that reads a recipe of the kind and makes the library; `groups` are the groups of the
    third-party data (`_third_party.GROUPS`) it reads; `settings` are its parameters, or a function of the recipe that
    gives them; `default` is the preset made when none is said (the only one when not said); `fit` tells a recipe of
    another kind from one of this one, where one class reads more than one kind; `count` says of a recipe how many
    templates its library has; `keys` are the keys a recipe of the kind takes, when the builder does not say them as
    KEYS. The presets are the YAML files in presets/<name>/."""

    def __init__(self, name, text, builder, groups=(), settings=(), default=None, fit=None, count=None, keys=None):
        self.name, self.text, self.builder = name, text, builder
        self.groups, self.default, self.fit, self.count = tuple(groups), default, fit, count
        self.keys = tuple(keys) if keys is not None else tuple(getattr(builder, 'KEYS', ()))
        self.settings = settings
        self.presets = {}  # {the name of a preset: its file}: what `find_presets` finds

    def __repr__(self):
        return 'Kind(%r)' % self.name

    def find_presets(self, directory):
        """The presets of the kind: the YAML files in `directory`."""
        from pathlib import Path
        self.presets = {path.stem: path for path in sorted(Path(directory).glob('*.yaml'))}
        if not self.presets:
            raise ValueError('%s: the kind %s has no preset here' % (directory, self.name))
        return self

    def preset(self, name=None):
        """(the name of a preset, its file): the one `name` says, else the default one."""
        if name is None:
            name = self.default if self.default is not None else next(iter(self.presets))
        if name not in self.presets:
            raise RecipeError('%s has no preset %r: %s' % (self.name, name, ', '.join(self.presets)))
        return name, self.presets[name]

    def settings_of(self, recipe):
        """The parameters of the kind for a recipe -- a recipe as it was read, or the mapping a YAML file gives."""
        settings = self.settings(recipe) if callable(self.settings) else self.settings
        return list(settings)

    def takes(self, recipe):
        """That a recipe is of this kind: said with RecipeError when it is not."""
        if self.fit is not None and not self.fit(recipe):
            raise RecipeError('%s is not a recipe of the kind %s' % (recipe.get('name', 'this recipe') if isinstance(recipe, dict) else getattr(recipe, 'name', 'this recipe'),
                                                                      self.name))

    def template_count(self, recipe):
        """What the library of the recipe has, in a line, when it can be said before the models are read; else None."""
        return self.count(recipe) if self.count is not None else None
