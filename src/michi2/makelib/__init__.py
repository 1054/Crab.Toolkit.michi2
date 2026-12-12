"""Making the libraries: a kind of library, its presets, and what they are made of.

A kind of library is declared in `_kinds/<kind>.py`: what the library is, its presets -- a preset is a recipe of the
kind, a YAML file in presets/<kind>/ --, the parameters a user changes with `--set` or in the wizard, the
third-party data it reads, and the class that makes the library from a recipe. `michi2 makelib <kind>` makes the
default preset, `--preset NAME` another, `--recipe FILE` a recipe of one's own, `--set NAME=values` changes a
parameter (a line of values `first,last,step`, the values one by one, or one value), and `michi2 makelib` without a
kind is the wizard. The kinds now are line ladders (RADEX over a grid) and templates of SEDs; every library says in
its header how it was made: the recipe, what was changed on it, and the files that were read by their SHA-256.
"""

import os
from pathlib import Path

from ._expression import RecipeError

__all__ = ['RecipeError', 'lumdist', 'load', 'make', 'every', 'kinds', 'kind', 'presets', 'prepare', 'read', 'of', 'data_there', 'data_text',
           'presets_text', 'rename', 'said']


def kinds():
    """The kinds of library there are, in the order the command line lists them."""
    from ._kinds import KINDS
    return list(KINDS.values())


def kind(name):
    """The kind of library `name`; RecipeError when there is none so called."""
    from ._kinds import KINDS
    if name not in KINDS:
        raise RecipeError('there is no kind of library called %r: %s' % (name, ', '.join(KINDS)))
    return KINDS[name]


def presets():
    """The presets of the package: (the kind, the name of the preset, its file, the first line of comment above it)."""
    found = []
    for of_kind in kinds():
        for name, path in sorted(of_kind.presets.items()):
            first = next((line.lstrip('#').strip() for line in path.read_text().split('\n') if line.strip()), '')
            found.append((of_kind.name, name, path, first))
    return found


def read(path):
    """The recipe a YAML file gives, of any kind, not checked: (the mapping, the text of the file, the path)."""
    import yaml
    from ..config import ConfigError
    path = Path(path)
    try:
        text = path.read_text()
    except OSError as error:
        raise ConfigError('there is no recipe %s: %s' % (path, error)) from None
    try:
        given = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not YAML: %s' % (path, error)) from None
    if not isinstance(given, dict):
        raise ConfigError('%s: the recipe is not a mapping' % path)
    return given, text, path


def of(given, text, path, overrides=(), applied=()):
    """The recipe of a mapping as `read` gives one, checked, with the `--set key=value` texts of `overrides` on it;
    (recipe, path). The texts of `applied` were put on the mapping already: both are said in the record of the library."""
    from ._lvg import of as of_ladders
    from ._sed import of as of_templates
    kind = given.get('kind')
    if isinstance(kind, str) and kind.startswith('sed.'):
        return of_templates(given, text, path, overrides, applied)
    return of_ladders(given, text, path, overrides, applied)


def load(path, overrides=()):
    """The recipe a YAML file gives -- a preset of the package, or one of one's own --, checked, with the `--set
    key=value` texts of `overrides` on it, every value read as YAML; (recipe, path)."""
    return of(*read(path), overrides)


def prepare(name, preset=None, sets=(), recipe=None):
    """What `michi2 makelib <kind>` makes: the recipe of the preset `preset` of the kind `name` -- its default one
    when none is said --, or of the file `recipe` when it is of that kind; with the `--set` texts of `sets` on it. A
    parameter of the kind is read as its form says (`_kind.Setting`); any other key of the recipe as YAML, as before.
    (recipe, the path of the recipe, the kind)."""
    from ..config import set_value
    from ._kinds import BUILDERS
    of_kind = kind(name)
    path = Path(recipe) if recipe is not None else of_kind.preset(preset)[1]
    given, text, path = read(path)
    of_kind.takes(given)
    if BUILDERS.get(given.get('kind')) is not of_kind.builder:
        raise RecipeError('%s is a recipe of another kind (%s), not of %s' % (path, given.get('kind'), name))
    settings = {setting.name: setting for setting in of_kind.settings_of(given)}
    plain = []
    for option in sets:
        key, separator, value = option.partition('=')
        setting = settings.get(key.strip())
        if not separator or setting is None or value.strip().startswith(('[', '{')):
            if separator and key.strip().split('.')[0] not in of_kind.keys:
                raise RecipeError('%s has no parameter %r: %s -- and any other key of its recipe, set as YAML' % (name, key.strip(), ', '.join(settings)))
            plain.append(option)  # a key of the recipe: read as YAML, as before
            continue
        for at, what in setting.parse(value.strip()).items():
            set_value(given, at, what)
    found = of(given, text, path, plain, sets)
    found[0].command = 'michi2 makelib %s%s' % (name, '' if preset is None or recipe is not None else ' --preset ' + preset)
    return found[0], found[1], of_kind


def make(recipe, directory, log=lambda text: None, **given):
    """Make the library, or the libraries, of the recipe in `directory` (see `_lvg.make` and `_sed.make`)."""
    from ._lvg import make as make_ladders
    from ._sed import make as make_templates
    if getattr(recipe, 'kind', 'lvg') == 'lvg':
        return make_ladders(recipe, directory, log=log, **given)
    return make_templates(recipe, directory, log=log, models=given.get('models'))


def every(directory, log=lambda text: None, formats=('fits',), radex=None, data_dir=None, processes=None, models=None):
    """Every preset of the package, made whole into `<directory>/<kind>/<preset>/`, in the `formats` -- FITS only by default,
    the smallest --, with an index of the libraries in `<directory>/index.tsv`: a row a library, its file, what it has, its
    SHA-256 and the command that makes it. The third-party data are needed, whole. Returns [(the kind, the preset, the name of
    the library, the library, its file)]. What could not be made is not passed over: the first that fails stops, as it would
    alone."""
    import hashlib
    directory = Path(directory)
    found = []
    for kind_name, preset, _, _ in presets():
        recipe, _, _ = prepare(kind_name, preset)
        recipe.formats = list(formats)
        where = directory / kind_name / preset
        made = (make(recipe, where, log=log, radex=radex, data_dir=data_dir, processes=processes) if getattr(recipe, 'kind', 'lvg') == 'lvg'
                else make(recipe, where, log=log, models=models))
        said(made, log)
        made_files = [Path(file) for file in made['files']]
        libraries = [(recipe.name, made['library'])] if 'library' in made else made['libraries']
        found += [(kind_name, preset, name, library, next(file for file in made_files if file.name.startswith(name + '.')))
                  for name, library in libraries]
    with open(directory / 'index.tsv', 'w') as out:
        out.write('kind\tpreset\tfile\ttemplates\tchannels\tparameters\tbytes\tsha256\tcommand\n')
        for kind_name, preset, name, library, file in found:
            out.write('%s\t%s\t%s\t%d\t%d\t%d\t%d\t%s\tmichi2 makelib %s --preset %s --formats %s\n' % (
                kind_name, preset, file.relative_to(directory).as_posix(), library.ntpl, library.nchan, library.npar, file.stat().st_size,
                hashlib.sha256(file.read_bytes()).hexdigest(), kind_name, preset, ','.join(formats)))
    log('%d libraries in %d presets, under %s; index.tsv says of each.' % (len(found), len({(kind, preset) for kind, preset, *_ in found}), directory))
    return found


def data_there():
    """{a group of the third-party data: whether it is all there}."""
    from ._third_party import GROUPS, status
    return {group.name: present for group, present, _, _ in status() if group in GROUPS}


def data_text(of_kind, there):
    """What a kind reads of the third-party data, and whether it is there."""
    found = ['%s: %s' % (group, 'there' if there.get(group) else 'NOT there') for group in of_kind.groups]
    return ', '.join(found) or 'nothing'


def presets_text(of_kind):
    """The presets of a kind, the one made when none is said first, with a star."""
    first = of_kind.default if of_kind.default is not None else next(iter(of_kind.presets))
    return ', '.join([first + ' *'] + sorted(set(of_kind.presets) - {first})) if len(of_kind.presets) > 1 else first


def rename(recipe, name):
    """The library under another name: what its files are called."""
    from ..config import ConfigError
    if getattr(recipe, 'kind', 'lvg') == 'lvg':
        if not name or os.path.basename(name) != name or name.startswith('.'):
            raise ConfigError('the name of the library (its files are <name>.lvg, <name>.fits), not %r' % name)
    else:
        from ._assemble import _file_name
        _file_name(name, '--name')
    recipe.name = name


def said(made, log):
    """What was made, in lines: the libraries of templates, or the library of line ladders with its runs."""
    if 'library' in made:  # line ladders
        library = made['library']
        for file in made['files']:
            log('Wrote %s%s' % (file, ': %d templates of %d lines, %d parameters' % (library.ntpl, library.nchan, library.npar) if file.suffix == '.lvg' else ''))
        log('The record of the runs: %s' % made['record'])
        if made['not_converged']:
            log('Note: %d runs of RADEX did not converge; their lines are in the library as RADEX left them, and they are listed in the header of '
                'the library and in the record of the runs. run.on_nonconvergence: stop writes no library then.' % len(made['not_converged']))
        if made['failed']:
            log('Note: %d runs of RADEX failed; the lines of those templates are NaN, as run.on_failure says.' % made['failed'])
    else:
        for name, library in made['libraries']:
            log('%s: %d templates of %d wavelengths, %d parameters' % (name, library.ntpl, library.nchan, library.npar))
        for file in made['files']:
            log('Wrote %s' % file)
    log('Done: %s' % ', '.join(str(file) for file in made['files'][:2]))


def lumdist(redshift):
    """The luminosity distance as the SuperMongo macro calc_lumdist gave it."""
    from ._kernel import lumdist as of_table
    return of_table(redshift)
