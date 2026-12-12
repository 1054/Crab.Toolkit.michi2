"""The wizard of `michi2 makelib`: what library to make, asked step by step.

Three steps, each answered with lines of the standard input (a test feeds them): the kind of library, with whether the
third-party data it reads are there; its preset and its parameters -- Enter keeps them all, `name values` changes one
(`ebv 0,2,0.1`; values one by one that are three are written as YAML, `lambda_eff=[80, 100, 120]`, as on the command
line), `name` alone says what it is --; and where the library goes, under what name, in what formats. The
wizard ends with the command line that makes the same library, offers to save what was answered as a recipe
(`--recipe FILE` takes it), and to make the library then and there.
"""

import datetime
import re
import shlex
import sys

FORMATS = ('ascii', 'fits', 'fits.gz', 'hdf5')
SEPARATORS = re.compile(r'\s+|\s*=\s*')  # between the name of a parameter and its values, as typed in the wizard
WRONG = (ValueError, OSError, KeyError, TypeError, IndexError, AttributeError)


def _typed(prompt):
    """A line typed at the prompt; None when there is nothing more to read."""
    print(prompt, end='', flush=True)
    line = sys.stdin.readline()
    return line.rstrip('\n') if line else None


def _choose(read, say, prompt, allowed, first):
    """One of what `allowed` maps ({what may be typed: what it names}); Enter is `first`; None when `q` is typed or
    the input ends."""
    while True:
        said = read(prompt)
        if said is None or said.strip().lower() == 'q':
            return None
        said = said.strip()
        if not said:
            return first
        found = allowed.get(said.lower())
        if found is not None:
            return found
        say('  `%s` is not one of them.' % said)


def run(log=lambda text: None, read=None):
    """The wizard; what the process gives back: 0 when a library was made or its command line printed, 1 when the
    input ended or `q` was typed before there was a library to make."""
    import yaml
    from . import data_text, data_there, presets_text, rename, said
    from ..config import set_value
    from . import kinds, make, of, prepare, read as read_recipe

    def stopped():
        log('Nothing is made.' if stage[0] < 2 else 'Nothing is made now.')
        return 1

    read = read or _typed
    there = data_there()
    found = kinds()

    # ---- 1. the kind
    log('What library to make? These are the kinds, with the third-party data each reads:')
    for n, of_kind in enumerate(found, start=1):
        log('  %d  %-15s [%s]' % (n, of_kind.name, data_text(of_kind, there)))
        log('     %s' % of_kind.text)
    by = {str(n): of_kind for n, of_kind in enumerate(found, start=1)}
    by.update({of_kind.name: of_kind for of_kind in found})
    stage = [0]
    of_kind = _choose(read, log, 'The kind, by its number or its name (Enter: %s; q: quit): ' % found[0].name, by, found[0])
    if of_kind is None:
        return stopped()

    # ---- 2. the preset and the parameters
    log('')
    log('%s: %s' % (of_kind.name, of_kind.text))
    names = [of_kind.default if of_kind.default is not None else next(iter(of_kind.presets))]
    names += sorted(set(of_kind.presets) - {names[0]})
    preset = names[0]
    if len(names) > 1:
        log('Its presets: %s.' % presets_text(of_kind).replace(' *', ' (the default)'))
        by = {str(n): name for n, name in enumerate(names, start=1)}
        by.update({name: name for name in names})
        preset = _choose(read, log, 'The preset, by its number or its name (Enter: %s): ' % names[0], by, names[0])
        if preset is None:
            return stopped()
    path = of_kind.presets[preset]
    given, text, _ = read_recipe(path)
    settings = {setting.name: setting for setting in of_kind.settings_of(given)}

    def read_again(mapping):
        """The recipe of the mapping as it stands, and what there is to say of its library; (None, why) when it cannot be read."""
        try:
            recipe, _ = of(mapping, text, path)
        except WRONG as error:
            return None, str(error)
        return recipe, of_kind.template_count(recipe) or 'not said before the models are read'

    recipe, count = read_again(given)
    if recipe is None:
        log('The preset cannot be read here: %s.' % count)
        return stopped()
    changed = []  # what --set says, in the order it was answered

    def show():
        log('Its parameters -- Enter keeps them all; `name values` changes one, `name` alone says what it is, `?` shows them again:')
        for setting in settings.values():
            value = setting.value_of(given)
            log('  %-16s = %s' % (setting.name, 'not said' if value is None else setting.shown(value)))

    show()
    stage[0] = 1
    while True:
        answer = read('Parameter to change (Enter: go on): ')
        if answer is None:
            return stopped()
        answer = answer.strip()
        if not answer:
            break
        if answer == '?':
            show()
            continue
        words = SEPARATORS.split(answer, maxsplit=1)
        setting = settings.get(words[0])
        if setting is None:
            log('  There is no parameter %r here: %s.' % (words[0], ', '.join(settings)))
            continue
        if len(words) == 1:
            value = setting.value_of(given)
            log('  %s%s%s -- now: %s' % (setting.text, ' [%s]' % setting.unit if setting.unit else '',
                                       '; among those there are: %s' % ', '.join(setting.shown(one) for one in setting.among) if setting.among else '',
                                       'not said' if value is None else setting.shown(value)))
            continue
        trial, fresh, why = dict(given), None, None
        typed = words[1].strip()
        try:
            if typed.startswith(('[', '{')):  # a value written as YAML, as on the command line: three values one by one are [a, b, c]
                from ..config import parse_value
                set_value(trial, setting.name, parse_value(typed))
            else:
                for at, what in setting.parse(typed).items():
                    set_value(trial, at, what)
            fresh, why = read_again(trial)
        except WRONG as error:
            why = str(error)
        if fresh is None:
            log('  Not changed: %s.' % why)
            continue
        given, recipe, count = trial, fresh, why  # as it can be read: the recipe is kept with the parameters that made it
        changed.append('%s=%s' % (words[0], words[1].strip()))
        log('  %s = %s; %s.' % (setting.name, setting.shown(setting.value_of(given)), count))

    # ---- 3. where it goes
    log('')
    log('The library: %s%s.' % (count, '' if not changed else ', with %s' % ' and '.join(changed)))
    stage[0] = 2
    answer = read('Its name -- what its files are called (Enter: %s): ' % given['name'])
    if answer is None:
        return stopped()
    name = answer.strip() or given['name']
    try:
        rename(recipe, name)
    except WRONG as error:
        log('michi2: %s.' % error)
        return 1
    answer = read('The directory to write it to (Enter: makelib_output): ')
    if answer is None:
        return stopped()
    directory = answer.strip() or 'makelib_output'
    answer = read('The formats, comma-separated among %s (Enter: %s): ' % (', '.join(FORMATS), ', '.join(given['formats'])))
    if answer is None:
        return stopped()
    formats = [form.strip() for form in answer.split(',')] if answer.strip() else list(given['formats'])
    if not formats or len(set(formats)) != len(formats) or any(form not in FORMATS for form in formats):
        log('michi2: the formats are %s, comma-separated, each once; not %s.' % (', '.join(FORMATS), ', '.join(formats)))
        return 1

    # ---- the command line, the recipe to save, and the library
    command = ['michi2', 'makelib', of_kind.name] + ([] if preset == names[0] and of_kind.default is not None else ['--preset', preset])
    command += [part for text in changed for part in ('--set', text)]
    if name != given['name']:
        command += ['--name', name]
    command += ['--out', directory, '--formats', ','.join(formats)]
    log('')
    log('The command that makes this library:')
    log('  ' + shlex.join(command))
    answer = read('Save what was answered as a recipe, for `--recipe FILE` (a file name; Enter: no): ')
    if answer is None:
        return stopped()
    if answer.strip():
        kept, comments = dict(given, name=name, formats=formats), []
        for line in text.split('\n'):
            if line.startswith('#'):
                comments.append(line)
            elif line.strip():
                break
        try:
            with open(answer.strip(), 'w', encoding='utf-8') as stream:
                stream.write('\n'.join(comments) + '\n\n')
                stream.write('# Saved by the wizard of michi2 makelib on %s, of the preset %s: %s\n'
                             % (datetime.datetime.now().strftime('%Y-%m-%d'), preset, shlex.join(command)))
                if changed:
                    stream.write('# Changed on the preset: %s\n' % ' and '.join(changed))
                stream.write(yaml.safe_dump(kept, sort_keys=False, width=120))
        except OSError as error:
            log('michi2: the recipe is not saved: %s.' % error)
        else:
            log('Saved %s: `michi2 makelib %s --recipe %s --out %s` makes this library again.' % (answer.strip(), of_kind.name, answer.strip(), directory))
    answer = read('Make it now? (Enter: yes; n: no): ')
    if answer is None or answer.strip().lower() in ('n', 'no'):
        log('Nothing is made now.')
        return 0
    recipe, _, _ = prepare(of_kind.name, None if preset == names[0] else preset, changed)  # as the command line says it: the record of the library says what was changed
    rename(recipe, name)
    recipe.formats = formats
    said(make(recipe, directory, log=log), log)
    return 0
