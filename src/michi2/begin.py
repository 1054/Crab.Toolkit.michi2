"""`michi2 init`: a configuration to begin with, and the libraries it names unpacked next to it.

What the configuration needs is asked for on the terminal -- an answer a line, Enter keeps what is in brackets -- or
given on the command line, which is then not asked for; what is neither given nor answered is what the template has.
Nothing is asked when the standard input is not a terminal, so that a script gets what it had. The libraries the
configuration names come from the `data/` of a checkout, as `michi2 lib deploy` does, so that the fit runs at once: a copy
next to the configuration (`--deploy`, or 1 at the question), or once for every working directory, in ~/.michi2/libraries
(`--no-deploy`, or 2), the configuration naming them by their full path there.
The kind of fit is the first question when `--sed` and `--lvg` are not said, and the formats of the tables are asked for too:
csv and FITS, or ascii (IPAC) and FITS with the tables of michi2 v05 by name (`--tables`, `--old-tables` say them).
What is asked is written as it is answered, into init.answers.yaml next to the configuration; the next init in the same
directory offers what was answered again, in the brackets -- Enter keeps it, typing replaces it, and what the command line
says is still not asked for (`--fresh` answers from the start, what was answered not read).
"""

import re
import sys
from pathlib import Path

from . import libraries, templates

YES, NO = ('y', 'yes', '1', 'true'), ('n', 'no', '0', 'false')
FIT = {'SED': 'SED', 'LVG': 'line ladder'}
COMPONENTS = (('agn', 'Fit an AGN? [Y/n]: '),
              ('dust', 'Fit dust, warm and cold sharing one grid point? [Y/n]: '),
              ('radio', 'Fit the radio continuum, tied to the infrared with qIR = 2.4? [Y/n]: '))


def terminal():
    """Whether what is typed is read from a terminal: then what the command line did not say is asked for."""
    try:
        return bool(sys.stdin.isatty())
    except (AttributeError, ValueError):  # no standard input, or one that cannot be asked
        return False


def _typed(prompt):
    """A line typed at the prompt; None when there is nothing more to read."""
    print(prompt, end='', flush=True)
    line = sys.stdin.readline()
    return line.strip() if line else None


def _redshift(said):
    """A redshift as typed, once it is one: a number from 0 up."""
    try:
        value = float(said)
    except ValueError:
        raise ValueError('the redshift: a number from 0 up, not %r' % said) from None
    if value != value or value < 0:
        raise ValueError('the redshift: a number from 0 up, not %r' % said)
    return str(said).strip()


def _distance(said):
    """A distance in Mpc as typed, once it is one: a number above 0."""
    try:
        value = float(said)
    except ValueError:
        raise ValueError('the distance in Mpc: a number above 0, not %r' % said) from None
    if not value > 0:
        raise ValueError('the distance in Mpc: a number above 0, not %r' % said)
    return str(said).strip()


def _one_copy_or_the_other(said):
    """1 (a copy next to the configuration; y is 1) or 2 (one copy for every working directory; n is 2), as typed."""
    if str(said).strip().lower() in ('1',) + YES:
        return True
    if str(said).strip().lower() in ('2',) + NO:
        return False
    raise ValueError('1 or 2, not %r' % said)


def _yes_no(said):
    """yes or no, as typed (y, n, yes, no, 1, 0, true, false; of either case)."""
    if str(said).strip().lower() in YES:
        return True
    if str(said).strip().lower() in NO:
        return False
    raise ValueError('yes or no, not %r' % said)


def _shown(value, one_or_the_other=False):
    """What a remembered answer reads as in the brackets of its question: 1 or 2 of the copy of the libraries and
    the tables (the questions of 1 and 2), Y/n of a yes and a no, the species with commas, the value itself otherwise."""
    if one_or_the_other:
        return '1' if value else '2'
    if isinstance(value, bool):
        return 'Y/n' if value else 'y/N'
    if isinstance(value, (list, tuple)):
        return ', '.join(str(one) for one in value)
    return str(value)


def _the_bracket_says(prompt, value, one_or_the_other=False):
    """The question with what stands in its brackets replaced by what a remembered answer reads as."""
    return re.sub(r'\[[^]]*\]', '[%s]' % _shown(value, one_or_the_other), prompt, count=1)


def kept(path, log=lambda text: None):
    """What init answered the last time in this directory, from the file of the answers (`init.answers.yaml`, the
    one `asked` writes when it keeps them): {'kind': 'SED' or 'LVG', 'answers': {the questions and their answers}}.
    None, when there is none; a file that cannot be read, or one that is not of the answers, is said and None."""
    import yaml
    try:
        given = yaml.safe_load(Path(path).read_text())
    except OSError:
        return None
    except yaml.YAMLError:
        log('%s cannot be read: the questions are asked from the start.' % path)
        return None
    if not isinstance(given, dict) or not isinstance(given.get('answers'), dict):
        log('%s is not what init keeps of its answers: the questions are asked from the start.' % path)
        return None
    return given


def from_checkout():
    """Whether michi2 runs from a checkout, whose `data/` has the libraries."""
    from .libraries import data_directory
    return data_directory() is not None


def _kind(said):
    """SED or LVG, as typed (sed, s, 1; lvg, l, 2; of either case)."""
    if str(said).strip().lower() in ('sed', 's', '1'):
        return 'SED'
    if str(said).strip().lower() in ('lvg', 'l', '2'):
        return 'LVG'
    raise ValueError('sed or lvg, not %r' % said)


def _formats(said):
    """The formats of the tables as given: a list, or comma-separated; each of csv, ascii, fits."""
    found = [name.strip() for name in (said if isinstance(said, (list, tuple)) else str(said).split(','))]
    if not found or not all(found) or any(name not in ('csv', 'ascii', 'fits') for name in found):
        raise ValueError('the formats of the tables: csv, ascii, fits, comma-separated, not %r' % said)
    return found


def _species(said):
    """The species of the line ladders as given (CO,HCN,CS,HCO+): the list of them, as the recipe says them."""
    from .makelib._species import parse
    return parse(','.join(said) if isinstance(said, (list, tuple)) else str(said))


def asked(kind, said, flags, deploy, ask, remembered=None, keep=None, read=None, say=print):
    """What `michi2 init` goes by: a mapping of the kind of fit (`kind`: 'SED' or 'LVG' -- asked for first when `ask` is true and
    none was said), the file of the observation (`file`), the redshift, the name of the source (`name`), the library of stars
    (`stellar`), whether the AGN, the dust and the radio are fitted (`agn`, `dust`, `radio`) -- of a line ladder: the library
    (`library`) and the distance (`distance`) --, the formats of the tables (`tables`: among csv, ascii, fits) with whether the
    tables of michi2 v05 are written by name (`old_tables`), and whether to unpack the libraries (`deploy`); None where what the
    template has is kept. `said` is what the command line gave (the same keys), `flags` what it said of the components, `deploy`
    what it said of the unpacking. What is not given is asked for when `ask` is: an answer a line, Enter keeps what the template
    has, the end of the input is Enter. What is given is checked as an answer would be. `remembered` is what init answered the
    last time in this directory, as `kept` reads it: a remembered answer is the default of its question, and is what the
    brackets say -- of another kind than this run, it is let be. `keep` is where the answers of this run are written as they
    are given (the file of the answers, when init asks on a terminal)."""
    read = read or _typed
    remembered = remembered or {}
    was = remembered.get('answers') or {}
    answers = {key: said.get(key) for key in ('file', 'redshift', 'name', 'stellar', 'library', 'distance', 'tables', 'old_tables', 'species', 'build', 'umin', 'qpah', 'minebv', 'free_radio', 'qir')}
    answers.update({key: flags.get(key) for key in ('agn', 'dust', 'radio')})
    answers['deploy'] = deploy
    said_here = {}   # what is answered here, of this run: written as it is given, for the next init in this directory

    def record():
        """What has been answered so far, into the file of the answers."""
        if keep is None:
            return
        import yaml
        text = ('# What michi2 init asked here and was answered; the next init in this directory offers it again, in the brackets,\n'
                '# Enter keeping it. Delete the file, or say --fresh, to answer from the start.\n')
        Path(keep).parent.mkdir(parents=True, exist_ok=True)
        Path(keep).write_text(text + yaml.safe_dump({'kind': answers.get('kind'), 'answers': said_here},
                                                    sort_keys=False, allow_unicode=True, width=400))

    def answer(key, prompt, default=None, checked=None, one_or_the_other=False):
        """One question. Answered on the command line already (`key` is one of `answers` and it says something): checked, and not
        asked. Else asked when `ask` is, until it is an answer; Enter or the end of the input is `default` -- what init answered
        here the last time is the default, and what the brackets say. The answer."""
        if key is not None and answers[key] is not None:
            if checked is not None:
                answers[key] = checked(answers[key])
            return answers[key]
        if not ask:
            return None
        if key is not None and was.get(key) is not None:
            default = was[key]
            prompt = _the_bracket_says(prompt, was[key], one_or_the_other)
        while True:
            typed = read(prompt)
            if typed is None or not typed:
                found = default
            else:
                try:
                    found = checked(typed) if checked is not None else typed
                except ValueError as error:
                    say('  %s.' % error)
                    continue
            if key is not None:
                answers[key] = found
                if found is not None and key != 'kind':   # the kind stands in the head of the file of the answers, not among them
                    said_here[key] = found
                    record()
            return found

    if ask:
        say('A fit with michi2. A question a line; Enter keeps what is in brackets.')
    answers['kind'] = kind
    if kind is None:
        if not ask:
            raise ValueError('a SED fit (--sed) or a fit of line ladders (--lvg): on a terminal michi2 init asks which')
        was_kind = remembered.get('kind')
        answers['kind'] = answer('kind', 'A SED fit, or a fit of molecular line ladders? [%s]: ' % (was_kind or 'SED').lower(),
                                 default=was_kind or 'SED', checked=_kind)
    kind = answers['kind']
    if was and remembered.get('kind') not in (None, kind):
        was = {}   # what init answered of the other kind of fit: not these questions
        said_here.clear()
        record()   # the file says the kind of this run again, and no answer of the other kind, at once
    kept = templates.DEFAULTS[kind]

    answer('file', 'The file of the observation [%s]: ' % kept['file'])
    answer('redshift', 'Redshift [%s]: ' % kept['redshift'], checked=_redshift)
    if kind == 'SED':
        answer('name', 'The name of the source, for the figure [none]: ')
        if answers['stellar'] is None and ask:
            say('The library of stars:')
            for number, library in enumerate(templates.STELLAR, start=1):
                say('  %d  %s' % (number, library))
        answer('stellar', 'Library of stars, its number or the file [1]: ', checked=templates.stellar_library)
        for key, question in COMPONENTS:
            answer(key, question, checked=_yes_no)
    else:
        answer('species', 'The species of the ladders, in the order of their line codes (101, 102, ...), e.g. CO,HCN,CS,HCO+ '
               '[a library of CO and C I that comes with michi2]: ', checked=_species)
        if not answers['species']:
            answer('library', 'The library, a file next to the configuration or one that `michi2 lib deploy LVG` unpacks [%s]: '
                   % templates.LVG_LIBRARY)
        else:
            answer('build', 'Make the library of them now, with RADEX, next to the configuration? [Y/n]: ', default=True, checked=_yes_no)
        answer('distance', 'The distance in Mpc [%s]: ' % kept['distance'], checked=_distance)
    if answers['tables'] is not None:  # said on the command line: checked; not said: asked for with the tables of v05, below
        answers['tables'] = _formats(answers['tables'])
    if answers['tables'] is None and answers['old_tables'] is None and ask:
        say('The tables of the fit: in csv and in FITS (1), or in ascii (IPAC) and in FITS with the tables of michi2 v05 by name,')
        say('best-fit_param_* and chi-square_table_* (2).')
        was_tables = was.get('tables')
        new = answer(None, 'The tables of the fit, 1 or 2 [%s]: ' % ('2' if was_tables == ['ascii', 'fits'] else '1'),
                     default=(was_tables == ['csv', 'fits']) if was_tables is not None else True, checked=_one_copy_or_the_other)
        answers['tables'], answers['old_tables'] = (['csv', 'fits'], False) if new else (['ascii', 'fits'], True)
        said_here['tables'], said_here['old_tables'] = answers['tables'], answers['old_tables']
        record()
    if answers['deploy'] is None and ask and from_checkout():
        say('The libraries are not in the michi2 package. For this fit: a copy of them next to the configuration (1), as michi2 v05 had it,')
        say('or one copy for every working directory, in %s, which the configuration names by its full path (2).' % libraries.shared_directory())
        answer('deploy', 'The libraries for this fit, 1 or 2 [1]: ', default=True, checked=_one_copy_or_the_other, one_or_the_other=True)  # Enter: 1
    return answers

def configuration(kind, answers, directory='.'):
    """(the text of the configuration, the libraries it names that are to be unpacked, by their names) from what `asked`
    gives, for a configuration in `directory`. With one copy for every working directory (`deploy` false), the configuration
    names the libraries by their full path there -- those that are next to the configuration stay as they are, and are
    not to be unpacked."""
    where = libraries.shared_directory() / kind if answers['deploy'] is False else None
    directory = Path(directory)
    if kind == 'SED':
        said = {key: answers[key] for key in ('file', 'redshift', 'name', 'stellar', 'agn', 'dust', 'radio', 'umin', 'qpah', 'minebv', 'free_radio', 'qir')}
        names = templates.sed_libraries(stellar=said['stellar'], agn=said['agn'], dust=said['dust'], radio=said['radio'])
    else:
        said = {key: answers[key] for key in ('file', 'redshift', 'library', 'distance')}
        names = [said['library'] or templates.LVG_LIBRARY]
        said['library'] = names[0]
    local = [name for name in names if where is not None and (directory / name).is_file()]  # said of the one copy only: a copy next to the configuration is of all
    text = templates.sed(where=where, local=local, **said) if kind == 'SED' else templates.lvg(**dict(said, library=templates.read_from(where, names[0], local)))
    return text, [name for name in names if name not in local]


def _listed(names):
    """Names in a sentence: one; two with and; more with commas, and before the last."""
    return names[0] if len(names) == 1 else ' and '.join(names[:-1] + []) if len(names) == 2 else '%s and %s' % (', '.join(names[:-1]), names[-1])


def unpack(kind, wanted, directory, log, place='next to the configuration'):
    """Unpack into `directory` the libraries `wanted` that are not there and that the checkout has; say what is left to be
    put there by hand (`place`: how `directory` is spoken of). ValueError when michi2 does not run from a checkout and a
    library is to be unpacked."""
    from .libraries import archives, deploy
    directory = Path(directory)
    missing = [name for name in wanted if not (directory / name).is_file()]
    if not missing:
        log('The libraries are %s already: %s.' % (place, ', '.join(wanted)))
        return []
    known = archives(kind)
    if not known:
        raise ValueError('the libraries are in a checkout of Crab.Toolkit.michi2, and michi2 does not run from one here: put %s %s '
                         'yourself' % (_listed(missing), place))
    found = [name for name in missing if name in known]
    if found:
        deploy(kind, found, directory)
        log('Unpacked %s: %s.' % (place, ', '.join(found)))
    left = [name for name in missing if name not in known]
    if left:
        log('Not among the libraries of the checkout, to be put %s by hand: %s.' % (place, ', '.join(left)))
    return found
