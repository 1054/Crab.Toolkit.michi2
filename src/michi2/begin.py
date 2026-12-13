"""`michi2 init`: a configuration to begin with, and the libraries it names unpacked next to it.

What the configuration needs is asked for on the terminal -- an answer a line, Enter keeps what is in brackets -- or
given on the command line, which is then not asked for; what is neither given nor answered is what the template has.
Nothing is asked when the standard input is not a terminal, so that a script gets what it had. The libraries the
configuration names come from the `data/` of a checkout, as `michi2 lib deploy` does, so that the fit runs at once: a copy
next to the configuration (`--deploy`, or 1 at the question), or once for every working directory, in ~/.michi2/libraries
(`--no-deploy`, or 2), the configuration naming them by their full path there.
"""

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


def from_checkout():
    """Whether michi2 runs from a checkout, whose `data/` has the libraries."""
    from .libraries import data_directory
    return data_directory() is not None


def asked(kind, said, flags, deploy, ask, read=None, say=print):
    """What `michi2 init` goes by, for a configuration of the kind: a mapping of
    the file of the observation (`file`), the redshift, the name of the source (`name`), the library of stars (`stellar`),
    whether the AGN, the dust and the radio are fitted (`agn`, `dust`, `radio`) -- of a line ladder: the library
    (`library`) and the distance (`distance`) --, and whether to unpack the libraries (`deploy`); None where what the
    template has is kept. `said` is what the command line gave (the same keys), `flags` what it said of the components,
    `deploy` what it said of the unpacking. What is not given is asked for when `ask` is: an answer a line, Enter keeps
    what the template has, the end of the input is Enter. What is given is checked as an answer would be."""
    read = read or _typed
    answers = {key: said.get(key) for key in ('file', 'redshift', 'name', 'stellar', 'library', 'distance')}
    answers.update({key: flags.get(key) for key in ('agn', 'dust', 'radio')})
    answers['deploy'] = deploy
    kept = templates.DEFAULTS[kind]

    def answer(key, prompt, default=None, checked=None):
        """One question. Answered on the command line already: checked, and not asked. Else asked when `ask` is, until it
        is an answer; Enter or the end of the input is `default`."""
        if answers[key] is not None:
            if checked is not None:
                answers[key] = checked(answers[key])
            return
        if not ask:
            return
        while True:
            typed = read(prompt)
            if typed is None or not typed:
                answers[key] = default
                return
            try:
                answers[key] = checked(typed) if checked is not None else typed
                return
            except ValueError as error:
                say('  %s.' % error)

    if ask:
        say('A %s fit. A question a line; Enter keeps what is in brackets.' % FIT[kind])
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
        answer('library', 'The library, a file next to the configuration or one that `michi2 lib deploy LVG` unpacks [%s]: '
               % templates.LVG_LIBRARY)
        answer('distance', 'The distance in Mpc [%s]: ' % kept['distance'], checked=_distance)
    if answers['deploy'] is None and ask and from_checkout():
        say('The libraries are not in the michi2 package. For this fit: a copy of them next to the configuration (1), as michi2 v05 had it,')
        say('or one copy for every working directory, in %s, which the configuration names by its full path (2).' % libraries.shared_directory())
        answer('deploy', 'The libraries for this fit, 1 or 2 [1]: ', checked=_one_copy_or_the_other)
    return answers


def configuration(kind, answers, directory='.'):
    """(the text of the configuration, the libraries it names that are to be unpacked, by their names) from what `asked`
    gives, for a configuration in `directory`. With one copy for every working directory (`deploy` false), the configuration
    names the libraries by their full path there -- those that are next to the configuration stay as they are, and are
    not to be unpacked."""
    where = libraries.shared_directory() / kind if answers['deploy'] is False else None
    directory = Path(directory)
    if kind == 'SED':
        said = {key: answers[key] for key in ('file', 'redshift', 'name', 'stellar', 'agn', 'dust', 'radio')}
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
