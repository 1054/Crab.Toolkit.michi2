"""The command line.

    michi2 init [options]                       a configuration to begin with: asked for, or given (--sed, --lvg)
    michi2 fit [CONFIG] [options]               a fit of the kind its configuration says (fit_type)
    michi2 sed fit [CONFIG] [options]          a SED fit: tables and plots
    michi2 lvg fit [CONFIG] [options]          a fit of line ladders (SLED)
    michi2 sed|lvg postprocess FIT_OUT [...]   the same, from a fit of michi2 v05
    michi2 batch CONFIG [options]            many pixels, one configuration: parameter maps
    michi2 lib deploy {SED,LVG} [NAMES ...]    the libraries of a checkout, unpacked
    michi2 lib info FILE ...                   what a library is
    michi2 lib check|convert ...               the library tools of the core
    michi2 makelib                            the wizard: a kind of library, its parameters, where it goes
    michi2 makelib list [KIND]                the kinds of library, their presets and their parameters
    michi2 makelib setup                      the third-party data the libraries are made of, put where they read it
    michi2 makelib KIND [options]             a library of that kind: its default preset, changed with --set
    michi2 makelib all [options]              every preset, made whole: the libraries ready-made
    michi2 core ARGS ...                       the core itself

A configuration is a YAML file. Whatever it says can be changed on the
command line with `--set key=value`, as many times as needed
(`--set solver.type=mcmc --set components.0.library=other.SED`). `michi2 init` asks on a
terminal for what the command line did not say, and unpacks the libraries next to the
configuration (`--deploy`).
"""

import argparse
import os
import re
import textwrap
import sys
from pathlib import Path

from . import __version__

CONFIG_FILE = 'michi2.yaml'
SOLVERS = ('auto', 'enumerate', 'mcmc', 'nested', 'legacy')
PLACEHOLDER = '(from the .info of the table)'  # a library, an observation, that `postprocess` takes from the .info
ANSWERS_FILE = 'init.answers.yaml'             # what init asked here and was answered, next to the configuration


def _parser(with_kinds=True):
    """The command line; the kinds of library are subcommands of makelib only when `with_kinds` -- reading what they
    are imports numpy and scipy, which nothing else on the command line needs to begin with."""
    parser = argparse.ArgumentParser(prog='michi2', description='Fitting a sum of templates from libraries to an observation.',
                                     epilog=textwrap.dedent(__doc__[__doc__.index('\n\n'):]).strip(), formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version='michi2 ' + __version__)
    parser.add_argument('--core', metavar='PATH', help='the michi2-core executable, when it is not found by itself')
    parser.add_argument('--quiet', '-q', action='store_true', help='print errors only')
    parser.add_argument('--color', choices=('auto', 'always', 'never'), default='auto',
                        help='colours on the terminal: when the output is one (auto; NO_COLOR says never), always, or never')
    parser.add_argument('--verbose', action='store_true', help='every note in full, as it stands in run.resolved.yaml, and every progress report a line')
    parser.add_argument('--debug', action='store_true', help=argparse.SUPPRESS)  # a traceback for every error
    commands = parser.add_subparsers(dest='command', metavar='<command>', required=True)

    init = commands.add_parser('init', help='write a configuration to begin with', description='Write a configuration with every key, its default, and what it means. '
                                                    'What it needs is asked for on the terminal, or given here; the libraries it names can be unpacked next to it.')
    kind = init.add_mutually_exclusive_group()  # not said, on a terminal: asked for first
    kind.add_argument('--sed', dest='kind', action='store_const', const='SED', help='a SED fit')
    kind.add_argument('--lvg', dest='kind', action='store_const', const='LVG', help='a fit of molecular line ladders')
    init.add_argument('--tables', metavar='LIST', help='the formats of the tables of the fit, comma-separated: csv, ascii, fits (csv and fits)')
    init.add_argument('--old-tables', dest='old_tables', action='store_const', const=True,
                      help='also the tables of michi2 v05 by name, best-fit_param_* and chi-square_table_* (the parameters table has all that they have)')
    init.add_argument('--no-old-tables', dest='not_old_tables', action='store_true', help='not the tables of michi2 v05 by name (as the template has it)')
    init.add_argument('-o', '--output', metavar='FILE', help='where to write it (default: %s)' % CONFIG_FILE)
    init.add_argument('--force', action='store_true', help='write over a file that is there')
    init.add_argument('--observation', metavar='FILE', help='the file of the observation: the photometry, the lines')
    init.add_argument('--redshift', metavar='Z', help='the redshift')
    init.add_argument('--name', metavar='NAME', help='a SED fit: the name of the source, written on the figure')
    init.add_argument('--stellar', metavar='N|FILE', help='a SED fit: the library of stars -- its number in the list printed when asked for, or the file')
    init.add_argument('--no-agn', dest='agn', action='store_false', help='a SED fit: no AGN')
    init.add_argument('--no-dust', dest='dust', action='store_false', help='a SED fit: no dust')
    init.add_argument('--no-radio', dest='radio', action='store_false', help='a SED fit: no radio continuum')
    init.add_argument('--umin', type=float, metavar='U', help='a SED fit: the smallest radiation field of the dust, a constraint warm_dust_Umin GE U')
    init.add_argument('--qpah', type=float, metavar='Q', help='a SED fit: the largest fraction of PAHs, a constraint warm_dust_qPAH LE Q')
    init.add_argument('--minebv', type=float, metavar='EBV', help='a SED fit: the smallest attenuation of the stars, a constraint stellar_EBV GE EBV')
    init.add_argument('--free-radio', dest='free_radio', action='store_true',
                      help='a SED fit: the radio goes free -- no constraint from the infrared, its normalization searched')
    init.add_argument('--qir', type=float, metavar='Q', help='a SED fit: the power of the radio-infrared relation, a constraint radio_NORM = '
                      '... 10^Q instead of the qIR = 2.4 of the template')
    init.add_argument('--library', metavar='FILE', help='a fit of line ladders: the library')
    init.add_argument('--species', metavar='LIST', help='a fit of line ladders: the species of the library, in the order of their line codes '
                      '(101, 102, ...), e.g. CO,HCN,CS,HCO+ -- a recipe is written next to the configuration and the library made of it '
                      '(asked on a terminal when not said; Enter keeps the library of CO and C I that comes with michi2)')
    init.add_argument('--set', action='append', default=[], metavar='KEY=VALUE',
                      help='with --species: a parameter of the recipe, as makelib --set takes it -- a line of an axis `first,last,step` '
                           '(`--set grid.log_T_kin=1.0,2.3,0.25`), values one by one (`--set grid.X_HCNCO=[0.0005,0.01]`), any other key of '
                           'the recipe as YAML (`--set model.line_width=42.47 --set redshift=0.0038`); else: any key of the configuration, '
                           'baked into what is written (`init --sed --set redshift=0.05 --set solver.mcmc.draws=20000`)')
    init.add_argument('--build', dest='build', action='store_const', const=True, help='with --species: make the library now, with RADEX')
    init.add_argument('--no-build', dest='not_build', action='store_true', help='with --species: not now; the makelib command is said instead')
    init.add_argument('--fresh', dest='fresh', action='store_const', const=True,
                      help='ask every question again: what init answered the last time in this directory (%s, next to the '
                           'configuration) is not read; what this run answers is written in its place' % ANSWERS_FILE)
    init.add_argument('--distance', metavar='MPC', help='a fit of line ladders: the distance in Mpc')
    init.add_argument('--deploy', dest='deploy', action='store_const', const=True,
                      help='a copy of the libraries the configuration names, next to it')
    init.add_argument('--no-deploy', dest='not_deploy', action='store_true',
                      help='no copy next to it: one copy for every working directory, in ~/.michi2/libraries ($MICHI2_LIBRARIES), which the '
                           'configuration names by its full path')
    init.set_defaults(function=_init, deploy=None, not_deploy=False, old_tables=None, not_old_tables=False, agn=None, dust=None, radio=None,
                      species=None, build=None, not_build=False, fresh=False, set=[], umin=None, qpah=None, minebv=None, free_radio=False, qir=None)

    def say_options(parser):
        """--color and --verbose after the command too (they are options of michi2 itself, and one writes them last); what is not
        said there leaves what was said before the command."""
        parser.add_argument('--color', choices=('auto', 'always', 'never'), default=argparse.SUPPRESS, help=argparse.SUPPRESS)
        parser.add_argument('--verbose', action='store_true', default=argparse.SUPPRESS, help=argparse.SUPPRESS)

    def fit_options(fit):
        """What `fit` takes: under `sed`, under `lvg`, and by itself (`michi2 fit`: the kind is the configuration's)."""
        say_options(fit)
        fit.add_argument('config', nargs='?', default=CONFIG_FILE, metavar='CONFIG', help='the YAML file (default: %(default)s; when there is none, only what --set says)')
        fit.add_argument('--out', '--output', dest='out', metavar='DIR',
                         help='where the run goes: that directory, made when it is not there; a relative path is from the working directory '
                              '(default: run.output_dir of the configuration)')
        fit.add_argument('--threads', type=int, metavar='N', help='how many threads (0: every one)')
        fit.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed: --set solver.type=mcmc')
        fit.add_argument('--solver', choices=SOLVERS, help='how the combinations of templates are looked at (default: auto)')
        fit.add_argument('--evidence', action='store_true', help='the Bayesian evidence as well (nested sampling)')
        fit.add_argument('--budget', type=float, metavar='SECONDS', help='what the exact enumeration may cost before chains are run instead')
        fit.add_argument('--marginal', action='store_true', help='integrate the coefficients out over a flat prior (coefficients.mode: marginal)')
        fit.add_argument('--no-plots', action='store_true', help='tables only')
        fit.add_argument('--legacy', action='store_true', help='as michi2 v05 fitted: its search and its fit (solver.type: legacy), the tables in '
                        'ascii and FITS, with the tables of v05 by name (outputs.tables, outputs.old_tables), and its table fit.out kept')

    for fit_type in ('sed', 'lvg'):
        outer = commands.add_parser(fit_type, help='a %s fit' % ('SED' if fit_type == 'sed' else 'line ladder (LVG)'))
        inner = outer.add_subparsers(dest='what', metavar='<what>', required=True)
        fit = inner.add_parser('fit', help='fit, and write the tables and the plots')
        fit_options(fit)
        fit.set_defaults(function=_fit, fit_type=fit_type)

        post = inner.add_parser('postprocess', help='the tables and the plots from a table of a fit that was made (michi2 v05, or the core)')
        post.add_argument('fit_out', metavar='FIT_OUT', help='the table of the fit (fit.out of michi2 v05, with its .info next to it)')
        post.add_argument('--config', metavar='YAML', help='a configuration: the components by name, and the rest')
        post.add_argument('--info', metavar='FILE', help='the .info of the table (default: FIT_OUT.info)')
        post.add_argument('--out', '--output', dest='out', metavar='DIR',
                         help='where the tables go, that directory being made; a relative path is from the working directory '
                              '(default: results_<name> next to the table)')
        post.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed')
        if fit_type == 'lvg':
            post.add_argument('--distance', type=float, metavar='MPC', help='the luminosity distance, for M_H2 and A_eff (lvg.distance_mpc)')
        else:
            post.add_argument('--redshift', type=float, metavar='Z', help='the redshift (observation.redshift)')
        post.add_argument('--no-plots', action='store_true', help='tables only')
        say_options(post)
        post.set_defaults(function=_postprocess, fit_type=fit_type)

    plain = commands.add_parser('fit', help='a fit of the kind its configuration says (fit_type: sed or lvg)')
    fit_options(plain)
    plain.set_defaults(function=_fit, fit_type=None)

    batch = commands.add_parser('batch', help='fit many pixels with one configuration (a table, or cubes): parameter maps and error maps')
    batch.add_argument('config', nargs='?', default=CONFIG_FILE, metavar='CONFIG', help='the YAML file, with its batch block (default: %(default)s)')
    batch.add_argument('--out', '--output', dest='out', metavar='DIR',
                       help='where the run goes: that directory, made when it is not there; a relative path is from the working directory '
                            '(default: run.output_dir of the configuration)')
    batch.add_argument('--processes', type=int, metavar='N', help='how many pixels are fitted at a time')
    batch.add_argument('--limit', type=int, metavar='N', help=argparse.SUPPRESS)  # the first N pixels only: to try a configuration
    batch.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='any key of the configuration, as many times as needed')
    say_options(batch)
    batch.set_defaults(function=_batch)

    lib = commands.add_parser('lib', help='the libraries')
    inner = lib.add_subparsers(dest='what', metavar='<what>', required=True)
    deploy = inner.add_parser('deploy', help='unpack the libraries a checkout has (its data/ directory)')
    deploy.add_argument('kind', choices=['SED', 'LVG', 'sed', 'lvg'])
    deploy.add_argument('names', nargs='*', metavar='NAME', help='the files (or the archives), by name; none: the five libraries of a SED fit')
    deploy.add_argument('--into', metavar='DIR', default='.', help='where (default: here)')
    deploy.add_argument('--config', metavar='FILE', help='the configuration whose libraries are to be unpacked, when no name is given '
                    '(default: michi2.yaml where they go, when there is one)')
    deploy.set_defaults(function=_deploy)
    info = inner.add_parser('info', help='what a library is: its shape and its parameters')
    info.add_argument('files', nargs='+', metavar='FILE')
    info.set_defaults(function=_info)
    for verb in ('check', 'convert'):
        tool = inner.add_parser(verb, help='given to michi2-core lib %s' % verb)
        tool.add_argument('rest', nargs=argparse.REMAINDER, metavar='...')
        tool.set_defaults(function=_lib_core, verb=verb)

    makelib = commands.add_parser('makelib', help='make a library: a kind, a preset of it, and the parameters as you like; alone: the wizard',
                                  description=textwrap.dedent('''\
                                      Say the kind of library (<what>; `michi2 makelib list` names the kinds and their presets), what
                                      to make of it, and where it goes. The kinds take --preset NAME, --recipe FILE and --set
                                      NAME=VALUES (their options: `michi2 makelib lvg --help`).
                                  '''),
                                  epilog=textwrap.dedent('''\
                                      A library is made of a recipe: a YAML file that says the kind of library, its parameters, and
                                      how it is to be made. A preset of the kind is one (--preset), and so are the files michi2
                                      writes: what `michi2 init --species` writes (of line ladders, lvg_recipe.yaml, next to the
                                      configuration), what `michi2 makelib lvg --species` writes (recipe.of.the.species.yaml), what
                                      the wizard saves at its end, what `--refine` writes. Edit the file, then make the library of
                                      it: michi2 makelib lvg --recipe lvg_recipe.yaml --out . (--set changes a recipe still, as
                                      --set grid.log_T_kin=5,200,1; --name, --out, --formats say what its files are called and where
                                      they go.)
                                  '''),
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    inner = makelib.add_subparsers(dest='what', metavar='<what>')
    makelib.set_defaults(function=_makelib_wizard)
    listing = inner.add_parser('list', help='the kinds of library, their presets and their parameters')
    listing.add_argument('kind', nargs='?', metavar='KIND', help='only this kind: its presets, its parameters, and what they are')
    listing.set_defaults(function=_makelib_list)

    from .makelib._third_party import DEFAULT_SOURCE, DEFAULT_FSPS, NAMES, PUBLISHED
    setup = inner.add_parser('setup', help='put the third-party data (RADEX, what BC03 and FSPS printed, ...) where the libraries read it')
    setup.add_argument('--from', dest='source', metavar='DIR', help='make.libs: only what the libraries read is copied of it, and it is not changed (default: %s)' % DEFAULT_SOURCE)
    setup.add_argument('--download', metavar='URL', nargs='?', const=PUBLISHED,
                       help='instead of --from: the archive of the data at this link, unpacked after --sha256 is checked; with no link, the archive '
                            'published with michi2, of which the SHA-256 is known')
    setup.add_argument('--sha256', metavar='HEX', help='what the archive downloaded must hash to')
    setup.add_argument('--only', type=_names, metavar='LIST', help='comma-separated: only these data (%s); all by default' % ', '.join(NAMES))
    setup.add_argument('--with-programs', action='store_true', help='also the codes that made the models (BC03, FSPS), to run them again: not needed to make a library')
    setup.add_argument('--fsps', metavar='DIR', help='where FSPS is, for --with-programs (default: %s)' % DEFAULT_FSPS)
    setup.add_argument('--into', metavar='DIR', help='where the data go (default: data/third_party of the checkout, else ~/.michi2/third_party; $MICHI2_THIRD_PARTY for both)')
    setup.add_argument('--force', action='store_true', help='write over the data that is there')
    setup.add_argument('--pack', metavar='FILE', help='instead of bringing the data in: write the data that are there into this archive (a .tar.gz or a .zip by '
                    'its name), as --download unpacks it, and print its SHA-256')
    setup.set_defaults(function=_makelib_setup)

    if with_kinds:
        from .makelib import kinds
        for of_kind in kinds():
            one = inner.add_parser(of_kind.name, help=of_kind.text, description='%s: %s' % (of_kind.name, of_kind.text))
            first = of_kind.default if of_kind.default is not None else next(iter(of_kind.presets))
            which = one.add_mutually_exclusive_group()
            which.add_argument('--preset', metavar='NAME', help='a preset of the kind: %s (default: %s)' % (
                ', '.join([first] + sorted(set(of_kind.presets) - {first})), first))
            which.add_argument('--recipe', metavar='FILE', help='a recipe of your own of this kind, instead of a preset: what the wizard saves, what `michi2 init '
                                '--species` wrote (of line ladders, lvg_recipe.yaml), what --refine wrote, a preset changed by hand; --set changes it still')
            if of_kind.name == 'lvg':
                which.add_argument('--species', metavar='LIST', help='the species of the ladders, in the order of their line codes (101, 102, ...), '
                                   'e.g. CO,HCN,CS,HCO+: a recipe is composed of them -- the first carries the abundance, every other one a ratio to it, '
                                   'the ladder of each is the whole one its file of molecular data has --, written next to the library, and the library made of it')
            one.add_argument('--set', action='append', default=[], metavar='NAME=VALUES',
                             help='a parameter of the kind -- first,last,step is a line of values, a,b,c the values one by one -- or any key of its recipe with a value as YAML; '
                                  'as many times as needed: --set ebv=0,2,0.1 (michi2 makelib list %s)' % of_kind.name)
            one.add_argument('--name', metavar='NAME', help='the name of the library: what its files are called (default: what the preset says)')
            one.add_argument('--out', metavar='DIR', help='where the library goes (default: %(default)s)')
            one.add_argument('--formats', metavar='LIST', help='comma-separated, in the place of what the preset says: ascii, fits, fits.gz, hdf5')
            if of_kind.name == 'lvg':
                one.add_argument('--processes', type=int, metavar='N', help='how many runs of RADEX at a time (default: what the recipe says)')
                one.add_argument('--radex', metavar='PATH', help='the RADEX executable (default: what the recipe says, else $MICHI2_RADEX, else the RADEX of the third-party data)')
                one.add_argument('--data-dir', metavar='PATH', help='the files of molecular data (default: what the recipe says, else $MICHI2_RADEX_DATA, else ../data next to RADEX, else the third-party data)')
                one.add_argument('--keep', action='store_true', help='keep the directory RADEX ran in')
                one.add_argument('--no-cache', dest='no_cache', action='store_true',
                                 help='not the runs of RADEX once made: every run runs again ($MICHI2_NO_CACHE says the same from the environment)')
                one.add_argument('--refine', metavar='FIT', help='the bestfit.json of a fit of a library of this recipe, or the directory of its run: '
                                  'the grid of the recipe is made fine about the values of its best components, and the library made of the fine grid')
                one.add_argument('--refine-component', metavar='NAME', help='with --refine: the window is about that component of the fit alone')
                one.add_argument('--refine-span', type=float, metavar='N', help='with --refine: the window of the old step about the best (default: 3)')
                one.add_argument('--refine-step', type=float, metavar='N', help='with --refine: the old step divided by it in the window (default: 2)')
            else:
                one.add_argument('--models', metavar='DIR', help='the directory of the models the recipe reads (default: what the recipe says, else $MICHI2_SED_MODELS, else the third-party data)')
            one.set_defaults(function=_makelib_kind, kind=of_kind.name, out='makelib_output')
        every = inner.add_parser('all', help='every preset of the package, made whole: the libraries ready-made, for those who have no RADEX, '
                                 'FSPS or BC03 at hand', description='all: every preset of the package, made whole into <out>/<kind>/<preset>/, '
                                 'with an index of the libraries in <out>/index.tsv. The third-party data are needed.')
        every.add_argument('--out', metavar='DIR', help='where the libraries go, a directory a kind and one a preset in it (default: %(default)s)')
        every.add_argument('--formats', metavar='LIST', help='comma-separated (default: %(default)s)')
        every.add_argument('--processes', type=int, metavar='N', help='for the line ladders: how many runs of RADEX at a time (default: what each recipe says)')
        every.add_argument('--radex', metavar='PATH', help='the RADEX executable (default: what each recipe says, else $MICHI2_RADEX, else the RADEX of the third-party data)')
        every.add_argument('--data-dir', metavar='PATH', help='the files of molecular data (default: what each recipe says, else $MICHI2_RADEX_DATA, else ../data next to RADEX, else the third-party data)')
        every.add_argument('--models', metavar='DIR', help='the directory of the models (default: what each recipe says, else $MICHI2_SED_MODELS, else the third-party data)')
        every.set_defaults(function=_makelib_all, out='makelib_libraries', formats='fits')

    core = commands.add_parser('core', help='michi2-core itself (its help: michi2 core help)')
    core.add_argument('rest', nargs=argparse.REMAINDER, metavar='...')
    core.set_defaults(function=_core)
    return parser


def _init(args, log):
    from . import begin, templates
    path = Path(args.output or CONFIG_FILE)
    answers_file = path.parent / ANSWERS_FILE
    if args.deploy is not None and args.not_deploy:
        raise ValueError('one of --deploy and --no-deploy: they say the opposite')
    if args.old_tables is not None and args.not_old_tables:
        raise ValueError('one of --old-tables and --no-old-tables: they say the opposite')
    if args.build and args.not_build:
        raise ValueError('one of --build and --no-build: they say the opposite')
    ask = begin.terminal()
    remembered = None if (args.fresh or not ask) else begin.kept(answers_file, log)
    if path.exists() and not args.force:
        if remembered is not None:
            while True:   # the answers of the last init are here: this is another one in the same directory; said once, not gone on with
                typed = begin._typed('%s is there already, and what init answered the last time is kept in %s: answer again and write over it? [Y/n]: '
                                     % (path, ANSWERS_FILE))
                try:
                    again = begin._yes_no(typed if typed not in (None, '') else 'y')
                    break
                except ValueError as error:
                    log('  %s.' % error)
            if not again:
                raise ValueError('%s is left as it is: --force writes over it without asking' % path)
        else:
            raise ValueError('%s is there: --force writes over it%s'
                             % (path, ' (--fresh answers the questions from the start again)' if answers_file.exists() else ''))
    # what the command line said; what it did not is asked for on a terminal
    said = {'file': args.observation, 'redshift': args.redshift, 'name': args.name, 'stellar': args.stellar, 'library': args.library,
            'distance': args.distance, 'tables': args.tables, 'old_tables': False if args.not_old_tables else args.old_tables,
            'species': args.species, 'build': False if args.not_build else args.build,
            'umin': args.umin, 'qpah': args.qpah, 'minebv': args.minebv, 'free_radio': args.free_radio, 'qir': args.qir}
    flags = {'agn': args.agn, 'dust': args.dust, 'radio': args.radio}
    answers = begin.asked(args.kind, said, flags, False if args.not_deploy else args.deploy, ask=ask,
                          remembered=remembered, keep=answers_file if ask else None, say=log)
    if answers['kind'] == 'LVG' and (args.umin is not None or args.qpah is not None or args.minebv is not None
                                     or args.free_radio or args.qir is not None):
        raise ValueError('--umin/--qpah/--minebv/--free-radio/--qir are of a SED fit, not of line ladders')
    if (args.umin is not None or args.qpah is not None) and args.dust is False:
        raise ValueError('Umin and qPAH are of the dust: do not say --no-dust with --umin or --qpah')
    if args.radio is False and (args.free_radio or args.qir is not None):
        raise ValueError('there is no radio to free or to scale: do not say --no-radio with --free-radio or --qir')
    if args.free_radio and args.qir is not None:
        raise ValueError('one or the other: --free-radio frees the radio of the infrared, --qir scales the constraint that ties them')
    if args.qir is not None and args.dust is False:
        raise ValueError('the constraint of qIR follows the infrared: do not say --no-dust with --qir')
    recipe = None
    if answers['kind'] == 'LVG' and answers['species']:
        recipe = _init_of_species(answers, path.parent, log, getattr(args, 'set', None))
        answers['library'] = recipe[1]
        answers['deploy'] = None
        if args.deploy is not None or args.not_deploy:
            log('The library of the species named is made, not unpacked: --deploy and --no-deploy are not of it.')
    text, wanted = begin.configuration(answers['kind'], answers, Path(args.output or CONFIG_FILE).parent)
    text = templates.with_outputs(text, answers['tables'], answers['old_tables'])
    if recipe is None and args.set:
        text = templates.with_sets(text, args.set)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    log('Wrote %s: the configuration of a %s fit. Edit it, then `michi2 fit %s`.' % (path, {'SED': 'SED', 'LVG': 'line ladder'}[answers['kind']], path))
    if recipe is not None:
        _init_of_the_library(args, answers, recipe[0], path.parent, log)
        return 0
    if answers['deploy']:
        begin.unpack(answers['kind'], wanted, path.parent, log)
    elif answers['deploy'] is False:
        from .libraries import shared_directory
        begin.unpack(answers['kind'], wanted, shared_directory() / answers['kind'], log, place='for every working directory, in %s' % shared_directory())
    return 0


def _init_of_species(answers, directory, log, sets=()):
    """`init --lvg --species`: the recipe of the species named written next to the configuration (they may edit the
    axes, the widths and the ladders there; the `--set` texts are on it already), the name of the library it makes:
    ((the path of the recipe, the name of the library))."""
    import os
    from .makelib._species import write
    from .makelib._third_party import radex_data
    data = os.environ.get('MICHI2_RADEX_DATA') or radex_data()
    redshift = answers['redshift'] if isinstance(answers['redshift'], (int, float)) else float(answers['redshift'] or 0.0)
    recipe_path, made = write(answers['species'], Path(directory) / 'lvg_recipe.yaml', redshift, data, sets or (), log)
    log('Wrote %s: the recipe of the library of %s. Edit it to change the axes, the widths, the ladders.' % (recipe_path, ', '.join(answers['species'])))
    return recipe_path, '%s.lvg' % made['name']


def _init_of_the_library(args, answers, recipe_path, directory, log):
    """With `--species`: the library made now, with RADEX (said on the command line, or asked on a terminal), or the
    makelib command said for when it is wanted."""
    from .makelib import make, prepare
    if not answers.get('build'):
        log('The library is made with: michi2 makelib lvg --recipe %s --out %s' % (recipe_path, directory))
        log('Then `michi2 fit` in the directory of the configuration runs the fit.')
        return
    log('Making the library with RADEX (%s):' % ', '.join(answers['species']))
    recipe, _, _ = prepare('lvg', recipe=str(recipe_path))
    made = make(recipe, directory, log=log)
    from .makelib import said
    said(made, log)
    log('Then `michi2 fit` in the directory of the configuration runs the fit.')


def _read(path):
    """The configuration as a YAML file gives it (not checked yet), and the
    file; ({}, None) when the file is not there."""
    import yaml
    from .config import ConfigError
    path = Path(path)
    if not path.is_file():
        return {}, None
    try:
        with open(path) as stream:
            given = yaml.safe_load(stream)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not YAML: %s' % (path, error)) from None
    if given is None:
        given = {}
    if not isinstance(given, dict):
        raise ConfigError('%s: the configuration is not a mapping' % path)
    return given, path


def _fit(args, log):
    from .config import apply_overrides, set_value, validate
    from .fit import run_fit
    given, path = _read(args.config)
    if path is None and not args.set:
        raise ValueError('there is no %s: write one (`michi2 init`), or say everything with --set' % args.config)
    if args.legacy and args.solver:
        raise ValueError('one of --legacy and --solver: --legacy is the search of michi2 v05')
    if args.fit_type is None and 'fit_type' not in given:
        raise ValueError('%s does not say fit_type, sed or lvg: `michi2 sed fit` or `michi2 lvg fit` says it' % (path or args.config))
    base = path.parent if path is not None else Path.cwd()
    if args.legacy:  # as michi2 v05 fitted; --set goes on top of it
        for key, value in (('solver.type', 'legacy'), ('outputs.tables', ['ascii', 'fits']), ('outputs.old_tables', True)):
            set_value(given, key, value)
    apply_overrides(given, args.set)
    for key, value in (('run.threads', args.threads), ('solver.type', args.solver), ('solver.budget_seconds', args.budget),
                       ('solver.evidence', True if args.evidence else None), ('coefficients.mode', 'marginal' if args.marginal else None),
                       ('outputs.plots', False if args.no_plots else None)):
        if value is not None:
            set_value(given, key, value)
    config = validate(given, args.fit_type)
    if args.out is not None:
        config['run']['output_dir'] = str(Path(args.out).resolve())
    from . import report
    say = report.Terminal(color=getattr(args, 'color', 'auto'), verbose=getattr(args, 'verbose', False), silent=args.quiet)
    say.title(__version__, config['fit_type'], config['observation'].get('name'), config['observation'].get('redshift'))
    outcome = run_fit(config, base=str(base), core=args.core, log=log, say=say)
    report.result_said(say, outcome.fit)
    report.written_said(say, outcome.directory, outcome.files)
    log('Done: %s' % outcome.directory)
    return 0


def _postprocess(args, log):
    """The configuration is optional here: the libraries and the observation
    are those the .info of the table names, and a configuration adds what it
    says (the names of the components, the distance, the redshift, ...)."""
    from .config import apply_overrides, set_value
    from .fit import postprocess_legacy
    given, path = _read(args.config or CONFIG_FILE)
    if path is None and args.config is not None:
        raise ValueError('there is no %s' % args.config)
    apply_overrides(given, args.set)
    for key, value in (('lvg.distance_mpc', getattr(args, 'distance', None)), ('observation.redshift', getattr(args, 'redshift', None)),
                       ('outputs.plots', False if args.no_plots else None)):
        if value is not None:
            set_value(given, key, value)
    # given as it is, unchecked: what only the .info of the table knows (the libraries, the observation) is put in there, and the
    # defaults filled in there are, from a table of v05, those of v05
    config = given or None
    info = args.info
    if info is None and not Path(str(args.fit_out) + '.info').is_file():
        for candidate in (str(args.fit_out) + '.out.info', Path(args.fit_out).with_suffix('.info')):  # fit.mac keeps its .info
            if Path(candidate).is_file():
                info = str(candidate)
                break
    from . import report
    say = report.Terminal(color=getattr(args, 'color', 'auto'), verbose=getattr(args, 'verbose', False), silent=args.quiet)
    say.title(__version__, args.fit_type, report.short(args.fit_out))
    outcome = postprocess_legacy(args.fit_type, args.fit_out, config, base=str(path.parent if path is not None else Path.cwd()), info_path=info,
                                 directory=args.out, log=log)
    report.result_said(say, outcome.fit, notes=True)
    report.written_said(say, outcome.directory, outcome.files)
    log('Done: %s' % outcome.directory)
    return 0


def _batch(args, log):
    import numpy as np
    from .batch import fit_pixels
    from .config import apply_overrides, set_value, validate
    given, path = _read(args.config)
    if path is None:
        raise ValueError('there is no %s: a batch needs a configuration, with its batch block' % args.config)
    apply_overrides(given, args.set)
    for key, value in (('batch.processes', args.processes), ('observation.file', PLACEHOLDER), ('outputs.plots', False), ('outputs.old_tables', False)):
        if value is not None:  # an option not given leaves what the configuration says
            set_value(given, key, value)
    config = validate(given, None)  # the file says whether it is a sed fit or a lvg fit
    if args.out is not None:
        config['run']['output_dir'] = str(Path(args.out).resolve())
    from . import report
    say = report.Terminal(color=getattr(args, 'color', 'auto'), verbose=getattr(args, 'verbose', False), silent=args.quiet)
    say.title(__version__, config['fit_type'])
    say.rule()
    table, _, directory = fit_pixels(config, base=str(path.parent), core=args.core, log=log, limit=args.limit, say=say)
    if len(table):
        log('Over the %d pixels fitted, the middle value (and the 16 to 84 per cent range over the pixels) of:' % int(np.isfinite(table['chi2']).sum()))
        for name in table.colnames:
            if name in ('x', 'y', 'n_points', 'chi2', 'error') or re.search(r'_(lo|hi|p16|p50|p84)$', name):
                continue
            values = np.asarray(table[name], dtype=float)
            values = values[np.isfinite(values)]
            if values.size:
                log('  %-20s %12.4g   %12.4g to %-12.4g' % (name, np.median(values), np.percentile(values, 16), np.percentile(values, 84)))
    log('Done: %s' % directory)
    return 0


def _summary(fit, log):
    """What was found, in a few lines: the chi2, every quantity with its
    interval (chi2 + 1 around the best value, and the 16 to 84 per cent under
    the posterior), the evidence."""
    import numpy as np
    from . import postprocess, tables
    solutions = fit.solutions
    if not len(solutions):
        log('No solution was fitted.')
        return
    rows = 'combinations, every one there is' if solutions.complete else 'draws' if solutions.equal_weights else 'solutions'
    log('chi2 = %.6g; %d %s%s.' % (fit.best_chi2, len(solutions), rows, ' from the fit of michi2 v05' if solutions.source == 'legacy' else ''))
    for note in fit.context.notes:
        if note.startswith(tables.LEFT_OUT_START):
            continue  # not on the terminal (what was not written makes one ask why): it is in run.resolved.yaml, with the other notes
        log('Note: ' + note)
    weights = None if solutions.weight is None or not np.isfinite(solutions.weight).any() else solutions.weight
    log('%-16s %12s %18s %18s' % ('quantity', 'best', 'chi2+1 [-, +]', '16 to 84 per cent'))
    for quantity in fit.quantities:
        low, high = postprocess.dchi2_interval(quantity.values, solutions.chi2, 1.0)
        best = quantity.values[fit.best]
        interval = '%.4g, %.4g' % (low - best, high - best) if np.isfinite(low) and np.isfinite(best) else '-'
        spread = postprocess.posterior_interval(quantity.values, weights) if weights is not None else None
        middle = '%.4g, %.4g' % (spread['p16'], spread['p84']) if spread and not np.isnan(spread['p16']) else '-'
        log('%-16s %12.4g %18s %18s%s' % (quantity.name, best, interval, middle, '   (log10)' if quantity.log else ''))
    if fit.log_z is not None:
        log('log evidence = %.4f%s (%s)' % (fit.log_z, ' +/- %.4f' % fit.log_z_error if fit.log_z_error is not None else '', fit.solver))


def _deploy(args, log):
    from . import libraries
    if not args.names:
        named = libraries.named_in(args.config or Path(args.into) / 'michi2.yaml', args.kind)
        if named:
            log('%s names %d libraries: %s' % (args.config or Path(args.into) / 'michi2.yaml', len(named), ', '.join(named)))
    written = libraries.deploy(args.kind, args.names, args.into, config=args.config)
    if len(written) > 12:
        log('  ...')
    for path in written[-11:] if len(written) > 12 else written:
        log('  %s' % path)
    log('%d %s written to %s' % (len(written), 'files' if len(written) > 1 else 'file', Path(args.into)))
    return 0


def _info(args, log):
    from .adapters.base import peek_library
    for path in args.files:
        info = peek_library(path)
        log('%s: %d templates, %d %s, %d parameters' % (path, info.ntpl, info.nchan, 'channels' if info.nchan > 1 else 'channel', info.npar))
        for n, name in enumerate(info.par_name):
            values = info.npar_values[n]
            log('    PAR%-2d %-20s %-10s %s' % (n + 1, name, '[%s]' % info.par_unit[n] if info.par_unit[n] else '', ('%s values' % values) if values else ''))
        log('    columns: %s' % ', '.join('%s [%s]' % (name, unit) if unit else name for name, unit in zip(info.column_name, info.column_unit)))
    return 0


def _command_of(argv):
    """The command `argv` names -- `makelib` or another -- read off the words, without parsing everything: the first
    word that is neither an option nor what --core takes."""
    skip = False
    for word in argv:
        if skip:
            skip = False
        elif word in ('--core', '--color'):
            skip = True  # what --core and --color take is not the command
        elif not word.startswith('-'):
            return word
    return None


def _say_kind(of_kind, log):
    """A kind in words: its presets, the data it reads, its parameters as the default preset has them."""
    from .makelib import data_text, data_there, prepare, presets_text, read
    log('%s: %s' % (of_kind.name, of_kind.text))
    there = data_there()
    log('presets: %s' % presets_text(of_kind).replace(' *', ' (the one made when none is said)'))
    log('the third-party data it reads: %s%s' % (data_text(of_kind, there), '' if all(there.get(group) for group in of_kind.groups)
                                                else '  -- `michi2 makelib setup` brings it'))
    given, _, _ = read(of_kind.preset()[1])
    log('the parameters, as the default preset has them (`--set NAME=values`: first,last,step is a line of values, a,b,c the values one by one):')
    for setting in of_kind.settings_of(given):
        value = setting.value_of(given)
        log('  %-14s = %s' % (setting.name, 'not said' if value is None else setting.shown(value)))
        log('  %-14s   %s%s%s' % ('', setting.text, ' [%s]' % setting.unit if setting.unit else '',
                                   '; among those there are: %s' % ', '.join(setting.shown(one) for one in setting.among) if setting.among else ''))
    try:
        recipe, _, _ = prepare(of_kind.name)
    except ValueError as error:
        log('the default preset cannot be read here: %s' % error)
    else:
        log('the default preset makes: %s' % (of_kind.template_count(recipe) or 'not said before the models are read'))
    return 0


def _makelib_list(args, log):
    from .makelib import data_text, data_there, kind as named, kinds, presets_text
    if args.kind is not None:
        return _say_kind(named(args.kind), log)
    there = data_there()
    log('%-15s %s' % ('kind', 'the presets, * the one made when none is said -- and the third-party data it reads'))
    for of_kind in kinds():
        log('%-15s %s   [%s]' % (of_kind.name, presets_text(of_kind), data_text(of_kind, there)))
    log('%d kinds. `michi2 makelib <kind>` makes one with its default preset, `--preset NAME` another, `--set NAME=values` changes a parameter '
        '(michi2 makelib list <kind> says which); `michi2 makelib` alone is the wizard.' % len(kinds()))
    return 0


def _names(text):
    """The comma-separated list --only gives: the names of the data."""
    from .makelib._third_party import NAMES
    found = [name.strip() for name in text.split(',')]
    if not all(found) or any(name not in NAMES for name in found):
        raise argparse.ArgumentTypeError('comma-separated, among %s; not %s' % (', '.join(NAMES), text))
    return found


def _formats_of(args):
    """The formats the command line asks for, or None: what the recipe says stands."""
    from .config import ConfigError
    if args.formats is None:
        return None
    found = [form.strip() for form in args.formats.split(',')]
    if not all(form in ('ascii', 'fits', 'fits.gz', 'hdf5') for form in found) or not found:
        raise ConfigError('--formats: ascii, fits, fits.gz, hdf5, comma-separated; not %s' % args.formats)
    return found


def _makelib_setup(args, log):
    from .makelib import _third_party as data
    if args.sha256 and not args.download:
        raise ValueError('--sha256 says what the archive of --download must hash to: give --download too')
    if args.pack:
        if args.download or args.sha256 or args.source:
            raise ValueError('--pack writes the data that are there into an archive: it goes with none of --from, --download and --sha256')
        digest, whole = data.pack(args.pack, only=args.only, programs=args.with_programs, log=log)
        log('SHA-256 of %s: %s' % (Path(args.pack).resolve(), digest))
        log('Once the archive is where others can get it: `michi2 makelib setup --download URL --sha256 %s` unpacks it.' % digest)
        return 0 if whole else 1
    if args.download:
        # with no link given, the archive published with michi2: what it hashes to is known
        known = data.PUBLISHED_SHA256 if args.download == data.PUBLISHED else None
        data.download(args.download, root=args.into, sha256_of=args.sha256 or known, log=log)
        data.build_uniform_sphere(data.root_to_fill(args.into), log)
    else:
        data.copy_from(args.source or data.DEFAULT_SOURCE, root=args.into, only=args.only, force=args.force, programs=args.with_programs, fsps=args.fsps, log=log)
    root = data.root_to_fill(args.into)
    log('The third-party data, in %s:' % root)
    log('%-16s %-18s %-5s %7s %9s  %s' % ('data', 'for the kinds', 'there', 'files', 'size', 'what it is'))
    missing = []
    for group, there, files, size in data.status(root):
        log('%-16s %-18s %-5s %7d %9s  %s%s' % (group.name, group.kinds, 'yes' if there else 'no', files, data.size_text(size), group.text,
                                               ' -- not needed to make a library' if group in data.PROGRAMS else ''))
        if not there and group in data.GROUPS:
            missing.append(group.name)
    if missing:
        log('Not there: %s. `michi2 makelib setup --from DIR` takes them from make.libs where it is; `michi2 makelib setup --download` unpacks '
            'the archive of the data published with michi2 (docs/models.md).' % ', '.join(missing))
    return 1 if missing else 0


def _makelib_kind(args, log):
    """`michi2 makelib <kind>`: the default preset, or another, or a recipe of one's own; the parameters changed."""
    from .makelib import make, prepare, rename, said
    if getattr(args, 'refine', None) is not None:
        if args.recipe is None:
            raise ValueError('--refine needs --recipe: the recipe the library of the fit was made of')
        from .makelib._refine import refine_recipe
        path, _ = refine_recipe(args.recipe, args.refine, args.refine_span if args.refine_span is not None else 3.0,
                                args.refine_step if args.refine_step is not None else 2.0, args.refine_component, args.out, log)
        args.recipe = str(path)
    if getattr(args, 'species', None):
        import os
        from .makelib._species import parse, write
        from .makelib._third_party import radex_data
        Path(args.out).mkdir(parents=True, exist_ok=True)
        data = os.environ.get('MICHI2_RADEX_DATA') or args.data_dir or radex_data()
        path, _ = write(parse(args.species), Path(args.out) / 'recipe.of.the.species.yaml', 0.0, data, log=log)
        log('Wrote %s: the recipe of the species named; the axes, the widths and the ladders are edited there.' % path)
        args.recipe = str(path)
    recipe, _, _ = prepare(args.kind, args.preset, args.set, args.recipe)
    formats = _formats_of(args)
    if formats is not None:
        recipe.formats = formats
    if args.name is not None:
        rename(recipe, args.name)
    if args.kind == 'lvg':
        if args.keep:
            recipe.run['keep_work'] = True
        made = make(recipe, args.out, log=log, radex=args.radex, data_dir=args.data_dir, processes=args.processes,
                    cache=False if getattr(args, 'no_cache', False) else None)
    else:
        made = make(recipe, args.out, log=log, models=args.models)
    said(made, log)
    return 0


def _makelib_all(args, log):
    """`michi2 makelib all`: every preset of the package, made whole."""
    from .makelib import every
    formats = _formats_of(args) or ['fits']
    every(args.out, log=log, formats=formats, radex=args.radex, data_dir=args.data_dir, processes=args.processes, models=args.models)
    return 0


def _makelib_wizard(args, log):
    """`michi2 makelib` alone: asked step by step, on the standard input."""
    from .makelib._wizard import run
    return run(log=log)


def _lib_core(args, log):
    from .core import run
    log(run(['lib', args.verb] + list(args.rest), core=args.core).rstrip())
    return 0


def _core(args, log):
    """michi2-core itself, and what it gives back; `michi2 core help` prints its usage (the core has no --help: asked, it prints
    the usage and exits with 2)."""
    import subprocess
    from .core import locate
    rest = [] if args.rest[:1] == ['help'] else list(args.rest)
    done = subprocess.run([str(locate(args.core))] + rest, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log(done.stdout.rstrip())
    return done.returncode if rest else 0


# what is wrong with what was given is told in a line, not in a traceback
GIVEN_WRONG = (ValueError, OSError, KeyError, ImportError, IndexError, TypeError, AttributeError)


def main(argv=None):
    """The command line; what the process gives back."""
    os.environ.setdefault('MPLBACKEND', 'Agg')  # the plots open no window
    argv = sys.argv[1:] if argv is None else list(argv)
    args = _parser(_command_of(argv) == 'makelib').parse_args(argv)

    def log(text=''):
        if text and not args.quiet:
            print(text, flush=True)

    try:
        return args.function(args, log) or 0
    except KeyboardInterrupt:
        print('michi2: interrupted', file=sys.stderr)
        return 130
    except GIVEN_WRONG as error:
        if args.debug:
            raise
        # a bug of michi2 shows its kind (an unhelpful message alone would hide it)
        inside = isinstance(error, (KeyError, IndexError, TypeError, AttributeError)) or (isinstance(error, RuntimeError) and type(error) is RuntimeError)
        print('michi2: %s%s' % ('%s: ' % type(error).__name__ if inside else '', error), file=sys.stderr)
        return getattr(error, 'code', None) or 1


if __name__ == '__main__':
    sys.exit(main())
