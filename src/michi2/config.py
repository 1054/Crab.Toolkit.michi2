"""The configuration of one fit: a YAML file, checked against what is known
and completed with the defaults (docs/refactor/design.md, section 4.3).

A configuration is a plain dictionary after `validate`: what was given, with
the defaults where nothing was, and nothing else. What is not known is
refused, as the core refuses what it does not know in its run specification.
"""

import copy
import re

import yaml


class ConfigError(ValueError):
    """What is wrong with a configuration, and where."""


FIT_TYPES = ('sed', 'lvg')

_SOLVERS = ('auto', 'enumerate', 'mcmc', 'nested', 'legacy')


def _number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


_FLOAT = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def _check(spec, value, path):
    kind = spec['type']
    if kind == 'object':
        if not isinstance(value, dict):
            raise ConfigError('%s is not a mapping' % (path or 'the configuration'))
        for key in value:
            if key not in spec['keys']:
                raise ConfigError('%s has "%s", which is not known' % (path or 'the configuration', key))
        out = {}
        for key, sub in spec['keys'].items():
            where = path + '.' + key if path else key
            if key not in value or value[key] is None:
                if 'default' in sub:
                    out[key] = copy.deepcopy(sub['default'])
                elif sub['type'] == 'object':  # a mapping not given: what its defaults make
                    out[key] = _check(sub, {}, where)
                else:
                    raise ConfigError('%s is not given' % where)
            else:
                out[key] = _check(sub, value[key], where)
        return out
    if kind == 'number':
        if isinstance(value, str) and _FLOAT.fullmatch(value.strip()):  # YAML reads 450e-6 as a text
            value = float(value.strip())
        if not _number(value):
            raise ConfigError('%s is not a number: %r' % (path, value))
        value = float(value)
        if value != value or value in (float('inf'), float('-inf')):
            raise ConfigError('%s is not a finite number' % path)
    elif kind == 'integer':
        if isinstance(value, bool) or not isinstance(value, (int, float)) or int(value) != value:
            raise ConfigError('%s is not a whole number: %r' % (path, value))
        value = int(value)
    elif kind == 'boolean':
        if not isinstance(value, bool):
            raise ConfigError('%s is not true or false: %r' % (path, value))
    elif kind == 'text':
        if not isinstance(value, str):
            raise ConfigError('%s is not a text: %r' % (path, value))
        if not value.strip():
            raise ConfigError('%s is empty' % path)
    elif kind == 'list':
        if not isinstance(value, (list, tuple)):
            raise ConfigError('%s is not a list: %r' % (path, value))
        return [_check(spec['of'], item, '%s[%d]' % (path, i)) for i, item in enumerate(value)]
    elif kind == 'map':
        if not isinstance(value, dict):
            raise ConfigError('%s is not a mapping' % path)
        return {str(key): _check(spec['of'], item, '%s.%s' % (path, key)) for key, item in value.items()}
    elif kind == 'any':
        return copy.deepcopy(value)
    else:
        raise AssertionError(kind)
    if 'min' in spec and (value <= spec['min'] if spec.get('above') else value < spec['min']):
        raise ConfigError('%s is %r, below %s' % (path, value, spec['min']))
    if 'max' in spec and value > spec['max']:
        raise ConfigError('%s is %r, above %s' % (path, value, spec['max']))
    if 'options' in spec and value not in spec['options']:
        raise ConfigError('%s is %r, which is not one of %s' % (path, value, ', '.join(map(str, spec['options']))))
    return value


def _rule(default_snr, default_low):
    """What is done with the points of a wavelength range whose signal-to-noise is below `snr`: kept, left out, or made an upper limit."""
    return {'type': 'object', 'keys': {
        'snr': {'type': 'number', 'default': default_snr, 'min': 0.0},
        'low': {'type': 'text', 'default': default_low, 'options': ['keep', 'drop', 'upper_limit']},
    }}


SCHEMA = {'type': 'object', 'keys': {
    'fit_type': {'type': 'text', 'default': None, 'options': list(FIT_TYPES)},
    'run': {'type': 'object', 'keys': {
        'name': {'type': 'text', 'default': 'run'},
        'output_dir': {'type': 'text', 'default': None},  # none: run_<name>
        'seed': {'type': 'integer', 'default': 1, 'min': 0, 'max': 4294967295},
        'threads': {'type': 'integer', 'default': 0, 'min': 0},  # 0: every thread there is
    }},
    'observation': {'type': 'object', 'keys': {
        'file': {'type': 'text'},
        'redshift': {'type': 'number', 'default': None, 'min': 0.0},
        'distance_mpc': {'type': 'number', 'default': None, 'min': 0.0, 'above': True},  # overrides the distance the redshift gives
        'stretch': {'type': 'number', 'default': None, 'min': 0.0, 'above': True},  # observed x -> the frame of the libraries; else from the redshift
        'name': {'type': 'text', 'default': None},  # the name of the source, written on the figure of a SED fit
    }},
    'components': {'type': 'list', 'of': {'type': 'object', 'keys': {
        'name': {'type': 'text', 'default': None},  # none: component1, component2, ...
        'library': {'type': 'text'},
        'kind': {'type': 'text', 'default': None},  # what the library is, when its header does not tell
        'role': {'type': 'text', 'default': None},  # of a dust library: warm or cold
    }}},
    'constraints': {'type': 'list', 'default': [], 'of': {'type': 'text'}},
    'coefficients': {'type': 'object', 'keys': {
        'non_negative': {'type': 'boolean', 'default': True},
        'mode': {'type': 'text', 'default': 'profile', 'options': ['profile', 'marginal']},
        # marginal: 'auto' (ten times the best coefficients of the profile; of a component whose best coefficient is 0, ten times
        # its largest over the profile fit) or one number per component (null for a component whose coefficient is tied to another's)
        'prior_max': {'type': 'any', 'default': 'auto'},
    }},
    'adaptive': {'type': 'object', 'keys': {
        # the levels of the grid: about the best of a fit, its libraries refined and the fit run
        # again, while the chi2 falls (the line ladders alone, the refine of the makelib is of them)
        'max_levels': {'type': 'integer', 'default': 1, 'min': 1},
        'min_chi2_gain': {'type': 'number', 'default': 0.1, 'min': 0.0},
        'span': {'type': 'number', 'default': 2.0, 'min': 0.0},
        'step': {'type': 'number', 'default': 4.0, 'min': 1.0},
    }},
    'solver': {'type': 'object', 'keys': {
        'type': {'type': 'text', 'default': 'auto', 'options': list(_SOLVERS)},
        'budget_seconds': {'type': 'number', 'default': 60.0, 'min': 0.0, 'above': True},
        'evidence': {'type': 'boolean', 'default': False},
        'enumerate': {'type': 'object', 'keys': {
            'samples': {'type': 'integer', 'default': 10000, 'min': 0},
            'minima': {'type': 'integer', 'default': 50, 'min': 0},
            # keep every fitted combination: what the tables of the parameters are made of when there are not too many
            'keep_states': {'type': 'boolean', 'default': None},
        }},
        'mcmc': {'type': 'object', 'keys': {
            'chains': {'type': 'integer', 'default': 4, 'min': 1},
            'burn_in': {'type': 'integer', 'default': 2000, 'min': 0},
            'draws': {'type': 'integer', 'default': 10000, 'min': 1},
            'thin': {'type': 'integer', 'default': 1, 'min': 1},
            'jump': {'type': 'number', 'default': 0.1, 'min': 0.0, 'max': 1.0},  # 1 itself is refused below
            'target': {'type': 'number', 'default': 0.3, 'min': 0.0, 'above': True, 'max': 1.0},
            'rhat_max': {'type': 'number', 'default': 1.01, 'min': 1.0, 'above': True},
            'ess_min': {'type': 'number', 'default': 100.0, 'min': 0.0, 'above': True},
            # the chains that did not converge are made 4 times longer and run again, as many times
            # as `retries` says, with a seed of their own each time; false leaves them as they are
            'auto_extend': {'type': 'boolean', 'default': True},
            'retries': {'type': 'integer', 'default': 2, 'min': 0},
            # the numbers of the combinations the chains start from, one a chain, apart from one
            # another (the minima of an enumeration say them): the chains beyond the list start anywhere
            'start_combinations': {'type': 'any', 'default': None},
        }},
        'nested': {'type': 'object', 'keys': {
            'live_points': {'type': 'integer', 'default': 1000, 'min': 2},
            'runs': {'type': 'integer', 'default': 4, 'min': 1},
            'samples': {'type': 'integer', 'default': 10000, 'min': 0},
            'tolerance': {'type': 'number', 'default': 0.0, 'min': 0.0},
            'steps': {'type': 'integer', 'default': 2, 'min': 1},
        }},
        # the search of michi2 v05 and its fit (solver.type: legacy, `michi2 fit --legacy`): `sampling` is a number of trials
        # from 1 up, or a fraction of the combinations below (0.8); `walkers` is how many searches of their own take turns from
        # one pool -- the output depends on it -- (1: the single thread of michi2 v05, the same on every machine; 0: as many as
        # the threads)
        'legacy': {'type': 'object', 'keys': {
            'sampling': {'type': 'number', 'default': 10000, 'min': 0.0, 'above': True},
            'walkers': {'type': 'integer', 'default': 1, 'min': 0},
        }},
    }},
    'outputs': {'type': 'object', 'keys': {
        # csv: the names of the columns in a line, then a row a line; ascii: IPAC, as michi2 v05 wrote its tables; fits
        'tables': {'type': 'list', 'default': ['csv', 'fits'], 'of': {'type': 'text', 'options': ['csv', 'ascii', 'fits']}},
        'plots': {'type': 'boolean', 'default': True},
        'plot_format': {'type': 'text', 'default': 'pdf', 'options': ['pdf', 'png']},
        'legacy_compat': {'type': 'boolean', 'default': False},  # the fit table of michi2 v05, for the old plotting scripts (the core writes it)
        # the tables the old plotting scripts wrote, best-fit_param_<name>.txt and chi-square_table_<name>.txt: a chi-square table has a
        # row for every fitted solution, so they are large when every combination was fitted. false (the default): none -- the parameters
        # table has all that the best-fit tables have --; true: always; a number: up to so many solutions (over it, only the best-fit
        # tables, and it is said)
        'old_tables': {'type': 'any', 'default': False},
    }},
    'sed': {'type': 'object', 'keys': {
        # what is done with the points of a photometry table before the fit (PREPARE_SCHEMA); false: nothing, the file is taken as it is
        'prepare': {'type': 'any', 'default': False},
        # the filter curves: auto (the curves the package knows, for the bands it knows; a point of another band, or without a curve
        # that runs over its wavelength, is a delta function at its wavelength), none (every point at its wavelength -- what michi2
        # v05 fitted when its list did not match the points), or a YAML file mapping band names to curves of one's own
        'filters': {'type': 'text', 'default': 'auto'},
        # where the curves are; none: the filters/ directory next to the libraries, then a checkout's data/deploy_SED/filters
        'filters_dir': {'type': 'text', 'default': None},
        # the luminosity of an AGN component of a Mullaney library: template (the Lbol of the solution's own template, as the
        # library's header says), or v05 (its Lbol of type 2 for every type). From a table of a fit of v05 the default is v05, so
        # that its tables are reproduced.
        'agn_luminosity': {'type': 'text', 'default': 'template', 'options': ['template', 'v05']},
    }},
    # `michi2 batch`: many pixels, one configuration (michi2.batch)
    'batch': {'type': 'object', 'keys': {
        'file': {'type': 'text', 'default': None},  # a table (ASCII or FITS) with a row a pixel, or cubes: flux, error and wave below
        'x': {'type': 'text', 'default': 'x'},  # the columns of the coordinates of a pixel in the table
        'y': {'type': 'text', 'default': 'y'},
        # the points of a pixel in the table: for each the x (the wavelength, or the code of a line), the column of the value, of its error
        'bands': {'type': 'list', 'default': [], 'of': {'type': 'object', 'keys': {
            'wave': {'type': 'number'},
            'flux': {'type': 'text'},
            'error': {'type': 'text'},
            'band': {'type': 'text', 'default': None},
        }}},
        'flux': {'type': 'text', 'default': None},  # or cubes (band, y, x): FILE or FILE[HDU] of the values, and of the errors
        'error': {'type': 'text', 'default': None},
        'wave': {'type': 'any', 'default': None},  # the x of the bands of the cubes: a list, or FILE[HDU]
        'band': {'type': 'any', 'default': None},  # the names of the bands of the cubes, that sed.filters knows them by: a list, as many as wave
        'min_points': {'type': 'integer', 'default': 1, 'min': 1},  # a pixel is fitted with at least so many points
        'processes': {'type': 'integer', 'default': 1, 'min': 1},  # how many pixels are fitted at a time
        'draws': {'type': 'integer', 'default': 1000, 'min': 0},  # the draws of the posterior kept a pixel; 0: every fitted solution
        'keep': {'type': 'boolean', 'default': False},  # keep what every pixel's run left
    }},
    'lvg': {'type': 'object', 'keys': {
        'distance_mpc': {'type': 'number', 'default': None, 'min': 0.0, 'above': True},  # enters M_H2 and A_eff; observation.distance_mpc when not given
        'helium_factor': {'type': 'number', 'default': 1.36, 'min': 1.0},  # M_H2 counts helium: 1.36; 1.0 for H2 only
    }},
}}

# what `sed.prepare` says (true: all the defaults): the rules of the SED fitting script of michi2 v05
PREPARE_SCHEMA = {'type': 'object', 'keys': {
    'optical': _rule(3.0, 'drop'),          # below 8 um: left out
    'infrared': _rule(2.0, 'upper_limit'),  # 8 to 1000 um
    'millimeter': _rule(2.0, 'upper_limit'),  # 1000 to 10000 um
    'radio': _rule(2.0, 'upper_limit'),     # 10000 um and above
    # the error is not allowed to be below the flux over this: a floor on the signal-to-noise; false for no floor
    'max_snr': {'type': 'any', 'default': 10.0},
    # points of one wavelength measured more than once are averaged with the inverse-variance weights
    'average_duplicates': {'type': 'boolean', 'default': True},
}}

_NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
_RESERVED = re.compile(r'LIB\d+')
_TOKEN = re.compile(r'[A-Za-z_][A-Za-z0-9]*(?:_[A-Za-z0-9]+)+\b')  # a word with an underscore in it
_PAR = re.compile(r'PAR\d+')


def translate_constraints(constraints, names, parameters=None):
    """The constraints as the core reads them, with LIB1, LIB2, ... in the
    order of the components. A constraint may name a component instead of its
    number: by its name ('warm_dust_INDEX = cold_dust_INDEX') and, when
    `parameters` gives the names of the parameters of every component, by the
    name of a parameter ('cold_dust_Umin GE 5', which is LIB3_PAR1)."""
    parameters = list(parameters or [None] * len(names))
    out = []
    for constraint in constraints:
        if not isinstance(constraint, str) or not constraint.strip():
            raise ConfigError('constraints: %r is not an expression' % (constraint,))

        def replace(match):
            word = match.group(0)
            body, _, last = word.rpartition('_')
            if _RESERVED.fullmatch(body) and (last in ('INDEX', 'NORM') or _PAR.fullmatch(last)):
                number = int(body[3:])
                if not 1 <= number <= len(names):
                    raise ConfigError('constraints: %r: LIB%d, but there are %d components' % (constraint, number, len(names)))
                return word
            for component, name in enumerate(names):  # the longest names first, so that a name with an underscore is taken whole
                if not word.startswith(name + '_'):
                    continue
                rest = word[len(name) + 1:]
                if rest in ('INDEX', 'NORM') or _PAR.fullmatch(rest):
                    return 'LIB%d_%s' % (component + 1, rest)
                if parameters[component] and rest in parameters[component]:
                    return 'LIB%d_PAR%d' % (component + 1, parameters[component].index(rest) + 1)
            raise ConfigError('constraints: %r: "%s" is not a component (%s), LIB<number>, or the name of a parameter of one'
                              % (constraint, word, ', '.join(names)))

        out.append(_TOKEN.sub(replace, constraint))
    return out


def dump(config, path, **extra):
    """Write the configuration as YAML, with what `extra` adds at the top (a
    dictionary; the provenance of a run, as a rule)."""
    document = {}
    for key, value in extra.items():
        document[key] = value
    document.update(config)
    with open(path, 'w') as stream:
        # width: a line is not folded at 80 characters -- a note stays on one line, and so does a long path (a key of the provenance)
        yaml.safe_dump(document, stream, sort_keys=False, default_flow_style=False, allow_unicode=True, width=400)


def _prepare_rule(value):
    """What `sed.prepare` is: false (nothing is done), true (the defaults) or a mapping of the keys of PREPARE_SCHEMA."""
    if value is False or value is None:
        return False
    out = _check(PREPARE_SCHEMA, {} if value is True else value, 'sed.prepare')
    if out['max_snr'] is not False and (not _number(out['max_snr']) or out['max_snr'] < 1.0):
        raise ConfigError('sed.prepare.max_snr: %r is neither a number from 1 nor false' % (out['max_snr'],))
    return out


def validate(config, fit_type=None):
    """A configuration as it is used: a plain dictionary with every key of
    SCHEMA -- what was given, checked, and the defaults where nothing was --
    and nothing else. `fit_type` ('sed' or 'lvg') is what the command says;
    the file may say it too, but not something else. ConfigError tells what
    is wrong and where. The constraints are translated to LIB1, LIB2, ...
    as far as the components' names go; the names of the parameters of the
    libraries are known to an adapter only, and are translated there."""
    if not isinstance(config, dict):
        raise ConfigError('the configuration is not a mapping')
    config = dict(config)
    if fit_type is not None:
        if config.get('fit_type') not in (None, fit_type):
            raise ConfigError('the configuration says fit_type %r, but this is a %s fit' % (config.get('fit_type'), fit_type))
        config['fit_type'] = fit_type
    elif config.get('fit_type') not in FIT_TYPES:
        raise ConfigError('fit_type is not given: sed or lvg')
    out = _check(SCHEMA, config, '')
    if not out['components']:
        raise ConfigError('components: at least one')
    names = []
    for number, component in enumerate(out['components'], 1):
        if component['name'] is None:
            component['name'] = 'component%d' % number
        if not _NAME.fullmatch(component['name']) or _RESERVED.fullmatch(component['name'].upper()):
            raise ConfigError('components.%d.name: %r is not a name (letters, digits and _; not LIB<number>)' % (number - 1, component['name']))
        names.append(component['name'])
    if len(set(names)) != len(names):
        raise ConfigError('two components have the same name: %s' % ', '.join(sorted(set(n for n in names if names.count(n) > 1))))
    for first in names:  # a name that begins with the name of another and '_' is ambiguous in a constraint
        for second in names:
            if first != second and first.startswith(second + '_'):
                raise ConfigError('the name %r begins with the name %r: a constraint could not tell which is meant' % (first, second))
    # a constraint is translated here as far as it goes without the parameters of the libraries
    checked = []
    for constraint in out['constraints']:
        try:
            checked += translate_constraints([constraint], names)
        except ConfigError:
            if not all(any(word.startswith(name + '_') for name in names) for word in _TOKEN.findall(constraint)):
                raise  # a word that is neither LIB<number>_..., nor <a component>_...
            checked.append(constraint)  # <component>_<the name of a parameter of its library>: translated when the library is read
    # two constraints that assign one variable would leave the last only: 'warm_dust_INDEX = cold_dust_INDEX' and then
    # 'warm_dust_INDEX EQ 22' fixes the warm dust and loses the tie. Refused here, with how to say it.
    from .adapters.base import assignment
    assigning = {}
    for given, translated in zip(out['constraints'], checked):
        assigning.setdefault(assignment(translated), []).append(given)
    for target, given in assigning.items():
        if target and len(given) > 1:
            raise ConfigError('constraints: %s is assigned twice, by %s. As the core reads it, EQ and = both assign, and the later '
                              'constraint replaces the earlier one. To fix a component that is tied to another, assign the other one '
                              '(a_INDEX = b_INDEX, then b_INDEX EQ 22); or keep one of the assignments.'
                              % (target, ' and by '.join(repr(text) for text in given)))
    out['constraints'] = checked
    coefficients = out['coefficients']
    count = len(out['components'])
    prior_max = coefficients['prior_max']
    if coefficients['mode'] == 'marginal':
        if prior_max == 'auto':
            pass
        elif _number(prior_max):
            if prior_max <= 0:
                raise ConfigError('coefficients.prior_max: %r, not above 0' % prior_max)
            coefficients['prior_max'] = [float(prior_max)] * count
        elif isinstance(prior_max, (list, tuple)) and len(prior_max) == count:
            for k, value in enumerate(prior_max):
                if value is None:
                    continue
                if not _number(value) or value <= 0:
                    raise ConfigError('coefficients.prior_max[%d]: %r is neither a number above 0 nor null' % (k, value))
            coefficients['prior_max'] = [None if value is None else float(value) for value in prior_max]
        else:
            raise ConfigError('coefficients.prior_max: auto, or one number, or a list of one number (or null, for a tied coefficient) per component')
    if out['solver']['mcmc']['jump'] >= 1.0:
        raise ConfigError('solver.mcmc.jump: %r, not below 1' % 'solver.mcmc.jump: %r, not below 1' % out['solver']['mcmc']['jump'])
        starts = out['solver']['mcmc']['start_combinations']
        if starts is not None:
            if not isinstance(starts, list) or not all(isinstance(one, int) and not isinstance(one, bool) and one >= 0 for one in starts):
                raise ConfigError('solver.mcmc.start_combinations: a list of the numbers of combinations, whole numbers 0 and up, '
                                  'one a chain, not %r' % (starts,))
    out['sed']['prepare'] = _prepare_rule(out['sed']['prepare'])
    batch = out['batch']
    if not (batch['file'] or batch['flux'] or batch['error']):
        pass  # no batch: nothing to check (the configuration is for one observation)
    elif not ((batch['file'] and batch['bands'] and not batch['flux']) or (batch['flux'] and batch['error'] and batch['wave'] is not None and not batch['file'])):
        raise ConfigError('batch: either a table (file, with its bands) or cubes (flux, error, wave)')
    if batch['wave'] is not None and not isinstance(batch['wave'], list) and not isinstance(batch['wave'], str):
        raise ConfigError('batch.wave: a list of the x of the bands, or FILE[HDU]')
    if batch['band'] is not None and not isinstance(batch['band'], list):
        raise ConfigError('batch.band: a list of the names of the bands of the cubes, as many as batch.wave')
    old = out['outputs']['old_tables']
    if not isinstance(old, bool):
        if not isinstance(old, (int, float)) or old < 1 or int(old) != old:
            raise ConfigError('outputs.old_tables: true, false, or the most solutions a fit may have for its chi-square tables of v05 to be written')
        out['outputs']['old_tables'] = int(old)
    if isinstance(out['sed']['filters'], str) and out['sed']['filters'].strip().lower() in ('none', 'auto'):
        out['sed']['filters'] = out['sed']['filters'].strip().lower()
    return out


def load(path, fit_type=None):
    """The configuration in a YAML file, validated (`validate`)."""
    try:
        with open(path) as stream:
            given = yaml.safe_load(stream)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not YAML: %s' % (path, error)) from None
    return validate(given, fit_type)


def set_value(config, key, value):
    """Set `key` to `value` in `config`, in place: the levels of the key are
    separated by dots ('solver.type', 'components.0.library',
    'sed.prepare.optical.low'), and a list is entered by its number. A
    mapping or a list that is not there yet is made where the key needs it.
    The configuration is to be validated again afterwards."""
    parts = key.split('.')

    def walk(here, parts):
        head, rest = parts[0], parts[1:]
        if isinstance(here, list):
            if not head.isdigit():
                raise ConfigError('%s: a list is entered by a number, not %r' % (key, head))
            at = int(head)
            while len(here) <= at:
                here.append(None)
            if not rest:
                here[at] = value
                return
            if not isinstance(here[at], (dict, list)):
                here[at] = [] if rest[0].isdigit() else {}
            walk(here[at], rest)
        elif not rest:
            here[head] = value
        else:
            if not isinstance(here.get(head), (dict, list)):
                here[head] = [] if rest[0].isdigit() else {}
            walk(here[head], rest)

    if not parts or not all(parts):
        raise ConfigError('%r is not a key' % key)
    walk(config, parts)
    return config


_ZERO_IN_FRONT = re.compile(r'[-+]?0[0-9]+')  # a number with a zero in front, which YAML reads as an octal


def parse_value(text):
    """The value of a `--set key=value` option: as YAML reads it (a number, a
    true or false, null, a list), or the text itself when it is not YAML; an
    empty text is an empty text."""
    if not text.strip():
        return ''
    if _ZERO_IN_FRONT.fullmatch(text.strip()):  # --set grid.r=0300: the decimal number it looks like, where YAML would read an octal
        return int(text.strip())
    try:
        value = yaml.safe_load(text)
    except yaml.YAMLError:
        return text
    if isinstance(value, str) and _FLOAT.fullmatch(value.strip()):  # --set lvg.distance_mpc=450e-6
        return float(value.strip())
    return value


def apply_overrides(config, overrides):
    """The `--set key=value` options (`overrides`: their texts) on the
    configuration as it was given; it is to be validated afterwards."""
    for option in overrides:
        key, separator, text = option.partition('=')
        if not separator or not key.strip():
            raise ConfigError('--set %s: a key, =, and a value are needed (--set solver.type=mcmc)' % option)
        set_value(config, key.strip(), parse_value(text.strip()))
    return config
