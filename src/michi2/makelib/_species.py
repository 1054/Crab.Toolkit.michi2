"""A recipe of line ladders composed from the species named: `michi2 makelib lvg --species CO,HCN,CS,HCO+` and
`michi2 init --lvg --species CO,HCN,CS,HCO+`. There is no table of species: the order the user gives them in is
the order of the codes (the first is 101, the next 102, ...; a line is id*1e6 + J_upper*1e3 + J_low, so the order
decides which codes the data are to match), the file of molecular data is the name in small letters and .dat (the
+ kept, as RADEX has it: hco+.dat; spelled HCOP, hcop.dat is tried after hco+.dat; the carbon under the names of
RADEX's own data after those of the formula: catom.dat of CI and C, c+.dat of CII), the frequencies of the ladder
come from the file itself, the first species carries the abundance in the ground -- X_<first>, 1e-4 -- and every
other one a ratio to it (X_<name><first>). The ranges of the axes are the defaults of this module (the preset
co_hcn_cs_hcop keeps its own, of the libraries v05 shipped); the model of a point of the grid, the collision
partners and the columns of the library are as the preset has them."""

from pathlib import Path

PRESET = 'co_hcn_cs_hcop'   # the skeleton: the model, the partners, the derived, the library and the run of it
FIRST_X = 1e-4              # [X]/[H2] of the first species, as the preset has CO
TRACER_RATIOS = [1e-5, 1e-4, 1e-3, 1e-2]   # [X]/[first X] of the dense-gas tracers (HCN, HCO+, CS, ...): galaxy
#   discs to starbursts, as the user gave them (1e-5 to 0.01)
CI_RATIOS = [0.05, 0.5, 5.0]               # [CI]/[CO]: the neutral carbon, a tenth of the CO up to several times it
#   -- the one exception there is (with the file catom.dat); any other species, --set or edit the recipe
DATA_ALIASES = {'CI': ['catom.dat', 'c.dat'],   # the neutral carbon, as RADEX and LAMDA name the file -- tried
                'C': ['catom.dat', 'ci.dat'],   #   after the names of the formula, which come first
                'CII': ['c+.dat']}              # the ionized, of the + as the rule of HCOP has it
AXES = {'log_n_H2': {'first': 2.5, 'last': 6.0, 'step': 0.25},          # log10 of the density of H2: 15 values
        'log_T_kin': {'first': 'log10(5.0)', 'last': 'log10(200.0)', 'step': 0.25}}   # 5 K to 200 K: 8 values, the
#   warm dust of a starburst heats the gas past 100 K, and the refinement makes it fine about the best in any case


def ratios_of(name):
    """The values of the axis [X]/[first] of a species: the neutral carbon of its own scale, the dense-gas tracers
    of the common one."""
    return list(CI_RATIOS if name in ('CI', 'C') else TRACER_RATIOS)


def parse(text):
    """The names a `--species` value gives, as the recipe says them (in capitals, the + said as P): a list.
    ValueError for a name with strange characters in it, an empty name, or one twice."""
    names = []
    for word in text.split(','):
        name = word.strip().upper().replace('+', 'P')
        if not name or not all(character.isalnum() for character in name):
            raise ValueError("a species is a molecule's formula of letters and digits and +, commas between: %r" % word)
        if name in names:
            raise ValueError('%s is said twice in the species' % name)
        names.append(name)
    if not names:
        raise ValueError('no species: name them as --species CO,HCN,CS,HCO+')
    return names


def data_file(name, given, log=lambda text: None):
    """The file of molecular data of a species of `name` (as the recipe says it): the name in small letters and
    .dat, the + of the formula kept -- HCOP of HCO+ tries hco+.dat first, then hcop.dat. The names RADEX and LAMDA
    give the files of the carbon under are tried after those of the formula: catom.dat of CI and C, c+.dat of CII.
    `given` is the directory of the data or None (not known here); the name of the file is what goes into the
    recipe either way, and the path when the file was found."""
    wanted = [name.lower() + '.dat']
    if name.endswith('P'):
        wanted.append((name[:-1] + '+').lower() + '.dat')
    for file in DATA_ALIASES.get(name, []):
        if file not in wanted:
            wanted.append(file)
    directory = Path(given) if given else None
    for file in wanted:
        if directory is not None and (directory / file).is_file():
            return file, directory / file
    if directory is None:
        log('the data of molecular data of %s: %s will be looked for where RADEX runs' % (name, wanted[0]))
        return wanted[0], None
    raise ValueError('the molecular data of %s is not in %s: tried %s; make the file there, or edit data: in the recipe'
                     % (name, directory, ' and '.join(wanted)))


def frequencies(path):
    """The lowest and the highest frequency of a radiative transition in a file of LAMDA molecular data (GHz):
    the rows of the !TRANS section that carries FREQ -- the one of the radiative transitions; the sections of the
    collision rates are headed !TRANS+ too --, the frequency next to the last number (the energy above the ground;
    the files of make.libs carry a column more than the files of Leiden do, the frequency is second to last in
    both). None when the file has no such section."""
    within, low, high = False, None, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('!'):
            if within:
                break   # the section of the transitions is over: what follows is of the collision partners
            within = line.startswith('!TRANS') and 'FREQ' in line
        elif within:
            words = line.split()
            if len(words) >= 4:
                try:
                    frequency = float(words[-2])
                except ValueError:
                    continue
                low = frequency if low is None else min(low, frequency)
                high = frequency if high is None else max(high, frequency)
    return None if low is None else (low, high)


def recipe(names, redshift=0.0, data_dir=None, log=lambda text: None):
    """The recipe of a library of line ladders of `names` (as `parse` gives them), for a `redshift`: the dict.
    The first species carries [X]/[H2] (X_<first>, 1e-4), every other one a ratio to it (X_<name><first>) of
    `RATIOS`; the temperature and the density as `AXES` has them. The frequencies are read from the files of
    molecular data -- the whole ladder; trim `frequency:` in the recipe for fewer transitions."""
    import yaml
    skeleton_file = Path(__file__).parent / 'presets' / 'lvg' / ('%s.yaml' % PRESET)
    skeleton = yaml.safe_load(skeleton_file.read_text())
    first = names[0]
    grid, ratios = {}, []
    for name in names[1:]:
        axis = 'X_%s%s' % (name, first)
        grid[axis] = ratios_of(name)
        ratios.append((axis, '[%s]/[%s]' % (name, first)))
    for axis in ('log_n_H2', 'log_T_kin'):
        grid[axis] = dict(AXES[axis])
    model = {(('X_%s' % first) if key == 'X_CO' else key): value for key, value in skeleton['model'].items()}
    made = []
    for number, name in enumerate(names):
        file, found = data_file(name, data_dir, log)
        span = frequencies(found) if found else None
        if found is None:
            span = span or (80.0, 700.0)
        elif span is None:
            raise ValueError('%s has no frequencies of transitions in it: not a file of LAMDA molecular data' % found)
        made.append({'name': name, 'id': 101 + number, 'data': file,
                     'abundance': 'X_%s' % first if number == 0 else 'sig(X_%s*X_%s%s, 10)' % (first, name, first),
                     'column': 'sig(column_H2*abundance, 10)',
                     'frequency': [int(span[0]), int(span[1]) + (1 if int(span[1]) < span[1] else 0)]})
    # the columns of the library: the parameters on the grid, the fastest first -- the temperature and the density
    # as the preset says them, one of the ratios for every axis of a ratio --, then the columns that every ladder
    # library has, with the species named in the notes of the id and of the name
    parameters = []
    for axis in reversed(('log_n_H2', 'log_T_kin')):
        parameters.append(next(entry for entry in skeleton['library']['parameters'] if entry.get('grid') == axis))
    for axis, note in reversed(ratios):
        # the text: what the library names the parameter of it, as the libraries of v05 name a ratio: X_{CICO} of X_CICO
        parameters.append({'name': axis, 'value': axis, 'format': '%10.4f', 'text': 'X_{%s}' % axis[2:], 'grid': axis, 'note': note})
    for entry in skeleton['library']['parameters']:
        if 'grid' in entry:
            continue
        entry = dict(entry)
        if entry['name'] == 'ID_species':
            entry['note'] = '%s.' % ', '.join('%d for %s' % (101 + number, name) for number, name in enumerate(names))
        elif entry['name'] == 'Name_species':
            entry['note'] = '%s.' % ', '.join(names)
        parameters.append(entry)
    return {'kind': 'lvg', 'name': 'lib_z_%s_with_%s' % ('%.3f' % redshift, '_'.join(names)),
            'radex': None, 'data_dir': None, 'formats': list(skeleton.get('formats', ['fits', 'ascii'])),
            'redshift': redshift, 'distance_mpc': 'calc_lumdist', 'grid': grid, 'model': model,
            'partners': skeleton['partners'], 'species': made, 'derived': skeleton['derived'],
            'library': dict(skeleton['library'], parameters=parameters), 'run': skeleton['run']}


def applied(made, sets, log=lambda text: None):
    """The recipe dict with the `--set` texts on it -- the same values `michi2 makelib --set` takes: a parameter of
    the kind as its form reads it (`grid.log_T_kin=first,last,step` a line of an axis, `grid.X_HCNCO=[a,b]` the
    values one by one), any other key of the recipe as YAML (`model.line_width=42.47`, `redshift=0.0038`). The dict,
    changed where it stands."""
    import yaml
    from ..config import set_value
    from ._kinds import KINDS
    of_kind = KINDS['lvg']
    settings = {setting.name: setting for setting in of_kind.settings_of(made)}
    for option in sets:
        key, separator, value = option.partition('=')
        key = key.strip()
        setting = settings.get(key)
        if separator and setting is not None and not value.strip().startswith(('[', '{')):
            for at, what in setting.parse(value.strip()).items():
                set_value(made, at, what)
        else:
            if separator and key.split('.')[0] not in of_kind.keys:
                raise ValueError('%s has no parameter %r: %s -- and any other key of its recipe, set as YAML'
                                 % (of_kind.name, key, ', '.join(settings)))
            set_value(made, key, yaml.safe_load(value))
    return made


def write(names, path, redshift=0.0, data_dir=None, sets=(), log=lambda text: None):
    """The recipe of the species written as YAML at `path`, a word above it of how it was made, the `--set` texts on
    it when they are given: (the path, the recipe). Edit the file to change the axes, the widths or the ladder of a
    species."""
    import yaml
    made = applied(recipe(names, redshift, data_dir, log), sets, log)
    text = ('# A library of line ladders of %s, composed by michi2 from the species given: %s. The first species\n'
            '# carries the abundance, every other one a ratio to it; a line is id*1e6 + J_upper*1e3 + J_low, so the\n'
            '# codes of the data are to match the ids in this order. The ladder of every species is the whole one its\n'
            '# file of molecular data has: trim frequency: for fewer transitions.\n' % (' and '.join(names), ', '.join(names))
            ) + yaml.safe_dump(made, sort_keys=False, allow_unicode=True)
    Path(path).write_text(text)
    return Path(path), made
