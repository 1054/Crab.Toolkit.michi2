"""A library of templates as the Python side holds it, and what every format
of it works out from a header. The same as the core holds
(core/include/michi2/michi2.hpp), field for field.
"""

import re

import numpy as np


class Library:
    """`ntpl` templates, each with `nchan` values on a common grid `x`, and
    `npar` parameters per template.

    x: (nchan,) float64
    values: (ntpl, nchan) float64
    params: (ntpl, npar) float64; what michi2 v05 makes of a text, 0 as a rule
    param_text: [t][n]; the text of a parameter that is not numbers throughout,
        '' for the rest
    par_name, par_unit: [n]
    npar_values: [n]; how many values parameter n has; the first parameter
        varies fastest
    par_values: [n] arrays; worked out
    column_name, column_unit: of the channel, of the values, of every parameter
    header_lines: the header of the ASCII library it came from, one entry per
        '#' line, without the '#' and without blanks at either end; kept as it
        is by every format
    header: the "KEY = value" pairs of the header lines; worked out
    order, xmin, xmax: of the channel coordinate; worked out
    row_params: None, or (ntpl, nchan, npar) float64 -- the parameters of
        every row (a row is a channel of a template) where they are not the
        same on every row of a template: the name of a species, the optical
        depth and the excitation temperature of a line in a library of line
        ladders; what michi2 v05 makes of a text, 0 as a rule. None when every
        row of a template has the template's parameters (as a rule): then
        every row has params.
    row_text: None, or [n]; for a parameter that is a text on the rows and not
        the same on every row of a template, an array (ntpl, nchan) of its
        texts; None for every other parameter. None as a whole with row_params;
        where a parameter's is None, its text on every row is the template's
        (param_text).
    """

    def __init__(self):
        self.path = None
        self.nchan = 0
        self.ntpl = 0
        self.npar = 0
        self.x = np.zeros(0)
        self.values = np.zeros((0, 0))
        self.params = np.zeros((0, 0))
        self.param_text = []
        self.par_name = []
        self.par_unit = []
        self.npar_values = []
        self.par_values = []
        self.column_name = []
        self.column_unit = []
        self.header_lines = []
        self.header = {}
        self.order = np.zeros(0, dtype=int)
        self.xmin = 0.0
        self.xmax = 0.0
        self.row_params = None
        self.row_text = None

    def text(self, t, n):
        """The text of parameter `n` of template `t`, '' when it is a number."""
        return self.param_text[t][n]

    def has_rows(self):
        """Whether the library has its parameters for every row, they not being the same on every row of a template."""
        return self.row_params is not None

    def row_par(self, t, i):
        """The parameters of row `i` of template `t`, when the library has them for every row."""
        return self.row_params[t, i]

    def text_on_rows(self, n):
        """Whether parameter `n` is a text that is not the same on every row of a template."""
        return self.row_text is not None and self.row_text[n] is not None

    def word(self, t, i, n):
        """The text of parameter `n` on row `i` of template `t`: its own there when it has one, else the template's."""
        return self.row_text[n][t, i] if self.text_on_rows(n) else self.text(t, n)

    def is_text(self, n):
        """Whether parameter `n` is a text anywhere, on the rows or on the templates."""
        return self.text_on_rows(n) or any(row[n] for row in self.param_text)

    def subindex(self, t, n):
        """Which of the values of parameter `n` the template `t` holds."""
        stride = 1
        for count in self.npar_values[:n]:
            stride *= count
        return (t // stride) % self.npar_values[n]

    def finish(self, name='library'):
        """What every reader works out once it has the numbers, with the checks
        that the sizes agree and that the grid multiplies up to the templates.
        In a library that has its parameters for every row, the parameters of a
        template are made those of its first row."""
        if self.has_rows():
            check_rows(self, name)
            self.params = np.array(self.row_params[:, 0, :], dtype=float)
            self.param_text = [[str(self.row_text[n][t, 0]) if self.text_on_rows(n) else '' for n in range(self.npar)] for t in range(self.ntpl)]
        check_sizes(self, name)
        if np.isnan(self.x).any():
            self.xmin, self.xmax = float(np.nanmin(self.x)), float(np.nanmax(self.x))
        else:
            self.xmin, self.xmax = float(self.x.min()), float(self.x.max())
        self.order = np.argsort(self.x, kind='stable')
        product = 1
        for count in self.npar_values:
            if count < 1:
                raise ValueError('%s: NPARn must be positive' % name)
            product *= count
        if self.npar > 0 and product != self.ntpl:
            raise ValueError('%s: the product of NPARn is %d but NVAR2 is %d' % (name, product, self.ntpl))
        self.par_unit += [''] * (self.npar - len(self.par_unit))  # a unit for every parameter, '' where none was given
        self.par_values = []
        for n in range(self.npar):
            indices = [j * self._stride(n) for j in range(self.npar_values[n])]
            self.par_values.append(self.params[indices, n].copy())
        self.header = header_pairs(self.header_lines)

    def _stride(self, n):
        stride = 1
        for count in self.npar_values[:n]:
            stride *= count
        return stride


def check_rows(library, name='library'):
    """Whether the parameters of every row of a library that has them agree
    with its sizes, and that a library that has none has no texts of rows."""
    disagree = '%s: the parameters of the rows of the library do not agree with its sizes' % name
    if library.has_rows():
        if library.npar < 1 or np.asarray(library.row_params).shape != (library.ntpl, library.nchan, library.npar) or len(library.row_text) != library.npar:
            raise ValueError(disagree)
        for texts in library.row_text:
            if texts is not None and np.asarray(texts).shape != (library.ntpl, library.nchan):
                raise ValueError(disagree)
    elif library.row_text is not None:
        raise ValueError('%s: the texts of the rows of a library that has no parameters for every row' % name)


def check_sizes(library, name='library'):
    """Whether the sizes of a library agree with each other."""
    if library.nchan < 1 or library.ntpl < 1 or library.npar < 0:
        raise ValueError('%s: a library needs channels, templates and no negative number of parameters' % name)
    x = np.asarray(library.x)
    values = np.asarray(library.values)
    params = np.asarray(library.params)
    if x.shape != (library.nchan,) or values.shape != (library.ntpl, library.nchan) or params.shape != (library.ntpl, library.npar):
        raise ValueError('%s: the sizes of the library do not agree with each other' % name)
    check_rows(library, name)
    if len(library.param_text) != library.ntpl or any(len(row) != library.npar for row in library.param_text):
        raise ValueError('%s: param_text is not one text per parameter of every template' % name)
    if len(library.par_name) != library.npar or len(library.npar_values) != library.npar:
        raise ValueError('%s: par_name and npar_values are not one per parameter' % name)


def row_parameters(library):
    """For every parameter of a library that has its parameters for every row:
    whether it is not the same on every row of a template. False for all of
    them in any other library. These are the parameters the FITS and the HDF5
    format keep in ROWS (docs/library_format.md); every row has the others
    from PARAMS."""
    varies = [False] * library.npar
    if not library.has_rows():
        return varies
    for n in range(library.npar):
        if library.text_on_rows(n):
            texts = library.row_text[n]
            varies[n] = bool(np.any(texts != texts[:, :1]))
        else:
            column = library.row_params[:, :, n]
            varies[n] = bool(np.any((column != column[:, :1]) & ~(np.isnan(column) & np.isnan(column[:, :1]))))
    return varies


def numbers_of_texts(words):
    """What michi2 v05 makes of each text of `words` (the number it starts with, 0 as a rule), as an array: a text
    seen once is read once, for a library has few different ones."""
    seen = {}
    for word in words:
        if word not in seen:
            seen[word] = number(word)
    return np.array([seen[word] for word in words], dtype=float)


def check_parameter_names(library, name='library'):
    """Whether every parameter has a name of its own: the FITS and the HDF5
    formats tell parameters apart by name."""
    seen = {}
    for n, given in enumerate(library.par_name):
        if not given:
            raise ValueError('%s: parameter %d has no name: the FITS and the HDF5 formats tell parameters apart by name' % (name, n + 1))
        if given in seen:
            raise ValueError('%s: parameter %d is called %s, like parameter %d: the FITS and the HDF5 formats tell parameters apart by name'
                             % (name, n + 1, given, seen[given] + 1))
        seen[given] = n


# ---- numbers as michi2 v05 takes them

_NUMBER = re.compile(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[+-]?(?:nan|inf(?:inity)?)', re.IGNORECASE)
_PREFIX = re.compile(r'\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?')
_INTEGER = re.compile(r'\s*[+-]?\d+')


def is_number(token):
    """Whether a token is a number through and through."""
    return _NUMBER.fullmatch(token) is not None


def number(token):
    """What michi2 v05 makes of a token: the number it starts with, 0 if it does not start with one."""
    if _NUMBER.fullmatch(token):
        return float(token)
    found = _PREFIX.match(token)
    return float(found.group()) if found else 0.0


def integer(text):
    """The integer a text starts with; ValueError when it does not start with one."""
    found = _INTEGER.match(text)
    if found is None:
        raise ValueError('not an integer: "%s"' % text)
    return int(found.group())


# ---- the header

def header_pairs(lines):
    """The "KEY = value" pairs of header lines, as michi2 v05 reads them: in
    every piece between two '#'."""
    pairs = {}
    for line in lines:
        for piece in line.split('#'):
            if '=' in piece:
                key, value = piece.split('=', 1)
                key = key.strip(' \t\r\n')
                if key:
                    pairs[key] = value.strip(' \t\r\n')
    return pairs


_KEYS = ('CVAR', 'CPAR', 'NPAR', 'NVAR', 'TPAR', 'TVAR')


def _placed_words(line):
    """The words of a line, with the place each one starts at."""
    words = []
    at, size = 0, len(line)
    while at < size:
        while at < size and line[at].isspace():
            at += 1
        start = at
        while at < size and not line[at].isspace():
            at += 1
        if at > start:
            words.append((start, line[start:at]))
    return words


def _units_under(names, units):
    """The units of the columns by where they stand under their names: a unit
    is the unit of the name it is most under, and -- when it is under none, in
    a gap -- of the name next to it; a name with no unit by it has none. A
    line of units with a word for every name is taken word by word, wherever
    the words stand."""
    out = [''] * len(names)
    if not names:
        return out
    if len(units) == len(names):
        return [word for _, word in units]
    for at, word in units:
        end = at + len(word)
        under, overlap, distance = None, 0, None  # the name it goes with, how much of it is under it (less than none: in a gap), and how far
        for c, (name_at, name) in enumerate(names):
            name_end = name_at + len(name)
            common = min(end, name_end) - max(at, name_at)
            far = name_at - at if at < name_at else at - name_end + 1
            # under a name: the one it is most under; under none: the one that comes nearest, then the nearest
            most = common > 0 and common > overlap
            nearest = overlap <= 0 and (common > overlap or (common == overlap and (distance is None or far < distance)))
            if under is None or most or nearest:
                under, overlap, distance = c, common, far
        if not out[under]:
            out[under] = word
    return out


def column_words(lines):
    """The names and the units of the columns as the ASCII format has them:
    the words of the last two header lines that have any. None when there are
    not two such lines.

    A unit is the unit of the name it stands under (a library has lines of
    units with nothing under the names that have none); a line of units with
    a word for every name is taken word by word.

    In the libraries of michi2 v05 the last line of the header but one names
    the columns and the last gives their units. A library without a line of
    units ends with the line that names them, after a line that says a key of
    the header ("CPAR16 = 18"): then the names are in the last line, and there
    are no units.
    """
    word_lines = [_placed_words(line) for line in lines if line.split()]
    if len(word_lines) < 2:
        return None
    names = [word for _, word in word_lines[-2]]
    units = _units_under(word_lines[-2], word_lines[-1])
    before = names
    if len(before) >= 2 and before[1] == '=' and len(before[0]) > 2 and before[0][:4] in _KEYS:
        names, units = [word for _, word in word_lines[-1]], []
    return names, units


def plain_unit(unit):
    """A unit as the ASCII format has it, made plain for the other formats:
    the brackets off ("[um]" is "um"), and "---", which says there is none, ''."""
    if unit == '---':
        return ''
    if len(unit) > 2 and unit.startswith('[') and unit.endswith(']'):
        return unit[1:-1]
    return unit


def ascii_layout(pairs, name='library'):
    """What the pairs of an ASCII header say about the shape of the library:
    the keys NVAR1, NVAR2, CVAR1, CVAR2, NPAR, CPARn, NPARn and TPARn."""
    def need(key):
        if key not in pairs:
            raise ValueError('%s: the header has no %s' % (name, key))
        try:
            return integer(pairs[key])
        except ValueError as error:
            raise ValueError('%s: %s is %s' % (name, key, error)) from None

    def count(key, fallback):
        return integer(pairs[key]) if key in pairs else fallback

    layout = {'nchan': need('NVAR1'), 'ntpl': need('NVAR2'), 'cvar1': count('CVAR1', 1), 'cvar2': count('CVAR2', 2), 'npar': count('NPAR', 0)}
    if layout['nchan'] < 1 or layout['ntpl'] < 1:
        raise ValueError('%s: NVAR1 and NVAR2 must be positive' % name)
    if layout['npar'] < 0 or layout['npar'] > 1000:
        raise ValueError('%s: NPAR is out of range' % name)
    layout['cpar'] = [need('CPAR%d' % (n + 1)) for n in range(layout['npar'])]
    layout['npar_values'] = [count('NPAR%d' % (n + 1), 1) for n in range(layout['npar'])]
    layout['par_name'] = [pairs.get('TPAR%d' % (n + 1), 'PAR%d' % (n + 1)) for n in range(layout['npar'])]
    return layout


def give_columns(library, names, units):
    """The names and the units of the columns as the ASCII format works them
    out from the header of a library. A library without header lines (one in
    the FITS or the HDF5 format that never was ASCII) takes the `names` and
    the `units` given, which are those of the keywords of its file."""
    words = column_words(library.header_lines)
    if words is None:
        library.column_name, library.column_unit = list(names), [plain_unit(unit) for unit in units]
    else:
        library.column_name, library.column_unit = words
    library.header = header_pairs(library.header_lines)


def columns_of(library):
    """The names and the units of the columns of a library: of the channel, of
    the values, of every parameter. Those of its header when it has them,
    else the names of the parameters and the column names it was given, and
    "x" and "y" for the first two when it has none of those either."""
    words = column_words(library.header_lines)
    given_names, given_units = words if words is not None else (library.column_name, library.column_unit)
    names, units = [''] * (2 + library.npar), [''] * (2 + library.npar)
    for col in range(len(names)):
        if col < len(given_names):
            names[col] = given_names[col]
        if col < len(given_units):
            units[col] = given_units[col]
    names[0] = names[0] or 'x'
    names[1] = names[1] or 'y'
    for n in range(library.npar):
        col = n + 2
        if units[col] == '---':
            units[col] = ''
        if not units[col] and library.par_unit[n] != '---':
            units[col] = library.par_unit[n]
        names[col] = names[col] or library.par_name[n] or 'PAR%d' % (n + 1)
    return names, units


def header_problems(library):
    """What the header lines of a library say that is not so: the shape and
    the parameters they describe against those the library has. Empty when the
    library has no header lines or they agree."""
    if not library.header_lines:
        return []
    try:
        layout = ascii_layout(header_pairs(library.header_lines), 'its header')
    except ValueError as error:
        return [str(error).removeprefix('its header: ')]
    problems = []

    def says(wrong, what):
        if wrong:
            problems.append(what)
    says(layout['nchan'] != library.nchan, 'NVAR1 = %d for %d channels' % (layout['nchan'], library.nchan))
    says(layout['ntpl'] != library.ntpl, 'NVAR2 = %d for %d templates' % (layout['ntpl'], library.ntpl))
    says(layout['npar'] != library.npar, 'NPAR = %d for %d parameters' % (layout['npar'], library.npar))
    says(layout['cvar1'] != 1 or layout['cvar2'] != 2, 'that the channels and the values are in columns other than the first two')
    for n in range(min(layout['npar'], library.npar)):
        says(layout['cpar'][n] != n + 3, 'CPAR%d = %d for a parameter in column %d' % (n + 1, layout['cpar'][n], n + 3))
        says(layout['npar_values'][n] != library.npar_values[n], 'NPAR%d = %d for a parameter with %d values' % (n + 1, layout['npar_values'][n], library.npar_values[n]))
        says(layout['par_name'][n] != library.par_name[n], 'TPAR%d = %s for a parameter called %s' % (n + 1, layout['par_name'][n], library.par_name[n]))
    return problems


def first_above_float32(library):
    """The first number of the channels or of the values of the templates
    that is above what float32 holds (3.4e38 in magnitude). 0 when there is
    none. What is below 1.2e-38 becomes 0 in float32, which the compact
    format allows: float32 keeps no precision there, and nothing is lost that
    a fit can see."""
    for numbers in (np.asarray(library.x).ravel(), np.asarray(library.values).ravel()):
        finite = numbers[np.isfinite(numbers)]
        above = finite[np.abs(finite) > 3.4028235e38]
        if above.size:
            return float(above[0])
    return 0.0
