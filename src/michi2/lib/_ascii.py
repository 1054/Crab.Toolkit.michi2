"""The ASCII format of a library: how michi2 v05 has it, read as michi2 v05
reads it, and written so that michi2 v05 can read it back."""

import math
import os
import re

import numpy as np

from ._library import (
    Library,
    ascii_layout,
    check_sizes,
    column_words,
    columns_of,
    header_pairs,
    header_problems,
    is_number,
    number,
    plain_unit,
)

BLANKS = ' \t\r\n'


def read_ascii(stream, name):
    """Read a library from the lines of a file in the ASCII format."""
    library = Library()
    library.path = name

    # ---- the header: the leading '#' lines, kept as they are
    line = None
    for raw in stream:
        line = raw.rstrip('\n')
        if line and line[0] != '#':
            break
        if line:
            library.header_lines.append(line[1:].strip(BLANKS))
    else:
        line = None
    layout = ascii_layout(header_pairs(library.header_lines), name)
    library.nchan, library.ntpl, library.npar = layout['nchan'], layout['ntpl'], layout['npar']
    library.par_name, library.npar_values = layout['par_name'], layout['npar_values']
    cvar1, cvar2, cpar = layout['cvar1'], layout['cvar2'], layout['cpar']
    columns = max([cvar1, cvar2] + cpar)

    # ---- the data: NVAR2 blocks of NVAR1 rows
    rows = []
    first = (line or '').strip(BLANKS)
    if first:
        rows.append(first)
    wanted = library.ntpl * library.nchan
    for raw in stream:
        if len(rows) >= wanted:
            break
        text = raw.strip(BLANKS)
        if not text or text[0] == '#':
            continue
        rows.append(text)
    if len(rows) < wanted:
        raise ValueError('%s: expected %d data rows (NVAR2 * NVAR1), found %d' % (name, wanted, len(rows)))

    # every number of the file at once when they all are numbers (which is
    # what a library of v05 is, bar the parameters that are text); else token
    # by token
    table, tokens = None, None
    text = '\n'.join(rows)
    words = re.findall(r'\S+', text)
    if words:
        try:
            flat = np.fromstring(text, dtype=float, sep=' ')  # stops where the text is not all numbers
        except ValueError:
            flat = np.zeros(0)
        if flat.size == len(words) and flat.size % len(rows) == 0 and flat.size // len(rows) >= columns:
            table = flat.reshape(len(rows), flat.size // len(rows))[:, :columns]
    if table is None:
        tokens = [row.split() + [''] * columns for row in rows]
        table = np.array([[number(token[col - 1]) for col in range(1, columns + 1)] for token in tokens], dtype=float).reshape(len(rows), columns)
        cells = [[token[col - 1] for col in cpar] for token in tokens[::library.nchan]]
    else:
        table = table[:, :columns]
        cells = [[_token_of(rows[t * library.nchan], col) for col in cpar] for t in range(library.ntpl)]
    library.x = table[:library.nchan, cvar1 - 1].copy()
    library.values = table[:, cvar2 - 1].reshape(library.ntpl, library.nchan).copy()

    # ---- the parameters: a number as michi2 v05 takes it (0 for a text), and
    # the text itself when the parameter is not numbers throughout
    library.params = np.array([[number(cell) for cell in row] for row in cells], dtype=float).reshape(library.ntpl, library.npar)
    library.param_text = [[''] * library.npar for _ in range(library.ntpl)]
    for n in range(library.npar):
        if any(not is_number(row[n]) for row in cells):
            for t in range(library.ntpl):
                library.param_text[t][n] = cells[t][n]

    # ---- the parameters that are not the same on every row of a template are kept for every row. Their numbers are
    # those of the table; the texts of a text parameter -- which its numbers do not tell apart (0, as a rule) -- are
    # looked at token by token.
    rows_of = table.reshape(library.ntpl, library.nchan, columns)
    varying = [False] * library.npar
    for n, col in enumerate(cpar):
        column = rows_of[:, :, col - 1]
        varying[n] = not bool(np.all((column == column[:, :1]) | (np.isnan(column) & np.isnan(column[:, :1]))))
    for n in range(library.npar):
        if not varying[n] and tokens is not None and any(library.param_text[t][n] for t in range(library.ntpl)):
            words_of = [tokens[r][cpar[n] - 1] for r in range(wanted)]
            varying[n] = any(words_of[r] != words_of[(r // library.nchan) * library.nchan] for r in range(wanted))
    if any(varying):
        library.row_params = np.empty((library.ntpl, library.nchan, library.npar))
        library.row_text = [None] * library.npar
        for n in range(library.npar):
            if varying[n]:
                library.row_params[:, :, n] = rows_of[:, :, cpar[n] - 1]
            else:  # the same on every row of a template: what the first row has
                library.row_params[:, :, n] = library.params[:, n][:, None]
            if varying[n] and tokens is not None:
                words_of = [tokens[r][cpar[n] - 1] for r in range(wanted)]
                if any(not is_number(word) for word in words_of):  # a text when any row of it is not a number
                    library.row_text[n] = np.array(words_of, dtype=object).reshape(library.ntpl, library.nchan)

    # ---- column names and units: the last two lines of the header that have words
    words = column_words(library.header_lines)
    if words is not None:
        library.column_name, library.column_unit = words
    library.par_unit = []
    for n in range(library.npar):
        at = cpar[n] - 1
        library.par_unit.append(plain_unit(library.column_unit[at]) if 0 <= at < len(library.column_unit) else '')
    library.finish(name)
    return library


def _token_of(row, column):
    """The `column`-th word of a row of text, '' when it has not that many."""
    tokens = row.split()
    return tokens[column - 1] if 0 < column <= len(tokens) else ''


# ---- writing

def _format_of(numbers):
    """How a column of numbers is written: whole numbers as they are
    (101001000, not 1.010010e+08); any other column with as few digits as
    give every number of it back to the last bit -- 7 significant digits as a
    rule, which is what the libraries of michi2 v05 have; more for a column
    that needs them. Returns (digits, -1 for whole numbers; width)."""
    numbers = np.asarray(numbers, dtype=float).ravel()
    if numbers.size and np.all(np.isfinite(numbers)) and np.all(np.abs(numbers) < 9.007199254740992e15) and np.all(numbers == np.floor(numbers)):
        width = max(len('%.0f' % value) for value in numbers)
        return -1, width + 2
    for digits in (6, 9, 15, 16):
        texts = ['%.*e' % (digits, value) for value in numbers]
        same = all(float(text) == value or (math.isnan(float(text)) and math.isnan(value)) for text, value in zip(texts, numbers))
        if same:
            return digits, (max(len(text) for text in texts) if texts else digits + 6) + 2
    return 16, 24


def _made_header(library):
    """The header of an ASCII library that says what this library is: for a
    library that has no header of its own."""
    names, units = columns_of(library)
    for name in names:
        if not name or re.search(r'[ \t#=]', name):
            raise ValueError('a column of the library is called "%s": the name of a column has blanks, a "#", an "=" or nothing in it' % name)
    for unit in units:
        if re.search(r'[ \t#=[]]', unit):
            raise ValueError('a column of the library has the unit "%s": the unit of a column has blanks, brackets or nothing in it' % unit)
    lines = ['NVAR = 2',
             'TVAR1 = ' + names[0] + (' [%s]' % units[0] if units[0] else ''),
             'TVAR2 = ' + names[1] + (' [%s]' % units[1] if units[1] else ''),
             'CVAR1 = 1', 'CVAR2 = 2',
             'NVAR1 = %d' % library.nchan, 'NVAR2 = %d' % library.ntpl, 'NPAR = %d' % library.npar]
    for n in range(library.npar):
        lines += ['TPAR%d = %s' % (n + 1, library.par_name[n]), 'CPAR%d = %d' % (n + 1, n + 3), 'NPAR%d = %d' % (n + 1, library.npar_values[n])]
    lines.append('')
    # the names of the columns, and under them their units ("---" where a column has none)
    shown = [unit or '---' for unit in units]
    widths = [max(len(name), len(unit)) for name, unit in zip(names, shown)]
    lines.append((''.join(name.ljust(width) + '  ' for name, width in zip(names, widths))).rstrip())
    lines.append((''.join(unit.ljust(width) + '  ' for unit, width in zip(shown, widths))).rstrip())
    return lines


def write_ascii(library, path, name):
    """Write the library in the ASCII format of michi2 v05 to a new file. An
    existing file is replaced; when the library cannot be written as it is,
    no file is left."""
    check_sizes(library, name)
    stream = None
    try:
        stream = open(path, 'w', encoding='utf-8', errors='surrogateescape', newline='')
        _write(library, stream, name)
    except BaseException:
        if stream is not None:
            stream.close()
        if os.path.exists(path):
            os.remove(path)
        raise
    stream.close()


def _write(library, stream, name):
    check_sizes(library, name)
    if library.header_lines:
        problems = header_problems(library)
        if problems:
            raise ValueError('%s: its header says %s, which is not what the library is. A library is written as ASCII with its header as it is, '
                             'so the two have to agree' % (name, problems[0]))
    lines = library.header_lines or _made_header(library)

    # the numbers: a format of its own for every column, of one width in it,
    # so that the rows are of one width, which michi2 v05 relies on
    values = np.asarray(library.values, dtype=float)
    params = np.asarray(library.params, dtype=float)
    formats = [_format_of(library.x), _format_of(values)]
    # of every parameter: how its numbers are written (on every row of a library that has its parameters for every
    # row, else on every template), or None when it is a text and how wide its column is
    has_rows = library.has_rows()
    of_parameter = [None] * library.npar
    text_width = [0] * library.npar
    for n in range(library.npar):
        if library.is_text(n):
            # a row of the ASCII format is cut at blanks: every text is looked at, on every row that has its own
            for t in range(library.ntpl):
                for i in (range(library.nchan) if library.text_on_rows(n) else (0,)):
                    word = library.word(t, i, n)
                    if word and re.search(r'[ \t#]', word):
                        raise ValueError('%s: parameter %d of template %d%s is the text "%s", with a blank or a "#" in it: the ASCII format cannot hold that'
                                         % (name, n + 1, t, ' on row %d' % i if i else '', word))
                    text_width[n] = max(text_width[n], len(word) + 2)
        else:
            of_parameter[n] = _format_of(library.row_params[:, :, n] if has_rows else params[:, n])

    def cells(numbers, how):
        digits, width = how
        return [('%.0f' % value).rjust(width) if digits < 0 else ('%.*e' % (digits, value)).rjust(width) for value in np.asarray(numbers, dtype=float).ravel()]

    channels = cells(library.x, formats[0])
    body = cells(values, formats[1])
    columns = [None if of_parameter[n] is None else cells(library.row_params[:, :, n] if has_rows else params[:, n], of_parameter[n])
               for n in range(library.npar)]

    for line in lines:
        stream.write('# ' + line + '\n')  # a '#' and a blank: michi2 v05 reads no header line that has not the blank
    nchan = library.nchan
    row = -1
    for t in range(library.ntpl):
        for i in range(nchan):
            row += 1
            at = row if has_rows else t  # a number of every row, or of every template
            tail = ''.join((' ' + library.word(t, i, n)).ljust(text_width[n]) if text_width[n] else columns[n][at] for n in range(library.npar))
            stream.write(channels[i] + body[row] + tail + '\n')
