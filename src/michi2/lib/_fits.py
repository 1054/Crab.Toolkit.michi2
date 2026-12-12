"""A library in the FITS format (the layout is in docs/library_format.md),
read and written with astropy."""

import os

import numpy as np
from astropy.io import fits

from ._library import (
    Library,
    check_sizes,
    check_parameter_names,
    columns_of,
    first_above_float32,
    give_columns,
    number,
    numbers_of_texts,
    plain_unit,
    row_parameters,
)

FORMAT = 'MICHI2-LIB'
VERSION = 1  # without ROWS
VERSION_WITH_ROWS = 2  # with ROWS: the parameters that are not the same on every row of a template
EXTENSIONS = ('CHANNELS', 'PARAMS', 'ROWS', 'TEMPLATES', 'HEADER')


def _text(value):
    """A string of a FITS file as text, whatever astropy gives it as."""
    if isinstance(value, (bytes, np.bytes_)):
        return bytes(value).decode('utf-8', errors='replace')
    return str(value)


def _string(value):
    """A string column of a FITS file: the strings, without trailing blanks."""
    return [_text(word).rstrip(' ') for word in np.asarray(value).tolist()]


def read_fits(path):
    """Read a library from a FITS file."""
    library = Library()
    library.path = str(path)
    with fits.open(path) as hdu:
        primary = hdu[0].header
        if primary.get('MICHIFMT') != FORMAT:
            raise ValueError('%s: not a library of michi2: MICHIFMT is %s' % (path, 'not there' if 'MICHIFMT' not in primary else repr(primary['MICHIFMT'])))
        if 'MICHIVER' not in primary or int(primary['MICHIVER']) not in (VERSION, VERSION_WITH_ROWS):
            raise ValueError('%s: written in version %s of the format; this reads versions %d and %d' % (path, primary.get('MICHIVER', 'none'), VERSION, VERSION_WITH_ROWS))
        version = int(primary['MICHIVER'])
        try:
            library.ntpl, library.nchan, library.npar = int(primary['NTPL']), int(primary['NCHAN']), int(primary['NPAR'])
        except KeyError as error:
            raise ValueError('%s: the primary header has no %s' % (path, error)) from None
        if library.nchan < 1 or library.ntpl < 1 or library.npar < 0:
            raise ValueError('%s: NTPL and NCHAN must be positive, and NPAR not negative' % path)
        keywords = [primary.get(key, '') for key in ('CHANNAME', 'CHANUNIT', 'VALNAME', 'VALUNIT')]

        # how many parameters are not the same on every row of a template (version 2): they are in ROWS
        nrowpar = int(primary.get('NROWPAR', 0))
        if nrowpar < 0 or nrowpar > library.npar:
            raise ValueError('%s: NROWPAR is %d for %d parameters' % (path, nrowpar, library.npar))
        if (version == VERSION_WITH_ROWS) != (nrowpar > 0):
            raise ValueError('%s: version %d of the format has the parameters that are not the same on every row of a template (NROWPAR above 0), and version %d '
                             'has none; this file says version %d and NROWPAR %d' % (path, VERSION_WITH_ROWS, VERSION, version, nrowpar))

        # only the extensions this version knows, in their order: another one
        # would be lost in a conversion
        wanted = ['CHANNELS'] + (['PARAMS'] if library.npar > 0 else []) + (['ROWS'] if nrowpar > 0 else []) + ['TEMPLATES']
        names = [element.name for element in hdu[1:]]
        if names != wanted and names != wanted + ['HEADER']:
            raise ValueError('%s: the extensions are %s, where the format has %s and at most HEADER: this version does not know the rest, and a '
                             'conversion would lose it' % (path, names, wanted))
        library.npar_values = [int(primary.get('NPAR%d' % (n + 1), 1)) for n in range(library.npar)]

        x = np.asarray(hdu['CHANNELS'].data, dtype=float)
        if x.shape != (library.nchan,):
            raise ValueError('%s: CHANNELS is not an image of %d pixels' % (path, library.nchan))
        library.x = x.copy()

        library.par_name = [''] * library.npar
        library.par_unit = [''] * library.npar
        library.params = np.zeros((library.ntpl, library.npar))
        library.param_text = [[''] * library.npar for _ in range(library.ntpl)]
        if library.npar > 0:
            table = hdu['PARAMS'].data
            header = hdu['PARAMS'].header
            if len(table) != library.ntpl or len(table.columns) != library.npar:
                raise ValueError('%s: PARAMS has %d rows and %d columns, for %d templates and %d parameters'
                                 % (path, len(table), len(table.columns), library.ntpl, library.npar))
            for n in range(library.npar):
                library.par_name[n] = _text(header.get('TTYPE%d' % (n + 1), '')) or 'PAR%d' % (n + 1)
                library.par_unit[n] = _text(header.get('TUNIT%d' % (n + 1), ''))
                column = table[library.par_name[n]]
                if np.asarray(column).dtype.kind in 'SU':
                    # a parameter that is text: what michi2 v05 makes of it is in params, 0 as a rule
                    texts = _string(column)
                    for t, word in enumerate(texts):
                        library.param_text[t][n] = word
                        library.params[t, n] = number(word)
                else:
                    library.params[:, n] = np.asarray(column, dtype=float)

        # ROWS (version 2): a row a channel of a template, template after template, and a column per parameter that is
        # not the same on every row of a template; every row has the other parameters from PARAMS
        if nrowpar > 0:
            table = hdu['ROWS'].data
            if len(table) != library.ntpl * library.nchan or len(table.columns) != nrowpar:
                raise ValueError('%s: ROWS has %d rows and %d columns, for %d rows (NTPL * NCHAN) and NROWPAR %d'
                                 % (path, len(table), len(table.columns), library.ntpl * library.nchan, nrowpar))
            library.row_params = np.repeat(library.params, library.nchan, axis=0).reshape(library.ntpl, library.nchan, library.npar)
            library.row_text = [None] * library.npar
            shape = (library.ntpl, library.nchan)
            for name in table.columns.names:
                if name not in library.par_name:
                    raise ValueError('%s: ROWS has the column %s, which is not a parameter of PARAMS' % (path, name))
                n = library.par_name.index(name)
                kind = table[name].dtype.kind
                if kind in 'SU':
                    words = np.array([_text(word).rstrip(' ') for word in table[name].tolist()], dtype=object).reshape(shape)
                    library.row_text[n] = words
                    library.row_params[:, :, n] = numbers_of_texts(words.ravel()).reshape(shape)
                elif kind in 'fiu':
                    library.row_params[:, :, n] = np.asarray(table[name], dtype=float).reshape(shape)
                else:
                    raise ValueError('%s: the column %s of ROWS is neither a number nor a text' % (path, name))

        values = np.asarray(hdu['TEMPLATES'].data, dtype=float)
        if values.shape != (library.ntpl, library.nchan):
            raise ValueError('%s: TEMPLATES is not an image of %d pixels by %d' % (path, library.nchan, library.ntpl))
        library.values = values.copy()

        if 'HEADER' in hdu:
            library.header_lines = _string(hdu['HEADER'].data[hdu['HEADER'].data.columns.names[0]])

    give_columns(library, list(keywords[:2]) + library.par_name, list(keywords[2:]) + library.par_unit)
    library.finish(str(path))
    return library


def write_fits(library, path, precision='float64'):
    """Write the library to a FITS file: every number to the last bit with
    float64, within 6e-8 of every value and half the room with float32. An
    existing file is replaced."""
    check_sizes(library, str(path))
    if precision not in ('float64', 'float32'):
        raise ValueError('precision is float64 or float32, not %r' % precision)
    check_parameter_names(library, str(path))
    if precision == 'float32':
        above = first_above_float32(library)
        if above != 0.0:
            raise ValueError('%s: the library has the number %.6g, above what float32 holds (3.4e38 in magnitude)' % (path, above))
    names, units = columns_of(library)
    units = [plain_unit(unit) for unit in units]

    # the parameters that are not the same on every row of a template go in ROWS, and make the file version 2 of the format
    on_rows = row_parameters(library)
    nrowpar = sum(on_rows)

    primary = fits.PrimaryHDU()
    header = primary.header
    header['MICHIFMT'] = (FORMAT, 'a library of templates for michi2')
    header['MICHIVER'] = (VERSION_WITH_ROWS if nrowpar else VERSION, 'version of the format')
    header['PREC'] = (precision, 'what TEMPLATES holds')
    header['CHANNAME'] = (names[0], 'what the coordinate of a channel is')
    header['CHANUNIT'] = (units[0], 'its unit')
    header['VALNAME'] = (names[1], 'what the value of a template is')
    header['VALUNIT'] = (units[1], 'its unit')
    header['CREATOR'] = ('michi2', 'the program that wrote this file')
    header['NTPL'] = (library.ntpl, 'number of templates')
    header['NCHAN'] = (library.nchan, 'number of channels')
    header['NPAR'] = (library.npar, 'number of parameters per template')
    for n in range(library.npar):
        header['NPAR%d' % (n + 1)] = (library.npar_values[n], 'values of parameter n; the first varies fastest')
    if nrowpar:
        header['NROWPAR'] = (nrowpar, 'parameters not the same on every row; in ROWS')

    elements = [primary, fits.ImageHDU(data=np.asarray(library.x, dtype='>f8'), name='CHANNELS')]
    if library.npar > 0:
        columns = []
        for n in range(library.npar):
            texts = [library.word(t, 0, n) for t in range(library.ntpl)]  # of the first row of every template
            if any(texts):
                width = max(len(text.encode('utf-8')) for text in texts) or 1
                array = np.array([text.encode('utf-8') for text in texts], dtype='S%d' % width)
                columns.append(fits.Column(name=library.par_name[n], format='%dA' % width, array=array, unit=library.par_unit[n] or None))
            else:
                columns.append(fits.Column(name=library.par_name[n], format='D', array=np.asarray(library.params[:, n], dtype='>f8'),
                                           unit=library.par_unit[n] or None))
        elements.append(fits.BinTableHDU.from_columns(columns, name='PARAMS'))

    # ROWS: the parameters that are not the same on every row of a template, on every row -- a channel of a template
    if nrowpar:
        columns = []
        for n in range(library.npar):
            if not on_rows[n]:
                continue
            if library.text_on_rows(n):
                words = [library.word(t, i, n) for t in range(library.ntpl) for i in range(library.nchan)]
                width = max(len(word.encode('utf-8')) for word in words) or 1
                columns.append(fits.Column(name=library.par_name[n], format='%dA' % width, array=np.array([word.encode('utf-8') for word in words], dtype='S%d' % width),
                                           unit=library.par_unit[n] or None))
            else:
                columns.append(fits.Column(name=library.par_name[n], format='D', array=np.ascontiguousarray(library.row_params[:, :, n], dtype='>f8').reshape(-1),
                                           unit=library.par_unit[n] or None))
        elements.append(fits.BinTableHDU.from_columns(columns, name='ROWS'))
    dtype = '>f8' if precision == 'float64' else '>f4'
    elements.append(fits.ImageHDU(data=np.asarray(library.values, dtype=dtype), name='TEMPLATES'))
    if library.header_lines:
        encoded = [line.encode('utf-8') for line in library.header_lines]
        width = max(len(line) for line in encoded)
        elements.append(fits.BinTableHDU.from_columns(
            [fits.Column(name='LINE', format='%dA' % width, array=np.array(encoded, dtype='S%d' % width))], name='HEADER'))
    try:
        fits.HDUList(elements).writeto(str(path), overwrite=True, output_verify='fix')
    except BaseException:
        if os.path.exists(path):
            os.remove(path)
        raise
