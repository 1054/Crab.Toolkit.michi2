"""A library in the HDF5 format (the layout is in docs/library_format.md),
read and written with h5py."""

import os

import numpy as np

from ._library import (
    Library,
    check_parameter_names,
    check_sizes,
    columns_of,
    first_above_float32,
    give_columns,
    number,
    numbers_of_texts,
    plain_unit,
    row_parameters,
)

try:
    import h5py
except ImportError:  # the format is an option
    h5py = None

HAVE_HDF5 = h5py is not None
FORMAT = 'MICHI2-LIB'
VERSION = 1  # without /rows
VERSION_WITH_ROWS = 2  # with /rows: the parameters that are not the same on every row of a template


def _text(value):
    if isinstance(value, (bytes, np.bytes_)):
        return bytes(value).decode('utf-8', errors='replace')
    return str(value)


def read_hdf5(path):
    """Read a library from an HDF5 file."""
    if h5py is None:
        raise RuntimeError('h5py is not installed: it is needed for the HDF5 format')
    library = Library()
    library.path = str(path)
    with h5py.File(path, 'r') as file:
        if _text(file.attrs.get('michifmt', '')) != FORMAT:
            raise ValueError('%s: not a library of michi2: michifmt is %s' % (path, 'not there' if 'michifmt' not in file.attrs else repr(_text(file.attrs['michifmt']))))
        version = int(file.attrs.get('michiver', 0))
        if version not in (VERSION, VERSION_WITH_ROWS):
            raise ValueError('%s: written in version %d of the format; this reads versions %d and %d' % (path, version, VERSION, VERSION_WITH_ROWS))
        try:
            library.ntpl, library.nchan, library.npar = int(file.attrs['ntpl']), int(file.attrs['nchan']), int(file.attrs['npar'])
        except KeyError as error:
            raise ValueError('%s: the file has no attribute %s' % (path, error)) from None
        if library.nchan < 1 or library.ntpl < 1 or library.npar < 0:
            raise ValueError('%s: ntpl and nchan must be positive, and npar not negative' % path)
        keywords = [_text(file.attrs.get(key, '')) for key in ('channame', 'chanunit', 'valname', 'valunit')]

        # how many parameters are not the same on every row of a template (version 2): they are in /rows
        nrowpar = int(file.attrs.get('nrowpar', 0))
        if nrowpar < 0 or nrowpar > library.npar:
            raise ValueError('%s: the attribute nrowpar is %d for npar %d' % (path, nrowpar, library.npar))
        if (version == VERSION_WITH_ROWS) != (nrowpar > 0):
            raise ValueError('%s: version %d of the format has the parameters that are not the same on every row of a template (nrowpar above 0), and version %d '
                             'has none; this file says version %d and nrowpar %d' % (path, VERSION_WITH_ROWS, VERSION, version, nrowpar))

        # only what this version of the format knows: anything else would be
        # lost in a conversion
        wanted = {'channels', 'templates', 'header'} | ({'params'} if library.npar > 0 else set()) | ({'rows'} if nrowpar > 0 else set())
        unknown = sorted(set(file.keys()) - wanted)
        if unknown:
            raise ValueError('%s: has %s in it, which this version does not know: a conversion would lose it' % (path, unknown[0]))

        library.npar_values = [1] * library.npar
        x = np.asarray(file['channels'][...], dtype=float)
        if x.shape != (library.nchan,):
            raise ValueError('%s: /channels does not have the shape the attributes of the file say' % path)
        library.x = x.copy()

        library.params = np.zeros((library.ntpl, library.npar))
        library.param_text = [[''] * library.npar for _ in range(library.ntpl)]
        library.par_name = [''] * library.npar
        library.par_unit = [''] * library.npar
        if library.npar > 0:
            data = file['params']
            dtype = data.dtype
            if dtype.names is None or len(dtype.names) != library.npar or data.shape != (library.ntpl,):
                raise ValueError('%s: /params is not a table with one member per parameter and a row per template' % path)
            for n, name in enumerate(dtype.names):
                library.par_name[n] = name or 'PAR%d' % (n + 1)
                kind = dtype[name].kind
                if kind == 'S':
                    # the text as it is; what michi2 v05 makes of it is in params
                    for t, word in enumerate(data[name]):
                        library.param_text[t][n] = bytes(word).rstrip(b'\x00').decode('utf-8', errors='replace')
                        library.params[t, n] = number(library.param_text[t][n])
                elif kind in 'fiu':
                    library.params[:, n] = np.asarray(data[name], dtype=float)
                else:
                    raise ValueError('%s: the parameter %s is a text of varying length or neither a number nor a text; the format has texts of a '
                                     'fixed length' % (path, name))
            library.par_unit = [_text(unit) for unit in file.attrs.get('par_units', [])]
            if len(library.par_unit) != library.npar:
                raise ValueError('%s: the attribute par_units does not have a unit per parameter' % path)
            library.npar_values = [int(count) for count in file.attrs.get('npar_values', [])]
            if len(library.npar_values) != library.npar:
                raise ValueError('%s: the attribute npar_values does not have a number per parameter' % path)

        # /rows (version 2): a table with a member per parameter that is not the same on every row of a template, an
        # element a channel of a template; every row has the other parameters from /params
        if nrowpar > 0:
            data = file['rows']
            if data.dtype.names is None or len(data.dtype.names) != nrowpar or data.shape != (library.ntpl, library.nchan):
                raise ValueError('%s: /rows is not a table with a member per row parameter (nrowpar %d) and an element per channel of a template' % (path, nrowpar))
            library.row_params = np.repeat(library.params, library.nchan, axis=0).reshape(library.ntpl, library.nchan, library.npar)
            library.row_text = [None] * library.npar
            for name in data.dtype.names:
                if name not in library.par_name:
                    raise ValueError('%s: /rows has the parameter %s, which is not one of /params' % (path, name))
                n = library.par_name.index(name)
                kind = data[name].dtype.kind
                if kind == 'S':
                    # the text as it is; what michi2 v05 makes of it is in row_params
                    words = np.array([bytes(word).rstrip(b'\x00').decode('utf-8', errors='replace') for word in data[name].ravel()], dtype=object)
                    words = words.reshape(library.ntpl, library.nchan)
                    library.row_text[n] = words
                    library.row_params[:, :, n] = numbers_of_texts(words.ravel()).reshape(library.ntpl, library.nchan)
                elif kind in 'fiu':
                    library.row_params[:, :, n] = np.asarray(data[name], dtype=float)
                else:
                    raise ValueError('%s: the parameter %s of /rows is a text of varying length or neither a number nor a text; the format has texts of a '
                                     'fixed length' % (path, name))

        values = np.asarray(file['templates'][...], dtype=float)
        if values.shape != (library.ntpl, library.nchan):
            raise ValueError('%s: /templates does not have the shape the attributes of the file say' % path)
        library.values = values.copy()

        if 'header' in file:
            library.header_lines = [bytes(line).rstrip(b'\x00').decode('utf-8', errors='replace') for line in file['header'][...]]

    give_columns(library, list(keywords[:2]) + library.par_name, list(keywords[2:]) + library.par_unit)
    library.finish(str(path))
    return library


def write_hdf5(library, path, precision='float64'):
    """Write the library to an HDF5 file: every number to the last bit with
    float64, within 6e-8 of every value and half the room with float32. An
    existing file is replaced."""
    if h5py is None:
        raise RuntimeError('h5py is not installed: it is needed for the HDF5 format')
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
    # the parameters that are not the same on every row of a template go in /rows, and make the file version 2 of the format
    on_rows = row_parameters(library)
    nrowpar = sum(on_rows)
    try:
        with h5py.File(path, 'w') as file:
            file.attrs['michifmt'] = FORMAT
            file.attrs['michiver'] = np.int64(VERSION_WITH_ROWS if nrowpar else VERSION)
            if nrowpar:
                file.attrs['nrowpar'] = np.int64(nrowpar)
            file.attrs['ntpl'] = np.int64(library.ntpl)
            file.attrs['nchan'] = np.int64(library.nchan)
            file.attrs['npar'] = np.int64(library.npar)
            file.attrs['prec'] = precision
            file.attrs['channame'], file.attrs['chanunit'] = names[0], units[0]
            file.attrs['valname'], file.attrs['valunit'] = names[1], units[1]
            file.attrs['creator'] = 'michi2'
            if library.npar > 0:
                file.attrs['npar_values'] = np.array(library.npar_values, dtype=np.int64)
                file.attrs['par_units'] = np.array(library.par_unit, dtype=h5py.string_dtype(encoding='utf-8'))
            file.create_dataset('channels', data=np.asarray(library.x, dtype='<f8'))
            if library.npar > 0:
                widths = [0] * library.npar
                for n in range(library.npar):
                    texts = [library.word(t, 0, n) for t in range(library.ntpl)]  # of the first row of every template
                    if any(texts):
                        widths[n] = max(len(text.encode('utf-8')) for text in texts) or 1
                dtype = np.dtype([(library.par_name[n], 'S%d' % widths[n] if widths[n] else '<f8') for n in range(library.npar)])
                rows = np.zeros(library.ntpl, dtype=dtype)
                for n in range(library.npar):
                    if widths[n]:
                        rows[library.par_name[n]] = np.array([library.param_text[t][n].encode('utf-8') for t in range(library.ntpl)], dtype='S%d' % widths[n])
                    else:
                        rows[library.par_name[n]] = np.asarray(library.params[:, n], dtype=float)
                file.create_dataset('params', data=rows)
            # /rows: the parameters that are not the same on every row of a template, on every channel of every template
            if nrowpar:
                on = [n for n in range(library.npar) if on_rows[n]]
                widths = [max(len(library.word(t, i, n).encode('utf-8')) for t in range(library.ntpl) for i in range(library.nchan)) or 1 if library.text_on_rows(n) else 0
                          for n in on]
                dtype = np.dtype([(library.par_name[n], 'S%d' % width if width else '<f8') for n, width in zip(on, widths)])
                rows = np.zeros((library.ntpl, library.nchan), dtype=dtype)
                for n, width in zip(on, widths):
                    if width:
                        rows[library.par_name[n]] = np.array([library.word(t, i, n).encode('utf-8') for t in range(library.ntpl) for i in range(library.nchan)],
                                                             dtype='S%d' % width).reshape(library.ntpl, library.nchan)
                    else:
                        rows[library.par_name[n]] = np.asarray(library.row_params[:, :, n], dtype=float)
                file.create_dataset('rows', data=rows)
            file.create_dataset('templates', data=np.asarray(library.values, dtype='<f8' if precision == 'float64' else '<f4'))
            if library.header_lines:
                encoded = [line.encode('utf-8') for line in library.header_lines]
                width = max(len(line) for line in encoded)
                file.create_dataset('header', data=np.array(encoded, dtype='S%d' % width))
    except BaseException:
        if os.path.exists(path):
            os.remove(path)
        raise
