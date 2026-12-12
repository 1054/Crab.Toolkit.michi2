# The formats of a library

A library is a set of templates -- `ntpl` of them -- that all give a value at
the same `nchan` channels, with `npar` parameters for each template. A
library can be kept in three formats, and it is the same library in all of
them: the core reads any of them wherever it takes a library, and what one
program writes in it (the core, or Python with astropy and h5py) the others
read.

| Format | What it is for | The LVG demo library | Read by the core |
|---|---|---|---|
| ASCII | The format of michi2 v05. Every old library is in it, and michi2 v05 reads nothing else. | 23.4 MB | 0.27 s |
| FITS | The main format. Readable with astropy, CFITSIO, ds9, and any other FITS program. | 7.8 MB (33 %); 2.3 MB gzipped (10 %) | 0.03 s |
| HDF5 | The same content as FITS, readable with h5py. | 7.7 MB (33 %) | 0.02 s |

(The numbers are for float64, the lossless kind, on one machine. The LVG
demo library keeps what every line has for itself -- version 2 of the format,
below --, and that is most of its room. A library of SEDs as a rule has
nothing of the kind, and its FITS file is about a tenth of its ASCII file.)

There are two versions of the FITS and the HDF5 format. **Version 1** is
what a library gets whose parameters are the same on every row of a template,
as the libraries of SEDs are, but for one. **Version 2** is what a library
gets with a parameter that is not the same on every row of a template -- in
a library of line ladders, the optical depth and the excitation temperature
of a line, the species it is a line of --: what differs from a row to the
other is kept for every row (`ROWS`), and the file is read as the ASCII one
is. A file of version 1 is read wherever one of version 2 is; the ASCII
format has had every row's parameters from the start.

One library of SEDs has such a parameter:
`lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED`: its seventh
parameter, `flux_unattenu`, is the flux of a template at every wavelength
before the attenuation, which `michi2_make_galaxy_SED.py` of michi2 v05
reads. Its file of version 1 kept the first row's value of it alone; version
2 keeps it all, and the file is 12.6 % of the ASCII one. The other libraries
of SEDs of the repository have none.

## The ASCII format

```
# 2020-06-16 15:24:00
# NVAR  = 2 # Variable X Y
# TVAR1 = X_species
# NVAR1 = 19 # CO J=1-0 to J=16-15 and CI ...
# NVAR2 = 2576 # combination of all independent parameters
# NPAR  = 15 # Parameter 1 2 3 ...
# TPAR1 = T_{kin}
# NPAR1 = 56
# CPAR1 = 3 # column number of this PAR
...
# X_species      S_species      T_Kin     n_H_2  ...
  101001000    2.420567e+01    25    1.000e+02  ...
```

- **The header** is every line at the top of the file that starts with `#`.
  Within a line, every piece between two `#` that has an `=` is a `KEY =
  value` pair. The keys that say what the library is: `NVAR1` (the channels,
  `nchan`), `NVAR2` (the templates, `ntpl`), `NPAR` (the parameters), `TPARn`
  (the name of parameter n), `NPARn` (how many values parameter n has on the
  grid), `CPARn` (the column of parameter n), `CVAR1` and `CVAR2` (the
  columns of the channel coordinate and of the value, 1 and 2 unless said).
  The last two lines of the header with words on them name the columns and
  give their units; a unit `---` says that there is none. Anything else in
  the header is for the reader.
- **The data** is `NVAR2` blocks of `NVAR1` rows, one block a template, one
  row a channel. A row is the coordinate of the channel, the value of the
  template there, then the parameters: those of the template, the same on
  every row of it (the kinetic temperature, in a library of line ladders),
  and those of the row itself, which differ from a row to the other of one
  template (the optical depth and the excitation temperature of the line).
- **The grid of the parameters**: the first parameter varies fastest. The
  template number t holds value `(t / stride) mod NPARn` of parameter n,
  where `stride` is the product of the `NPARm` of the parameters before it.
  Six of the old libraries do not have their data in this order, and their
  header says they do; `michi2-core lib check` tells them (it makes no
  difference to a fit, which goes by the index of a template).
- **A parameter that is text** (the name of a species, say) is one that is
  not numbers throughout. What michi2 v05 makes of a text is the number it
  starts with, 0 as a rule.

When the core or Python writes a library in this format the header is
written as the library has it, a `#` and a blank before every line (michi2
v05 reads no header line without the blank). The numbers are written with as
few digits as give every one of them back to the last bit -- 7 significant
digits, as the old libraries have, when the numbers allow it, 10, 16 or 17
when they need them -- and the whole numbers as they are (`101001000`, not
`1.010010e+08`). Every row is of one width, which michi2 v05 relies on.

## The FITS format

| HDU | What it holds |
|---|---|
| 0 | No data. The keywords below. |
| `CHANNELS` | An image with one axis, `NCHAN` pixels: the coordinate of every channel, float64. It need not be in increasing order. |
| `PARAMS` | A binary table with a row a template and a column a parameter: `TTYPE` is the name of the parameter and `TUNIT` its unit; a number is a `D` column (float64), a text an `A` column. What a template has is what its first row has. Left out when there is no parameter. |
| `ROWS` | Version 2 only (`NROWPAR` above 0). A binary table with `NTPL * NCHAN` rows -- a row a channel of a template, template after template -- and a column a parameter that is not the same on every row of a template, named and in its unit as in `PARAMS`. Every other row of `PARAMS` holds for every row here. |
| `TEMPLATES` | An image of `NCHAN` by `NTPL` pixels (the channel varies fastest, as FITS has it): the value of every template at every channel. float64 or float32. |
| `HEADER` | A binary table with one column, `LINE`, and a row for every line of the header of the ASCII library it came from. Left out when there is none. |

The keywords of HDU 0:

| Keyword | Meaning |
|---|---|
| `MICHIFMT` | `MICHI2-LIB`: the file is a library of michi2. |
| `MICHIVER` | The version of the format: 1 without `ROWS`, 2 with it. |
| `NTPL`, `NCHAN`, `NPAR` | The templates, the channels, the parameters. |
| `PREC` | What `TEMPLATES` holds: `float64` or `float32`. |
| `CHANNAME`, `CHANUNIT` | What the coordinate of a channel is, and its unit. |
| `VALNAME`, `VALUNIT` | What the value of a template is, and its unit. |
| `NPAR1`, ... | How many values every parameter has on the grid; the first varies fastest. |
| `NROWPAR` | Version 2 only: how many parameters are in `ROWS`. |
| `CREATOR` | The program that wrote the file. |

A file whose name ends in `.fits.gz` is the same file compressed; every
reader of FITS opens it.

## The HDF5 format

The same content, with names in lower case:

| Where | What it holds |
|---|---|
| Attribute `michifmt`, `michiver` | `MICHI2-LIB`, and the version of the format: 1 or 2, as `MICHIVER`. |
| Attributes `ntpl`, `nchan`, `npar`, `prec` | The templates, the channels, the parameters, and what `/templates` holds (`float64` or `float32`). |
| Attributes `channame`, `chanunit`, `valname`, `valunit` | What the coordinate of a channel is and its unit; what the value of a template is and its unit. |
| Attributes `npar_values`, `par_units` | How many values every parameter has on the grid; the unit of every parameter. |
| Attribute `nrowpar` | Version 2 only: how many parameters are in `/rows`. |
| Attribute `creator` | The program that wrote the file. |
| `/channels` | `(nchan,)` float64. |
| `/params` | A compound dataset with a row a template and a member a parameter, named after it: a float64 or a fixed-length string (zero-padded). Left out when there is no parameter. |
| `/rows` | Version 2 only: a compound dataset of shape `(ntpl, nchan)` -- a channel of a template an element, template after template --, with a member a parameter that is not the same on every row of a template, as in `/params`. |
| `/templates` | `(ntpl, nchan)` float64 or float32. |
| `/header` | `(nlines,)` fixed-length strings: the header of the ASCII library it came from. Left out when there is none. |

## The rules

- **The header of an ASCII library is kept as it is**, in every format. It
  is what tells a reader what the numbers mean, and it is what a library
  written back as ASCII has again.
- **float64 is lossless**: every number is what the ASCII library gives, to
  the last bit. **float32 is compact**: half the room, and every value within
  6e-8 (relative) of what it was. A number below 1.2e-38 in magnitude becomes
  0 in float32 -- it keeps no precision there, and a fit cannot tell --; a
  library with a number above 3.4e38 is not written compactly: it is refused,
  not changed.
- **A text parameter is a parameter that is not numbers throughout.** In the
  ASCII format a text cannot have a blank in it, and a library with one is
  not written as ASCII.
- **The FITS and the HDF5 formats tell parameters apart by name**: every
  parameter needs a name of its own there.
- **A library is written as ASCII with its header as it is, so the header has
  to describe the library** (`NVAR1`, `NVAR2`, `NPAR`, `TPARn`, `NPARn`,
  `CPARn`). One that does not is refused. A library that has no header of its
  own (one made from scratch, or converted from FITS or HDF5 to ASCII for the
  first time) gets one that says what it is.
- **A parameter that is not the same on every row of a template is kept for
  every row**, in every format: it is what a line has for itself. What is
  the same on every row of a template is the template's, and is kept once.
  The judgement is made on the numbers as the library has them (two NaN are
  the same number) and on the texts as they are written; a library is
  converted from one format to another with the same parameters in `ROWS`
  as it had. The parameters of a template -- what a fit takes as the
  parameters of a template it has chosen -- are those of its first row.
- **Only what versions 1 and 2 of the format know is read.** A FITS file with
  another extension in it, or an HDF5 file with another dataset in it, is
  refused: a conversion would lose it. A file is refused too that says one
  version and has the other -- version 2 without `ROWS`, or `ROWS` in a file
  that says version 1.
- **A file written twice from one library is the same file to the bit**
  (`.fits.gz` excepted, whose gzip header has the time of day).
- `michi2-core lib convert` reads back what it wrote and compares before it
  says anything; so does `michi2.lib.convert`. Two libraries are compared by
  what they say, not by where they keep it: one that has a parameter for
  every row and one that has it once, where it is the same on every row, are
  the same library.

What is known not to hold:

- CFITSIO 4.6.3, which the core reads FITS with, makes 0 of a subnormal
  number (|x| < 2.2e-308) in an image. The core finds out once whether the
  CFITSIO it runs with does, and refuses to write such a number in the FITS
  format; the HDF5 format keeps it. No library has one.
- A FITS keyword holds a string of 68 characters at most: the name and the
  unit of the channel and of the value have to be shorter.
- A third axis of `TEMPLATES` is reserved for later versions and is not
  written now.
- An ASCII library is read a second time for the parameters of its rows when
  it has any, which is why the line-ladder library above takes 0.27 s and
  not 0.12 s. A library without such a parameter is read once, as before.

## Using it

```
michi2-core info --lib PATH
```
says what a library is: its format, size, how long the core took to read it,
its channels, its parameters and their grid, and its header.

```
michi2-core lib convert --in FILE --out FILE [--precision float64|float32]
```
writes a library in the format the end of `--out` asks for: `.fits` or
`.fits.gz`, `.h5` or `.hdf5`, anything else the ASCII format.

```
michi2-core lib check --lib PATH
```
says what is wrong with a library file, if anything: NaN and the like -- in
the templates, in the parameters of the templates, and in those of the rows
--, a channel coordinate with a value twice, parameters that do not follow
their grid, a header that does not describe the data; and for the ASCII
format, rows that do not have the numbers their header names or are not of
one width. It ends with 1 when something is wrong.

In Python, `michi2.lib` does the same:

```python
from michi2 import lib

library = lib.read_library('lib.fits')      # any format: the file says which
library.values                              # (ntpl, nchan)
library.params, library.param_text          # (ntpl, npar) and the texts: what every template has, as its first row does
library.par_name, library.par_unit, library.npar_values
library.has_rows()                          # whether any parameter is not the same on every row of a template
library.row_params                          # then (ntpl, nchan, npar): the parameters of every row; None otherwise
library.row_text                            # then one list per parameter; a parameter that is a text on the rows has
                                            # (ntpl, nchan) words there, every other has None
library.word(t, i, n)                       # the word of parameter n on row i of template t, wherever it is kept
lib.row_parameters(library)                 # for every parameter: whether it is not the same on every row of a template
lib.write_library(library, 'lib.h5', precision='float32')
lib.convert('lib.SED', 'lib.fits')          # writes, reads back, compares
lib.check('lib.fits')                       # what is wrong with it
```

The adapters read a template with `michi2.adapters.base.read_template(path,
info, index)`: its grid, its values, and the parameters of every row
`(nchan, npar)` -- from an ASCII library, and from one of version 2. A
library of version 1 gives the parameters of the template alone, `(npar,)`.
`library_of(path)` reads a library in FITS or HDF5 once and keeps it while
the file is not rewritten.
