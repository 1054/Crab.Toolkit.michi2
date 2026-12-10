# The formats of a library

A library is a set of templates -- `ntpl` of them -- that all give a value at
the same `nchan` channels, with `npar` parameters for each template. A
library can be kept in three formats, and it is the same library in all of
them: the core reads any of them wherever it takes a library, and what one
program writes in it (the core, or Python with astropy and h5py) the others
read.

| Format | What it is for | The LVG demo library | Read by the core |
|---|---|---|---|
| ASCII | The format of michi2 v05. Every old library is in it, and michi2 v05 reads nothing else. | 23.4 MB | 0.12 s |
| FITS | The main format. Readable with astropy, CFITSIO, ds9, and any other FITS program. | 1.5 MB (6.4 %) | 0.003 s |
| HDF5 | The same content as FITS, readable with h5py. | 1.5 MB | 0.001 s |

(The numbers are for float64, the lossless kind, on one machine.)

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
  template there, then the parameters of the template (the same on every row
  of the template).
- **The grid of the parameters**: the first parameter varies fastest. The
  template number t holds value `(t / stride) mod NPARn` of parameter n,
  where `stride` is the product of the `NPARm` of the parameters before it.
  Four of the old libraries do not have their data in this order, and their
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
| `PARAMS` | A binary table with a row a template and a column a parameter: `TTYPE` is the name of the parameter and `TUNIT` its unit; a number is a `D` column (float64), a text an `A` column. Left out when there is no parameter. |
| `TEMPLATES` | An image of `NCHAN` by `NTPL` pixels (the channel varies fastest, as FITS has it): the value of every template at every channel. float64 or float32. |
| `HEADER` | A binary table with one column, `LINE`, and a row for every line of the header of the ASCII library it came from. Left out when there is none. |

The keywords of HDU 0:

| Keyword | Meaning |
|---|---|
| `MICHIFMT` | `MICHI2-LIB`: the file is a library of michi2. |
| `MICHIVER` | The version of the format: 1. |
| `NTPL`, `NCHAN`, `NPAR` | The templates, the channels, the parameters. |
| `PREC` | What `TEMPLATES` holds: `float64` or `float32`. |
| `CHANNAME`, `CHANUNIT` | What the coordinate of a channel is, and its unit. |
| `VALNAME`, `VALUNIT` | What the value of a template is, and its unit. |
| `NPAR1`, ... | How many values every parameter has on the grid; the first varies fastest. |
| `CREATOR` | The program that wrote the file. |

A file whose name ends in `.fits.gz` is the same file compressed; every
reader of FITS opens it.

## The HDF5 format

The same content, with names in lower case:

| Where | What it holds |
|---|---|
| Attribute `michifmt`, `michiver` | `MICHI2-LIB`, and the version of the format: 1. |
| Attributes `ntpl`, `nchan`, `npar`, `prec` | The templates, the channels, the parameters, and what `/templates` holds (`float64` or `float32`). |
| Attributes `channame`, `chanunit`, `valname`, `valunit` | What the coordinate of a channel is and its unit; what the value of a template is and its unit. |
| Attributes `npar_values`, `par_units` | How many values every parameter has on the grid; the unit of every parameter. |
| Attribute `creator` | The program that wrote the file. |
| `/channels` | `(nchan,)` float64. |
| `/params` | A compound dataset with a row a template and a member a parameter, named after it: a float64 or a fixed-length string (zero-padded). Left out when there is no parameter. |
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
- **Only what version 1 of the format knows is read.** A FITS file with
  another extension in it, or an HDF5 file with another dataset in it, is
  refused: a conversion would lose it.
- **A file written twice from one library is the same file to the bit**
  (`.fits.gz` excepted, whose gzip header has the time of day).
- `michi2-core lib convert` reads back what it wrote and compares before it
  says anything; so does `michi2.lib.convert`.

What is known not to hold:

- CFITSIO 4.6.3, which the core reads FITS with, makes 0 of a subnormal
  number (|x| < 2.2e-308) in an image. The core finds out once whether the
  CFITSIO it runs with does, and refuses to write such a number in the FITS
  format; the HDF5 format keeps it. No library has one.
- A FITS keyword holds a string of 68 characters at most: the name and the
  unit of the channel and of the value have to be shorter.
- A third axis of `TEMPLATES`, and an extension `LINES` with the name and the
  transition of every channel of a line library, are reserved for later
  versions and are not written now.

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
says what is wrong with a library file, if anything: NaN and the like, a
channel coordinate with a value twice, parameters that do not follow their
grid, a header that does not describe the data; and for the ASCII format,
rows that do not have the numbers their header names or are not of one
width. It ends with 1 when something is wrong.

In Python, `michi2.lib` does the same:

```python
from michi2 import lib

library = lib.read_library('lib.fits')      # any format: the file says which
library.values                              # (ntpl, nchan)
library.params, library.param_text          # (ntpl, npar), and the texts
library.par_name, library.par_unit, library.npar_values
lib.write_library(library, 'lib.h5', precision='float32')
lib.convert('lib.SED', 'lib.fits')          # writes, reads back, compares
lib.check('lib.fits')                       # what is wrong with it
```
