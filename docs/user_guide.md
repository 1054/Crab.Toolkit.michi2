# michi2: the user guide

michi2 fits a sum of templates, taken from libraries, to one observation: the
spectral energy distribution (SED) of a galaxy by a stellar population, an
AGN, dust and a radio power law, or a ladder of molecular lines by clouds of
large-velocity-gradient (LVG) models. The combinations of templates are looked
at exhaustively where that is cheap and by sampling where it is not; the
normalisation coefficients are at their best-fit values, or integrated out.

This guide is for the Python package: installing it, fitting, and reading what
a fit left. The formats of a library are in [`library_format.md`](library_format.md);
the formulas and conventions behind the derived quantities are listed in
[`refactor/derived_quantities.md`](refactor/derived_quantities.md); the design
is in [`refactor/design.md`](refactor/design.md). The scripts of michi2 v05
keep working as they are; section 7 says how the new version differs from them.

## Contents

1. [Install](#1-install)
2. [A SED fit in one command](#2-a-sed-fit-in-one-command)
3. [A fit of line ladders in one command](#3-a-fit-of-line-ladders-in-one-command)
4. [The configuration](#4-the-configuration)
5. [What a run leaves](#5-what-a-run-leaves)
6. [Many pixels](#6-many-pixels)
7. [Fits made by michi2 v05](#7-fits-made-by-michi2-v05)
8. [The libraries](#8-the-libraries)
9. [Making a library of line ladders](#9-making-a-library-of-line-ladders)
10. [The command line](#10-the-command-line)

## 1. Install

The package carries the compiled core. Installing it from a checkout builds
the core with CMake, so it needs CMake (3.16 or later) and a C++20 compiler.
CFITSIO and HDF5 are optional: CMake uses them when they are on the machine
(FITS and HDF5 libraries), and the package is built without them otherwise.

```bash
git clone https://github.com/1054/Crab.Toolkit.michi2
cd Crab.Toolkit.michi2
pip install .            # or: pip install -e .   to work on the package itself
michi2 --version
```

Python 3.10 or later, with `numpy`, `pyyaml`, `astropy` and `matplotlib` (put
on by `pip`); `h5py` for HDF5 libraries (`pip install ".[hdf5]"`).

The core is looked for where the environment variable `MICHI2_CORE` says, then
in the `build/` directory of a checkout, then next to the Python modules (the
one the package carries), then on the `PATH`. `--core PATH` says where it is
for one command.

The model libraries are not installed with the package (they are large): they
are in the `data/` directory of a checkout, and `michi2 lib deploy` unpacks
them into a working directory (section 8).

## 2. A SED fit in one command

In an empty working directory, with the photometry of one galaxy in it as
`datatable_photometry.txt`:

```
#  wave_um    flux_mJy          fluxerr_mJy            phot_band                         ref_bibcode
    0.1531   0.0937562            0.0103623            GALEX_FUV        "Brown,2014ApJS..212...18B"
    0.2026    0.237684             0.0218915           Swift_UVW2        "Brown,2014ApJS..212...18B"
    ...
```

The first three columns are the wavelength in um, the flux density in mJy and
its error; what follows is kept and written on (the band and the reference, as
a rule). Then:

```bash
michi2 lib deploy SED                 # the five libraries and the filter curves, into this directory
michi2 init --sed                     # writes michi2.yaml: every key, its default, and what it means
${EDITOR} michi2.yaml                 # the redshift, at least; the libraries, the constraints
michi2 sed fit michi2.yaml
```

The last command does everything: the points of the table are prepared as the
SED fitting script of v05 prepared them (section 4), the bands the package
knows are fitted through their filter curves and the others at their
wavelengths (section 4), every combination of the templates is fitted (the
427 680 of the five libraries in 1.3 s on a laptop; every fitted combination
is kept in the tables up to two millions of them), and the run directory has
the tables and the plots. On the screen:

```
chi2 = 586.61; 427680 combinations, every one there is.
Note: 25 of 88 points fitted through the filter curve of their band (sed.filters: auto); the others as delta functions at their wavelength.
...
quantity                 best      chi2+1 [-, +]  16 to 84 per cent
Mstar                   10.83               0, 0       10.83, 10.83   (log10)
Age                       0.9               0, 0           0.9, 0.9   (log10)
...
LAGN                     -inf                  -           -inf, -inf   (log10)
AGN_TYPE                    1               0, 2               1, 3
...
```

Anything in the configuration can be changed for one run on the command line,
as many times as needed: `--set solver.type=mcmc`, `--set lvg.distance_mpc=...`,
`--set 'constraints=[stellar_INDEX EQ 8]'`, `--set sed.filters=none` (every
point at its tabulated wavelength, as michi2 v05 fitted). `--out DIR` says
where the run goes, `--threads N` how many threads the core uses, `--no-plots`
leaves the plots out.

Two more ways of treating the coefficients are a switch away:
`--marginal` integrates them out over a flat prior whose upper ends are ten
times the best coefficients of the profile fit (a profile fit is run first,
and left in `profile/`; of a component whose best coefficient is 0, ten times
its largest coefficient in that fit); `--evidence` has nested sampling give
the Bayesian evidence with its error.

## 3. A fit of line ladders in one command

An observation is a table of lines: the code of the line (as the library codes
it: the species times a million, plus the upper level times a thousand, plus
the lower level), its flux and its error:

```
# X_species  S_species  E_S_species   Molecule
#
101001000  88458.248  2836.2273  CO10
101002001 416666.091  2504.2895  CO21
101004003 631833.817 39042.3997  CO43
102001000 159101.627 14105.0384  CI10
```

```bash
michi2 init --lvg                     # michi2.yaml: put the LVG library next to it
${EDITOR} michi2.yaml                 # the library, the distance
michi2 lvg fit michi2.yaml
```

Every component is one cloud. With two, the second can be told to be the
cooler one: `constraints: ['cloud2_PAR1 LE cloud_PAR1']` — a parameter of an
LVG library is named `PAR<number>` in the order of the library's header when
its name is not an identifier (`T_{kin}`); `michi2 lib info FILE` lists them.

The distance enters M_H2 and A_eff only (`lvg.distance_mpc`, or
`observation.distance_mpc`; 10 Mpc, at which the LVG libraries are normalised,
when neither is given, and it is said).

## 4. The configuration

A YAML file with one key for each part of the fit. `michi2 init` writes one
with every key and its default; whatever is not known is refused, as is a key
that is not a number where one is needed. Paths are relative to the file.
The file says whether it is a `sed` fit or an `lvg` fit (`fit_type`), so that
`michi2 sed fit` refuses a line-ladder configuration.

| Key | What it says |
|---|---|
| `run` | `name`; `output_dir` (`run_<name>` when not given); `seed`; `threads` (0: every thread there is) |
| `observation` | `file`; `redshift`; `distance_mpc` (instead of the luminosity distance the redshift gives); `stretch`; `name` (the name of the source, on the figure of a SED fit) |
| `components` | a list: `name`, `library` (a file in any of the three formats), and for a library whose header does not tell what it is `kind` (stellar, agn, dust, radio, graybody) and, of dust, `role` (warm or cold) |
| `constraints` | expressions the core checks (below) |
| `coefficients` | `non_negative` (true); `mode`: `profile` or `marginal`; `prior_max`: `auto` (ten times the profile's best coefficients; of a component whose best coefficient is 0, ten times its largest over that fit), a number, or one number (or null, for a tied coefficient) per component |
| `solver` | `type`: `auto`, `enumerate`, `mcmc`, `nested`; `budget_seconds` (what the enumeration may cost before chains are run instead; 60); `evidence`; and the parameters of each: `enumerate` (`samples`, `minima`, `keep_states`), `mcmc` (`chains`, `burn_in`, `draws`, `thin`, `jump`, `target`, `rhat_max`, `ess_min`), `nested` (`live_points`, `runs`, `samples`, `tolerance`, `steps`) |
| `outputs` | `tables` (`ascii`, `fits`); `plots`; `plot_format` (`pdf` or `png`); `old_tables` (the two tables of v05 by name: `true`, `false`, or the most solutions a fit may have for its chi-square tables; 20000); `legacy_compat` (the fit table of v05 for the old plotting scripts; false) |
| `sed` | `prepare` (below); `filters` (below); `filters_dir`; `agn_luminosity` (section 5) |
| `lvg` | `distance_mpc`; `helium_factor` (1.36; 1.0 for H2 only) |
| `batch` | section 6 |

**Constraints.** A component is named by its name, a parameter by its name or
by `PAR<number>`: `warm_dust_INDEX = cold_dust_INDEX` (the warm and the cold
dust share one grid point), `cold_dust_Umin GE 5`,
`radio_NORM = ((warm_dust_NORM*(10^warm_dust_lgLTIR))+(cold_dust_NORM*(10^cold_dust_lgLTIR)))*40.31970/3750/10^2.4`
(the radio follows the infrared with qIR = 2.4, as `michi2-run-SED-fitting-v5`
constrains it by default). `LIB1`, `LIB2`, ... number the components in the
order of `components`, `INDEX` is the template, `NORM` the coefficient, with
`+ - * / ^` and parentheses. A constraint is one of two things, as v05 reads
it:

- an assignment, `X = expr` or `X EQ expr`, where X is the `INDEX` or the
  `NORM` of a component: that component is not searched any more, it takes
  the value of the expression in every solution (`stellar_INDEX EQ 8` fixes
  the stellar population; `warm_dust_INDEX = cold_dust_INDEX` ties the warm
  dust to the cold one);
- a condition on what is searched: `GE`, `GT`, `LE`, `LT`, `NE`, or `==`, `>`,
  `<`, `>=`, `<=`, `!=` (`cold_dust_Umin GE 5`).

The `INDEX` or the `NORM` of a component is assigned by one constraint only.
With `warm_dust_INDEX = cold_dust_INDEX` and then `warm_dust_INDEX EQ 22` the
second would replace the first and the tie would be lost, so it is refused. To
fix a tied component, assign the one it is tied to: keep
`warm_dust_INDEX = cold_dust_INDEX` and write `cold_dust_INDEX EQ 22`.

**The photometry, before a SED fit (`sed.prepare`).** What the SED fitting
script of v05 did with the points of a table, and what it told of them:

| Wavelength | A point under `snr` | By default |
|---|---|---|
| below 8 um (`optical`) | `drop`: left out | 3 sigma |
| 8 to 1000 um (`infrared`) | `upper_limit`: the flux + 1 error from 1 to 2 sigma, + 2 errors under 1 sigma | 2 sigma |
| 1000 to 10000 um (`millimeter`) | as the infrared | 2 sigma |
| 10000 um and above (`radio`) | as the infrared | 2 sigma |

The points of one wavelength are averaged with the inverse-variance weights
(`average_duplicates`), a point with no error gets a third of its flux, and
the error is not below the flux over `max_snr` (10; `false` for no floor). A
point of an invalid wavelength or error (`1e10` or more) is left out. With
`prepare: false` the file is fitted as it is.

**Filter curves (`sed.filters`).** By default (`auto`) the bands the package
knows are fitted through their filter curves: `michi2/adapters/sed_filters.yaml`
lists them (Spitzer IRAC and MIPS, WISE, 2MASS, SDSS, Herschel PACS and SPIRE,
CFHT, UKIDSS, VISTA). The curves are in `data/deploy_SED/filters` of a
checkout, and `michi2 lib deploy SED` puts them next to the libraries;
`sed.filters_dir` says where else they are. Every other point — a band that is
not in the list, or whose curve does not run over its wavelength — is a delta
function at its tabulated wavelength, and the notes of the run say which. A
YAML file of one's own adds bands to the list, or replaces the curve of a band
of it; a band set to `null` there is a delta function. With `none` every point
is fitted at its tabulated wavelength — which is what michi2 v05 did in
practice, since its standard `filter.list` never had one row per point and was
ignored without a word. A curve gives the wavelength in um and the
transmission; rows of one wavelength (a curve printed to few decimals) are one
row, the mean of their transmissions. The model through a curve is
Σ(Y·R)/ΣR over the wavelength grid of the library, the curve interpolated by
a natural cubic spline — the definition of v05, on a standard spline.

## 5. What a run leaves

```
run.resolved.yaml   the configuration as it was used (the constraints as the core reads
                    them, the prior of the coefficients), and where it all came from: the
                    versions, the commit of the checkout, the checksums of the libraries and
                    of the observation, what was done with the points, the notes
run.json            the run specification the core was given
input/              the observation file for the core (prepared), the list of filter curves
core/               what the core wrote: spec.json, bestfit.json, posterior.json,
                    samples.json and samples.bin, evidence.json, diagnostics.json
tables/             below
plots/              sed (the figure of the SED plotting script of v05, below),
                    sled (the observation, the best model and its components, the
                    models within chi2_min + delta), chisq (the chi2 distribution of
                    every pair of quantities), corner (when the posterior is spread
                    over enough solutions for it to show anything), chains (after
                    chains or nested sampling)
profile/            with --marginal: the fit of the profile the prior is taken from
```

**The figure of the SED** is the figure of the SED plotting script of v05:
8 by 5 inches, on log axes from 0.1 um to 1 mm (further only where a point
is outside) and with the flux range the script had by redshift, the ticks
in on the four sides, a light grid, the labels as the script wrote them
(a plain number to 1000, a power of ten beyond). The photometry is in blue
circles; the best solution is a near-black line with its components dashed
in the colours of what they are — cyan for a stellar population, gold for an
AGN, red and blue for the warm and the cold dust, purple for the radio; the
stellar one is drawn to 50 um and the radio one from 2 mm, as the script
had it —, and under them the other solutions within chi2_min + 5.89 (at most
15, grey by their chi2, the best drawn last). chi2 and chi2_r. (the chi2
over the number of points less the number of components) are at the top
left with those of the solutions drawn, z next to them, and the name of the
source (`observation.name`) at the top right. It is in Computer Modern, as
the LaTeX of the script was, from the math layout of Matplotlib: no TeX is
needed. A PNG of it has 300 dots an inch.

**The tables of michi2 v05**, with their names and columns, so that what reads
them keeps working:

- `best-fit_param_<name>.txt`: the median, the best value, sigma, L68 and H68
  in the definition of v05 — the binned chi2 profile of the quantity, and the
  first and the last place where it crosses chi2_min + delta (5.89 for a SED
  fit, 3.505883 for a line-ladder fit; one delta for the whole fit), the
  "median" being the middle of that interval and "sigma" half its width;
- `chi-square_table_<name>.txt`: the chi2 and the quantity itself (not its
  logarithm) of every fitted solution.

They are written for the quantities v05 made them for (18 for the five
libraries of a SED fit, 8 for a line-ladder fit), and only when the quantity
varies. A chi-square table has a row for every fitted solution, so with the
exact enumeration they are large (18 × 427 680 rows, about 320 MB, for the Arp 220
configuration). `outputs.old_tables` says what is written: a number (20000 by
default) — both while the fit has at most so many solutions, and over it only
the best-fit tables, with a note that says so; `true` — always both; `false`
— neither.

**The new tables**, in ASCII (IPAC) and FITS:

- `parameters.txt`: a row a quantity: its value at the best solution, its
  interval of chi2 + 1 (this quantity alone, the others left free), how many
  separate ranges that interval has, its quantiles under the posterior (2.5,
  16, 50, 84 and 97.5 per cent; the coefficients and the other quantities
  integrated out), and the five numbers of v05;
- `templates.txt`: a row a template of every component: whether a solution has
  it, its lowest chi2 among those, its share in the posterior;
- `samples.txt`: a row a solution or a draw (chi2, weight, coefficients,
  templates, quantities) — in ASCII when there are at most 20 000 rows;
- `channels.txt`: what was observed against the model of the best solution,
  its components, the residuals;
- `minima.txt`: the local minima of chi2, when the solver looked for them.

**The quantities of a SED fit**, with dL the luminosity distance in Mpc and z
the redshift, tabulated as log10 where they say so:

| Quantity | Definition | |
|---|---|---|
| `Mstar` | a / (Lsun 1e26 / (4 pi dL^2 9.52140e48)) * Mass / (1 + z) | log |
| `Age`, `Tau`, `EBV` | the parameters of the stellar library (`Age` is written `Tau` when the library has `Tau`) | log, log, linear |
| `LIR_warm`, `LIR_cold`, `LIR_total` | a * 10^lgLTIR * 4 pi dL^2 / (1 + z) | log |
| `LIR_total_40_400`, `LIR_total_40_122` | the same of `lgLFIR`, `lgLFIR122` (libraries that have them) | log |
| `Mdust_warm`, `Mdust_cold`, `Mdust_total` | a * dL^2 / (1 + z) | log |
| `Umin_warm`, `Umin_cold`, `qPAH_warm`, `qPAH_cold` | the parameters of the dust libraries | linear |
| `fPDR_total` | Mdust_warm / (Mdust_warm + Mdust_cold) | log |
| `Umean_total` | (1 - fPDR) Umin_cold + fPDR Umin_warm ln(Umax / Umin_warm) / (1 - Umin_warm / Umax), Umax = 1e6 (1e7 for the `DL07.2010.03.18` libraries) | linear |
| `LAGN` | a * Lbol * 4 pi dL^2 / (1 + z) | log |
| `AGN_TYPE` | the type of the Mullaney library | linear |

`LAGN` is where v05 and the library's header disagree: the header says a
solution's luminosity is its coefficient times the `Lbol` of its own template,
and the three types of the Mullaney library have 4519.7, 5133.9 and 5627.3;
v05 took 5133.9 for every type — 14 per cent high for type 1 and 9 per cent
low for type 3. (The number is typed into the plotting script of v05, with a
comment saying the type 2 template was integrated by hand from 1 to 1000 um;
the `Lbol` column of the library is dated the same day as the first commit
that has that number, and the script was never changed to read it.) The
default (`sed.agn_luminosity: template`) is the luminosity of each solution's
own template. From the table of a fit that v05 made (section 7) what v05
computed is the default instead, so that its tables are reproduced, unless a
configuration says `template`. Every other parameter of the libraries that is
a property of a template (the metallicity, the SFR, the power-law index, ...)
is a quantity too, under the name the library gives it.

**The quantities of a line-ladder fit:** `Tkin`, `nH2`, `N_H2`, `MH2`,
`XCICO` (and `XCSCO`, `XHCNCO`, `XHCOPCO` when the library has them), `Aeff`,
and the other properties of the templates:

| Quantity | Definition | |
|---|---|---|
| `MH2` | a * N_H2 * (dL / 10 Mpc)^2 / (1 + z) * 1.602e-14 * helium_factor | log |
| `Aeff` | a * (dL / 10 Mpc)^2 / (1 + z) | log |

1.602e-14 is 1 kpc^2 in cm^2 times the mass of an H2 molecule in solar masses,
the library being normalised to 1 kpc^2 at 10 Mpc. With more than one cloud
every quantity has the number of its cloud (`Tkin_1`, `Tkin_2`), and `MH2_total`
is the mass of them all.

**Three intervals.** The tables give three, and say which is which: the
interval of v05 (above); chi2 + 1 around the best value of the quantity, the
others left free — 1 sigma for one parameter of interest; and the quantiles
under the posterior, which is the only one that accounts for the others being
uncertain. The models are on a grid, so the second is often the one grid point
of the best solution; the third, and the corner plot, are the ones to read
then. A quantity that is 0 in a solution — a component that solution does
without — has -inf for its logarithm, and that counts as a value: where most
of the posterior does without the component, its quantiles are -inf. (On the
Arp 220 photometry fitted through the filter curves no AGN is needed in 99
per cent of the posterior.)

**A redshift and a distance.** The luminosities and the masses need the
luminosity distance of the redshift (flat Lambda-CDM, H0 = 70, Om0 = 0.27).
Without a redshift and without a distance they are not computed, the fit
itself is, and the notes say so.

## 6. Many pixels

`michi2 batch CONFIG` fits every pixel of a map with one configuration:

```yaml
batch:
  flux: flux.fits          # cubes (band, y, x) of the fluxes and of the errors, and the
  error: error.fits        # wavelengths: a FITS file (FILE[HDU]), or a list
  wave: [3.6, 4.5, 5.8, 8.0, 24, 100, 160, 250, 350, 500]
  band: [IRAC_I1, IRAC_I2, IRAC_I3, IRAC_I4, MIPS_M1, PACS_100, PACS_160, SPIRE_250, SPIRE_350, SPIRE_500]
                           # a SED fit: the name of every band, as `sed.filters` knows it;
                           # a point whose band is not named is a delta function
  processes: 8             # how many pixels are fitted at a time
  draws: 1000              # the draws of a pixel's posterior kept for its intervals; 0: every solution
```

or a table with a row a pixel (`band`: the column of the names of the bands):

```yaml
batch:
  file: pixels.txt
  bands: [{wave: 101001000, flux: CO10, error: eCO10}, {wave: 101002001, flux: CO21, error: eCO21}]
```

A pixel is fitted when it has `batch.min_points` points with a flux and an
error above 0; its points are dealt with as one observation's (`sed.prepare`,
`sed.filters`). Every pixel is a run of the core of its own — the libraries
are read again for each, 0.6 s of the time of a pixel with the ASCII ones, so
FITS libraries save little here — as many at a time as `processes`, with one
thread each when `run.threads` is 0. The run directory has `pixels.txt`
and `pixels.fits` (a row a pixel: its coordinates, its chi2, its evidence, and
for every quantity that varies from solution to solution its value at the best
solution, the ends of its interval of chi2 + 1 and its 16, 50 and 84 per cent
under the posterior) and `maps.fits` (an image a column; NaN where a pixel was
not fitted, and where the quantity has no finite value — the logarithm of a
quantity that is 0 is -inf in the tables of the pixels; with the header of the
cube, its celestial WCS). A pixel that could not be fitted has the reason in
the `error` column, and the batch goes on.

A pixel with the exhaustive enumeration of the Arp 220 configuration takes
about 6 s on one core: the core's own run is 5 s of it — reading the ASCII
libraries 0.6 s, looking at the 427 680 combinations the rest — and Python
adds the start of the process and the reading of the result. On 8 processes a
hundred pixels take a little over a minute, a thousand about 12 minutes.

## 7. Fits made by michi2 v05

The tables and the plots of the new version can be made from a fit that v05
made long ago, from its `fit.out` and the `.info` next to it:

```bash
michi2 sed postprocess fit_5.out [--redshift Z] [--distance MPC]
michi2 lvg postprocess output/fit.out --distance 450e-6
```

The libraries and the observation are those the `.info` names (next to the
table, in the directories above it, or in the working directory); a
configuration (`--config`) names the components and says the rest — what it
does not say is as v05 had it, `LAGN` included. The output
goes to `results_<name>` next to the table, or to `--out`. The tables of v05
are those the old plotting scripts wrote, byte for byte: the ten of the LVG
demo, the 36 of the Arp 220 run (`tests/test_package_lvg.py`,
`tests/test_package_sed.py`). What is drawn from the table beyond them has no
model from the core, so the model at the points of the observation is made
from the best solution's templates here.

**What is different from v05 in a new fit.**

- Every combination is looked at where it costs less than `budget_seconds`,
  instead of a sample of them. For the Arp 220 configuration the 600 trials of
  the frozen run of v05 came no nearer than chi2 = 1841 to the best chi2 —
  586.6 through the filter curves, 587.4 at the tabulated wavelengths as v05
  fitted —; none of the 601 solutions is within 5.89 of it, and the
  exhaustive fit takes 1.3 s.
- Where a coefficient stood at 0, the Levenberg-Marquardt fit of v05 stopped
  short of the optimum (526 of its 601 Arp 220 solutions, by 0.2 per cent in
  chi2 as a rule and by 2.1 per cent at most); the core solves the least
  squares with a >= 0 itself.
- The chi2 and the coefficients are not rounded to six digits in the tables.
- The points go through the filter curves where the package has them; v05
  fitted at the tabulated wavelengths, and went on without the curves when its
  list had not one row a point, saying nothing (section 4).
- `LAGN` is the luminosity of each solution's own template; v05 took the Lbol
  of the type 2 for every type (section 5). The preparation of the points is
  as v05 had it (section 4).

## 8. The libraries

A library is a set of templates that all give a value at the same channels,
with a parameter for each; it can be kept in ASCII (the format of v05), FITS or
HDF5, and it is the same library in all three ([library_format.md](library_format.md)).
`michi2 lib` deals with them:

```bash
michi2 lib deploy SED [NAMES ...] [--into DIR]   # unpack the libraries of a checkout's data/ (and the filter curves)
michi2 lib deploy LVG NAME [--into DIR]
michi2 lib info FILE ...                         # what a library is: its shape, its parameters
michi2 lib check --lib FILE                      # given to michi2-core lib check
michi2 lib convert --in FILE --out FILE [...]    # given to michi2-core lib convert
```

The three formats hold the same thing, and a fit is the same fit with a
library in any of them. One difference there is between libraries: in a
library of line ladders every line of a template has parameters of its own
(tau, T_ex, T_RJ, J, the species), where a library of SEDs as a rule has one
set of parameters a template (one keeps the flux before the attenuation at
every wavelength: the BC03 library of constant star formation over ages).
What a row has for itself is kept in every format (version 2 of the FITS and
the HDF5 format, [library_format.md](library_format.md)). For line ladders
that means that the lines are named as the library names them, and that the
table of the lines (`channels`) says of each one what the library says. A
file of version 1 of these formats, written before, has the parameters of
the first line of each template only; it is still read: the lines are named
from their codes, the table has no tau and T_ex of the lines, and a note
says why. To have the rest, convert it again from the ASCII library
(`michi2 lib convert`).

## 9. Making a library of line ladders

A library of line ladders is RADEX (van der Tak et al. 2007) run on every
point of a grid, gathered into a library. A *recipe* says how: a YAML file
with the grid, what RADEX is asked at a point of it, the species, and the
columns of the library. Two recipes come with the package, and they are the
SuperMongo recipes of `make.libs` in Python:

| recipe | what it makes |
|---|---|
| `co_ci_varying_abundance` | CO and C I with [C I]/[CO] on a grid: the library of the line-ladder demo (section 3) |
| `co_ci` | CO and C I with fixed abundances, at z = 2.125 |

```bash
michi2 makelib list                              # the recipes of the package, and the *.yaml around
michi2 makelib lvg co_ci_varying_abundance --radex /path/to/radex --data-dir /path/to/data
michi2 makelib lvg my_recipe.yaml --out DIR --processes 8 --set redshift=0.05 --formats ascii,fits
```

**RADEX is not distributed with michi2.** It is the radiative transfer code
of van der Tak et al. (2007); its public version (`30nov2011`) is to be had
from the page of its author, https://personal.sron.nl/~vdtak/radex/ . It
builds with `gfortran -O2` by its Makefile, with nothing else, and
`method = 2` in `radex.inc` is the geometry the recipes here are for (an
expanding sphere: the LVG approximation). The files of molecular data are
those of LAMDA (https://home.strw.leidenuniv.nl/~moldata/).
`--radex` is the executable, or `$MICHI2_RADEX`; `--data-dir` the directory
of the files of molecular data, or `$MICHI2_RADEX_DATA`, else `../data` next
to the executable. The library of the demo takes 6273 runs of RADEX, 11 s
with twelve at a time on a laptop.

What is written, into `--out` (`makelib_output` unless said):

- `<name>.fits` and `<name>.lvg`: the same library in the two formats
  (`formats` of the recipe; `fits.gz` and `hdf5` are taken too). It is what
  the formats say, to the digit: the FITS library holds the numbers the ASCII
  one prints, and what every line has for itself (its optical depth, its
  excitation temperature, its species) as the ASCII one does.
- `<name>.runs.txt`: a line for every run of RADEX -- the point of the grid,
  the column it was given, how many attempts, how many iterations, whether it
  converged, and what went wrong.
- a directory RADEX ran in, removed at the end unless `keep_work: true` or a
  run failed.

The first lines of the header of the library are its record: the date, the
version of michi2, the recipe as it was read and its SHA-256, RADEX by its
SHA-256 and the version it says of itself, the files of molecular data by
their SHA-256, how many runs there were and how many failed or did not
converge, and which ones; and `SPECIES`, the names of the species by their
id, and `CHANNELPARS`, the parameters that belong to a line rather than to a
template: a fit does not make a quantity of one of them, and a file of
version 1 of the FITS or the HDF5 format, which has the first line of every
template only, knows them by this line where the other libraries know them
by their rows (section 8). In the ASCII library the record is the top of the
file; in the FITS and the HDF5 one the `HEADER` extension keeps it.

### The recipe

The recipe of the demo is the model to copy; these are its parts.

- `kind: lvg`, `name`: the files are `<name>.lvg` and `<name>.fits`.
- `redshift` and `distance_mpc`: the library is for this redshift, and its
  fluxes are for this luminosity distance. `calc_lumdist` is the distance as
  the SuperMongo macro of `make.libs` gave it (a table of 41 values; which
  cosmology they were computed with is not recorded).
- `grid`: the parameters that are independent, **the slowest first** (the
  order of the loops in the recipes of `make.libs`); a list of values, or
  `first`, `last`, `step`.
- `model`: what is evaluated at a point of the grid, in this order. RADEX is
  asked for `T_kin`, `T_background` and `line_width`, so they are there or on
  the grid.
- `partners`: the collision partners RADEX is given, with their densities.
- `species`: one run of RADEX at every point of the grid for each: its `id`
  (a line is `id*1e6 + J_upper*1e3 + J_low`), its file of molecular data
  (`data`, looked for in the directory of the data), the `abundance`, the
  `column` RADEX is given (with `abundance` in it), and the range of
  `frequency` in GHz its lines are reported in. Runs that RADEX would be
  given the same are made once.
- `derived`: what is evaluated of a line: the names of the grid and of the
  model, `z`, `distance_mpc`, `id`, `abundance`, `column`, and of the line
  `J_upper`, `J_low`, `E_up`, `frequency`, `wavelength`, `T_ex`, `tau`,
  `T_RJ`, `pop_up`, `pop_low`, `flux_K_kms`, `flux_erg`.
- `library`: the two columns every library has (`channel`: the coordinate of
  a line; `template`: the value of a template on it) and the `parameters`
  after them, each with its printf `format`. A parameter on the grid says
  which with `grid:` -- **from the one that varies fastest to the slowest**,
  which is the reverse of the `grid` above, as michi2 v05 orders them.
- `run`: `processes` at a time, `attempts` for a run that fails,
  `timeout_seconds`, `on_failure`, `on_nonconvergence`, `keep_work`.

An expression has numbers, the names it is given, `+ - * / **`, and the
functions `sqrt`, `exp`, `log`, `log10`, `abs` and `sig(value, digits)`
(the value rounded to so many significant digits). In a mapping written with
braces an expression with a comma in it goes between quotes:
`{name: CO, column: 'sig(column_H2*abundance, 10)'}`. A number goes into the
input of RADEX with ten significant digits, and the recipe of the demo
rounds the column it gives RADEX to ten twice, as the recipes of `make.libs`
did: it is what makes their libraries come out the same to the last digit.
The grid must climb, and `distance_mpc` is above 0.

### When RADEX fails or does not converge

A run that fails (RADEX ends with another code than 0, writes no output,
prints no line) is run again, at most `attempts` times in all, the last time
with an ear to what RADEX prints. If it fails after that: `on_failure: stop`
(the default) writes no library and says which point of the grid failed;
`nan` writes the library with NaN where the run failed, said in its header.
The record of the runs is written either way.

RADEX writes its lines even when it did not converge in its 9999 iterations.
`on_nonconvergence: keep` (the default) keeps them, as the libraries of
`make.libs` do, and lists the runs in the header of the library and in the
record. The other value, `stop` (in the `run:` block of a recipe, or
`--set run.on_nonconvergence=stop` on the command line), is for when a
library is wanted that has no such run in it: then one run that did not
converge makes the maker write no library at all -- only the record of the
runs, which says which points of the grid did not converge --, and say
which was the first. The recipe of the demo has no such run on the machine
this was written on; `co_ci` has 32 among its 5520.

### Against the libraries that exist

`python -m pytest tests/test_makelib.py`, with `MICHI2_RADEX` set, makes the
library of the demo and compares it with the one in `demo/`: every line above
1 mK is the same to the last digit printed. The lines below are what RADEX
calculates to round-off (T_RJ under a microkelvin), and the library of the
demo was made with another build of RADEX: there a quarter of them differ in
the last digits, by at most 1e-9 K. With the build that made a library, a
recipe gives it back row for row.

## 10. The command line

```
michi2 init (--sed | --lvg) [-o FILE] [--force]     a configuration to begin with
michi2 sed fit [CONFIG] [options]                   a SED fit: tables and plots
michi2 lvg fit [CONFIG] [options]                   a fit of line ladders
michi2 sed|lvg postprocess FIT_OUT [options]        the same, from a fit of michi2 v05
michi2 batch CONFIG [options]                       many pixels: parameter maps
michi2 lib deploy|info|check|convert ...            the libraries
michi2 makelib list [DIR]                           the recipes of line ladders
michi2 makelib lvg RECIPE [options]                 a library of line ladders: RADEX over a grid
michi2 core ARGS ...                                the core itself (its usage: michi2 core help)
```

`CONFIG` is `michi2.yaml` unless said. The options of `fit`: `--out DIR`,
`--threads N`, `--set KEY=VALUE` (as many times as needed),
`--solver auto|enumerate|mcmc|nested`, `--evidence`, `--marginal`,
`--budget SECONDS`, `--no-plots`. Of `postprocess`: `--config YAML`,
`--info FILE`, `--out DIR`, `--distance MPC` (a line-ladder fit),
`--redshift Z` (a SED fit), `--set`, `--no-plots`. Of `batch`: `--out DIR`,
`--processes N`, `--set`. Of `makelib lvg`: `--out DIR`, `--processes N`,
`--radex PATH`, `--data-dir PATH`, `--formats LIST`, `--set`, `--keep`
(section 9). Of `michi2` itself: `--core PATH`, `--quiet`.
What is wrong with what was given is told in one line and the exit code is 1;
`--debug` shows the traceback instead.
