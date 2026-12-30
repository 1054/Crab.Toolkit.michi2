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
9. [Making a library: kinds, presets and parameters](#9-making-a-library-kinds-presets-and-parameters)
10. [Making a library of SED templates](#10-making-a-library-of-sed-templates)
11. [The command line](#11-the-command-line)
12. [A workflow that works: enumerate, refine, chains](#12-a-workflow-that-works-enumerate-refine-chains)

## 1. Install

The package carries the compiled core. Installing it from a checkout builds
the core with CMake, so it needs CMake (3.16 or later) and a C++20 compiler.
CFITSIO and HDF5 are optional: CMake uses them when they are on the machine
(FITS and HDF5 libraries), and the package is built without them otherwise.

```bash
git clone -b refactor https://github.com/1054/Crab.Toolkit.michi2   # michi2 6 is on refactor; master is michi2 v05
cd Crab.Toolkit.michi2
pip install .            # or: pip install -e .   to work on the package itself
michi2 --version
```

The manual of michi2 v05 is in [`v05.md`](v05.md), and what of v05 works with
this version in the README of the repository ("Compatible with michi2
v05").

Python 3.10 or later, with `numpy`, `scipy`, `pyyaml`, `astropy` and
`matplotlib` (put on by `pip`; scipy is needed by astropy's cosmology too, for
the luminosity distance of a SED fit); `h5py` for HDF5 libraries (`pip install
".[hdf5]"`).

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
michi2 init                            # asks on the terminal -- a SED fit or a fit of line ladders, the
                                      # photometry, the redshift, the libraries, the tables; Enter keeps what
                                      # is in brackets --, writes michi2.yaml and unpacks the libraries
                                      # next to it (what is said on the command line is not asked)
michi2 fit michi2.yaml                 # a fit of the kind the configuration says
```

`michi2 init` asks a question a line, and Enter keeps what is in brackets:
whether it is a SED fit or a fit of line ladders (when `--sed` or `--lvg` was
not said), the file of the observation, the redshift, the name of the source,
the library of stars (five to choose from), whether to fit an AGN, dust and
the radio, in what tables the fit is written, and whether to unpack the
libraries here. What is said on the command line is not asked for. Where the standard input is not a terminal
nothing is asked and nothing is unpacked, and the file is the template with
every key and its default, to be edited:

```bash
michi2 init --sed --observation mygal.txt --redshift 0.05 --name MyGal --stellar 2 --no-agn --deploy
```

What is asked is written as it is answered, into `init.answers.yaml` next to
the configuration, and the next `michi2 init` in the same directory offers
what was answered again, in the brackets: Enter keeps it, typing replaces it,
and what the command line says is still not asked for. Of another kind of fit
(`--sed` after a `--lvg` init) nothing is offered. `--fresh` answers from the
start, what was answered not read (deleting the file does the same). A
`michi2.yaml` that is there is asked about once, when the answers of the last
init are kept and the input is a terminal; otherwise `--force` writes over it,
as before.

`--stellar` is a number of the list, or the file of a library of one's own;
the constraints follow the components. `--tables csv,fits` says the formats
of the tables (below), `--old-tables` that the tables of v05 are written by
name too.

The libraries are not in the package, and a fit reads them from where they are
named: next to the configuration, or by their full path. `michi2 init` puts them
in one of two places, from the `data/` of a checkout (as `michi2 lib deploy`
does, section 8):

- `--deploy` (1 at the question, the default): a copy next to the configuration,
  as michi2 v05 had it. Every working directory has its own.
- `--no-deploy` (2): no copy. One copy for every working directory, in
  `~/.michi2/libraries` (`$MICHI2_LIBRARIES` names another place), unpacked the
  first time it is asked for, which the configuration names by its full path.

Libraries that are already next to the configuration are left as they are, and
a path of one's own is written as given. Without a checkout the libraries
cannot be unpacked: `--deploy` and `--no-deploy` say so then, and the file is
still written.

**The tables of the fit** are csv and FITS by default. A csv file has the
names of its columns in the first line, then a row a line (a number as Python
writes it; nan, inf, -inf as such): `pandas.read_csv('parameters.csv')`. Of
the tables of v05 none are written, as the `parameters` table has their five
numbers for every quantity (section 5). `--tables ascii,fits --old-tables` at
`init` (2 at its question) has them as before: in ascii (IPAC) and FITS, with
`best-fit_param_*` and `chi-square_table_*`.

**The way michi2 v05 fitted** is a switch away:

```bash
michi2 fit michi2.yaml --legacy --set solver.legacy.sampling=10000
```

the search of v05 and its fit, the tables in ascii (IPAC) and FITS with those
of v05 by name, and the table of v05 itself, `fit.out`, in the run directory
(section 7).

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
point at its tabulated wavelength, as michi2 v05 fitted). `--out DIR` (or
`--output DIR`) says where the run goes — that directory, made when it is not
there; a relative path is from the working directory, not from the
configuration's —, `--threads N` how many threads the core uses, `--no-plots`
leaves the plots out. What the fit says on the terminal -- its mode, the
data, the libraries, the progress, the result, what was written -- is in
section 11.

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
michi2 init --lvg                     # asks for the lines, the redshift, the library and the distance
                                      # (or takes them on the command line), writes michi2.yaml, and
                                      # unpacks the library next to it
michi2 lvg fit michi2.yaml
```

As for a SED fit (section 2): `--observation`, `--redshift`, `--library`,
`--distance`, `--deploy` are not asked for; Enter keeps the lines and the
library of the demo. `--umin`, `--qpah` and `--minebv` add the bounds as
constraints (`warm_dust_Umin GE`, `warm_dust_qPAH LE`, `stellar_EBV GE`);
the radio is tied to the infrared as the template has it (qIR = 2.4),
`--free-radio` frees it (its normalization searched, the component still
there) and `--qir Q` ties it at another power; and `--set` bakes any key of
the configuration into what is written —
`--set redshift=0.05 --set sed.prepare.infrared.snr=5 --set
solver.mcmc.draws=20000` —, the whole section a key belongs to appended
complete at the end, where the last of duplicate keys wins.

With `--species CO,HCN,CS,HCO+` a library of the species named is made
instead of the one of the demo: the species are numbered in the order given
(101, 102, ... — a line is id×10⁶ + J_upper×10³ + J_low, so the codes of the
data are to match this order; `+` of HCO+ is said P in the names), the first
carries the abundance (X_CO, 10⁻⁴) and every other one a ratio to it — the
dense-gas tracers [10⁻⁵, 10⁻⁴, 10⁻³, 10⁻²], the neutral carbon of its own
scale ([0.05, 0.5, 5]; the one exception there is) —, the ladder of each is
the whole one its file
of molecular data has, and the axes take their defaults here: T_kin 5–200 K
and log n(H₂) 2.5–6.0, a step of 0.25 dex, the refinement making it fine
about the best in any case. `--set` changes a parameter of the recipe as
`makelib --set` takes it — `--set grid.log_T_kin=0.9,2.3,0.25`,
`--set grid.X_HCNCO=[0.0005,0.01]`, `--set model.line_width=42.47`,
`--set redshift=0.0038` —, the values written into `lvg_recipe.yaml`. A
recipe `lvg_recipe.yaml` is written next to the configuration — the axes,
the widths and the ladders are edited there —, and michi2 asks whether to
make the library now, with RADEX (`--build`, `--no-build`); once it stands
there, `michi2 lvg fit michi2.yaml` runs. `michi2 makelib lvg --species …`
makes the library of the species named without a configuration, `--set` over
it as usual.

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
| `solver` | `type`: `auto`, `enumerate`, `mcmc`, `nested`; `budget_seconds` (what the enumeration may cost before chains are run instead; 60); `evidence`; and the parameters of each: `enumerate` (`samples`, `minima`, `keep_states`), `mcmc` (`chains`, `burn_in`, `draws`, `thin`, `jump`, `target`, `rhat_max`, `ess_min`, `auto_extend`, `retries`, `start_combinations`), `nested` (`live_points`, `runs`, `samples`, `tolerance`, `steps`) |
| `outputs` | `tables` (`csv`, `ascii`, `fits`; csv and fits); `plots`; `plot_format` (`pdf` or `png`); `old_tables` (the two tables of v05 by name: `false` -- none --, `true`, or the most solutions a fit may have for its chi-square tables; false); `legacy_compat` (the fit table of v05 for the old plotting scripts; false) |
| `sed` | `prepare` (below); `filters` (below); `filters_dir`; `agn_luminosity` (section 5) |
| `lvg` | `distance_mpc`; `helium_factor` (1.36; 1.0 for H2 only) |
| `adaptive` | the levels of the grid: about the best of a fit, its libraries refined (`makelib --refine`) and the fit run again, while the chi2 falls by `min_chi2_gain` (0.1) -- `max_levels` of them (1: off), `span` (3) of the step of the level before about the best, the step divided by `step` (2); an axis keeps round(`span`×`step`)+1 values in the window (7, of the defaults). The line ladders alone, and the solver of every level is the one the configuration says (the enumeration of every combination is the natural one here). The plots of the run gather the corners of the levels (every level's own corner as `corner_density_level_n`, and `corner_levels`, them all one over the other); `solver.mcmc.start_combinations`, being the combinations of the first grid, are dropped from the levels |
| `batch` | section 6 |

**Chains, or every combination exactly.** `auto` (the default) fits every
combination of the templates exactly when that costs less than
`budget_seconds`, and runs Markov chains otherwise. For a few hundred
thousand combinations the enumeration is a matter of a second or two -- with
332 640 combinations and four ASCII libraries, 0.8 s of reading the
libraries and 0.4 s of fitting --, and it leaves nothing out: chains have
nothing to add there. Chains are for the combinations too many to be counted
one by one. A chain walks from combination to combination, a step being one
least-squares fit of the coefficients (about ten microseconds with 16 points
and 4 components, so 4 chains of 12 000 steps take a tenth of a second; a
chain has a thread of its own, so 4 chains use 4 threads whatever is said).
What is slower is the eye, not the fit: whether what the chains say is the
posterior is another matter, and the fit says so on the terminal when its
chains did not converge (section 11). The table of such a fit is not the
posterior: make the chains longer (`solver.mcmc.draws`), start more of them
(`solver.mcmc.chains`), or fit every combination exactly when that can be
done (`--solver enumerate`).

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

The run goes to `run.output_dir` of the configuration — `output`, next to
the configuration, in one written by `michi2 init`; `run_<name>` when none is
named. `--out DIR` (or `--output DIR`) names another for one run: a relative
path is from the working directory, and the directory is made when it is not
there. In it:

```
run.resolved.yaml   the configuration as it was used (the constraints as the core reads
                    them, the prior of the coefficients), and where it all came from: the
                    versions, the commit of the checkout, the checksums of the libraries and
                    of the observation, what was done with the points, the notes. Of an
                    adaptive run, the refined recipes and the libraries of every level are
                    in the same checksums (of the audit afterwards, without going through
                    the directories of the levels)
run.json            the run specification the core was given
input/              the observation file for the core (prepared), the list of filter curves
core/               what the core wrote: spec.json, bestfit.json, posterior.json,
                    samples.json and samples.bin, evidence.json, diagnostics.json
tables/             below
plots/              sed (the figure of the SED plotting script of v05, below),
                    sled (the observation, the best model and its components, the
                    models within chi2_min + delta), chisq (the chi2 distribution of
                    every pair of quantities), corner_grid (when the posterior is
                    spread over enough solutions for it to show anything: the cells
                    of the grid, the style of v05) and corner_density (the same
                    corner in the manner of the corner package of
                    Foreman-Mackey: the density smoothed (never narrower than
                    0.08 of the range the draws span), dashed lines at the 16/50/84
                    per cent of the mass on the diagonal, the draws themselves
                    beneath the density), chains (after chains or nested
                    sampling)
profile/            with --marginal: the fit of the profile the prior is taken from
fit.out,            with --legacy, instead of run.json and core/: the table of the
fit.out.info        fit as michi2 v05 wrote it, and its .info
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
configuration). `outputs.old_tables` says what is written: `false` — neither,
the default, as the `parameters` table has the five numbers of v05 for every
quantity; a number — both while the fit has at most so many solutions, and
over it only the best-fit tables, with a note that says so; `true` — always
both.

**The new tables**, in csv and FITS by default (`outputs.tables`: any of
`csv`, `ascii` -- IPAC, as michi2 v05 wrote its tables --, `fits`; a file a
format, `parameters.csv`, `parameters.fits`, ...):

- `parameters`: a row a quantity: its value at the best solution, its
  interval of chi2 + 1 (this quantity alone, the others left free), how many
  separate ranges that interval has, its quantiles under the posterior (2.5,
  16, 50, 84 and 97.5 per cent; the coefficients and the other quantities
  integrated out), and the five numbers of v05;
- `templates`: a row a template of every component: whether a solution has
  it, its lowest chi2 among those, its share in the posterior;
- `samples`: a row a solution or a draw (chi2, weight, coefficients,
  templates, quantities) — as text (csv or ascii) when there are at most
  20 000 rows;
- `channels`: what was observed against the model of the best solution,
  its components, the residuals;
- `minima`: the local minima of chi2, when the solver looked for them;
- `best_fit_sed.csv`, of a SED fit: the model of the best solution as a
  spectrum, on the union of the grids of the libraries -- the wavelength in
  um (observed frame), the flux density of the model in mJy, then that of
  every component.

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
thread each when `run.threads` is 0. The run directory has `pixels.csv`
(or `pixels.txt`, as `outputs.tables` says) and `pixels.fits` (a row a pixel: its coordinates, its chi2, its evidence, and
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
goes to `results_<name>` next to the table, or to `--out`. The tables of v05,
when `outputs.old_tables` asks for them (`--set outputs.old_tables=true`), are
those the old plotting scripts wrote, byte for byte: the ten of the LVG
demo, the 36 of the Arp 220 run (`tests/test_package_lvg.py`,
`tests/test_package_sed.py`). What is drawn from the table beyond them has no
model from the core, so the model at the points of the observation is made
from the best solution's templates here.

**The SED fitting script of v05, `michi2-run-SED-fitting-v5`, fits by the new
michi2.** Its options and its outputs are as they were: it unpacks the
libraries with `michi2 lib deploy SED`, makes the search of v05 with
`michi2 core legacy` -- as many walkers as `-parallel` --, which writes the
`fit_5.out` of v05 and its `.info`, and the plotting script of v05 reads them
as before; `michi2 sed postprocess fit_5.out` gives the tables and the plots
of the new version from the same fit. So the script needs the package
(`pip install`), or a checkout with its core built, and no michi2_v05. Two
things are not as they were: the draws come from a seeded generator, so that
a run can be repeated (the seed is 1 unless `-seed N`); and the filter curves
are taken only when `filter.list` has one row a point of the observation, as
v05 did in practice without saying it -- the script says so now.

**The way michi2 v05 fitted: `michi2 fit --legacy`.** The search of v05 --
`solver.legacy.sampling` trials out of all the combinations that pass the
constraints (10000 by default), by as many walkers as `solver.legacy.walkers`
(1: the single thread of v05; the table depends on the seed, the walkers and
the sampling, not on the timing) -- and its Levenberg-Marquardt fit, made by
the core. The run directory has the table of v05, `fit.out` and its `.info`,
which the old plotting script reads; the new tables are written in ascii
(IPAC) and FITS, with those of v05 by name. The coefficients are at the values
of that fit, and the chi2 and the coefficients are as the table has them, to
six digits. `--set` goes on top of `--legacy`
(`--legacy --set outputs.old_tables=false`); `--legacy` goes with neither
`--solver` nor `--marginal`, and not with `michi2 batch`.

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
michi2 lib deploy LVG NAME [--into DIR]         # with no name: those a configuration there names
michi2 lib info FILE ...                         # what a library is: its shape, its parameters
michi2 lib check --lib FILE                      # given to michi2-core lib check
michi2 lib convert --in FILE --out FILE [...]    # given to michi2-core lib convert
```

With no name, what a configuration names is unpacked: `michi2.yaml` where they
go, when there is one (`--config FILE`: another) -- of a SED fit or of a fit
of line ladders; with none there, the five libraries of a SED fit.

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

## 9. Making a library: kinds, presets and parameters

`michi2 makelib` makes the libraries. A *kind* of library says what is made
and of what. A kind has *presets* -- complete recipes, YAML files in
`michi2/makelib/presets/<kind>/`, the first of which is made when none is
named -- and *parameters*, which `--set` changes on top of a preset:

| kind | presets, the first the one made when none is named |
|---|---|
| `lvg` | `co_ci_varying_abundance`, `co_ci`, `co_hcn_cs_hcop`, `one_zone_577`, `one_zone_577e`, `one_zone_577f`, `one_zone_577g`, `subbeam`, `subbeam_uniform_sphere`: line ladders, RADEX on a grid |
| `bc03` | `multiage`, `age200myr`, `age400myr`: stellar populations of BC03, of constant star formation |
| `fsps` | `tau_varying`, `const_50myr`, `tau_0p1gyr`, `tau_1gyr`: composite populations of FSPS |
| `fsps_ssp` | `default`: simple stellar populations of FSPS at three ages |
| `mullaney_agn` | `default`: the three types of AGN of Mullaney et al. (2011) |
| `dl07_dust` | `default`: Draine & Li (2007), their files as first published |
| `dl14_dust` | `default`, `fir_40_122um`: the same, their files updated in 2014 -- the second with a third band, 40–122 µm |
| `mbb_dust` | `default`: modified blackbodies, the slope β and the temperature on a grid |
| `fir_thick_dust` | `default`, `lambda_eff_100um`, `lambda_eff_80_100_120um`, `lambda_eff_80_100_300um`: dust grey and thick in the far-infrared |
| `siebenmorgen_agn` | `plain`, `extrapolated`, `single_hotest`, `extrapolated_single_hotest`, `grid`: the models of Siebenmorgen et al. |
| `radio_powerlaw` | `varied_slope`, `single`: power laws of the radio continuum |
| `radio_mm_fir_lines` | `default`, `all_lines`: the lines of the radio, the millimetre and the far-infrared |
| `hfls3_sb` | `default`: the starburst template of HFLS-3 |

```bash
michi2 makelib list                          # the kinds, their presets, and whether the third-party data are there
michi2 makelib list bc03                     # a kind: its parameters, and what its default preset has for them
michi2 makelib bc03                          # the default preset
michi2 makelib bc03 --preset age200myr
michi2 makelib bc03 --set ebv=0,2,0.1 --set ages=0.1,0.5 --name my.lib --out DIR --formats ascii,fits
michi2 makelib lvg --radex /path/to/radex --processes 8
michi2 makelib all --out DIR                  # every preset, made whole: the libraries ready-made
michi2 makelib bc03 --recipe mine.yaml       # a preset changed by hand, or what the wizard saves
michi2 makelib                               # the wizard
```

A parameter is given to `--set` as `NAME=first,last,step` (a line of values)
or `NAME=a,b,c` (the values one by one); one that is a single value takes
one, and one that is a flag takes `true` or `false`. A value written as YAML
-- starting with `[` or `{` -- is taken as a recipe would have it, so that
three values one by one are `[a, b, c]`; the three of a line may be an expression
(``wavelength=log10(3.0),6.01,0.01``, ``t_dust=1,2,1.0/19.0``). Some parameters name what there is
-- the ages of BC03 among those it printed (`ages`), the time scales FSPS was
run for (`tau`), the minimum radiation fields and the mixtures of PAHs of
Draine & Li (`umin`, `qpah`), the values on the five axes of the grid of
Siebenmorgen et al. (`grid.r`, `grid.vc`, …) --, and a value that is not
among them is refused with the list of those there are. The lines of
`radio_mm_fir_lines` are named as CrabPdBI names them, the brackets of the
ions may be left out (``lines=CO(1-0),CII(1-0)``); a list of them that begins
with `[` is written as YAML: ``--set "lines=['[CII](1-0)']"``. A number with
zeros in front is the decimal it looks like (`grid.r=0300` is 300), where
YAML would read an octal. Any other key of the recipe is set as before, its
value read as YAML: `--set ebv.last=2.0`. `--name` is the name
of the library, `--out` the directory (`makelib_output` unless said), and
`--formats` the formats; `lvg` has `--radex`, `--data-dir`, `--processes` and
`--keep` too, the others `--models`. The header of the library says the
recipe and every `--set`.

**Lines.** The frequencies of the lines of the radio, the millimetre and the
far-infrared, the lines within a range of frequencies, and the flux of a line
and its luminosities turned into one another are those of CrabPdBI, which is in
the package as `michi2.pdbi` (`from michi2 import pdbi`; its page says what it
has, and how it is as it was in Crab.Toolkit.Python). The kinds of library that
make templates of lines call it.

**The wizard.** `michi2 makelib` alone asks for a library in three steps, on
the standard input: the kind, with whether the third-party data it reads are
there; its preset and its parameters -- Enter keeps them all, `name values`
changes one (`ebv 0,2,0.1`; three values one by one are written as YAML,
`lambda_eff=[80, 100, 120]`, as on the command line), `name` alone says what it is, and after every
change it says how many templates the library has (for line ladders, how many
runs of RADEX, and about how long they take) --; and where the library goes,
under what name, in what formats. It ends with the command line that makes
the same library, offers to save what was answered as a recipe (`--recipe
FILE` takes it), and asks whether to make it then.

The kinds, their presets and their parameters are above; the third-party
data they read are next, then the line ladders at large, then how to add a
kind. The libraries of SED templates are in section 10, the command line in
section 11.

### The third-party data

**The models do not come with michi2.** They are what their authors
distributed -- RADEX and the files of molecular data of LAMDA; BC03 (Bruzual
& Charlot 2003; Charlot & Bruzual 2016) and FSPS (Conroy, Gunn & White 2009;
Conroy & Gunn 2010), which have to be run once and their output kept; the
files of Draine & Li (2007), table 3 of Mullaney et al. (2011), the models of
Siebenmorgen et al. and the template of HFLS-3, which are downloaded --, and
they are in the *third-party data*: one directory in a fixed layout, by
which the recipes find their files by themselves. `michi2 makelib setup`
fills it:

```bash
michi2 makelib setup                    # from make.libs, where it is on the machine
michi2 makelib setup --from DIR         # make.libs is elsewhere
michi2 makelib setup --download          # the archive of the data as published, its SHA-256 checked; with a link, another archive
michi2 makelib setup --pack FILE.tar.gz # the data that are there, into the archive --download unpacks
```

The directory is `data/third_party/` of a checkout -- not in the repository,
not in the wheel --, else `~/.michi2/third_party`, or what
`$MICHI2_THIRD_PARTY` names. Of make.libs, `setup` copies what the libraries
read and nothing of what the runs left, and does not change make.libs; it
prints a table of what is there. Run again, it copies nothing of what is
there (`--force` writes over it); `--only radex,dl07` takes some of the data;
`--with-programs` adds BC03 and FSPS themselves, to run them again.

`--pack` writes the archive that `--download` unpacks: every group that is
all there, with the `README.md` of the data, which says of each item whose
it is and what to cite. The same data give the same archive, so the
SHA-256 that `--pack` prints is published with the link and given to
`--download` as `--sha256 HEX`. With no link, `--download` takes the
archive of the data as published with michi2, and checks the SHA-256 it
is known by; its link is in [models.md](models.md) too. The executables of
RADEX are for macOS on arm64 and on x86_64 and for Linux on x86_64, and
each needs the Fortran runtime of the machine it was built on (that of
Homebrew's gcc on arm64; `libgfortran5` on Linux); where that is not at
hand, RADEX is built from `src/` by its Makefile, with gfortran. On a
machine that has no RADEX of the uniform sphere, `setup` builds it from
its source.

| in the third-party data | what is in it | in `make.libs` it is |
|---|---|---|
| `radex/` | RADEX for macOS on arm64 (`bin/radex`), for macOS on x86_64 (`bin_mac/`) and for Linux on x86_64 (`bin_linux/`); its source; the source of the RADEX of the uniform sphere; `data/`, the files of molecular data of LAMDA | `01_RadiativeTransferCode/RADEX/` |
| `bc03/` | a spectrum of constant star formation at each age (`out_constant_SFH_wave_flux_at_*.txt`) and the table of the ages and masses | `BC03_output_files.zip` in `02_Make_Lib_SED/BC03_Constant_SFH_at_multiple_ages/` |
| `fsps/csp/` | the runs of FSPS with composite populations, a directory a run, with `CSP*.out.spec` in it | `01_SED_Models/FSPS/fsps_csp/` |
| `fsps/ssp/` | the runs with simple stellar populations (`SSP_*.out.spec`) | `SSP_Padova_BaSeL_Chabrier_allZ.tar.gz` in `01_SED_Models/FSPS/fsps_ssp/` |
| `dl14/` | the files of Draine & Li updated in 2014: `U0.100_0.100_MW3.1_000/spec_1.0.dat`, … | `01_SED_Models/DL07_2014_updates/dl2014/` |
| `dl07/` | their original files: `U0.10/U0.10_0.10_MW3.1_00.txt`, … | `DL07spec.tgz` in `01_SED_Models/DL07/` |
| `mullaney/` | `Mullaney_AGN_table3.txt` | `01_SED_Models/MullaneyAGNspec/` |
| `hfls3/` | the starburst template of HFLS-3: `sed_z101_U101_radio.Riechers.txt` | `02_Make_Lib_SED/HFLS-3_SB_Template/` |
| `siebenmorgen/` | the 3600 models of Siebenmorgen et al.: `R0300_Vc015_Ac0000_Ad0000.th1`, … | `agnsed.zip` in `01_SED_Models/AGN_Siebenmorgen/` |

What the directory holds altogether is in its `README.md`, with where each
item comes from and what to cite; RADEX is in the next subsection.

**The libraries, ready-made.** `michi2 makelib all` makes every preset of
the package whole -- the third-party data are needed, and the line ladders
take minutes of RADEX -- into `<out>/<kind>/<preset>/`, in FITS unless
`--formats` says else, and writes `index.tsv` under `--out`: a library a
row, with what it has, its SHA-256 and the command that makes it. Those
who have no RADEX, FSPS or BC03 at hand can take libraries so made
instead of making them: an archive of them is published with the archive
of the data, at `cosmos.ac.cn/michi2/` ([models.md](models.md)), and a
library is given to a fit by its file. The line ladders in it are those
of one build of RADEX: their weakest lines differ in the last digits from
those of another build.

The models can be elsewhere too: the directory is then `--models DIR`, or
`$MICHI2_SED_MODELS`, or `models:` in the recipe, in the layout above or in
one of one's own when the recipe is; a relative one is relative to where it
is given (the recipe, or the command line), and a file named in a recipe is
relative to it. The radio power laws, the modified blackbodies and the dust
grey and thick need nothing, nor the lines of the radio, the millimetre and
the far-infrared, which CrabPdBI -- in the package -- calibrates; the HFLS-3
template reads `hfls3/`, a table of 1985 wavelengths and fluxes, and the
models of Siebenmorgen et al. `siebenmorgen/`. Where each model
comes from, how it is built and what was run for the libraries of v05 is in
[models.md](models.md).

### Line ladders

A library of line ladders is RADEX (van der Tak et al. 2007) run on every
point of a grid, gathered into a library. A *recipe* says how: a YAML file
with the grid, what RADEX is asked at a point of it, the species, and the
columns of the library. The presets of `lvg` are the SuperMongo recipes of
`make.libs` in Python:

| preset | what it makes |
|---|---|
| `co_ci_varying_abundance` | CO and C I with [C I]/[CO] on a grid: the library of the line-ladder demo (section 3) |
| `co_ci` | CO and C I with fixed abundances, at z = 2.125 |
| `co_hcn_cs_hcop` | CO, HCN, CS and HCO⁺, the ratios of the last three to CO on a grid: no library made with its macro was kept |
| `one_zone_577` | CO and C I of one cloud whose radius follows from its column and its density, and whose line width from both: `lib_one_zone_model_577_z6.000.lvg` |
| `one_zone_577e`, `one_zone_577f`, `one_zone_577g` | the same model as the later macros had it: a sphere, the line integrated as a Gaussian, `nu_rest` a column; `f` and `g` with another line, `g` to 200 K (no library was made with it) |
| `subbeam`, `subbeam_uniform_sphere` | the model of `one_zone_577` on a grid wide in the density and short in the temperature; the second for a uniform sphere |

```bash
michi2 makelib lvg                                   # RADEX of the third-party data (above: `michi2 makelib setup`)
michi2 makelib lvg --preset co_ci --radex /path/to/radex --data-dir /path/to/data
michi2 makelib lvg --recipe my_recipe.yaml --out DIR --processes 8 --set redshift=0.05 --formats ascii,fits
michi2 makelib lvg --set grid.X_CICO=0.05,2,0.5 --set model.dvddr=8.0 --set grid.log_T_kin=log10(5),log10(200),0.1
michi2 makelib lvg --preset one_zone_577 --set redshift=0.0 --name lib_one_zone_model_577_z0.000
michi2 makelib lvg --preset subbeam_uniform_sphere
```

**The cache of the runs.** Every run of RADEX is kept by its content in
`~/.michi2/cache/radex` (`$MICHI2_CACHE` says where), keyed by what RADEX
reads, the molecular data by their content, RADEX by its own bytes and this
code — the same key, the same lines out. A library made again of what once
was made (the refinement of another level, the same window, a fit run again)
runs RADEX for nothing; the log says `from the cache: N; RADEX ran: M`.
`--no-cache` runs everything again (`$MICHI2_NO_CACHE=1` the same), and the
refined libraries of an adaptive fit go through the cache as well.

**The one-zone model.** In the presets from `one_zone_577` on, a point of
the grid is a cloud by its column N_H2, its density n_H2 and its
temperature. Its radius is R = N_H2 / n_H2 / 2 (with N_H2 / 3e18 in pc)
and its line width that of a virialised cloud, 5.77 (N_H2 / 62e20)^½
(R / 40 pc)^½ (Sun+2018, Eq. 13), cut to what RADEX takes, 1e-3 to 1e3
km/s; dv/dr is the width before it is cut over 2R, as the macro had it.
The fluxes are those of the square of the thickness of the cloud at 10 Mpc,
at every redshift, in `one_zone_577` and `subbeam`; in the later macros
those of the section of a sphere of half that thickness, at the luminosity
distance of the redshift from z = 0.5 on. A library has 8,784 to 38,064
points of the grid, two runs of RADEX each: two to seven minutes. Where
the line is cut to 1e-3 km/s RADEX refuses to run -- its least width is the
single-precision 1e-3, which is above the double --: `one_zone_577f` and
`one_zone_577g` have 0 there, as the library of `make.libs` has, and say
so in their header.

The parameters of `lvg` are the axes of its grid and the constants of the
model of a point of it, with the redshift, the distance and the geometry.
An axis may be
given as an expression (`log10(5)`): the commas within parentheses are not
separators.

**RADEX is not distributed with michi2.** It is the radiative transfer code
of van der Tak et al. (2007); its public version (`30nov2011`) is to be had
from the page of its author, https://personal.sron.nl/~vdtak/radex/ . It
builds with `gfortran -O2` by its Makefile, with nothing else, and
`method = 2` in `radex.inc` is the geometry the recipes here are for (an
expanding sphere: the LVG approximation); `method = 1` is a uniform sphere,
which `geometry: uniform_sphere` in a recipe runs (`radex_uniform_sphere`,
built by `setup` from the source beside the other, with gfortran, when the
machine has none). The files of molecular data are
those of LAMDA (https://home.strw.leidenuniv.nl/~moldata/). Where RADEX and
its data come from and how it is built is in [models.md](models.md).

`michi2 makelib setup` (the third-party data, above) puts both in the third-party data of
the checkout, in `radex/`, and a recipe finds them there by itself. Said
otherwise, `--radex` is the executable, or `$MICHI2_RADEX`; `--data-dir` the
directory of the files of molecular data, or `$MICHI2_RADEX_DATA`, else
`../data` next to the executable. The library of the demo takes 6273 runs of
RADEX, 11 s with twelve at a time on a laptop.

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
  cosmology they were computed with is not recorded), 10 Mpc at and below
  z = 0.0025 as the recipes took it; `{calc_lumdist: 0.5}` is the table
  from that redshift on and 10 Mpc below, as the macros of the one-zone
  model had it.
- `grid`: the parameters that are independent, **the slowest first** (the
  order of the loops in the recipes of `make.libs`); a list of values, or
  `first`, `last`, `step`.
- `model`: what is evaluated at a point of the grid, in this order. RADEX is
  asked for `T_kin`, `T_background` and `line_width`, so they are there or on
  the grid.
- `geometry`: `lvg` (the default) or `uniform_sphere`: which RADEX is run
  when the recipe does not say `radex:`.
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
  `timeout_seconds`, `on_failure` (`stop`, `nan` or `zero`),
  `on_nonconvergence`, `keep_work`.

An expression has numbers, `pi`, the names it is given, `+ - * / **`, and
the functions `sqrt`, `exp`, `log`, `log10`, `abs`, `min(a, b)`, `max(a, b)`,
`clip(value, lowest, highest)` and `sig(value, digits)` (the value rounded
to so many significant digits). In a mapping written with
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
`nan` writes the library with NaN where the run failed, said in its header;
`zero` writes 0 where the lines of the run are, as the recipes of
`make.libs` wrote a run that failed. The record of the runs is written
either way.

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

`python -m pytest tests/test_makelib.py`, with `MICHI2_RADEX` set or the
third-party data in place, makes the library of the demo and compares it
with the one in `demo/`: every line above
1 mK is the same to the last digit printed. The lines below are what RADEX
calculates to round-off (T_RJ under a microkelvin), and the library of the
demo was made with another build of RADEX: there a quarter of them differ in
the last digits, by at most 1e-9 K. With the build that made a library, a
recipe gives it back row for row.

The presets of the one-zone model are held against the 22 libraries that
`make.libs` keeps of them (`tests/test_makelib_one_zone.py`, which needs
`make.libs`). Their whole grids were compared once in making them: 552,096 runs
of RADEX, 5,244,912 rows. In the 4,334,213 lines that RADEX calculates to more than
round-off, every column the package computes itself is the same text; of
RADEX's own four (the flux, tau, T_ex, T_RJ) at most 695 are not, by 9e-4 at
most -- those libraries were made with other builds of RADEX. The other
rows, a sixth, are what RADEX calculates to round-off; a third of them
differ in their last digits. The ten libraries below the beam (2019-09 to
2020-01) were made with the line of Sun+2018 Eq. 12 (`--set
model.width_raw=...` gives it back), and four of those for a uniform sphere,
made before 2019-10-05, have their fluxes and their masses of H2 a million
times too large.

### Adding a kind

A kind is one file, `src/michi2/makelib/_kinds/<kind>.py`, with three things
in it, and is known to the command line by being registered once. A new
library of line ladders is not a new kind: it is a new preset of `lvg`, a
recipe like the one above.

1. **The builder**: the class that reads a recipe of the kind and makes the
   library. For a library of SED templates it is a subclass of
   `_assemble.Recipe` with `kind` (the name of the kind), `KEYS` (the keys a
   recipe of the kind takes: `COMMON` and its own), `__init__`, which reads
   the recipe and refuses what is wrong with it by a `RecipeError` that says
   what and why, and `build()`, which reads its models and returns what
   `self.one(...)` gives: one library, of an array of wavelengths, an array of
   fluxes (a template a row) and the parameters -- each a `Parameter`, with
   its text in the header, its unit, its note and the printf `format` of its
   column, and an array of values, one a template. A file of the models is
   had with `self.file(name, what)`: it is looked for where the models are
   (`--models`, `$MICHI2_SED_MODELS`, or the third-party data) and remembered
   for the record of the library. `hfls3_sb.py` is the smallest example.
2. **The declaration**: `KIND = Kind(name, text, builder, groups, settings,
   default=..., count=...)`. `text` says in a line what the library is (the
   wizard and `list` print it). `groups` names the groups of the third-party
   data it reads (`_third_party.GROUPS`; none for a kind that computes its
   templates or reads nothing). `settings` are its parameters, a `Setting`
   each: the `name` as `--set` names it (a key of the recipe), what it is and
   in what `unit`, the `form` (`range`: first, last, step; `list`: the values
   one by one; `one`; `flag`), `among` when there are but some values (the
   others are refused with the list of them), and `default`, what a recipe
   has that does not say it. `default` names the preset made when none is;
   `count` says of a recipe, in a line, how many templates its library has.
3. **The presets**: YAML files in `src/michi2/makelib/presets/<kind>/`, a
   recipe each; the first by name is the one made when none is named, unless
   `default` says.

To register it, `_kinds/__init__.py` gains its import, its `KIND` in
`KINDS` (the order there is that of the command line) and, for a library
of SED templates, its builder in `BUILDERS`, under the `kind:` its recipes
say (`sed.<kind>`).

What else a kind brings with it:

- a group in `_third_party.GROUPS` when it reads data no kind reads yet --
  where make.libs has it, the files that are there when it is all there, and
  its directory under the root --, with a row in `data/third_party/README.md`
  and in the table above, and a section in [models.md](models.md);
- its presets in the baseline of the digests (`python
  tests/baseline/make_makelib_digests.py`; a grid that is minutes long is
  digested on a slice of it, `SLICES` in the script);
- tests: the kind on inputs made for the test, by formulas written out, in a
  file of its own; and the lists in `tests/test_makelib_kinds.py` (the kinds,
  their parameters, what is refused), `tests/test_makelib_sed.py` (the
  presets of every kind) and `tests/test_makelib.py`;
- a row in the table of this section and in `README.md`.

## 10. Making a library of SED templates

A library of SED templates is what the models printed, read as a *recipe*
says: the spectra of BC03 and FSPS dimmed by the law of Calzetti et al. (2000)
on a grid of E(B−V), the dust emission of Draine & Li (2007), the AGN spectra
of Mullaney et al. (2011) and the models of Siebenmorgen et al., power laws
of the radio continuum, modified blackbodies and dust grey and thick in the
far-infrared, the lines of the radio, the millimetre and the far-infrared, the
starburst template of HFLS-3. A library is
rest-frame (the `(1+z)` of the formula in its header is applied in the fit),
so nothing of a redshift goes into it. The kinds are those of the table in
section 9, and their presets are in `michi2/makelib/presets/<kind>/`: each is
one of the libraries that were made before -- most came with michi2 v05;
`tau_varying` of `fsps` is the library of 2025; the modified blackbodies, the HFLS-3
template, the three other grids of the dust grey and thick and the two libraries
of the hottest model of Siebenmorgen et al. are those of make.libs, and the grid
of its models was never made whole --, and gives it back (the last subsection
but one).

| kind: preset | what it makes |
|---|---|
| `bc03`: `age200myr`, `age400myr` | BC03, constant star formation at one age; E(B−V) from 0 to 1 |
| `bc03`: `multiage` | BC03 at ten ages from 0.1 to 1 Gyr; E(B−V) from 0 to 1.3; keeps the flux before the attenuation (section 8) |
| `fsps`: `tau_1gyr`, `tau_0p1gyr` | FSPS, star formation declining with a time scale, at ten ages |
| `fsps`: `const_50myr` | FSPS, constant star formation up to 0.05 Gyr, at half the solar metallicity |
| `fsps`: `tau_varying` | FSPS at 15 time scales τ from 0.1 to 1.5 Gyr, 20 ages each; the library of 2025, its fluxes in units of 1e10 L☉/Hz |
| `fsps_ssp`: `default` | FSPS, simple stellar populations at three ages |
| `dl07_dust`: `default` | Draine & Li (2007), their original files: `lib.DL07.HiExCom` and `lib.DL07.LoExCom` |
| `dl14_dust`: `default` | Draine & Li, their files updated in 2014: `lib.DL07UPD2010.HiExCom` and `lib.DL07UPD2010.LoExCom` |
| `dl14_dust`: `fir_40_122um` | the same with a third band, the flux over 40–122 µm (`lgLFIR122`): `lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122.HiExCom` and `.LoExCom` |
| `mbb_dust`: `default` | modified blackbodies, β from 1.5 to 3.2 (18) and T from 10 to 100 K (46), `lib.dust.MBB`; made in 2019, not shipped with v05 |
| `fir_thick_dust`: `default` | dust grey and thick, λ_eff from 80 to 200 µm (10), β from 1.6 to 2.4 (9), T from 10 to 100 K in log10 (20): `lib.FIR.optical.thick.graybody.dust` |
| `fir_thick_dust`: `lambda_eff_100um`, `lambda_eff_80_100_120um`, `lambda_eff_80_100_300um` | the same on the three other grids the scripts of 2023 had; libraries that were not kept |
| `siebenmorgen_agn`: `plain` | four models of Siebenmorgen et al., the coldest to the hottest, on the 473 wavelengths of their files: `lib.SiebenmorgenAGN` |
| `siebenmorgen_agn`: `extrapolated` | the same four put by a spline in log10 on 281 wavelengths from 1 nm to 10 mm, extrapolated beyond the models: `lib.SiebenmorgenAGN.Extrapolated` |
| `siebenmorgen_agn`: `single_hotest`, `extrapolated_single_hotest` | the hottest of the four alone, as in the two above; libraries that were not kept |
| `siebenmorgen_agn`: `grid` | every model of the grid, 3600, on the wavelengths of its file; ``--set grid.r=300,1000`` and the like choose a part of it; never made whole before |
| `mullaney_agn`: `default` | the three types of AGN of Mullaney et al. (2011) |
| `radio_powerlaw`: `varied_slope`, `single` | power laws of the radio continuum, the slope on a grid or one |
| `radio_mm_fir_lines`: `default` | the lines of the radio, the millimetre and the far-infrared, each a Gaussian: 3 widths by 2 starburstinesses, `lib.Radio.mm.FIR.lines` |
| `radio_mm_fir_lines`: `all_lines` | the same with every line CrabPdBI has from 30 µm to 1 mm: 23 today, where the library of 2018 has 19 |
| `hfls3_sb`: `default` | the starburst template of HFLS-3, `lib.HFLS-3_SB`; made in 2017, not shipped with v05 |

```bash
michi2 makelib setup                             # once: the third-party data, where the recipes read them
michi2 makelib dl14_dust
michi2 makelib dl14_dust --models /path/to/the/models
michi2 makelib bc03 --set ebv=0,2,0.5 --set ages=0.1,0.5 --name mine --out DIR --formats ascii,fits,hdf5
michi2 makelib fsps --set tau=0.5,1.0,1.5
```

What is written, into `--out` (`makelib_output` unless said): `<name>.SED`,
`<name>.fits`, `<name>.fits.gz` or `<name>.h5`, by `formats` of the recipe
(`--formats` in its place). It is the same library in all of them, to the
digit: every number is written as the ASCII format prints it, and the other
formats hold that. The twenty-nine presets take about 57 seconds together on a
laptop; the largest is the grid of the models of Siebenmorgen et al. (3600
spectra of 473 wavelengths, 136 MB in ASCII); the largest library that was
shipped, `tau_varying` of `fsps` (1800 spectra of 1963
wavelengths), is 417 MB in ASCII and 28 MB in FITS or HDF5; the one of dust
grey and thick (1800 spectra of 1000 wavelengths) 164 MB and 14 MB. The first lines of
the header are the record, as for a library of line ladders (section 9): the
date, the version of michi2, the recipe as it was read and its SHA-256, a
`SET =` line for every `--set`, and an `INPUTSHA =` line for every file that
was read, its SHA-256 and its path in the directory of the models.

### The recipe

The recipe of each kind is in the table above; these are its parts. `kind` is
`sed.` and one of the eleven below, `name` is the name of the files, `formats`
and `models` as in section 9. A list of values can be written out, or as
`first`, `last`, `step`; a number that YAML does not read as one (`2e5`: it
wants a sign, `2.0e+5`) is a number all the same, and the three of a line may
be an expression in quotes (`'120.0/9.0'`, `'1.0/19.0'`): ten points from 80
to 200 µm, or twenty from 10 to 100 K in log10, are such lines.

- `sed.bc03`: `metallicity`; `spectra`, a list of the files of BC03, each with
  its `age_myr` -- or all of them by a `table` with, a row a spectrum, the age
  in yr, the stellar mass, the SFR and the mass returned to the gas; `sfr`
  (1 M☉/yr) when there is no table; `ebv`; `flux_unattenu`, to keep the flux
  before the attenuation as a parameter of every wavelength.
- `sed.fsps_csp`: `metallicity`; `spectra`, the runs of FSPS, each with its
  `tau` in Gyr when there are several; `ages`: `every` (one age in so many of
  a run, from the first), `last` (the last age too; true), and `until`, the age
  of the system in Gyr, of the ages taken none beyond it but the first one past
  it; `ebv`; `scale`, what everything is multiplied by (1).
- `sed.fsps_ssp`: `spectra`, a run of FSPS with its `metallicity` each;
  `ages`: `every`, and `keep`, the ages in Gyr wanted, each taken as the one
  of the run nearest to it (within a per mil); `ebv`.
- `sed.dl07`: `layout` (2014 or 2007) and `directory`; `umin`, as text, as the
  directories are named; `qpah` and `dust_to_gas`, as many of one as of the
  other; `codes`, how the original directories name the qPAH (00 to 60);
  `alpha` (2.0), the exponent of the distribution of the radiation fields of
  the high-excitation component; `bands`, named as their parameter, the flux
  integrated over two wavelengths as log10 -- a third one, `lgLFIR122` over
  40–122 µm, in the preset `fir_40_122um` --; `step` of that integral (0.005;
  0.0001 in both presets of this kind);
  `dgr_column`, whether `fGDR` is a column (true for the files of 2014). Two
  libraries are made, `<name>.HiExCom` and `<name>.LoExCom`.
- `sed.mullaney_agn`: `table`; `types`, the column of the table for each type
  of the library (3, 2, 4); `prepend`, the three points at shorter wavelengths;
  `band` over which Lbol is integrated; `step`.
- `sed.radio_powerlaw`: `slopes`; `wavelength`, the grid in log10 of the
  wavelength in µm; `normalised_at`, where every power law is 1 mJy.
- `sed.mbb_dust`: `beta`; `t_dust`, the temperatures in K; `wavelength`, the grid
  in log10 of the wavelength in µm; `kappa_850`, the mass-opacity of the dust at
  850 µm in cm² g⁻¹ (1.5); `band`, the two wavelengths of `L_dust` (8 and 1000
  µm). The flux is B_ν(T) (ν/ν_850)^β κ_850 for a solar mass of dust a megaparsec
  away, in mJy per solar mass per Mpc²; `L_dust` is its integral over `band`,
  the trapezoid rule on the wavelengths of the library, in L☉ per Mpc².
- `sed.fir_thick_dust`: `lambda_eff` in µm; `beta`; `t_dust`, the grid in log10 of
  the temperature in K; `wavelength`, as above; `kappa_250`, the mass-opacity at
  `lambda_0` (6 cm² g⁻¹ at 250 µm); `band`, the two wavelengths of `lgLIR` (8 and
  1000 µm). The opacity is κ = κ_eff (1 − e^(−(ν/ν_eff)^β)) with κ_eff =
  κ_250 (ν_eff/ν_0)^β: it grows as (ν/ν_eff)^β up to λ_eff, where the optical
  depth is one, and stays there. `lgLIR` is the log10 of Σ Δν S_ν over `band` in
  mJy GHz per solar mass per Mpc² (divide by 40.31970 for L☉ per Mpc²), each
  wavelength standing for its distance to the next one in frequency.
- `sed.hfls3_sb`: `table`, the table of HFLS-3 (`hfls3/sed_z101_U101_radio.Riechers.txt`,
  its first column the wavelength in µm and its second the flux); `smooth`, the
  width in points of the running mean the wavelength times the flux is made into
  (13; 1: none). One template, without a parameter.
- `sed.siebenmorgen_agn`: the models named one by one in `spectra`, as their
  files are (`R0300_Vc015_Ac0045_Ad0030.th1`: the radius 300, the filling
  factor 1.5, the depth of a cloud 0.45, the depth of the disk 30, the angle
  1) -- or chosen on `grid`, the values on the five axes as the library has
  them, every combination of them being a model: the radius the slowest and
  the angle the fastest; a recipe that has a `grid` chooses on it whatever
  `spectra` says, and `grid: null` is no grid. `AGN_TYPE` is the number of
  the model in the list. Without `extrapolate` a spectrum is the model on
  its own wavelengths, a flux that is not positive put at `floor` (1e-90
  mJy). With it the spectrum is a natural cubic spline of the model in
  log10 put on `wavelength`, a grid in log10 of the wavelength in µm; short
  of the model the flux is `floor` (1e-99 mJy in the preset), beyond the
  model it falls from the last point as the wavelength to the power
  `-slope` (3.8); and `cut`, two wavelengths within which the first model
  is kept before (0.02–200 µm in the preset, as the macro cut its first
  type). `Lbol` is the flux integrated over `band` (1–1000 µm) with the step
  `step` (0.005), in L☉ per Mpc², and the flux is normalised to it; the
  library of 2018 printed it with seven significant digits, and prints it so
  when the spectra are not extrapolated, in the exponent form otherwise.
- `sed.radio_mm_fir_lines`: `lines`, the lines named as CrabPdBI names them
  (`CO(1-0)`, `[CII](1-0)`, `[OI](3P1-3P2)`, `H2O(3_{1,2}-2_{2,1})`; the
  brackets of the ions may be left out), or `all`: every line CrabPdBI has
  within `range` in µm, the faint ones (HCN) left out; `linewidth`, the full
  widths at half maximum in km/s; `starburst`, the starburstinesses;
  `ir_color` (0.6), the IR colour of the calibrations, to which the
  starburstiness is added; `velocity` (2500 km/s), how far on either side
  of its centre a line is drawn; `resolution` (10 km/s), the step of the
  velocity grid; `wavelength`, a grid in log10 of the wavelength in µm
  with no flux, between the lines; `redshift` (3) and `l_ir` (1e12 L☉),
  what the library is made for: its wavelengths and fluxes are divided by
  1 + z, and `z`, `dL` (the luminosity distance in the cosmology of
  CrabPdBI) and `LIR` are parameters, that a fit may undo it.

### What is kept of the old scripts

The libraries are made as the IDL programs and the SuperMongo macros of
`make.libs` made them, in double precision:

- The law of Calzetti et al. (2000) as the macros wrote it: one polynomial
  below 0.63 µm, the other from 0.63 µm to 1 cm, none beyond and where the law
  would be negative (beyond 3.1 µm, where it is not measured); no flux below
  1e-30. At 0.63 µm itself it is the second polynomial, as the macros had it
  written; the libraries that were shipped have the first one there, because
  SuperMongo reads the literal `0.63` a hair above 0.63 (decided 2026-12-12).
- `lgLTIR`, `lgLFIR` and `Lbol` as the macro `calc_ltir` gave them: νf_ν put on
  a grid equally spaced in log10 ν by a natural cubic spline, summed with the
  step -- each point standing for a whole step, not a trapezoid --, and
  divided by 40.31970, the mJy GHz per Mpc² that are one L☉ per Mpc². Being
  such a sum, the result depends on the step: with the 0.0001 of the files
  updated in 2014 it is within a part in 1e4 of the integral (4e-5 in
  log10); with the 0.005 of the original files of Draine & Li and of the AGN
  it is off it by up to 0.3% (0.0013 in log10) and by 0.006%. The recipes
  keep the steps the old libraries were made with, so that their values come
  back; `step: 0.0001` in a recipe gives the integral.
- The modified blackbodies as the script of 2019 computed them, with what
  astropy 2 to 3 gave it: h and k_B of CODATA 2014, the solar mass as the
  nominal GM☉ over G of CODATA 2014 (1.98847541533e33 g), the megaparsec as the
  au over tan of a second of arc. The dust grey and thick as the script of 2023
  did, with what astropy 5 gave it: h and k_B of CODATA 2018, the solar mass as
  the nominal GM☉ over G of CODATA 2018 (1.9884098707e33 g), the megaparsec of
  IAU 2015. These are written out in `_kernel.py`, that a library does not
  move with the version of astropy. **The solar mass of the first library is
  larger than that of the second by 3.3e-5** (G changed between CODATA 2014 and
  2018): the flux per solar mass of dust of the two kinds is not on the same
  scale. The mass, the opacity, the 1e26 of the Jy and the square of the
  distance are multiplied into one factor before they meet the black body,
  that no number is lost on the way: the flux is 0 only where eˣ − 1
  overflows, x = hν/kT above 709.78. The opacity of the dust grey and
  thick is 1 − exp(−τ) as −expm1(−τ), without the subtraction: with it,
  as the script of 2023 wrote it, the last digit of a few numbers at
  the longest wavelengths depended on the platform (the digest of the
  library differed between a Mac and Linux).
- In the headers of the old libraries a parameter that is not on the grid
  was called non-independent, whatever it was; the header of a library now
  says of each whether it is the same for every template or a value for
  each template that the others determine (as `R` is by `AGN_TYPE`, or
  `Lbol`). The extrapolated library of Siebenmorgen et al. says that beyond
  the models the flux falls as the frequency to the power −2: the macro
  makes it fall as the wavelength to the power −3.8, and so does the
  preset.
- The HFLS-3 template as the macro of 2017 made it: the wavelength times the
  flux of the table, a running mean of 13 points in which the first and the last
  number stand in for what lies beyond them.
- The models of Siebenmorgen et al. as the macros of 2018 made them: the
  flux through the logarithm and back; `Lbol` by `calc_ltir` over 1–1000 µm
  with the step 0.005. The library that was shipped has 1e-90 mJy where a
  model has no flux, and the preset keeps it so (the macro says 1e-99
  today: it was changed after the library was made, and 1e-99 is what the
  extrapolated library has short of its models).
- The lines as the script of 2018 drew them: each a Gaussian of its width
  with the flux the calibrations of CrabPdBI give it, the lines put on one
  array of wavelengths, a grid with no flux between them; made for 1e12 L☉
  at z = 3 and divided by 1 + z; the IR colour 0.6 + starburstiness. The
  library that was shipped has the nineteen lines CrabPdBI had in 2018;
  CO(11-10) to CO(14-13) came later, and the preset `all_lines` has them.
  The library made now has the columns of the one that was shipped and its
  rows in another order: there the starburstiness varied fastest with the
  width the first parameter, which the format does not allow (the first
  parameter is the one that varies fastest), and `michi2 lib check` says
  so of it; here the width varies fastest.
- Three mistakes of the old headers are corrected in the text, not in the
  numbers: the MultiAge library of BC03 said `*(1+z)` where the fit has
  `/(1+z)`; the libraries of Draine & Li said that `lgLTIR` was in mJy·GHz
  where it is in L☉ per Mpc²; the libraries of FSPS said `PAR4` for the
  sixth parameter; the modified blackbodies said that `L_dust` was
  integrated over 1–1000 µm (it is 8–1000 µm) and called their flux Jy (it is
  mJy); the library of dust grey and thick calls its last parameter `lgMdust`
  where the column is `Mdust`, 1.000. The other comments of the header are the same in every
  library now (`the column of this parameter`, `values on the grid`), where
  the old ones had their own wording each.

### Against the libraries that exist

`MICHI2_SED_MODELS=/path/to/the/models python -m pytest tests/test_makelib_sed.py`,
or the same without the variable when the third-party data are in place,
makes the fifteen libraries of `data/lib_SED` again and compares every row
with them (without either, these tests are skipped):

| libraries | rows the same to the digit | what differs |
|---|---|---|
| the two of the radio, Mullaney AGN, the six of Draine & Li | all | nothing: SuperMongo alone made them |
| the AGN of Siebenmorgen et al. on the wavelengths of its models | all | nothing |
| the AGN of Siebenmorgen et al. extrapolated | all but 5 fluxes in 1124 | beyond the models, by one in the last digit: the logarithm and the powers of SuperMonkey and those of numpy part in the tenth digit there (the macro, run in SuperMonkey today, gives the old library exactly) |
| the three of BC03 | 77% – 82% | at 0.63 µm the flux, by 2.3% at E(B−V) = 1 and 3% at 1.3 (the law above); everything else in the last digit printed (3% of the numbers), IDL having read the models in single precision |
| the three of FSPS with composite populations | 40% – 79% | in the last digit printed (3% – 8% of the numbers): the wavelength as IDL kept it in single precision, 745 Å being 0.07449999 µm, which the law turns into a part in 1e5 of the flux in the far ultraviolet at the highest E(B−V); and the SFR of ages past the star formation, less than single precision holds (0 there, 1e-70 here) |
| the simple stellar populations | 66% | the first age, typed in as 0.0075 Gyr where FSPS says 0.0074989; everything else in the last digit printed, as above (IDL read the spectrum itself in single precision too) |

The library of 2025 with every τ is made too, and is checked for its shape.
`tests/test_makelib_dust.py` makes the library of dust grey and thick again
(in `data/lib_SED`, so on a fresh checkout) and compares every number with
it: all are the same but 3150 fluxes deep in the tail of Wien (below
4.4e-284 mJy), where the library of 2023 has 0 and the formula the number
itself: astropy's `BlackBody` multiplied eˣ − 1 by c² before dividing by
it, which overflows for x = hν/kT above 670.75; the formula is 0 only above
709.78, where eˣ − 1 itself overflows; and five more at the
longest wavelengths, by one in the last digit — the script wrote its
opacity as 1 − exp(−τ), a subtraction that loses digits where τ is small,
where the kernel has −expm1(−τ), the same without the loss. Where make.libs is on
the machine (`MICHI2_MAKE_LIBS`, or where `setup` takes it by default) it
makes the modified blackbodies again, every number the same, and the HFLS-3
template, its flux the same to the digit (its wavelengths have one digit more
than in 2017).
`tests/test_makelib_agn_lines.py` makes the library of the lines of 2018
again -- it reads nothing but CrabPdBI, so on a fresh checkout -- and the
two of Siebenmorgen et al. (the third-party data): every wavelength, and
the width, the starburstiness, the redshift and the luminosity of the
lines to the digit; 93.6% of the fluxes to the digit and the rest within a
unit of the last digit, the calibrations of CrabPdBI and the luminosity
distance of astropy having moved in the seventh digit since 2018; the rows
of the library that was shipped are paired with these in the order of the
width. The same file holds every template of each preset of the lines
against the sum of the Gaussians of its lines, point by point: the lines
put on one another's points by straight segments lose nothing and double
nothing.
`tests/test_makelib_digests.py` goes with what the package makes now: of
every recipe, the library again, and the SHA-256 of its data rows against
`tests/baseline/makelib_digests.json`.

## 11. The command line

```
michi2 init [options]                                a configuration to begin with: asked for, or given (--sed, --lvg)
michi2 fit [CONFIG] [options]                        a fit of the kind its configuration says
michi2 sed fit [CONFIG] [options]                   a SED fit: tables and plots
michi2 lvg fit [CONFIG] [options]                   a fit of line ladders
michi2 sed|lvg postprocess FIT_OUT [options]        the same, from a fit of michi2 v05
michi2 batch CONFIG [options]                       many pixels: parameter maps
michi2 lib deploy|info|check|convert ...            the libraries
michi2 makelib                                    the wizard: a kind of library, its parameters, where it goes
michi2 makelib list [KIND]                        the kinds of library, their presets and their parameters
michi2 makelib setup [--from DIR | --download [URL] | --pack FILE]  the third-party data, put where the recipes read it, or into an archive
michi2 makelib KIND [options]                     a library of that kind: its default preset, changed with --set
michi2 makelib all [options]                      every preset, made whole: the libraries ready-made
michi2 core ARGS ...                                the core itself (its usage: michi2 core help)
```

`CONFIG` is `michi2.yaml` unless said. The options of `fit`: `--out DIR`
(also spelled `--output`; the directory of the run, made when it is not
there, a relative path from the working directory),
`--threads N`, `--set KEY=VALUE` (as many times as needed),
`--solver auto|enumerate|mcmc|nested|legacy`, `--evidence`, `--marginal`,
`--budget SECONDS`, `--no-plots`, `--legacy` (the way michi2 v05 fitted:
section 7). Of `postprocess`: `--config YAML`,
`--info FILE`, `--out DIR`, `--distance MPC` (a line-ladder fit),
`--redshift Z` (a SED fit), `--set`, `--no-plots`. Of `batch`: `--out DIR`,
`--processes N`, `--set`. Of `init`: `--sed`, `--lvg`, `--observation FILE`, `--redshift Z`,
`--tables LIST` (csv, ascii, fits; csv and fits), `--old-tables`,
`--no-old-tables`,
`--deploy` (a copy of the libraries next to the configuration), `--no-deploy` (one copy
for every working directory, in `~/.michi2/libraries`, named by its full path),
`-o FILE`, `--force`, `--fresh` (ask every question again: what init answered
the last time in this directory, in `init.answers.yaml`, not read); of a SED fit also `--name NAME`, `--stellar N|FILE`,
`--no-agn`, `--no-dust`, `--no-radio`; of a fit of line ladders also
`--library FILE`, `--distance MPC` (section 2). Of `makelib KIND`: `--preset NAME`, `--recipe
FILE`, `--set NAME=VALUES`, `--name NAME`, `--out DIR`, `--formats LIST`; of
`lvg` also `--processes N`, `--radex PATH`, `--data-dir PATH`, `--keep`, of
the others `--models PATH`. Of `makelib setup`: `--from DIR`, `--download [URL]`,
`--pack FILE`, `--sha256 HEX`, `--only LIST`, `--with-programs`, `--fsps DIR`,
`--into DIR`, `--force` (section 9). Of `makelib all`:
`--out DIR`, `--formats LIST`, and for the line ladders `--processes N`,
`--radex PATH`, `--data-dir PATH`, for the others `--models PATH`. Of
`michi2` itself: `--core PATH`, `--quiet`, `--color auto|always|never`,
`--verbose`. The last two may be written after the command as well as before
it (`michi2 fit --verbose`).
What is wrong with what was given is told in one line and the exit code is 1;
`--debug` shows the traceback instead.

**What a fit says on the terminal.** In sections, in this order: what is
fitted and how -- the mode, the data, the libraries --, said before the fit
begins; the progress while the core runs; the result; what was written.

```
michi2 6.0.0.dev0
SED fit  Arp220  z = 0.018126
────────────────────────────────────────────────────────────────
Mode      every combination fitted exactly; the coefficients at their best values
Data      datatable_photometry.txt: 88 points fitted
          • 15 wavelengths measured 2 to 3 times: averaged into one point (22.14, 71.8, 167, 849.27 um, and 11 more)
          • 72 of a signal-to-noise over 10: the error set to the flux / 10
          • through the filter curve of their band: 25 of 88 points; the other 63 at their wavelength
Libraries
          stellar     lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED  (60 templates)
          ...
          427 680 combinations of templates, 2 constraints
Fitting   427 680 combinations on 12 threads ...
          ────────────░░░░░░░░  58%  248 000 / 427 680   1.6 s   1.2 s left   (combinations)  best so far: chi2 586.61 at 8 0 22 22 2
          1.9 s; the best chi2 586.61 at templates 8 0 22 22 2
────────────────────────────────────────────────────────────────
Result    chi2 = 586.61; 427 680 combinations, every one there is.
          chi2_r = 7.068: the chi2 over 88 points less 5 components
          quantity                 best      chi2+1 [-, +]  16 to 84 per cent
          ...
────────────────────────────────────────────────────────────────
Output    output
          tables/   parameters (csv, fits), templates (csv, fits), samples (fits), channels (csv, fits), ...
          plots/    sed.pdf, chisq_grid.pdf
          also      core/, input/, run.json, run.resolved.yaml
Done: /path/to/output
```

- The notes of a fit -- what was done with the points, which bands were
  fitted through their curves -- are the bullets under `Data`, the alike
  together and a long list folded to its first names; those that only become
  known with the result (a library of an old format, the weights of a table of
  v05) are under `Notes`. `--verbose` says every note in full, as it stands in
  `run.resolved.yaml`. What was not written is not said on the terminal.
- The progress is the core's: asked for by `michi2 fit`, it writes a line on
  stderr at most every half second (`michi2-core run --progress 0.5`, and
  `--progress` of `legacy`), which is read while it runs. On a terminal the
  line is rewritten in place; in a file or a pipe it is a line at most every
  ten seconds, and with `--verbose` every line of the core. Of nested
  sampling there is no end to count towards: its line has the iterations, the
  evidence so far, and what the live points could still add to it. The search
  of michi2 v05 says the best solution met so far and the template it takes
  from each library; what every trial met is in `fit.out`, as v05 wrote it.
  `michi2 batch` says how many pixels are fitted and what is left.
- Colours only on a terminal (`--color auto`, the default; `NO_COLOR` says
  never): the title, the labels, the chi2, the progress line. In a file the
  words are the same with nothing that paints.
- Chains that did not converge are said so, in yellow, after the fitting:
  what is wrong with them -- they end in different clusters of solutions, an
  R-hat above what is wanted (`solver.mcmc.rhat_max`), an effective sample
  size below it (`solver.mcmc.ess_min`) -- and what to do (section 4). A fit
  by chains that converged says nothing of it; what the chains said of
  themselves is in `core/diagnostics.json` (`converged`, `split`, the R-hat
  and the effective size of every quantity).
  Chains that did not converge are made 4 times longer and run again, as
  many times as `solver.mcmc.retries` says (2), a seed of their own each
  time, and said as it is done; `solver.mcmc.auto_extend: false` leaves them
  as they are. The Mode line says of a fit by chains that it is a sampling of
  the combinations, not every one of them fitted. Where conditions hold two
  libraries to the same values of parameters (`LIB1_PAR3 == LIB2_PAR3`), the
  chains propose the tied libraries together (a slab of the shared values,
  and a template of it for each), for a proposal to one library alone such an
  equality refuses nearly every time.

## 12. A workflow that works: enumerate, refine, chains

Of a fit on the cells of a grid (a library), the enumeration of every
combination is exact and finds the best there is, but the chains cannot be
trusted to find it by themselves in a space of many combinations, and the
refinement of the library wants a best it can trust. What worked on the trial
of a real galaxy (ten lines, two clouds, three hundred million combinations):

1. **A coarse library, fitted whole.** A grid wide and coarse
   (0.2 dex on the step of the axes of the temperature and the density, a
   few points on each of the rest), `solver.type: enumerate`, the
   coefficients integrated out (`coefficients.mode: marginal`) when the
   evidence is wanted. Hundreds of millions of combinations fit in seconds
   to minutes; the chains, asked to walk the same space, missed the best by
   a factor of seventeen in the chi2.
2. **The library made fine about the best, the fit again.** Either the
   configuration says `adaptive: {max_levels: 4, min_chi2_gain: 0.1}` and
   the fit refines its own libraries about its own best as many times as
   the gain holds (`adaptive/level_n/` of the run keeps every level), or
   `michi2 makelib lvg --refine` makes a fine recipe by hand
   (`--refine-component` for one cloud of two, whose window is its own).
   The refinement reads the recipe of the library itself, so a level made
   of a level carries the fine axes of the level before. The loop stops
   when the chi2 falls by less than `min_chi2_gain`: at the level it stops
   at, the posterior inside the window is nearly flat, and the width of the
   window is the uncertainty the data have -- read the parameters off the
   window, not off the shape inside it.
3. **The chains on the fine library, from the minima of the enumeration.**
   `solver.type: mcmc` with `solver.mcmc.start_combinations` -- one number
   of combination for every chain, taken from `core/diagnostics.json`
   (`minima`, every one with its `number`) of the enumeration of the same
   library: the best one for a chain, and distinct minima for the others,
   that the starts stay overdispersed and the R-hat honest. The chains
   sample; the enumeration answers what the best is. A fit by chains whose
   best chi2 does not match the enumeration's within a tenth is a chains
   problem, not a science result.

The evidence of two models (`michi2 lvg fit` writes `core/evidence.json`
when the coefficients are integrated out) compares them for the preference
of the data, the chi2 of the best fits for the greatest likelihood; a model
of more components wins only on both, or on the evidence, for the chi2 alone
can be bought with a parameter.
