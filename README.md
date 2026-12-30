# Crab.Toolkit.michi2

**michi2** is a _Crab_ toolkit for minimizing chi-square in any 1D model fit —
for example, galaxy spectral energy distribution (SED) fitting and molecular
line ladder (SLED) fitting. The SED fitting models a galaxy as a linear
combination of up to five components — BC03 stellar populations, Mullaney+2011
AGN, Draine & Li (2007) warm and cold dust, and a radio power law (FSPS
stellar populations and the AGN of Siebenmorgen et al. as well since michi2
6) — and goes through the combinations of the templates one by one, giving
fine grids of ISRF (Umin) and dust mass. A fit of line ladders does the same
with clouds of large-velocity-gradient (LVG) models.

> **If you use this code in a publication, please cite**
> [Liu 2020, ascl:2005.002](https://ui.adsabs.harvard.edu/abs/2020ascl.soft05002L)
> (the code paper) and
> [Liu et al. 2021, ApJ, 909, 56](https://ui.adsabs.harvard.edu/abs/2021ApJ...909...56L)
> (the science application). BibTeX at the bottom of this page.

**This branch, `refactor`, is michi2 6**: a Python package that drives a
compiled C++ core, with `michi2 makelib` to make the model libraries. It is
being tried out before its release — the version is `6.0.0.dev0`, and nothing
is tagged. The scripts of michi2 v05 keep working; for the SED fitting they
are [compatible with the new version](#compatible-with-michi2-v05). The
`master` branch is michi2 v05 as it was (the tag `v0.5-legacy`); its manual
is kept as [`docs/v05.md`](docs/v05.md).

## Install

```bash
git clone -b refactor https://github.com/1054/Crab.Toolkit.michi2
cd Crab.Toolkit.michi2
pip install .            # builds the core: needs CMake (3.16 or later) and a C++20 compiler
michi2 --version
```

Python 3.10 or later. `numpy`, `scipy`, `pyyaml`, `astropy` and `matplotlib`
are put on by `pip`; `pip install ".[hdf5]"` adds `h5py`, for libraries in
HDF5. CFITSIO, for libraries in FITS, is used when it is on the machine.

## Quick start (michi2 6)

In an empty working directory, with the photometry of one galaxy in it as a
table of three columns — the wavelength in um, the flux density in mJy and
its error:

```bash
michi2 init                 # asks on the terminal: a SED fit or a fit of line ladders, the photometry,
                            # the redshift, the libraries, the tables (Enter keeps what is in brackets,
                            # what is answered kept for the next init here); writes michi2.yaml and
                            # unpacks the libraries next to it
michi2 fit michi2.yaml      # the fit, of the kind its configuration says
```

A fit leaves a run directory (`run_<name>/`) with the configuration as it was
used and where everything came from, the tables (csv and FITS: the parameters
with their uncertainties, the templates, the samples, the channels, and
`best_fit_sed.csv`, the best model as a spectrum) and the plots (the SED; the
chi2 distribution of every pair of quantities; a corner plot when at least 20
solutions carry the posterior, as after `--solver mcmc` or `nested`), and
says on the screen what it is doing: the mode, the data, the libraries, the
progress while the core runs, the result, and what was written — with colours
on a terminal (`--color`), and every note in full with `--verbose`.

The way michi2 v05 fitted is a switch away: `michi2 fit michi2.yaml --legacy`
is its search and its fit, its tables, and `fit.out` as it wrote it.

Anything in the configuration can be changed for one run: `--set
sed.filters=none`, `--set solver.type=mcmc`, `--out DIR`, `--threads N`.

| To | Run |
|---|---|
| fit a ladder of molecular lines | `michi2 lvg fit` |
| fit many pixels with one configuration (parameter maps, error maps) | `michi2 batch` |
| make the new tables and plots from a fit michi2 v05 made | `michi2 sed postprocess fit_5.out` |
| make a library | `michi2 makelib` (below) |
| the libraries: unpack, say what one is, check, convert | `michi2 lib` |

## The libraries

The model libraries are not in the package. A fit reads them from where they
are named, next to the configuration or by their full path. They come three
ways:

- **From a checkout.** They are zipped in `data/`, and `michi2 init` unpacks
  the ones its configuration names: next to the configuration, a copy for
  each working directory (as michi2 v05 had it), or once for every working
  directory in `~/.michi2/libraries` (`$MICHI2_LIBRARIES` names another
  place). `michi2 lib deploy SED` and `michi2 lib deploy LVG` do the
  unpacking alone.
- **Ready-made, as published.**
  [`michi2-libraries-2026-12-13.tar.gz`](https://cosmos.ac.cn/michi2/michi2-libraries-2026-12-13.tar.gz)
  has the 39 libraries of the 36 presets of `michi2 makelib` in FITS (291 MB
  unpacked), and `index.tsv`, which says of each what it has and the command
  that makes it. Unpack it where you like and name the libraries by path in
  the configuration — the way for a package installed by `pip`, with no
  checkout at hand.
- **Made**, with `michi2 makelib` (below).

## Compatible with michi2 v05

The SED fitting of michi2 v05 works on this branch as on `master`: the same
files, the same options, the same outputs.

| Of michi2 v05 | On this branch |
|---|---|
| `bin/michi2_v05` | The same binary, byte for byte (`bin/bin_mac/` and `bin/bin_linux_glibc_2_22/` likewise). It runs as before, on a machine it was compiled for. |
| `bin/michi2-run-SED-fitting-v5` | The same options and the same outputs (`<fit-name>.out`, its `.info`, `results_<fit-name>/`). Since 2026-12-13 the fit is made by michi2 6: the script unpacks the libraries with `michi2 lib deploy SED` and makes the search of michi2_v05 with `michi2 core legacy`. So it needs the package installed (`pip install .`), or a checkout with its core built (`cmake -S . -B build && cmake --build build`); `michi2_v05` itself is not run. There is one option more, `-seed N`: the search is seeded (1 unless said), so a fit repeats exactly with the same `-seed` and `-parallel`, where michi2_v05 sampled differently every time. |
| `bin/michi2_plot_SED_fitting_results_for_michi2_v05.py` | The same script. It reads the `<fit-name>.out` of the script above and the one of michi2_v05 alike. |
| `bin/michi2-deploy-files`, `bin/michi2_filter_flux*.py`, `SETUP.bash` | The same. |
| The input format, the flags, the output files, the definitions | The same. The manual is kept, as it was, in [`docs/v05.md`](docs/v05.md). |

```bash
# as in michi2 v05:
source /path/to/Crab.Toolkit.michi2/SETUP.bash
cd an-empty-working-directory
michi2-run-SED-fitting-v5 -redshift 1.5 -flux extracted_flux.txt -parallel 2
```

The three demos of the SED fitting — [`GN20`](demo/SED_fitting_michi2/GN20/),
[`Arp220`](demo/SED_fitting_michi2/Arp220/) and
[`ID_628146`](demo/SED_fitting_michi2/ID_628146/)
([`demo/SED_fitting_michi2/`](demo/SED_fitting_michi2/)) — run through that
script, and the tests run them.

**The new from the old.** `michi2 sed postprocess fit_5.out` makes the new
tables and plots from a fit that michi2 v05 made.

**Not covered.** The LVG fitting of michi2 v05 — `michi2_v05` with the LVG
libraries, and `bin/michi2_plot_LVG_fitting_results.py` — is left as it is.
`michi2 lvg fit` is its counterpart in michi2 6.

## Making a library

`michi2 makelib` makes a library by kind: line ladders (`lvg`, RADEX over a
grid), the stellar populations of BC03 and FSPS, the dust of Draine & Li,
modified blackbodies and dust grey and thick in the far-infrared, the AGN of
Mullaney et al. and of Siebenmorgen et al., power laws of the radio continuum,
the lines of the radio, the millimetre and the far-infrared, and the
starburst template of HFLS-3. Each kind has presets — the first is made when
none is named — and parameters, which `--set` changes on top of a preset;
`michi2 makelib` alone is a wizard that asks for them step by step. The
header of a library says how it was made.

```bash
michi2 makelib list                          # the kinds, their presets, and whether the third-party data are there
michi2 makelib list bc03                     # a kind: its parameters, and what its default preset has for them
michi2 makelib bc03                          # the default preset
michi2 makelib bc03 --set ebv=0,2,0.5 --set ages=0.1,0.5 --name mine --out DIR
michi2 makelib all --out DIR                 # every preset, made whole: the libraries ready-made
michi2 makelib                               # the wizard
```

The models the libraries are made of are not in the package either:
`michi2 makelib setup` puts them where the presets read them, from the
directory in which the libraries of v05 were made, or from the archive of the
data as published (`michi2 makelib setup --download`, 770 MB unpacked; the
link and its checksum are in [`docs/models.md`](docs/models.md)).

## Documentation

| | |
|---|---|
| [`docs/user_guide.md`](docs/user_guide.md) | The guide: installing, a fit in one command, the configuration, what a run leaves, many pixels, the libraries, making a library, the command line |
| [`docs/library_format.md`](docs/library_format.md) | The formats of a library (ASCII, FITS, HDF5) |
| [`docs/models.md`](docs/models.md) | The third-party models: where each comes from, how to build it, the archives as published, what to cite |
| [`docs/v05.md`](docs/v05.md) | The manual of michi2 v05 |
| [`docs/refactor/`](docs/refactor/) | The development: the design (`design.md`); the requirements, with every decision as it was taken (`requirements.md`, in Chinese — its last section is the summary of the stage and the handover to whoever continues); the formulas of the derived quantities (`derived_quantities.md`); the coefficients at their best values or integrated out, compared (`marginal_report.md`); the timings of v05, the baseline (`baseline_v05.md`) |

## Development status

Done and tested: the C++ core (exact enumeration, Markov chain Monte Carlo,
nested sampling; libraries in ASCII, FITS and HDF5); the Python package
(`michi2 init`, `fit`, `batch`, `postprocess`, `lib`); and `michi2 makelib`,
with every library that came with michi2 v05 and more. Open before the
release: the author's own use of the package and what it brings (a walk
through the guide, the defaults to settle), how an installed package gets its
libraries, the form of the release, and the tidying of the old files into
`legacy/`. The list — what is done, what is left, what was decided and what
is still to be decided — is at the end of
[`docs/refactor/requirements.md`](docs/refactor/requirements.md), section
12.20.

# Citation

If you use michi2, please cite:

```bibtex
@MISC{2020ascl.soft05002L,
  author = {{Liu}, Daizhong},
  title = "{michi2: SED and SLED fitting tool}",
  year = 2020,
  journal = {Astrophysics Source Code Library, record ascl:2005.002},
  url = {https://ascl.net/2005.002}
}

@ARTICLE{2021ApJ...909...56L,
  author = {{Liu}, Daizhong and {Daddi}, Emanuele and {Schinnerer}, Eva and others},
  title = "{CO Excitation, Molecular Gas Density, and Interstellar Radiation
           Field in 76 Local Star-forming Galaxies Detected in CO(2--1) and CO(5--4)}",
  journal = {The Astrophysical Journal},
  year = 2021,
  volume = 909,
  number = 1,
  pages = {56},
  doi = {10.3847/1538-4357/abd801}
}
```

## Licence

michi2 is under the MIT licence ([`LICENSE`](LICENSE)). The models and data
it is made of -- RADEX and the molecular data of LAMDA, BC03, FSPS, the dust
of Draine & Li, the AGN of Mullaney et al. and of Siebenmorgen et al., the
starburst of HFLS-3 -- are not michi2's and keep their own terms: where each
comes from and what to cite is in
[`data/third_party/README.md`](data/third_party/README.md) and
[`docs/models.md`](docs/models.md).
