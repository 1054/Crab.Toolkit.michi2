# The models and the codes a library is made of: where to get them, how to build them, what to run, what their authors say of use

`michi2 makelib` reads what the models printed. The models themselves are
not in the package: they are third-party, each with its own terms, and the
package gives the way to get them, not the files. This page says of each
where it comes from, how it is built, and what was run for the libraries that
michi2 v05 shipped. How a recipe then reads the files is in the user guide
(sections 9 and 10). The scripts with which the old libraries were made are
kept outside the repository, in the directory `Crab.Toolkit.michi2.make.libs`,
with the notes that say how the models were run.

## 1. What there is

| model or code | what it gives | the kinds of library that need it | where from |
|---|---|---|---|
| RADEX (van der Tak et al. 2007) | the excitation and the lines of a molecule, in the large velocity gradient or in a uniform sphere | `lvg` | the author's page, linked from LAMDA's page for RADEX |
| the molecular data of LAMDA | the collision rates RADEX reads | `lvg` | LAMDA |
| BC03 (Bruzual & Charlot 2003) | stellar populations | `bc03` | the site of G. Bruzual, the version of 2003 |
| FSPS (Conroy, Gunn & White 2009; Conroy & Gunn 2010) | stellar populations | `fsps`, `fsps_ssp` | the code on GitHub |
| Draine & Li (2007), and its files updated in 2014 | the emission of dust | `dl07_dust`, `dl14_dust` | the site of B. Draine; the files updated in 2014 as CIGALE has them |
| Mullaney et al. (2011) | the spectra of AGN | `mullaney_agn` | table 3 of the paper |
| Siebenmorgen & Efstathiou | the spectra of a dusty torus around an AGN | `siebenmorgen_agn` | the page of R. Siebenmorgen at ESO, which does not answer today |
| Riechers et al. (2013) | the starburst spectrum of HFLS-3 | `hfls3_sb` | a file of D. Riechers |

The other kinds -- modified blackbodies, dust grey and thick in the
far-infrared, power laws of the radio continuum, the lines of the radio to
the far-infrared -- compute their templates and read nothing; the lines are
calibrated by CrabPdBI, which is in the package as `michi2.pdbi`.

Kept with the old scripts and used by no library of the package: RADMC-3D,
a three-dimensional radiative transfer code.

The addresses were visited on 2026-12-12 and on 2026-12-13; those that did
not answer are said so where they come. What the pages say of the use of
each item is quoted in section 9.

## 2. RADEX

RADEX is the one-dimensional, non-LTE radiative transfer code of van der Tak
et al. (2007, A&A 468, 627), in the escape probability approximation. The
public version (`30nov2011`) is linked from LAMDA's page for RADEX,
https://home.strw.leidenuniv.nl/~moldata/radex.html (last updated on 23 May
2025), which gives the author's page for the source code,
https://sronpersonalpages.nl/~vdtak/radex/index.shtml ; the address that
the Makefile of RADEX gives, `sron.rug.nl/~vdtak/radex/`, did not answer on
2026-12-12.

**Building.** In `src/`, the Makefile has a compiler a line, commented; with
`FC = gfortran` and `FFLAGS += -O2` it builds with nothing else. In
`radex.inc` the escape probability method is chosen: `method = 2`, an
expanding sphere, is the large velocity gradient that the recipes of michi2
are for. The other settings of the file are those RADEX comes with (at least
10 and at most 9999 iterations, a relative tolerance of 1e-6). The copies
kept with the old scripts have one change of their own, `debug = .true.`,
which makes RADEX print a great deal; the driver of michi2 throws what RADEX
prints away, so it is not needed.

**The uniform sphere.** `method = 1` in `radex.inc` is a uniform sphere: a
sphere of one density and one temperature. With the old scripts is a copy
of `radex.inc` that says so, beside the source for macOS on arm64
(`radex(copy-uniform-sphere).inc`); no executable built with it is kept.
`michi2 makelib setup` copies that source into `radex/src_uniform_sphere/`
of the third-party data and, when the machine has no `radex_uniform_sphere`,
builds it there with `gfortran -O2`, as the Makefile does; a recipe says
`geometry: uniform_sphere` to run it.

**The executables** are three: for macOS on arm64, for macOS on x86_64 and
for Linux on x86_64. Each needs the Fortran runtime of the machine it was
built on -- the first that of Homebrew's gcc (`brew install gcc`), the
last `libgfortran5` --; where that is not at hand, RADEX is built from its
source. `michi2 makelib setup` makes them executable whatever they came
with: the one for Linux has not the bit in make.libs.

**The molecular data** are the files of LAMDA (https://home.strw.leidenuniv.nl/~moldata/):
`co.dat`, `catom.dat` for C I, and `hcn.dat`, `cs.dat`, `hco+.dat` for the
other molecules. The recipes find both in `radex/` of the third-party data
(section 7); `--radex` is the executable and `--data-dir` the directory of
these files, said otherwise (user guide, section 9).

**Builds differ.** The old libraries were made with three builds of RADEX --
one on a Mac with an x86_64 processor, one on a Linux machine, one on a Mac
with Apple silicon (2025). The lines that RADEX calculates to round-off (T_RJ
under a microkelvin) differ in their last digits from one build to another
(user guide, section 9): with the build that made a library, a recipe gives
it back row for row.

## 3. BC03

The models of Bruzual & Charlot (2003, MNRAS 344, 1000), the version of 2003:
http://www.bruzual.org/bc03/Original_version_2003/ -- the source (`src.tgz`)
and the models (`bc03.models.padova_1994`, the BaSeL spectra among others).
The site also has the version updated in 2016, which was kept too; the
libraries that were shipped are of the version of 2003, as their names say
(`Padova1994.BaSeL.Z0.0190`). The site is a list of files; its `README_BC03`
says where the models are to be downloaded from, and nothing of the terms
of their use (section 9).

**Building.** In `bc03/src`: `source .bc_bash`, then `make`, with the
`gfortran` of the Makefile replaced by the compiler at hand (`gfortran-mp-4.8`
in 2017; `gfortran-8` of `brew install gcc@8` on macOS 13 in 2023).

**What was run.** `csp_galaxev`, asked for the simple stellar population
`models/Padova1994/chabrier/bc2003_lr_BaSeL_m62_chab_ssp.ised` (m62: about
the solar metallicity), no dust, a constant star formation of 1 M☉/yr up to
20 Gyr, the output called `out_constant_SFH`; it writes
`out_constant_SFH.ised`. Then a spectrum is taken at each age:

```bash
$bc03/interpolate_ised out_constant_SFH.ised 200e6 > out_constant_SFH_wave_flux_at_200Myr.txt
```

for 100e6 up to 1e9 years: the wavelength in Å and λL_λ in L☉/Å at that age.
These files are what the recipes read (`bc03/out_constant_SFH_wave_flux_at_*.txt`
in the third-party data, section 7).
The library over ten ages reads a table too,
`out_constant_SFH_age_and_mass_tot.txt`: a row an age, with the age in years,
the stellar mass, the SFR and the mass returned to the gas, gathered from
what the run printed at that age. The notes of all this are in
`Crab.Toolkit.michi2.make.libs/make_lib_SED/01_SED_Models/BC03/`, with the input
files that
were kept; the one called `inputfile_constant_SFH_200Myr` is for
`galaxevpl`, the other driver of BC03, and is not what made these spectra.

## 4. FSPS

FSPS, the flexible stellar population synthesis of Conroy, Gunn & White
(2009, ApJ 699, 486) and Conroy & Gunn (2010, ApJ 712, 833), is on GitHub,
https://github.com/cconroy20/fsps (under the MIT licence); the page recorded
with it is http://people.ucsc.edu/~conroy/FSPS.html . The licence is that of
the code: the README says nothing of the terms of the isochrones and of the
spectral libraries that are in the repository with it (section 9).

**Building.** The isochrones and the spectra are chosen in `src/autosps.f90`;
then `make clean` and `make` give `src/autosps.exe`. The libraries that were
shipped are of the Padova isochrones and the BaSeL spectra, with the Chabrier
IMF, as their names say. `SPS_HOME` is the directory of FSPS.

**What was run.** `autosps.exe`, answering its questions: the IMF (1 is
Chabrier 2003), a composite population (1), the time scale τ in Gyr, the
fraction of the mass formed in the constant component, the age of the system
in Gyr, the fraction in a burst and when, the number of the metallicity on
the list of FSPS (20 is the solar one), whether to add dust (no), and the
name of the output. It writes `$SPS_HOME/OUTPUTS/<name>.out.spec`, which is
what the recipes read, and `<name>.out.mags`. The run of fifteen time scales
is written out in
`Crab.Toolkit.michi2.make.libs/make_lib_SED/01_SED_Models/FSPS/a_dzliu_code_run_fsps_csp_tau_varying.bash`;
the others are named by what they were given, and the ReadMe of the directory
of a library in `Crab.Toolkit.michi2.make.libs/make_lib_SED/02_Make_Lib_SED/`
says how it went:

| the run of FSPS | what it was asked |
|---|---|
| `Z_EQ_1.0_Zsun_tau_EQ_1.0_fburst_EQ_0_tburst_EQ_99` | the solar metallicity, τ = 1 Gyr, no burst |
| `Z_EQ_1.0_Zsun_tau_EQ_0.1_fburst_EQ_0.2_tburst_EQ_0.1` | τ = 0.1 Gyr, a burst of a fifth of the mass at 0.1 Gyr |
| `Z_EQ_0.5_Zsun_tau_EQ_0.5_const_EQ_1.0_age_EQ_0.050_fburst_EQ_0.0_tburst_EQ_0.0` | half the solar metallicity, a constant star formation up to 0.05 Gyr |
| `Z_EQ_1.0_Zsun_tau_varying` | fifteen runs, τ from 0.1 to 1.5 Gyr by 0.1 |

The simple stellar populations are the set computed for every metallicity
that FSPS offers, `SSP_Padova_BaSeL_Chabrier_allZ.tar.gz`: its
`SSP_*.out.spec` are what the recipe `fsps_ssp` reads.

`read_spec.pro`, with which the old scripts in IDL read a `.out.spec`, is
FSPS's own (it is in the `pro/` directory of FSPS); it is not redistributed
with michi2.

## 5. Draine & Li

The emission of the dust model of Draine & Li (2007, ApJ 657, 810): the
original files are on the site of B. Draine,
https://www.astro.princeton.edu/~draine/dust/irem.html (`DL07spec.tgz`:
`U0.10/U0.10_0.10_MW3.1_00.txt`, and so on). The files updated in 2014
were taken as CIGALE v0.12.1 has them, `database_builder/dl2014` of
https://gitlab.lam.fr/cigale/cigale (a directory a model,
`U0.100_0.100_MW3.1_000/spec_1.0.dat`): B. Draine shared them with the
CIGALE team, as the note kept with the old scripts says. Which paper the
update of 2014 belongs to was not found. The page of B. Draine says nothing
of the terms of use of the files (section 9). Both sets are read as they
come: no building, nothing to run.

## 6. The AGN of Mullaney et al.

Table 3 of Mullaney et al. (2011, MNRAS 414, 1082) gives the wavelength and
the flux of the mean AGN, of the luminous ones and of the less luminous
ones; the recipe reads it as text (`mullaney/Mullaney_AGN_table3.txt` in the
third-party data, section 7).
The three points at 0.1, 0.344 and 0.65 µm put before the table are in the
recipe.

## 7. The torus of Siebenmorgen et al.

A grid of 3600 spectra of a dusty torus around an AGN -- five radii of its
inner edge, four volume filling factors of the clouds, four optical depths
of a cloud in V, five of the disc, nine angles of view --, which the page of
Ralf Siebenmorgen at ESO offered, `http://www.eso.org/~rsiebenm/agn_models/`
(not answered on 2026-12-12). The paper kept with them is the proceedings of
Siebenmorgen & Efstathiou, *SED models of AGN* (arXiv astro-ph/0412023), whose
abstract ends the promise of the grid: "A full grid of model spectra are made
available at: http://www.eso.org/~rsiebenm/agn_models/." The files are read
as they come -- a wavelength and a flux a row, the longest wavelength first,
`R<radius>_Vc<filling>_Ac<cloud>_Ad<disc>.th<angle>` (`siebenmorgen/` of the
third-party data, section 10). No building, nothing to run.

## 8. The starburst of HFLS-3

`hfls3/sed_z101_U101_radio.Riechers.txt`: 1985 wavelengths and fluxes, the
spectrum of the starburst of HFLS-3 (Riechers et al. 2013, Nature 496, 329),
a file that carries the name of Dominik Riechers; no public source of it was
found. The kind `hfls3_sb` smooths it with a running mean of 13 points, as
the macro of 2017 did.

## 9. What the pages say of use

Quoted as the pages said it on 2026-12-13. None of what is in this page is
michi2's, and the licence of michi2 does not cover it.

- **RADEX.** The author's page: "Everyone is free to use the program,
  provided that publications make a reference to our paper" -- van der Tak et
  al. 2007. It says nothing of modifying or redistributing the code. A later
  version of RADEX (2017) is on Zenodo at the author's own record
  (`zenodo.org/record/8283117`) under "Apache License 2.0"; the version michi2
  has is that of 2011. LAMDA's page for RADEX says nothing of terms.
- **The molecular data of LAMDA.** LAMDA's home page: "If you use the data
  files in your work please refer to the publication" (Schöier et al. 2005),
  "Please mention the date when you accessed the database, in case questions
  arise about different versions of datafiles.", and "When individual
  molecules are considered, we strongly suggest that you also refer to the
  original papers" that provided the spectroscopic and collisional data. No
  licence is stated.
- **FSPS.** The code: "The MIT License (MIT)", "Copyright (c) 2009-2021
  Charlie Conroy & contributors."; "When using this code please cite the
  following papers". Of the isochrones and the spectral libraries in the
  repository nothing is said.
- **BC03.** The `README_BC03` of the site: where the model files "can be
  downloaded from", and nothing of terms. None was found elsewhere either,
  nor anything of the terms of BaSeL or of the Padova tracks.
- **Draine & Li (2007).** The page of the emission says that the spectra "are
  available here as text files" and how to download the directory; nothing of
  terms.
- **Mullaney et al. (2011).** Table 3 is in the paper; the arXiv record
  (`arXiv:1102.1425`) carries arXiv's non-exclusive licence to distribute, and
  no other.
- **The torus of Siebenmorgen et al.** The paper kept with the models says
  the grid "is made available" at the page; nothing of terms.
- **The starburst of HFLS-3.** No public statement found.

## 10. The third-party data

The recipes find all of this by themselves in one directory, the
*third-party data*, in a fixed layout (the table in `data/third_party/README.md`,
the one file of it that is in the repository; RADEX in `radex/`):
`data/third_party/` of a checkout -- none else of it in the repository --,
else `~/.michi2/third_party`, or what `$MICHI2_THIRD_PARTY` names.

    michi2 makelib setup                      # from make.libs, the directory in which the libraries of v05 were made
    michi2 makelib setup --download           # the archive of the data as published, its SHA-256 checked
    michi2 makelib setup --download URL --sha256 HEX   # another archive of the data
    michi2 makelib setup --pack FILE.tar.gz   # the data that are there, into the archive others download

`--pack` writes an archive that `--download` unpacks: what is whole under
the directory, with its README, which says of each item whose it is and what
to cite. The same data give the same archive, so the SHA-256 that `--pack`
prints is published with the link and given to `--download` as
`--sha256 HEX`.

The archive of the data is published at
<https://cosmos.ac.cn/michi2/michi2-third-party-2026-12-13.tar.gz>: made
on 2026-12-13, 13,954 files, 770 MB unpacked and 220 MB packed, and it
hashes to
`c90f484d4abfd6ef08188a855d612348b277f3f54371caa82eacae8621c608c1`. That
is what `--download` takes when no link is given, checking that digest.
Taken so from the link on 2026-12-13, it gave the 13,954 files and made
libraries. An archive is not replaced where it is: one made again has the
day of its making in its name, and its link and digest come here, and
into `PUBLISHED` and `PUBLISHED_SHA256` of
`src/michi2/makelib/_third_party.py`.

The libraries the presets make are given the same way, for those who have
no RADEX, FSPS or BC03 at hand: `michi2 makelib all --out DIR` makes every
preset whole into `DIR/<kind>/<preset>/`, in FITS, and writes
`DIR/index.tsv`. An archive so made is published at
<https://cosmos.ac.cn/michi2/michi2-libraries-2026-12-13.tar.gz>: made on
2026-12-13, the 39 libraries of the 36 presets, 291 MB unpacked and 105 MB
packed, and it hashes to
`cc2a8895e69fadc11f314cd5657d5cd4d675d36eb299049c4aa7dc40bcd25074`. It is
unpacked wherever wanted,

    curl -O https://cosmos.ac.cn/michi2/michi2-libraries-2026-12-13.tar.gz
    tar -xzf michi2-libraries-2026-12-13.tar.gz

and each library is at `<kind>/<preset>/<name>.fits`; `index.tsv` says of
each what it has, its SHA-256, and the command that makes it.

## 11. What was not ported of the old scripts

Every script of `make.libs` that makes a library is in `michi2 makelib` now
but these:

- The LVG macros obsolete since 2019-01-28
  (`make_lib_LVG/02_Make_Lib_LVG/obsolete_since_20190128/`, about 25): a
  ladder of one molecule or of a few at one redshift, with the gradient of
  the velocity and the line width fixed -- with `_Faster`, `_Cold` and
  `_Warm` variants --, and libraries of a fixed shape ("flower") at the
  redshifts of three sources. Any of them is `co_ci`, or a recipe of one's
  own, with `--set redshift=... --set model.dvddr=... --set
  model.line_width=...`.
- Two libraries of BC03 called "from_plang": they read two IDL save files
  that are not in `make.libs`.
- The FSPS library `tau_age_grid`: its input directory,
  `fsps_csp/tau_age_grid/`, is not in `make.libs`.
