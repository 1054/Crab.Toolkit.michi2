# The models and the codes a library is made of: where to get them, how to build them, what to run

`michi2 makelib` reads what the models printed. The models themselves are
not in the package: they are third-party, each with its own terms, and the
package gives the way to get them, not the files. This page says of each
where it comes from, how it is built, and what was run for the libraries that
michi2 v05 shipped. How a recipe then reads the files is in the user guide
(sections 9 and 10). The scripts with which the old libraries were made are
kept outside the repository, in the directory `Crab.Toolkit.michi2.make.libs`,
with the notes that say how the models were run.

## 1. What there is

| model or code | what it gives | the libraries that need it | where from |
|---|---|---|---|
| RADEX (van der Tak et al. 2007) | the excitation and the fluxes of a molecule | every library of line ladders | LAMDA's page for RADEX |
| the molecular data of LAMDA | the collision rates RADEX reads | every library of line ladders | LAMDA |
| BC03 (Bruzual & Charlot 2003) | stellar populations | the three libraries of BC03 | the site of G. Bruzual, the version of 2003 |
| FSPS (Conroy, Gunn & White 2009; Conroy & Gunn 2010) | stellar populations | the six libraries of FSPS | the code on GitHub; the page of C. Conroy |
| Draine & Li (2007), and its files updated in 2014 | the emission of dust | the four libraries of Draine & Li | the site of B. Draine; the files updated in 2014 as CIGALE has them |
| Mullaney et al. (2011) | the spectra of AGN | `lib.MullaneyAGN` | table 3 of the paper |

Two more were kept with the old scripts and are used by no library of the
package: RADMC-3D (a three-dimensional radiative transfer code) and the
models of an AGN torus of Siebenmorgen et al., whose recorded address
(`http://www.eso.org/~rsiebenm/agn_models/`) answers 404 today.

The addresses were visited on 2026-12-12; the two that did not answer are
said so where they come.

## 2. RADEX

RADEX is the one-dimensional, non-LTE radiative transfer code of van der Tak
et al. (2007, A&A 468, 627), in the escape probability approximation. The
public version (`30nov2011`) is linked from LAMDA,
http://home.strw.leidenuniv.nl/~moldata/radex.html ; the address of the
author that the Makefile of RADEX gives is
https://sron.rug.nl/~vdtak/radex/index.shtml (not answered on 2026-12-12).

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
(`Padova1994.BaSeL.Z0.0190`).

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
(2009, ApJ 706, 544) and Conroy & Gunn (2010, ApJ 712, 833), is on GitHub,
https://github.com/cconroy20/fsps (under the MIT licence); the page recorded
with it is http://people.ucsc.edu/~conroy/FSPS.html .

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
CIGALE team, as the note kept with the old scripts says. Both sets are read
as they come: no building, nothing to run.

## 6. The AGN of Mullaney et al.

Table 3 of Mullaney et al. (2011, MNRAS 414, 1082) gives the wavelength and
the flux of the mean AGN, of the luminous ones and of the less luminous
ones; the recipe reads it as text (`mullaney/Mullaney_AGN_table3.txt` in the
third-party data, section 7).
The three points at 0.1, 0.344 and 0.65 µm put before the table are in the
recipe.

## 7. The third-party data

The recipes find all of this by themselves in one directory, the
*third-party data*, in a fixed layout (the table in the user guide, section
10; RADEX in `radex/`): `data/third_party/` of a checkout -- none of it in
the repository --, else `~/.michi2/third_party`, or what
`$MICHI2_THIRD_PARTY` names.

    michi2 makelib setup                  # from make.libs, the directory in which the libraries of v05 were made
    michi2 makelib setup --download URL   # the archive of the data

The archive is to go on GitHub Releases or Zenodo. Its link is not public:
before it is, whether each item may be passed on is to be settled -- BC03
and its models, the models of Siebenmorgen et al. and the table of Mullaney
et al. above all --, and the table of where each comes from and under what
terms is to be agreed.
