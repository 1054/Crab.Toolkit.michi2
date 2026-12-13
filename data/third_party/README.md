# The third-party data of makelib

This directory holds what the libraries of michi2 are made of and what is
not michi2's: RADEX and its files of molecular data, what BC03 and FSPS
printed, the files of Draine & Li (2007), table 3 of Mullaney et al. (2011),
the spectra of the torus models of Siebenmorgen et al., and the starburst
template of HFLS-3. Each has its own terms, so none of it is in the
repository -- this page is the only file that is -- and none is in the wheel.
The licence of michi2 does not cover any of it; where each item comes from
and what to cite is in the table at the end. The package gives the way to
get it:

```bash
michi2 makelib setup                    # from make.libs, where it is on this machine
michi2 makelib setup --from DIR         # make.libs is elsewhere: only what the libraries read is copied
michi2 makelib setup --download          # the archive of the data as published, its SHA-256 checked (docs/models.md)
michi2 makelib setup --only radex,dl07  # some of it
michi2 makelib setup --with-programs    # also BC03 and FSPS themselves, to run them again
michi2 makelib setup --pack FILE.tar.gz # the data that are there, into one archive to give to others
```

Run again, `setup` says what is there and what is not, and copies nothing of
what is there (`--force` writes over it).

The archive of the data as published is
`https://cosmos.ac.cn/michi2/michi2-third-party-2026-12-13.tar.gz`
(made on 2026-12-13: 13,954 files, 220 MB), of SHA-256
`c90f484d4abfd6ef08188a855d612348b277f3f54371caa82eacae8621c608c1`; with
no link, `--download` takes it and checks that digest. To have the data
from an archive that is elsewhere, then: `michi2 makelib setup --download
URL --sha256 HEX`.

`--pack` writes an archive that `--download` unpacks: the whole of every
group of the data that is there, with this page; nothing hidden goes in. The
same data give the same archive, so the SHA-256 that `--pack` prints can be
published with it, and given to `--download` as `--sha256 HEX`.
When the data are unpacked into a checkout, its own copy of this page is
left as it is.

What is there follows one layout, by which every recipe of the package finds
its files without anything being said:

| directory | what is in it | read by the recipes of |
|---|---|---|
| `radex/` | `bin/radex` for macOS on arm64; `bin_mac/` for macOS on x86_64 (`radex_LVG`, `radex_uniform_sphere`); `bin_linux/` for Linux on x86_64; `src/`; `src_uniform_sphere/`, the source of the RADEX of the uniform sphere, which `setup` builds (`radex_uniform_sphere`) with gfortran; `data/`, the files of molecular data | line ladders |
| `bc03/` | `out_constant_SFH_wave_flux_at_*.txt`, `out_constant_SFH_age_and_mass_tot.txt`: what BC03 printed | BC03 |
| `fsps/` | `csp/<run>/CSP*.out.spec` of composite populations; `ssp/SSP_*.out.spec` of simple ones | FSPS |
| `dl07/` | `U0.10/U0.10_0.10_MW3.1_00.txt`, ...: the files of Draine & Li as they were first published | Draine & Li (2007) |
| `dl14/` | `U0.100_0.100_MW3.1_000/spec_1.0.dat`, ...: the same files updated in 2014 | Draine & Li, updated |
| `mullaney/` | `Mullaney_AGN_table3.txt` | the AGN of Mullaney et al. |
| `siebenmorgen/` | the 3600 spectra `R*.th*` | the torus of Siebenmorgen et al. |
| `hfls3/` | `sed_z101_U101_radio.Riechers.txt` | the starburst of HFLS-3 |
| `bc03/program/`, `fsps/program/` | the codes that made the models, with `--with-programs` only | nothing: to run them again |

The executables of RADEX are for the three machines named, and each needs
the Fortran runtime of the machine it was built on: that of Homebrew's gcc
on macOS on arm64 (`brew install gcc`), `libgfortran5` on Linux, and for
the two of macOS on x86_64 the library where Homebrew or MacPorts had it
then. Where that is not at hand, RADEX is built from `src/` by its
Makefile, with gfortran; on a machine that has no RADEX of the uniform
sphere, `setup` builds it from its source (docs/models.md).

Another directory is named with `$MICHI2_THIRD_PARTY`; the data go elsewhere
with `--into DIR`. The directory is found as `data/third_party/` of a
checkout, or `~/.michi2/third_party` when the package is installed. What a
single recipe reads from elsewhere is said with `--radex`, `--data-dir` and
`--models` (user guide, sections 9 and 10).

## Where each item comes from, and what to cite

The addresses were visited on 2026-12-13; what the pages say of the use of
each item is quoted in docs/models.md.

| directory | whose it is, and where from | to cite |
|---|---|---|
| `radex/` | RADEX, the public version of 30 November 2011, of Floris van der Tak and his co-authors: the author's page, `sronpersonalpages.nl/~vdtak/radex/` (linked from LAMDA's page for RADEX) | van der Tak, Black, Schöier, Jansen & van Dishoeck 2007, A&A 468, 627 |
| `radex/data/` | the files of molecular data of LAMDA, the Leiden Atomic and Molecular Database: `home.strw.leidenuniv.nl/~moldata/` | Schöier, van der Tak, van Dishoeck & Black 2005, A&A 432, 369; and, for the data of a molecule, the papers its file names |
| `bc03/` | what a run of BC03 printed, with the models of 2003: the site of Gustavo Bruzual, `www.bruzual.org/bc03/` | Bruzual & Charlot 2003, MNRAS 344, 1000 |
| `fsps/` | what runs of FSPS printed: the code of Charlie Conroy and contributors, `github.com/cconroy20/fsps`, under the MIT licence | Conroy, Gunn & White 2009, ApJ 699, 486; Conroy & Gunn 2010, ApJ 712, 833 |
| `dl07/` | the emission of dust of Bruce Draine and Aigen Li, as first published: `www.astro.princeton.edu/~draine/dust/irem.html` | Draine & Li 2007, ApJ 657, 810; Li & Draine 2001, ApJ 554, 778 |
| `dl14/` | the same files as updated in 2014, as the CIGALE team has them | Draine & Li 2007, ApJ 657, 810 |
| `mullaney/` | table 3 of the paper | Mullaney, Alexander, Goulding & Hickox 2011, MNRAS 414, 1082 |
| `siebenmorgen/` | the models of the dusty torus of Ralf Siebenmorgen and Andreas Efstathiou, which his page at ESO offered (`eso.org/~rsiebenm/agn_models/`, not answered today) | Siebenmorgen & Efstathiou, SED models of AGN, arXiv astro-ph/0412023 |
| `hfls3/` | the starburst spectrum of HFLS-3, a file of Dominik Riechers | Riechers et al. 2013, Nature 496, 329 |
| `bc03/program/` | BC03 itself: the site of G. Bruzual | Bruzual & Charlot 2003, MNRAS 344, 1000 |
| `fsps/program/` | FSPS itself, under the MIT licence | Conroy, Gunn & White 2009; Conroy & Gunn 2010 |
