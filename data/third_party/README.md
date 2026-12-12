# The third-party data of makelib

This directory holds what the libraries of michi2 are made of and what is
not michi2's: RADEX and its files of molecular data, what BC03 and FSPS
printed, the files of Draine & Li (2007), table 3 of Mullaney et al. (2011),
the spectra of the torus models of Siebenmorgen et al., and the starburst
template of HFLS-3. Each has its own terms, so none of it is in the
repository -- this page is the only file that is -- and none is in the wheel.
The package gives the way to get it:

```bash
michi2 makelib setup                    # from make.libs, where it is on this machine
michi2 makelib setup --from DIR         # make.libs is elsewhere: only what the libraries read is copied
michi2 makelib setup --download URL     # the archive of the data, by its link (docs/models.md)
michi2 makelib setup --only radex,dl07  # some of it
michi2 makelib setup --with-programs    # also BC03 and FSPS themselves, to run them again
```

Run again, `setup` says what is there and what is not, and copies nothing of
what is there (`--force` writes over it).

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

Another directory is named with `$MICHI2_THIRD_PARTY`; the data go elsewhere
with `--into DIR`. The directory is found as `data/third_party/` of a
checkout, or `~/.michi2/third_party` when the package is installed. What a
single recipe reads from elsewhere is said with `--radex`, `--data-dir` and
`--models` (user guide, sections 9 and 10).
