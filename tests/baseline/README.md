# Frozen reference outputs of the legacy pipeline

Produced by `make_baseline.py` with the commands defined in
`../legacy_commands.py`; the tests compare against these files. A difference in
them means that the results of the legacy pipeline (michi2_v05 and the old
plotting scripts) have changed.

| path | content |
|---|---|
| `lvg_demo/fit.out`, `lvg_demo/fit.out.info` | michi2_v05 on the LVG demo, every one of the 5576 templates (`-sampling 20000`, one thread). The rows are sorted by template index: michi2_v05 writes them in sampling order, which differs between platforms. |
| `lvg_demo/plot/` | the tables that `michi2_plot_LVG_fitting_results.py` writes for that fit |
| `sed_arp220/inputs/` | the configuration of the 2019 Arp220 run, used by the tests: `fit_5.in`, `filter.list`, the filter curves it refers to, and the photometry table that the plotting script reads. The demo directory holds the photometry only. |
| `sed_arp220/fit_5.<platform>.out`, `.info` | michi2_v05 on that configuration (`-sampling 600`, one thread, the two default constraints) |
| `sed_arp220/plot_<platform>/` | the tables that the SED plotting script writes for that fit |

`radex/co_t5_n2.inp`, `radex/co_t5_n2.out`, `radex/catom_not_converged.out` are
what the public RADEX (30nov2011, built with gfortran on an arm64 Mac) read
and wrote for one run each: the input, a run that converged, and one that did
not ("**** iterations"). `tests/test_makelib.py` reads them, and with
`MICHI2_RADEX` set runs the first again and compares.

`<platform>` is `mac` or `linux`. The michi2_v05 output of the SED run is kept
per platform because which trials it samples depends on `rand()`, whose sequence
differs between platforms. With one thread it is deterministic: a second run
gives the same output. The other files do not depend on the platform.

The SED libraries are unzipped from `data/lib_SED` (zip files in git), so the
tests run on a fresh checkout.

`makelib_digests.json` is of the libraries michi2 makes, not of v05: of
every preset of the package (`<kind>/<preset>`) the number and the SHA-256 of
the data rows of its library, and the SHA-256 of the RADEX that ran for the
line ladders. It was written on 2026-12-12 with the package at 1ec7f80, by
`make_makelib_digests.py` next to it (it needs the third-party data,
`michi2 makelib setup`, or the models by `MICHI2_SED_MODELS` and RADEX by
`MICHI2_RADEX`); `tests/test_makelib_digests.py` makes the libraries again
and compares. The rows are what the presets make; the header, which has the
date, is not hashed. The seven presets of the modified blackbodies, of the dust
grey and thick, of the HFLS-3 template and of the third band of Draine and Li
were added on 2026-12-12 with the package at `466702a` (the note of the file
says which). What `mbb_dust` and `fir_thick_dust` make is compared on a fresh
checkout too, by `tests/test_makelib_dust.py`: they need no third-party data.
(The first digests of the dust grey and thick, taken before its opacity
was written without the subtraction, differed on ubuntu from a Mac: with
`1 - exp(-tau)` the last digit of a few numbers depends on the platform.)
The seven presets of the AGN of Siebenmorgen et al. and of the lines were
added the same day with the package at `932fe2c`; what the two of the
lines make is compared with the baseline on a fresh checkout too, by
`tests/test_makelib_agn_lines.py`.

The seven presets of the line ladders that came with makelib step 6
(`co_hcn_cs_hcop`, `one_zone_577`, `one_zone_577e`, `one_zone_577f`,
`one_zone_577g`, `subbeam`, `subbeam_uniform_sphere`) were added on
2026-12-13 with the package at `49695a5`: the first whole, the other six on
a slice of their grid (`SLICES` in the script), as their grids are minutes
of RADEX; what they make whole is compared with the libraries of make.libs
where those are (`tests/test_makelib_one_zone.py`). The file keeps too the
SHA-256 of the RADEX of the uniform sphere that ran.

Regenerate, from the root of the repository (the michi2_v05 binary of your
platform must be runnable):

    python tests/baseline/make_baseline.py          # both
    python tests/baseline/make_baseline.py lvg      # one of them

The tests:

| test | needs | time |
|---|---|---|
| `test_legacy_scripts_compile.py` | nothing | seconds |
| `test_lvg_demo_pipeline.py::test_plotting_script_reproduces_the_frozen_tables` | nothing | 5 s |
| `test_sed_demo_pipeline.py::test_plotting_script_reproduces_the_frozen_tables` | a frozen michi2_v05 output for the platform | 5 s |
| `test_demos.py` | the michi2_v05 binary | 10–33 s each |
| `test_lvg_demo_pipeline.py::test_v05_visits_every_template_with_the_same_chi2` | the michi2_v05 binary | 51 s |
| `test_sed_demo_pipeline.py::test_v05_gives_the_frozen_output` | the binary and a frozen output for the platform | 96 s |
| `test_makelib_digests.py` | the third-party data, and for the line ladders the build of RADEX that made the digests | 145 s |
| `test_makelib_one_zone.py`, the two slow ones | make.libs, RADEX, and the RADEX of the uniform sphere | 25 s |

`pytest -m "not slow"` runs the first three; `pytest` runs all of them.
