# Example 3 — SED fit of an A³COSMOS source (ID 628146, z = 1.4456)

About 100 bands from the UV to the radio, fitted with the default five
components: BC03.MultiAge stellar + Mullaney AGN + DL07UPD2010 warm and cold
dust + radio frozen to the IR–radio relation (qIR = 2.4).

| file | content |
|------|---------|
| `datatable_photometry.txt` | the photometry: wavelength, flux, error, unit, band name |
| `datatable_id_ra_dec_zspec.txt` | ID, RA, Dec, spectroscopic redshift (fourth column) |
| `run_demo.bash` | deploys the libraries, runs a smoke test and the fit |

## Run it

```bash
source /path/to/Crab.Toolkit.michi2/SETUP.bash     # BASH shell only
bash run_demo.bash
```

The script works inside the working directory `run_ID_628146/`: it (1) deploys
the zipped model libraries, the filter curves and `filter.list`, (2) runs a
30-trial smoke test, and (3) runs a `-sampling 3000` fit (a few minutes with 2
threads).

`SAMPLING`, `PARALLEL` and `WORKDIR` can be set as environment variables.

## Outputs (in `run_ID_628146/`)

```
fit_5.out                              # chi2 + params per model combination
results_fit_5/best-fit_param_*.txt     # per-parameter statistics
results_fit_5/chi-square_table_*.txt   # raw (chi2, param) pairs
results_fit_5/fit_5.pdf                # best-fit SED + component decomposition
```
