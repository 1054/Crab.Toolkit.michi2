# Example 2 — SED fit of Arp220 (z = 0.018126)

Arp220, a nearby luminous infrared galaxy. The only input is
`datatable_photometry.txt`: photometry compiled from the literature, with the
band name and the reference code in every row (105 rows, from the UV to the
radio).

The fit uses five components: the FSPS CSP (tau = 1 Gyr) stellar library, the
Mullaney AGN templates, the DL07 warm and cold dust, and the radio power law.
The warm and the cold dust share one grid point and the radio normalisation is
tied to the IR luminosity (the wrapper's defaults).

## Run it

```bash
source /path/to/Crab.Toolkit.michi2/SETUP.bash     # BASH shell only
bash run_demo.bash
```

The script (1) deploys the zipped model libraries, the filter curves and
`filter.list` from `data/` of the toolkit, (2) runs a 30-trial smoke test, and
(3) runs the fit — all inside the working directory `run_Arp220/`, so that this
directory stays as it is.

In steps 2 and 3, `-filter-flux` prepares `fit_5.in`: bands with a low
signal-to-noise ratio are dropped and bands measured twice are averaged. 88
bands are fitted.

| variable | default | meaning |
|----------|---------|---------|
| `SAMPLING` | 1000 | number of trials. 1000 is a quick look (about one minute with 4 threads); use 15000 or more for reported values |
| `PARALLEL` | 4 | number of threads |
| `WORKDIR` | `run_Arp220` | working directory |

## Outputs (in `run_Arp220/`)

```
fit_5.out                              # chi2 + params per model combination
results_fit_5/best-fit_param_*.txt     # per-parameter statistics
results_fit_5/chi-square_table_*.txt   # raw (chi2, param) pairs
results_fit_5/fit_5.pdf                # best-fit SED + component decomposition
results_fit_5/fit_5.best.pdf           # the best-fit SED only
```

A run with `-sampling 1000` (4 threads) gave log Mstar = 10.83,
log LIR_total = 11.82 and log Mdust_total = 8.98 (best values). The
library-combination sampling is stochastic, so expect some run-to-run scatter,
and use `-sampling 15000+` for reported values.
