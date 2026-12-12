# LVG fitting demo: a single-component fit

Four lines (CO J=1-0, 2-1, 4-3 and [C I] 1-0) are fitted with one component,
using a z = 0 large-velocity-gradient (LVG) library in which T_kin, n_H2 and
X_CI/X_CO vary (5576 templates).

| file | content |
|---|---|
| `lines.txt` | observed line fluxes: X_species code, flux, error, name |
| `lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg.zip` | the LVG library, zipped; the run script unzips it |
| `run_lvg_fitting_michi2.sh` | fits and plots |

The library is made again with `michi2 makelib lvg co_ci_varying_abundance`, the
recipe of the package for it (RADEX is needed; the user guide, section 9).

Run it from anywhere, after `source SETUP.bash` (BASH shell):

```bash
bash run_lvg_fitting_michi2.sh
```

The script works inside the working directory `run_lvg/`: it unzips the library
there and writes the outputs to `run_lvg/output/`: `fit.out`,
`best-fit_param_*.txt`, `chi-square_table_*.txt`, `fit.pdf`, `fit.chisq.pdf`.

| variable | default | meaning |
|---|---|---|
| `SAMPLING` | 20000 | number of trials. It is more than the 5576 templates of the library, so every template is fitted |
| `PARALLEL` | 2 | number of threads |
| `WORKDIR` | `run_lvg` | working directory |

`-distance 450e-6` is 450 pc in Mpc; the distance enters M_H2 only.
