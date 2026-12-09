#!/bin/bash
# LVG demo: fit the four lines in lines.txt with one component, and plot the result.
#
# Usage (BASH shell only):
#     source /path/to/Crab.Toolkit.michi2/SETUP.bash
#     bash run_lvg_fitting_michi2.sh
#
# The unzipped library and the outputs go into the working directory WORKDIR,
# so that this directory stays as it is. SAMPLING, PARALLEL and WORKDIR can be
# set as environment variables.
#

set -e

LIB=lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg
SAMPLING="${SAMPLING:-20000}"
PARALLEL="${PARALLEL:-2}"
WORKDIR="${WORKDIR:-run_lvg}"

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

if [[ ! -f "$here/lines.txt" || ! -f "$here/${LIB}.zip" ]]; then
    echo "Error! lines.txt or ${LIB}.zip not found in $here!"
    exit 255
fi

mkdir -p "$WORKDIR" && cd "$WORKDIR"
cp "$here/lines.txt" .
unzip -o -q "$here/${LIB}.zip"

# 20000 is more than the number of templates (5576), so every template is fitted
michi2_v05 -obs lines.txt \
           -lib ${LIB} \
           -out output/fit.out \
           -sampling ${SAMPLING} \
           -parallel ${PARALLEL}

# 450e-6 Mpc = 450 pc; the distance enters M_H2 only
michi2_plot_LVG_fitting_results.py output/fit.out -distance 450e-6

echo ""
echo "Done. Key outputs (in $WORKDIR/output):"
echo "  fit.out                     (chi2 + params per template)"
echo "  best-fit_param_*.txt        (per-parameter statistics)"
echo "  fit.pdf, fit.chisq.pdf      (the line ratios, and the chi-square distributions)"
