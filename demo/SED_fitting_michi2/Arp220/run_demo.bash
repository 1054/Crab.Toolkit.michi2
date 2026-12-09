#!/bin/bash
#
# michi2 SED-fitting example — Arp220 (z = 0.018126), a nearby luminous
# infrared galaxy.
#
# The only input is datatable_photometry.txt: photometry compiled from the
# literature, with the band name and the reference code in every row
# (105 rows, from the UV to the radio).
#
# Usage (BASH shell only):
#     source /path/to/Crab.Toolkit.michi2/SETUP.bash
#     bash run_demo.bash
#
# The libraries and the outputs go into the working directory WORKDIR, so that
# this directory stays as it is. SAMPLING, PARALLEL and WORKDIR can be set as
# environment variables, e.g. SAMPLING=15000 bash run_demo.bash
#

set -e

FLUX_FILE="datatable_photometry.txt"
REDSHIFT="0.018126"
SAMPLING="${SAMPLING:-1000}"
PARALLEL="${PARALLEL:-4}"
WORKDIR="${WORKDIR:-run_Arp220}"

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

if [[ ! -f "$here/$FLUX_FILE" ]]; then
    echo "Error! \"$FLUX_FILE\" not found in $here!"
    exit 255
fi

mkdir -p "$WORKDIR" && cd "$WORKDIR"
cp "$here/$FLUX_FILE" .

# 1. Deploy the model libraries (FSPS stellar, Mullaney AGN, DL07 warm and cold
#    dust, radio), the filter curves and filter.list.
michi2-deploy-files SED FSPS

# 2. Quick smoke test (sampling 30 — checks the pipeline only; the fitted
#    parameter files from a trial run are NOT meaningful).
michi2-run-SED-fitting-v5 -flux "$FLUX_FILE" -redshift $REDSHIFT \
    -lib-stellar FSPS.CSP.tau.1Gyr -obj-name Arp220 -filter-flux -trial -overwrite

# 3. The fit. -filter-flux prepares fit_5.in: bands with a low signal-to-noise
#    ratio are dropped and bands measured twice are averaged; 88 bands are fitted.
#    1000 is a quick look (about one minute with 4 threads); use 15000 or more
#    for reported values.
michi2-run-SED-fitting-v5 -flux "$FLUX_FILE" -redshift $REDSHIFT \
    -lib-stellar FSPS.CSP.tau.1Gyr -obj-name Arp220 -filter-flux \
    -parallel $PARALLEL -sampling $SAMPLING -overwrite

echo ""
echo "Done. Key outputs (in $WORKDIR):"
echo "  fit_5.out                                (chi2 + params per combination)"
echo "  results_fit_5/best-fit_param_*.txt       (per-parameter statistics)"
echo "  results_fit_5/fit_5.pdf                  (best-fit SED + components)"
