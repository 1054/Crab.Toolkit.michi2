#!/bin/bash
#
# michi2 SED-fitting example — an A³COSMOS source (ID 628146, z = 1.4456).
#
# The inputs are datatable_photometry.txt (about 100 bands from the UV to the
# radio, with the band name in every row) and datatable_id_ra_dec_zspec.txt
# (the spectroscopic redshift is its fourth column). The fit uses the default
# five components: BC03.MultiAge stellar + Mullaney AGN + DL07UPD2010 warm and
# cold dust + radio.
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
SAMPLING="${SAMPLING:-3000}"
PARALLEL="${PARALLEL:-2}"
WORKDIR="${WORKDIR:-run_ID_628146}"

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

if [[ ! -f "$here/$FLUX_FILE" ]]; then
    echo "Error! \"$FLUX_FILE\" not found in $here!"
    exit 255
fi

mkdir -p "$WORKDIR" && cd "$WORKDIR"
cp "$here/$FLUX_FILE" "$here/datatable_id_ra_dec_zspec.txt" .
redshift=$(grep -v '^#' datatable_id_ra_dec_zspec.txt | awk '{ print $4 }')

# 1. Deploy the model libraries (required in a fresh directory — the wrapper's
#    auto-deploy does not trigger when none of the libraries are present yet),
#    the filter curves and filter.list.
michi2-deploy-files SED

# 2. Quick smoke test (sampling 30 — checks the pipeline only).
michi2-run-SED-fitting-v5 -flux "$FLUX_FILE" -redshift $redshift -trial

# 3. The fit (3000 is a quick look; use 15000 or more for reported values).
michi2-run-SED-fitting-v5 -flux "$FLUX_FILE" -redshift $redshift \
    -parallel $PARALLEL -sampling $SAMPLING -lib-stellar BC03.MultiAge -overwrite

echo ""
echo "Done. Key outputs (in $WORKDIR):"
echo "  fit_5.out                              (chi2 + params per combination)"
echo "  results_fit_5/best-fit_param_*.txt     (per-parameter statistics)"
echo "  results_fit_5/fit_5.pdf                (best-fit SED + components)"
