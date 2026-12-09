"""The legacy SED pipeline on the Arp220 demo: michi2_v05 and the SED plotting script.

These tests characterise the pipeline before the refactor. They need the
libraries of the demo, which are in data/lib_SED, and are skipped without them.

The frozen output of michi2_v05 is kept per platform: which trials it samples
depends on rand(), whose sequence differs between platforms.
"""

import shutil

import numpy as np
import pytest

import legacy_commands as L
import table_utils

FROZEN = L.BASELINE / 'sed_arp220'


def frozen_fit_out():
    return FROZEN / ('fit_5.%s.out' % L.platform_key())


@pytest.mark.slow
def test_v05_gives_the_frozen_output(v05, sed_dir):
    if not frozen_fit_out().exists():
        pytest.skip('no frozen michi2_v05 output for this platform; run tests/baseline/make_baseline.py sed')
    L.run(L.v05_sed_fit(), sed_dir)

    indices, _, chi2 = table_utils.fit_out_rows(sed_dir / L.SED_FIT_OUT)
    reference_indices, _, reference_chi2 = table_utils.fit_out_rows(frozen_fit_out())
    assert len(indices) > 100
    assert indices == reference_indices  # with one thread michi2_v05 samples the same trials every time
    np.testing.assert_allclose(chi2, reference_chi2, rtol=1e-9)


def test_plotting_script_reproduces_the_frozen_tables(sed_dir):
    fit_out = frozen_fit_out()
    if not fit_out.exists():
        pytest.skip('no frozen michi2_v05 output for this platform; run tests/baseline/make_baseline.py sed')
    shutil.copy(fit_out, sed_dir / L.SED_FIT_OUT)
    shutil.copy(str(fit_out) + '.info', sed_dir / (L.SED_FIT_OUT + '.info'))
    L.run(L.sed_plot(), sed_dir)

    table_utils.assert_tables_equal(sed_dir / 'results_fit_5', FROZEN / ('plot_%s' % L.platform_key()))
    assert (sed_dir / 'results_fit_5' / 'fit_5.pdf').stat().st_size > 0
