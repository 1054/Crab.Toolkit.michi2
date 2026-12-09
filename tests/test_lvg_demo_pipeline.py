"""The legacy LVG pipeline on the LVG demo: michi2_v05 and michi2_plot_LVG_fitting_results.py.

These tests characterise the pipeline before the refactor. michi2_v05 must give
the same chi2 for every template, and the plotting script the same tables, as the
outputs frozen in tests/baseline/lvg_demo (see tests/baseline/README.md).
"""

import shutil

import numpy as np
import pytest

import legacy_commands as L
import table_utils

FROZEN = L.BASELINE / 'lvg_demo'


@pytest.mark.slow
def test_v05_visits_every_template_with_the_same_chi2(v05, lvg_dir):
    (lvg_dir / 'output').mkdir()
    L.run(L.v05_lvg_fit(), lvg_dir)

    indices, _, chi2 = table_utils.fit_out_rows(lvg_dir / 'output' / 'fit.out')
    reference_indices, _, reference_chi2 = table_utils.fit_out_rows(FROZEN / 'fit.out')
    assert len(indices) == len(set(indices)) == L.LVG_N_TEMPLATES
    assert set(indices) == set(reference_indices)

    chi2_of = dict(zip(indices, chi2))
    reference = dict(zip(reference_indices, reference_chi2))
    order = sorted(reference)
    np.testing.assert_allclose([chi2_of[index] for index in order],
                               [reference[index] for index in order], rtol=1e-9)


def test_plotting_script_reproduces_the_frozen_tables(tmp_path, lvg_dir):
    (lvg_dir / 'output').mkdir()
    for name in ('fit.out', 'fit.out.info'):
        shutil.copy(FROZEN / name, lvg_dir / 'output' / name)
    L.run(L.lvg_plot(), lvg_dir)

    table_utils.assert_tables_equal(lvg_dir / 'output', FROZEN / 'plot')
    for name in ('fit.pdf', 'fit.chisq.pdf'):
        assert (lvg_dir / 'output' / name).stat().st_size > 0
