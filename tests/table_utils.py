"""Reading the ASCII tables that michi2_v05 and the old plotting scripts write."""

import re


def numeric_rows(path):
    """All rows of an ASCII table that consist of numbers only.

    Works for the fit tables of michi2_v05, for the IPAC tables
    `best-fit_param_*.txt` and for the `chi-square_table_*.txt` files, whose
    data lines start with a '#'. Header lines are skipped.
    """
    rows = []
    with open(path, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            tokens = line.lstrip().lstrip('#').split()
            if not tokens:
                continue
            try:
                rows.append([float(token) for token in tokens])
            except ValueError:
                continue
    return rows


def _n_libraries(fit_out):
    """Number of libraries from the header line of a michi2_v05 output table."""
    with open(fit_out, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if line.startswith('#'):
                names = line.lstrip('#').split()
                if names:
                    return sum(1 for name in names if re.fullmatch(r'i[1-9]\d*', name))
    raise ValueError('no header line in %s' % fit_out)


def fit_out_rows(fit_out):
    """Rows of a michi2_v05 output table as (indices, coefficients, chi2).

    The columns are i0, chi2, i1, a1, i2, a2, ..., followed by the parameters.
    `indices` is the tuple (i1, i2, ...) of every row, `coefficients` the tuple
    (a1, a2, ...).
    """
    n_lib = _n_libraries(fit_out)
    indices, coefficients, chi2 = [], [], []
    for row in numeric_rows(fit_out):
        indices.append(tuple(int(value) for value in row[2:2 + 2 * n_lib:2]))
        coefficients.append(tuple(row[3:3 + 2 * n_lib:2]))
        chi2.append(row[1])
    return indices, coefficients, chi2


def assert_tables_equal(actual_dir, expected_dir, rtol=1e-8, atol=1e-12, any_order=False):
    """Every table of `expected_dir` exists in `actual_dir` with the same numbers.

    With `any_order` the rows are compared as sets: for a table written in the
    order in which the trials came, which is the order of the random draws.
    """
    import os

    import numpy as np

    names = sorted(os.listdir(expected_dir))
    assert names, 'no tables in %s' % expected_dir
    for name in names:
        actual = numeric_rows(os.path.join(actual_dir, name))
        expected = numeric_rows(os.path.join(expected_dir, name))
        assert len(actual) == len(expected) > 0, name
        if any_order:
            assert all(len(row) == len(reference) for row, reference in zip(actual, expected)), name
            key = lambda row: tuple(np.nan_to_num(np.array(row, dtype=float), nan=0.0, posinf=1e308, neginf=-1e308))
            actual, expected = sorted(actual, key=key), sorted(expected, key=key)
        assert all(len(row) == len(reference) for row, reference in zip(actual, expected)), name
        np.testing.assert_allclose(actual, expected, rtol=rtol, atol=atol, equal_nan=True, err_msg=name)
