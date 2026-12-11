"""The statistics of the new tables of a fit (milestone M4): the quantiles under the posterior, and whether a quantity varies."""

import numpy as np
import pytest

from michi2 import postprocess
from michi2.adapters.base import Quantity


def test_the_quantiles_under_the_posterior():
    """Where the weights running up, over the values sorted, cross q times their sum -- between one value and the next in proportion,
    as the core does it for the parameters of a library. A nan is no value; a weight of 0 counts for nothing."""
    values, weights = [3.0, 1.0, np.nan, 2.0, 4.0], [0.25, 0.5, 9.0, 0.25, 0.0]

    def quantile(q):
        return postprocess.weighted_quantile(values, weights, q)
    # sorted: 1 (a weight of 0.5), 2 (0.25), 3 (0.25)
    assert quantile(0.16) == pytest.approx(1.32)  # 0.16 of the weight into the 0.5 of the value 1: 0.32 of the way to the value 2
    assert quantile(0.5) == pytest.approx(2.0)
    assert quantile(0.6) == pytest.approx(2.4)  # past the weight of 1 and 0.1 into that of 2: 0.4 of the way to 3
    assert quantile(0.9) == 3.0
    assert np.isnan(postprocess.weighted_quantile([np.nan, 1.0], [1.0, 0.0], 0.5))  # nothing that counts
    assert postprocess.weighted_quantile([1.0, 3.0], None, 0.5) == 3.0  # no weights: every value counts once
    interval = postprocess.posterior_interval(values, weights)
    assert list(interval) == ['p2.5', 'p16', 'p50', 'p84', 'p97.5'] and interval['p84'] == 3.0  # 0.84 is within the weight of the value 3
    assert all(np.isnan(value) for value in postprocess.posterior_interval(values, None).values())  # no posterior: no quantiles


def test_the_quantiles_of_a_quantity_that_is_zero_in_solutions():
    """-inf is the logarithm of a quantity that is 0 -- a component a solution does without --: a value. Where most of the weight is
    on it the quantile is -inf; were it left out, the quantiles would be those of the little that is left."""
    interval = postprocess.posterior_interval([-np.inf, 8.0, 9.0], [0.7, 0.2, 0.1])
    assert interval['p2.5'] == -np.inf and interval['p16'] == -np.inf and interval['p50'] == -np.inf
    assert interval['p84'] == pytest.approx(8.7) and interval['p97.5'] == 9.0  # past the weight on -inf: among the values that are left
    assert postprocess.posterior_interval([-np.inf, -np.inf], [0.5, 0.5])['p97.5'] == -np.inf


def test_whether_a_quantity_varies():
    """A nan is no value; -inf is one, so a quantity that is 0 in some solutions and not in others varies."""
    def varies(*values):
        return Quantity('x', 'x', '', np.array(values)).varied
    assert not varies(2.0, 2.0) and not varies(2.0, 2.0 + 1e-13)
    assert not varies(np.nan, np.nan) and not varies(-np.inf, -np.inf)
    assert varies(2.0, 3.0) and varies(2.0, np.nan, 3.0) and varies(-np.inf, 8.0)
