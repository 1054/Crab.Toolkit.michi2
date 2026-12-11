"""What is made of the chi2 and of the posterior of every solution: the
intervals of a quantity, and the binned chi2 profile the scripts of michi2
v05 made.

Three intervals of a quantity are had, and the tables say which is which:

- `legacy_profile`: the definition of the scripts of v05 (CrabBin): the
  binned lowest chi2 against the quantity, interpolated in log between the
  bins, and the first and last crossing of chi2_min + delta -- one delta for
  all the quantities of a fit (5.89 for a SED fit, 3.505883 for a LVG fit),
  the "median" being the middle of the interval and "sigma" half its width;
  with several peaks the gap between them counts as in the interval;
- `dchi2_interval`: chi2_min + 1, the interval of this quantity alone, when
  the others are at their best (the profile likelihood);
- `posterior_interval`: the quantiles under the posterior, the coefficients
  and the other quantities integrated out.
"""

import math

import numpy as np


def _interp_log(x, y, at):
    """y interpolated at `at`, linearly in its logarithm in base 10; NaN
    where `at` is outside `x` or `y` was not above 0."""
    x, y, at = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(at, dtype=float)
    good = np.isfinite(y) & (y > 0.0)
    if good.sum() < 2:
        return np.full(at.shape, np.nan)
    return np.power(10.0, np.interp(at, x[good], np.log10(y[good]), left=np.nan, right=np.nan))


def legacy_profile(chisq, param, delta_chisq=2.3, log=False, nbin=None, step=None, smooth=None, within=None):
    """The binned chi2 profile of a quantity and the interval the scripts of
    michi2 v05 gave it (CrabBin.crab_bin_compute_param_chisq_histogram,
    followed step by step, so that a table made from an old fit table is the
    table the old scripts made).

    `chisq` and `param`: one value per solution (the chi2, and the quantity
    -- its logarithm in base 10 is taken here when `log` is set). `within`
    (the lowest and the highest value the quantity may take, in its own
    units) is the range binned: the solutions outside it do not count -- the
    LVG script of v05 gave one for every quantity, the SED script did not
    (the whole extent of the quantity was taken). Returns a
    dictionary: valid (any solution within chi2_min + delta_chisq), best (the
    mean of the parameter over the solutions of the lowest chi2, as logged
    when `log`), median, sigma, L68, H68, min_chisq, threshold_chisq,
    bin_edge, hist_x and hist_y (the lower edge of every bin with a solution
    and the lowest chi2 in it), smooth_x and smooth_y.
    """
    chisq = np.array(chisq, dtype=float)
    param = np.array(param, dtype=float)
    stats = {'valid': False, 'median': np.nan, 'sigma': np.nan, 'L68': np.nan, 'H68': np.nan, 'delta_chisq': delta_chisq}
    if chisq.size == 0 or not np.isfinite(chisq).any():
        stats.update({'best': np.nan, 'global_min_chisq': np.nan, 'min_chisq': np.nan, 'threshold_chisq': np.nan, 'bin_edge': np.zeros(0),
                      'hist_x': np.zeros(0), 'hist_y': np.zeros(0), 'smooth_x': np.zeros(0), 'smooth_y': np.zeros(0), 'min': np.nan, 'max': np.nan})
        return stats
    chisq = np.where(np.isnan(chisq), np.nan, chisq)
    chisq_global_min = np.nanmin(chisq)
    with np.errstate(invalid='ignore'):
        logged = np.where(param > 0, np.log10(np.where(param > 0, param, 1.0)), np.nan) if log else param.copy()
    param_min, param_max = np.nanmin(logged), np.nanmax(logged)
    if within is not None:  # what was given, in the units of the quantity
        with np.errstate(invalid='ignore', divide='ignore'):
            param_min = np.log10(within[0]) if log else within[0]
            param_max = np.log10(within[1]) if log else within[1]
    tied = np.abs(chisq - chisq_global_min) < 1e-6
    best = param[tied]
    best = np.mean(best) if len(best) > 1 else (best[0] if len(best) == 1 else np.nan)
    if log:
        with np.errstate(invalid='ignore', divide='ignore'):
            best = np.log10(best)
    # the solutions in range (all of them: the range is the whole extent of the quantity)
    in_range = ~np.isnan(logged)
    chisq_copy = np.where(in_range, chisq, np.nan)
    chisq_min, chisq_max = np.nanmin(chisq_copy), np.nanmax(chisq_copy)
    chisq_nonan = np.where(np.isnan(chisq_copy), chisq_max + 99.0, chisq_copy)
    param_nonan = np.where(np.isnan(logged), np.nanmin(logged) - 99.0, logged)
    valid_mask = chisq_nonan <= chisq_min + delta_chisq
    valid = bool(np.count_nonzero(valid_mask) > 0)
    valid_xrange = np.array([np.nan, np.nan])
    redefine = True
    if step is not None:
        nbin = int(np.ceil((param_max - param_min) / step))
        edge = np.linspace(param_min, param_max, num=nbin + 1, endpoint=True)
    elif nbin is not None:
        edge = np.linspace(param_min, param_max, num=nbin + 1, endpoint=True)
        redefine = False
    else:
        nbin = 100
        edge = np.linspace(param_min, param_max, num=nbin + 1, endpoint=True)
    bin_step = (param_max - param_min) / nbin
    if valid and redefine:
        # finer bins where the quantity is within chi2_min + delta_chisq, and
        # less fine around it: 0.6, 0.7 and 0.8 of the step
        xclip_min, xclip_max = np.nanmin(logged[valid_mask]), np.nanmax(logged[valid_mask])
        if xclip_min == xclip_max:
            valid_xrange = np.array([xclip_min - 0.05 * xclip_min, xclip_max + 0.05 * xclip_max])
        else:
            valid_xrange = np.array([xclip_min, xclip_max])
            with np.errstate(divide='ignore', invalid='ignore'):
                inverse = 1.0 / chisq_nonan
            xclip3_min = np.nanmin(logged[inverse >= 0.362 * np.max(inverse)])
            xclip3_max = np.nanmax(logged[inverse >= 0.362 * np.max(inverse)])
            xclip2_min = np.nanmin(logged[inverse >= 0.618 * np.max(inverse)])
            xclip2_max = np.nanmax(logged[inverse >= 0.618 * np.max(inverse)])
            edges = []
            cursor = param_min
            for until, factor in ((xclip3_min, 1.0), (xclip2_min, 0.8), (xclip_min, 0.7), (xclip_max, 0.6), (xclip2_max, 0.7), (xclip3_max, 0.8)):
                if cursor < until:
                    edges.extend(np.arange(cursor, until, bin_step * factor).tolist())
                    cursor = until
            if cursor <= param_max:
                edges.extend(np.arange(cursor, param_max + bin_step * 0.5, bin_step).tolist())
            edge = np.array(edges)
            nbin = len(edge) - 1
    # every point in its bin (the last bin is closed, as in CrabBin), then whether a bin has a point and the lowest chi2 in it
    count = len(edge) - 1
    at = np.clip(np.searchsorted(edge, param_nonan, side='right') - 1, 0, count - 1)
    in_bins = (param_nonan >= edge[0]) & (param_nonan <= edge[-1])
    counted = np.bincount(at[in_bins], minlength=count)
    lowest = np.full(count, np.inf)
    numbered = in_bins & ~np.isnan(chisq_copy)
    np.minimum.at(lowest, at[numbered], chisq_copy[numbered])
    has = counted > 0
    hist_x, hist_y = edge[:-1][has], np.where(np.isfinite(lowest[has]), lowest[has], np.nan)
    if smooth is not None:
        try:
            smooth = float(smooth)
        except (TypeError, ValueError):
            smooth = 0
        if smooth > 1.0:
            half = int(np.ceil(5.0 * smooth) / 2)
            x = np.arange(half * 2 + 1) - float(half)
            gaussian = np.exp(-0.5 * (x / (smooth / 2.35482)) ** 2)
            hist_y = np.convolve(hist_y, gaussian / np.sum(gaussian), mode='same')
            hist_y = hist_y - np.min(hist_y) + chisq_min
    smooth_x, smooth_y = hist_x.copy(), hist_y.copy()
    smooth_xrange = np.array([np.nan, np.nan])
    if valid and len(hist_x) > 1:
        # the profile interpolated in log10(chi2) at every left edge of a bin, and the first and the last bin where it is below the threshold
        smooth_x = edge[0:-1]
        smooth_y = _interp_log(hist_x, hist_y, smooth_x)
        below = np.argwhere(smooth_y <= chisq_min + delta_chisq).flatten()
        left, right = below[0], below[-1] + 1
        smooth_xrange = np.array([edge[left], edge[right]])
    if valid:
        if not np.isnan(smooth_xrange[0]) and not np.isnan(smooth_xrange[1]):
            stats['median'], stats['sigma'] = (smooth_xrange[0] + smooth_xrange[1]) / 2.0, (smooth_xrange[1] - smooth_xrange[0]) / 2.0
            stats['L68'], stats['H68'] = smooth_xrange[0], smooth_xrange[1]
        else:
            stats['median'], stats['sigma'] = (valid_xrange[0] + valid_xrange[1]) / 2.0, (valid_xrange[1] - valid_xrange[0]) / 2.0
            stats['L68'], stats['H68'] = valid_xrange[0], valid_xrange[1]
    stats.update({'valid': valid, 'best': float(best), 'global_min_chisq': float(chisq_global_min), 'min_chisq': float(chisq_min), 'max_chisq': float(chisq_max),
                  'threshold_chisq': float(chisq_min + delta_chisq), 'bin_step': float(bin_step), 'bin_numb': int(nbin), 'bin_edge': edge,
                  'hist_x': hist_x, 'hist_y': hist_y, 'smooth_x': smooth_x, 'smooth_y': smooth_y, 'smooth_xrange': smooth_xrange,
                  'min': float(param_min), 'max': float(param_max)})
    return stats


def dchi2_interval(values, chisq, delta=1.0):
    """The lowest and the highest value of the quantity among the solutions
    with chi2 <= chi2_min + delta: the interval of this quantity alone at
    delta (1: 1 sigma for one parameter of interest). (nan, nan) when there is none."""
    values, chisq = np.asarray(values, dtype=float), np.asarray(chisq, dtype=float)
    good = np.isfinite(values) & np.isfinite(chisq)
    if not good.any():
        return np.nan, np.nan
    inside = good & (chisq <= np.nanmin(chisq[good]) + delta)
    if not inside.any():
        return np.nan, np.nan
    return float(np.min(values[inside])), float(np.max(values[inside]))


def weighted_quantile(values, weights, q):
    """The quantile `q` (0 to 1) of `values` under `weights`: where the
    weights running up (over the values sorted) cross q times their sum,
    between one value and the next in proportion -- as the core does it for
    the parameters of a library. nan when nothing is had.

    A nan is no value and is left out. -inf is a value -- the logarithm of a
    quantity that is 0, a component the solution does without -- and counts:
    where most of the weight is on it, the quantile is -inf. There is no way
    from it to the next value, so it is not interpolated."""
    values, weights = np.asarray(values, dtype=float), np.asarray(weights, dtype=float)
    if weights.ndim == 0:  # none given: every value counts once
        weights = np.ones(values.shape)
    good = ~np.isnan(values) & np.isfinite(weights) & (weights > 0)
    if not good.any():
        return np.nan
    values, weights = values[good], weights[good]
    order = np.argsort(values, kind='stable')
    values, weights = values[order], weights[order]
    total = weights.sum()
    running = np.cumsum(weights)
    at = int(np.searchsorted(running, q * total, side='left'))
    at = min(at, len(values) - 1)
    before = running[at] - weights[at]
    if at + 1 == len(values) or q * total <= before or not (np.isfinite(values[at]) and np.isfinite(values[at + 1])):
        return float(values[at])
    # the share of the way from this value to the next that the running weights went past q
    return float(values[at] + (values[at + 1] - values[at]) * (q * total - before) / weights[at])


QUANTILES = (0.025, 0.16, 0.5, 0.84, 0.975)


def posterior_interval(values, weights):
    """The quantiles of a quantity under the posterior (2.5, 16, 50, 84 and
    97.5 per cent) as a dictionary {'p2.5': .., 'p16': .., 'p50': .., 'p84': .., 'p97.5': ..}."""
    keys = ('p2.5', 'p16', 'p50', 'p84', 'p97.5')
    if weights is None:
        return {key: np.nan for key in keys}
    return {key: weighted_quantile(values, weights, q) for key, q in zip(keys, QUANTILES)}


def peaks(values, chisq, delta=1.0):
    """How many separate regions of the quantity are within chi2_min + delta:
    0 when none, 1 when one, more when the solutions that close lie in
    separate ranges of the value (the grid values in between all far worse)."""
    low, high = dchi2_interval(values, chisq, delta)
    if not np.isfinite(low):
        return 0
    values, chisq = np.asarray(values, dtype=float), np.asarray(chisq, dtype=float)
    good = np.isfinite(values) & np.isfinite(chisq)
    grid, at = np.unique(values[good], return_inverse=True)  # the values in their order, each with the lowest chi2 of its solutions
    lowest = np.full(len(grid), np.inf)
    np.minimum.at(lowest, at, chisq[good])
    within = lowest <= lowest.min() + delta
    # how many runs of values there are between the first and the last that are within
    return int(np.count_nonzero(np.diff(np.concatenate(([False], within)).astype(int)) == 1))
