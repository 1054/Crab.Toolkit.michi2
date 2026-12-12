"""Plots made with the public interface of Matplotlib only (F4): figures
are made without pyplot, and saved as PDF or PNG."""

import math
from pathlib import Path

import matplotlib
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib import ticker

import numpy as np

STYLES = ('-', '--', '-.', ':')
# The look of the figures of the plotting scripts of michi2 v05: Computer Modern on a figure of 8 by 5 inches, the ticks in on the
# four sides, a light dashed grid. Matplotlib's own math layout stands in for LaTeX, so that no TeX is needed.
LOOK = {
    'font.family': ['cmr10', 'STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'cm',
    'axes.unicode_minus': False,  # cmr10 has no minus sign of its own
    'axes.formatter.use_mathtext': True,  # what Matplotlib asks of cmr10
    'xtick.top': True,
    'ytick.right': True,
    'xtick.direction': 'in',
    'ytick.direction': 'in',
    'xtick.major.size': 10,
    'ytick.major.size': 10,
    'xtick.minor.size': 5,
    'ytick.minor.size': 5,
    'axes.grid': True,
    'grid.linestyle': '--',
    'grid.linewidth': 0.25,
    'grid.alpha': 0.8,
    'grid.color': 'b0b0b0',
}


def look():
    """The look of the figures of michi2 v05 (LOOK) around the figures that are made -- and saved: the math layout is read
    when the figure is drawn -- in it. Nothing of it is left afterwards."""
    return matplotlib.rc_context(LOOK)


def plain_or_power(value, position=None):
    """A tick of a logarithmic axis as the plotting scripts of michi2 v05 wrote it: a plain number from 0.001 to 1000, a power
    of ten beyond."""
    if value > 1000 or value < 0.001:
        return '10$^{%g}$' % np.log10(value)
    return '%g' % value


def logarithmic(axis):
    """A tick at every power of ten and a small one at each of 2 to 9 times it, as the scripts of michi2 v05 had their log axes."""
    axis.set_major_locator(ticker.LogLocator(base=10, numticks=30))
    axis.set_minor_locator(ticker.LogLocator(base=10, numticks=30, subs=np.arange(2.0, 10.0)))
    axis.set_major_formatter(ticker.FuncFormatter(plain_or_power))


def chi2_labels(ax, chi2, degrees, x=0.05, y=0.95):
    """The chi2 of the solutions drawn, at the top left of the axes as the plotting scripts of michi2 v05 wrote it: chi2 and --
    when `degrees` is above 0 -- chi2_r., the chi2 over it, on the first line; under them the values of the solutions in `chi2`
    ((the chi2, the colour it is drawn in), the worst first): the first, the last and every seventh-ish one in between, and a
    row of dots before the last. Returns where the text ends, in the coordinates of the axes."""
    chi2 = list(chi2)
    ax.text(x, y, r'$\chi^2$:', transform=ax.transAxes)
    columns = [(x + 0.04, lambda value: '%.1f' % value)]
    if degrees > 0:
        ax.text(x + 0.10, y, r'$\chi^2_{r.}$:', transform=ax.transAxes)
        columns.append((x + 0.14, lambda value: '%.2f' % (value / degrees)))
    step = len(chi2) // 7 + 1
    row = 0
    for n, (value, colour) in enumerate(chi2):
        last = n + 1 == len(chi2)
        if last:
            for at, _ in columns:
                ax.text(at, y - 0.03 * row, '......', color=colour, transform=ax.transAxes)
            row += 1
        if (n + 1) % step == 0 or n == 0 or last:
            for at, write in columns:
                ax.text(at, y - 0.03 * row, write(value), color=colour, transform=ax.transAxes)
            row += 1
    return x + 0.10 * len(columns)


def figure(width, height, rows=1, columns=1, dpi=None):
    """A figure of `rows` by `columns` axes, with an Agg canvas (the PDF and
    the PNG are both had from it), of `dpi` dots an inch (100 when not given)."""
    fig = Figure(figsize=(width, height), dpi=dpi)
    FigureCanvasAgg(fig)
    axes = np.array(fig.subplots(rows, columns, squeeze=False))
    return fig, axes


def save(fig, path, formats=('pdf',), tight=True):
    """Save `fig` to `path` without its extension, in every format; the files
    written. `tight`: cropped to what the figure holds; else as the figure is
    laid out."""
    path = str(path)
    stem = path[: -len(formats[0]) - 1] if any(path.endswith('.' + fmt) for fmt in formats) else path
    written = []
    for fmt in formats:
        fig.savefig('%s.%s' % (stem, fmt), **({'bbox_inches': 'tight'} if tight else {}))
        written.append(Path('%s.%s' % (stem, fmt)))
    return written


def weighted_histogram(values, weights, bins, range=None):
    """The weighted histogram of `values`: (edges, weights in every bin)."""
    values = np.asarray(values, dtype=float)
    good = np.isfinite(values)
    if weights is None:
        height, edges = np.histogram(values[good], bins=bins, range=range)
    else:
        weights = np.asarray(weights, dtype=float)
        height, edges = np.histogram(values[good], bins=bins, range=range, weights=weights[good])
    return edges, height


def _lowest(x, y, chi2, most=300):
    """The lowest chi2 at every point of the grid two quantities make: (x of the columns, y of the rows, the matrix, NaN where there is no solution).
    A quantity with more than `most` values is binned in 200."""
    x, y, chi2 = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(chi2, dtype=float)
    good = np.isfinite(x) & np.isfinite(y) & np.isfinite(chi2)
    x, y, chi2 = x[good], y[good], chi2[good]
    columns, rows = None, None
    if len(np.unique(x)) > most:
        columns = np.linspace(x.min(), x.max(), 201)
    if len(np.unique(y)) > most:
        rows = np.linspace(y.min(), y.max(), 201)
    if columns is not None:
        x = 0.5 * (columns[1:] + columns[:-1])[np.clip(np.searchsorted(columns, x, side='right') - 1, 0, len(columns) - 2)]
    if rows is not None:
        y = 0.5 * (rows[1:] + rows[:-1])[np.clip(np.searchsorted(rows, y, side='right') - 1, 0, len(rows) - 2)]
    ux, at_x = np.unique(x, return_inverse=True)
    uy, at_y = np.unique(y, return_inverse=True)
    lowest = np.full((len(uy), len(ux)), np.inf)
    np.minimum.at(lowest, (at_y, at_x), chi2)
    lowest[~np.isfinite(lowest)] = np.nan
    return ux, uy, lowest, x, y, chi2


def chisq_maps(quantities, chi2, delta, pairs=None, columns=4, filename=None, title=None, within=10.0):
    """The chi-square distribution of a fit, as the scripts of michi2 v05 drew it: for every pair of quantities a panel, coloured by
    1/chi2 (white: the lowest chi2 there is; black: chi2_min + `within` deltas and worse) -- the lowest chi2 of the solutions at that
    point of the grid the two make, the others left free --, the solutions within chi2_min + delta ringed, the best one marked. What
    is shown is the range of the solutions within chi2_min + `within` deltas. `pairs`: the pairs of quantities, (the one on the x axis,
    the one on the y axis); by default every pair, in the order of the quantities."""
    quantities = [quantity for quantity in quantities if quantity.varied]
    pairs = pairs or [(quantities[j], quantities[i]) for i in range(1, len(quantities)) for j in range(i)]
    rows = int(np.ceil(len(pairs) / columns)) if pairs else 0
    if not rows:
        return None
    fig, axes = figure(3.3 * columns, 3.0 * rows, rows, columns)
    chi2 = np.asarray(chi2, dtype=float)
    lowest_all = np.nanmin(chi2[np.isfinite(chi2)])
    faint = 1.0 / (lowest_all + within * delta)  # what is black
    for ax, (first, second) in zip(axes.ravel(), pairs):
        ux, uy, lowest, x, y, here = _lowest(first.values, second.values, chi2)
        finite = np.isfinite(lowest)
        if finite.any():
            ax.pcolormesh(ux, uy, np.maximum(1.0 / lowest, faint), shading='nearest', cmap='gray', vmin=faint, vmax=1.0 / lowest_all,
                          linewidth=0, rasterized=True)
            inside = here <= lowest_all + delta
            if inside.any():
                ax.scatter(x[inside], y[inside], s=24, facecolors='none', edgecolors='tab:orange', lw=0.9)
            at_best = np.flatnonzero(here == lowest_all)
            ax.scatter(x[at_best], y[at_best], marker='*', s=80, facecolors='c', edgecolors='k', lw=0.4, zorder=5)
            near = here <= lowest_all + within * delta
            _ax_view(ax.set_xlim, ux, x, near)
            _ax_view(ax.set_ylim, uy, y, near)
        ax.set_xlabel(first.label, fontsize=8)
        ax.set_ylabel(second.label, fontsize=8)
        ax.tick_params(labelsize=7)
        if len(ux) <= 8:  # a grid of few values: a tick at each
            ax.set_xticks(ux)
        if len(uy) <= 8:
            ax.set_yticks(uy)
    for ax in axes.ravel()[len(pairs):]:
        ax.set_visible(False)
    if title:
        fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    if filename:
        save(fig, filename)
    return fig


def _ax_view(set_limits, grid, values, near, around=3):
    """The range of an axis of a chi2 map: the values that the solutions `near` take, on the `grid` of the axis, with `around` steps
    of the grid on either side, and half a step more for the cells of the map."""
    grid, values, near = np.asarray(grid, dtype=float), np.asarray(values, dtype=float), np.asarray(near, dtype=bool)
    if not near.any():
        return
    low = int(np.flatnonzero(grid == values[near].min())[0])
    high = int(np.flatnonzero(grid == values[near].max())[0])
    low, high = max(0, low - around), min(len(grid) - 1, high + around)
    below = 0.5 * (grid[low + 1] - grid[low]) if low + 1 < len(grid) else 0.0
    above = 0.5 * (grid[high] - grid[high - 1]) if high > 0 else 0.0
    set_limits(grid[low] - below, grid[high] + above)


def spread(weights):
    """How many solutions carry all but one per cent of the weight: whether a corner plot of the posterior has anything to show."""
    weights = np.asarray(weights, dtype=float)
    good = np.isfinite(weights) & (weights > 0)
    if not good.any():
        return 0
    order = np.sort(weights[good])[::-1]
    running = np.cumsum(order) / order.sum()
    return int(np.searchsorted(running, 0.99) + 1)


def corner(values, labels, weights=None, bins=30, ranges=None, filename=None, title=None):
    """The corner plot of quantities given per draw (`values`: one array per
    quantity; the draws of one weight when `weights` is None). On the
    diagonal the histogram of a quantity, below it the points (or the
    weighted density) of every pair. Returns the figure."""
    n = len(values)
    fig, axes = figure(2.2 * n + 1.0, 2.2 * n, n, n)
    for i in range(n):
        for j in range(n):
            ax = axes[i][j]
            x = np.asarray(values[j], dtype=float)
            if i == j:
                edges, height = weighted_histogram(x, weights, bins, ranges[i] if ranges else None)
                centres = 0.5 * (edges[1:] + edges[:-1])
                ax.step(centres, height, where='mid', color='k', lw=0.9)
                ax.set_yticks([])
            elif j < i:
                y = np.asarray(values[i], dtype=float)
                good = np.isfinite(x) & np.isfinite(y)
                if weights is not None and good.any():
                    span = [list(ranges[j]), list(ranges[i])] if ranges else None
                    ax.hist2d(x[good], y[good], bins=bins, weights=np.asarray(weights, dtype=float)[good], cmap='binary', cmin=1e-300, range=span)
                else:
                    ax.scatter(x[good], y[good], s=1.5, c='k', alpha=0.25, lw=0)
            else:
                ax.set_visible(False)
                continue
            if i == n - 1:
                ax.set_xlabel(labels[j])
            if j == 0 and i != 0:
                ax.set_ylabel(labels[i])
            ax.set_yticks([])
            if i != n - 1:
                ax.tick_params(labelbottom=False)
            if ranges and (j < i or i == j):
                ax.set_xlim(*ranges[j])
            if ranges and i != j:
                ax.set_ylim(*ranges[i])
    if title:
        axes[0][0].set_title(title, fontsize=10)
    if filename:
        save(fig, filename)
    return fig


def traces(chains, chi2, indices, labels, filename=None):
    """The chains as they ran: chi2 against the draw, then the index of every
    component. `chains` says (from 0) which chain every draw is of; the
    draws of one chain are traced as one line."""
    n = len(labels)
    fig, axes = figure(8.0, 1.6 * (n + 1) + 0.5, n + 1, 1)
    chains = np.asarray(chains)
    rows = [(np.asarray(chi2, dtype=float), r'$\chi^2$', True)] + [(np.asarray(index, dtype=float), label, False) for index, label in zip(indices, labels)]
    for ax, (value, label, log) in zip(axes[:, 0], rows):
        for chain in np.unique(chains):
            here = chains == chain
            ax.plot(np.flatnonzero(here), value[here], lw=0.6, color='C%d' % (int(chain) % 10))
        ax.set_ylabel(label)
        if log:
            finite = value[np.isfinite(value) & (value > 0)]
            if finite.size:
                ax.set_yscale('log')
                ax.set_ylim(max(finite.min() * 0.8, 1e-300), finite.max() * 1.3)
    axes[-1][0].set_xlabel('draw')
    fig.tight_layout()
    if filename:
        save(fig, filename)
    return fig


def profiles(quantities, chi2, weights=None, columns=3, filename=None, title=None, log_y=True):
    """The chi2 against every quantity, every solution a point: the
    chi-square distribution of a fit, on a log scale (the scripts of michi2
    v05 drew 1/chi2 against one quantity, for one value of another)."""
    n = len(quantities)
    rows = int(np.ceil(n / columns))
    fig, axes = figure(3.4 * columns, 2.9 * rows, rows, columns)
    for ax, quantity in zip(axes.ravel(), quantities):
        good = np.isfinite(quantity.values) & np.isfinite(chi2)
        x, y = quantity.values[good], chi2[good]
        if good.any():
            order = np.argsort(-y, kind='stable')  # the best solutions drawn last
            ax.scatter(x[order], y[order], s=2.5, c='k', alpha=0.25, lw=0)
        label = quantity.label
        ax.set_xlabel(label)
        if log_y:
            finite = y[np.isfinite(y) & (y > 0)]
            if finite.size:
                ax.set_yscale('log')
                ax.set_ylim(max(finite.min() * 0.85, 1e-300), finite.max() * 1.2)
        ax.set_ylabel(r'$\chi^2$')
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    if filename:
        save(fig, filename)
    return fig
