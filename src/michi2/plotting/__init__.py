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
    # the lengths of the ticks: what Matplotlib has of them, 3.5 and 2.0 points -- the scripts of v05 never
    # set them, and the defaults of the setters of CrabPlot (10 and 5) were never asked for by a script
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


def chisq_maps(quantities, chi2, delta, pairs=None, columns=4, filename=None, title=None, within=10.0, rings=5000):
    """The chi-square distribution of a fit, as the scripts of michi2 v05 drew it: for every pair of quantities a panel, coloured by
    1/chi2 (white: the lowest chi2 there is; black: chi2_min + `within` deltas and worse) -- the lowest chi2 of the solutions at that
    point of the grid the two make, the others left free --, the solutions within chi2_min + delta ringed (no more than `rings` of
    them a panel, drawn as one raster image: a likelihood flat over thousands of solutions is thousands of vector paths otherwise,
    and the reader of the figure stalls), the best one marked. What is shown is the range of the solutions within chi2_min + `within`
    deltas. `pairs`: the pairs of quantities, (the one on the x axis, the one on the y axis); by default every pair, in the order of
    the quantities."""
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
            inside = np.flatnonzero(here <= lowest_all + delta)
            if len(inside) > rings:  # one seed: two runs draw the same rings
                inside = np.sort(np.random.default_rng(0).choice(inside, size=int(rings), replace=False))
            if len(inside):
                ax.scatter(x[inside], y[inside], s=24, facecolors='none', edgecolors='tab:orange', lw=0.9, rasterized=True)
            at_best = np.flatnonzero(here == lowest_all)
            ax.scatter(x[at_best], y[at_best], marker='*', s=80, facecolors='c', edgecolors='k', lw=0.4, zorder=5)
            near = here <= lowest_all + within * delta
            _ax_view(ax.set_xlim, ux, x, near)
            _ax_view(ax.set_ylim, uy, y, near)
        # a quantity whose grid is log spaced (Tkin of the LVG): the axis in log, its ticks saying the values as they are
        if getattr(first, 'axis_log', False):
            ax.set_xscale('log')
            ax.xaxis.set_major_formatter(ticker.FuncFormatter(plain_or_power))
            ax.xaxis.set_minor_locator(ticker.NullLocator())
        if getattr(second, 'axis_log', False):
            ax.set_yscale('log')
            ax.yaxis.set_major_formatter(ticker.FuncFormatter(plain_or_power))
            ax.yaxis.set_minor_locator(ticker.NullLocator())
        ax.set_xlabel(first.label, fontsize=9)
        ax.set_ylabel(second.label, fontsize=9)
        ax.tick_params(labelsize=8)
        if len(ux) <= 8:  # a grid of few values: a tick at each
            ax.set_xticks(ux)
            if getattr(first, 'axis_log', False):
                ax.set_xticklabels([plain_or_power(value) for value in ux])
        if len(uy) <= 8:
            ax.set_yticks(uy)
            if getattr(second, 'axis_log', False):
                ax.set_yticklabels([plain_or_power(value) for value in uy])
    for ax in axes.ravel()[len(pairs):]:
        ax.set_visible(False)
    _plain(fig)
    if title:  # the room for the title is reserved first: tight_layout does not see the suptitle, and it lay on the first row of panels
        fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.97))
        fig.suptitle(title, fontsize=10)
    else:
        fig.tight_layout()
    if filename:
        save(fig, filename)
    return fig


def chisq_hist_panels(quantities, chi2, delta, columns=4, title=None, panel=(1.6, 1.2), gap=0.1, vgap=0.32):
    """The chi-square distribution of a fit in one dimension, as the script of michi2 v05 drew it: for every quantity a panel
    of 1/chi2 against it, binned -- a bin as tall as the smallest chi2 of the solutions in it --, the same read smoother on it,
    and the interval of chi2 <= chi2_min + delta shaded gold. A quantity whose grid is log spaced (Tkin of the LVG) on an axis
    in log, its ticks saying the values as they are. The quantities that vary. The panels are of a size of their own, `panel`
    inch, `gap` inch between two of them side by side and `vgap` inch between two rows (which holds the tick labels and the
    name of the axis of the row above), and the size of the figure is computed of them -- so that the letters are always as
    large on a panel, however many the panels are (`_grid_layout`; the figure is saved as it is laid out, not cropped)."""
    quantities = [quantity for quantity in quantities if quantity.varied]
    rows = int(np.ceil(len(quantities) / columns)) if quantities else 0
    if not rows:
        return None
    (width, height), layout = _grid_layout(rows, columns, panel, gap, vgap, left=0.55, right=0.10, bottom=0.42,
                                           top=0.30 if title else 0.10)
    fig, axes = figure(width, height, rows, columns)
    fig.subplots_adjust(**layout)
    chi2 = np.asarray(chi2, dtype=float)
    for index, (ax, quantity) in enumerate(zip(axes.ravel(), quantities)):
        given = _chisq_hist_of(quantity.values, chi2, delta)
        if given is not None:
            (hx, hy, hd), (sx, sy), window, smallest = given
            ax.bar(hx, 1.0 / hy, width=hd * 0.9, align='edge', color='#1e90ff', alpha=0.5, linewidth=0, zorder=2)
            ax.bar(sx, 1.0 / sy, width=np.append(np.diff(sx), hd[-1]) * 0.9, align='edge', color='#1e90ff', alpha=0.5,
                   linewidth=0, zorder=3)
            ax.fill_between(window, 0.0, 1.0 / smallest, color='gold', alpha=0.5, linewidth=0, zorder=4)
        if getattr(quantity, 'axis_log', False):
            ax.set_xscale('log')
            ax.xaxis.set_major_formatter(ticker.FuncFormatter(plain_or_power))
            ax.xaxis.set_minor_locator(ticker.NullLocator())
        ax.set_xlabel(quantity.label, fontsize=9)
        if index % columns == 0:   # 1/chi2 is one and the same axis of all of them: said on the first panel of a row alone
            ax.set_ylabel(r'$1/\chi^2$', fontsize=9)
        else:
            ax.tick_params(labelleft=False)
        ax.tick_params(labelsize=8)
        if given is not None:
            ax.set_ylim(0.0, 1.1 / smallest)
    for ax in axes.ravel()[len(quantities):]:
        ax.set_visible(False)
    _plain(fig)
    if title:
        fig.suptitle(title, fontsize=10)
    return fig


def _chisq_hist_of(values, chi2, delta):
    """A quantity binned, each bin as tall as the smallest chi2 of the solutions in it, as the script of v05 binned it: the
    range in a hundred steps to begin with, made finer towards the window of chi2_min + delta and of two of them; (the bins,
    their edges, the smallest chi2 of each and their widths), the same read smoother on the edges of them all, the interval of
    chi2 <= chi2_min + delta that the smoother one says, and the smallest chi2. None when no solution, or one value alone."""
    finite = np.isfinite(values) & np.isfinite(chi2)
    values, chi2 = values[finite], chi2[finite]
    if len(values) < 2 or values.min() >= values.max():
        return None
    low, high = values.min(), values.max()
    smallest = float(chi2.min())
    step = (high - low) / 100.0
    inside = chi2 <= smallest + delta
    edges, at = [low], low
    if inside.any():
        wide = 1.0 / chi2 >= 0.362 * (1.0 / chi2).max()   # the window of two deltas, and of one, finer as the script had them
        mid = 1.0 / chi2 >= 0.618 * (1.0 / chi2).max()
        for stop, factor in ((values[wide].min(), 1.0), (values[mid].min(), 0.8), (values[inside].min(), 0.7),
                             (values[inside].max(), 0.6), (values[mid].max(), 0.7), (values[wide].max(), 0.8)):
            if at < stop:
                edges.extend(np.arange(at, stop, step * factor).tolist())
                at = stop
    if at <= high:
        edges.extend(np.arange(at, high + 0.5 * step, step).tolist())
    edges = np.asarray(edges, dtype=float)
    which = np.clip(np.searchsorted(edges, values, side='right') - 1, 0, len(edges) - 2)
    best = np.full(len(edges) - 1, np.nan)
    np.fmin.at(best, which, chi2)   # fmin: a chi2 that is nan is no chi2
    have = np.isfinite(best)
    hx, hy, hd = edges[:-1][have], best[have], np.diff(edges)[have]
    if not len(hx):
        return None
    smooth_x = edges[:-1]
    smooth_y = 10.0 ** np.interp(smooth_x, hx, np.log10(hy))   # read between the bins in the logarithm, as the script read it
    within = np.flatnonzero(smooth_y <= smallest + delta)
    if len(within):
        window = (edges[within[0]], edges[min(within[-1] + 1, len(edges) - 1)])
    else:
        window = (values[inside].min(), values[inside].max())
    return (hx, hy, hd), (smooth_x, smooth_y), window, smallest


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


def corner(values, labels, weights=None, bins=30, ranges=None, panel=1.35, gap=0.12, left=0.55, right=0.12, bottom=0.45, top=0.25,
           filename=None, title=None):
    """The corner plot of quantities given per draw (`values`: one array per
    quantity; the draws of one weight when `weights` is None). On the
    diagonal the histogram of a quantity, below it the points (or the
    weighted density) of every pair. The layout is said in absolute lengths
    (`_corner_layout`: a panel, the gap of two panels, the four margins, in
    inches). Returns the figure."""
    n = len(values)
    (width, height), subplots = _corner_layout(n, panel, gap, left, right, bottom, top)
    fig, axes = figure(width, height, n, n)
    fig.subplots_adjust(**subplots)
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
    _plain(fig)
    if title:
        axes[0][0].set_title(title, fontsize=10)
    if filename:
        save(fig, filename, tight=False)
    return fig


def _smoothed(values_xy, weights, grid_x, grid_y, smooth=0.025):
    """The density of the draws (`values_xy`: two draws a row) on the grid of `grid_x` and `grid_y`, a Gaussian kernel
    of the width of Scott of the weighted draws, and the weights of them, but never narrower than `smooth` of the
    range the draws span on the axis -- of a posterior on the cells of a grid, that alone keeps the figure from
    being a scatter of the cells: an array of the grid, of a mass of one."""
    x, y = values_xy[:, 0], values_xy[:, 1]
    w = np.asarray(weights, dtype=float) if weights is not None else np.ones(len(x))
    good = np.isfinite(x) & np.isfinite(y) & (w > 0)
    x, y, w = x[good], y[good], w[good]
    if not len(x):
        return None
    mean_x, mean_y = np.sum(w * x) / w.sum(), np.sum(w * y) / w.sum()
    var_x, var_y = np.sum(w * (x - mean_x) ** 2) / w.sum(), np.sum(w * (y - mean_y) ** 2) / w.sum()
    effective = w.sum() ** 2 / np.sum(w * w)
    width_x, width_y = var_x ** 0.5 * effective ** -0.2, var_y ** 0.5 * effective ** -0.2
    span_x = max(float(x.max() - x.min()), 1e-300)
    span_y = max(float(y.max() - y.min()), 1e-300)
    width_x = max(width_x, smooth * span_x)
    width_y = max(width_y, smooth * span_y)
    width_x = max(width_x, 1e-12 * max(1.0, abs(mean_x)))
    width_y = max(width_y, 1e-12 * max(1.0, abs(mean_y)))
    # the grid of the pairs of the values of the two axes, one row a cell of the map: the array is
    # indexed [the axis of y, the axis of x], as the imshow and the contour of the corners draw it
    # (they stood the other way about once, and every density of a corner was its own mirror)
    pairs_y = np.repeat(np.asarray(grid_y, dtype=float), len(grid_x))
    pairs_x = np.tile(np.asarray(grid_x, dtype=float), len(grid_y))
    dx = (pairs_x[:, None] - x[None, :]) / width_x
    dy = (pairs_y[:, None] - y[None, :]) / width_y
    density = (np.exp(-0.5 * (dx * dx + dy * dy)) @ w).reshape(len(grid_y), len(grid_x))
    return density / (density.sum() or 1.0)


def _mass_lines(density, ks):
    """The values of the density that enclose the mass 1 - exp(-k^2/2) of a Gaussian of k sigma: the lines the corner
    package of Foreman-Mackey draws (1 and 2 sigma: 39 and 87 per cent of the mass within)."""
    flat = np.sort(density.ravel())[::-1]
    running = np.cumsum(flat)
    return [float(flat[min(np.searchsorted(running, 1.0 - math.exp(-0.5 * k * k)), len(flat) - 1)]) for k in ks]


class _Numbers(ticker.Formatter):
    """The numbers of one axis: two decimals at the least, as many as the axis can show (an axis a
    hair wide needs three, or every tick says the same), said in full while every value of the range
    lies in [0.01, 1000), and in the scientific notation -- the multiplier drawn by the axis itself,
    in the size and the family of the ticks -- as soon as one of them leaves it. The renderer's own
    shorthand (a `1e-4` beside an axis of abundances, a `+2.3e1` of an offset) made a reader multiply
    every tick by a caption; the numbers are copied off the page, and the caption is one more thing
    to get wrong."""

    def __init__(self, low, high):
        super().__init__()
        self._low, self._high = float(low), float(high)
        scale = self._scale()
        span = abs(self._high - self._low) / scale
        self._decimals = max(2, min(6, math.ceil(-math.log10(span / 6.0)) if span > 0 else 0))
        self._offset = r'$\times10^{%d}$' % round(math.log10(scale)) if scale != 1.0 else ''

    def _scale(self):
        """10 to the exponent of the range, when a value of the range is smaller than 0.01 or 1000 and
        more; 1 when every value of it lies in [0.01, 1000) and the numbers are said in full."""
        magnitude = max(abs(self._low), abs(self._high))
        if magnitude and (magnitude < 0.01 or magnitude >= 1000.0):
            return 10.0 ** math.floor(math.log10(magnitude))
        return 1.0

    def get_offset(self):
        """The multiplier of the axis (`$\\times10^{-4}$`), or nothing: the base class of the formatters
        says no word of it, and the axis asks the formatter itself."""
        return self._offset

    def __call__(self, value, position=None):
        return '%.*f' % (self._decimals, value / self._scale())


def _corner_layout(n, panel, gap, left, right, bottom, top):
    """The layout of a corner of `n` quantities said in absolute lengths -- every panel `panel` inch
    a side, `gap` inch between two panels, `left`/`right`/`bottom`/`top` inch of the figure edge (the
    edge holds the tick labels and the names of the axes, so it wants more than a tenth of an inch) --
    and what matplotlib asks for in return: the size of the figure, and the four margins and the two
    spaces as fractions (of the figure for the margins, of the panel for the spaces). The fractions
    are set with `subplots_adjust`, and the figure is saved as it is laid out (not cropped)."""
    width = left + right + n * panel + (n - 1) * gap
    height = top + bottom + n * panel + (n - 1) * gap
    return (width, height), dict(left=left / width, right=1.0 - right / width,
                                 bottom=bottom / height, top=1.0 - top / height,
                                 wspace=gap / panel, hspace=gap / panel)


def _grid_layout(rows, columns, panel, gap, vgap, left, right, bottom, top):
    """The layout of a grid of `rows` by `columns` panels said in absolute lengths -- every panel
    `panel` inch, `(width, height)`, `gap` inch between two panels side by side and `vgap` inch between
    two rows (the second holds the tick labels and the name of the axis of the row above it),
    `left`/`right`/`bottom`/`top` inch of the edge of the figure --, and what matplotlib asks for in
    return: the size of the figure, and the four margins and the two spaces as fractions. Set with
    `subplots_adjust`; the figure is saved as it is laid out (not cropped), as `_corner_layout` is."""
    width = left + right + columns * panel[0] + (columns - 1) * gap
    height = top + bottom + rows * panel[1] + (rows - 1) * vgap
    return (width, height), dict(left=left / width, right=1.0 - right / width,
                                 bottom=bottom / height, top=1.0 - top / height,
                                 wspace=gap / panel[0], hspace=vgap / panel[1])


def _plain(figure):
    """The numbers of every axis of the figure said as `_Numbers` says them, the multiplier, when
    there is one, in the size and the family of the ticks. An axis without ticks (the diagonal of a
    corner, whose density is not a quantity) says no numbers and so no multiplier."""
    for ax in figure.axes:
        for axis in (ax.xaxis, ax.yaxis):
            labels = axis.get_ticklabels()
            if not labels:
                continue
            try:
                low, high = axis.get_view_interval()
            except TypeError:
                continue  # an axis without a range of its own
            numbers = _Numbers(low, high)
            numbers.set_axis(axis)
            axis.set_major_formatter(numbers)
            offset = axis.get_offset_text()
            offset.set_fontsize(labels[0].get_fontsize())
            offset.set_fontfamily(labels[0].get_fontfamily())
            offset.set_fontstyle('normal')


def _weighted_quantiles(x, w, quantiles):
    """The values of `x` at the fractions of the weighted mass: of draws of one weight, the plain quantiles."""
    x, w = np.asarray(x, dtype=float), np.ones(len(x)) if w is None else np.asarray(w, dtype=float)
    good = np.isfinite(x) & (w > 0)
    if not good.any():
        return []
    x, w = x[good], w[good]
    order = np.argsort(x)
    return np.interp(quantiles, np.cumsum(w[order]) / w.sum(), x[order])


def _marginal(x, weight, grid, smooth=0.025):
    """The marginal density of the draws on the grid, of the width of Scott of the weighted draws but
    never narrower than `smooth` of the range they span, normalised to its area of one -- the one
    dimension of `_smoothed`, for a diagonal needs no grid of the pairs of two quantities. `weight`
    of `None` says draws of one weight. Nothing (no draw to speak of)."""
    x = np.asarray(x, dtype=float)
    weight = np.ones(len(x)) if weight is None else np.asarray(weight, dtype=float)
    good = np.isfinite(x) & (weight > 0)
    x, weight = x[good], weight[good]
    if not len(x):
        return None
    effective = weight.sum() ** 2 / (weight * weight).sum()
    width = max(x.std() * effective ** -0.2, smooth * max(float(x.max() - x.min()), 1e-300), 1e-300)
    density = np.exp(-0.5 * ((grid[:, None] - x[None, :]) / width) ** 2) @ weight
    return density / (density.sum() or 1.0)


def corner_density_levels(groups, labels, points=48, ks=(1.0, 2.0), smooth=0.08, quantiles=(0.16, 0.5, 0.84), draws=20000,
                          panel=1.35, gap=0.12, left=0.55, right=0.12, bottom=0.45, top=0.45, filename=None, title=None):
    """The corner of the posteriors of several fits of the same quantities, one over the other -- of a
    fit refined on the cells of its grid, say, the window of every level about the best of the level
    before: the shape on the widest window, the position on the finest. `groups`: (the name, the
    colour, the values of every quantity, the weight of every draw) a fit brings, **the finest last**.
    On the diagonal the marginal density of every one of them, each on the grid of its own window and
    normalised to the peak of one, with the `quantiles` of the finest marked dashed; under the
    diagonal the density of the finest as the filled image, and the lines that enclose the mass of
    one and two sigma of **every** one of them in its colour, each computed on the grid of its own
    window (a window of the finest level is a cell of the grid of the coarsest, and one shared grid
    would dissolve it). Every axis spans the union of the windows. The draws of every group are
    subsampled to `draws` (of their weights, one seed): the kernel of a panel is a matrix of the cells
    against the draws, and a hundred thousand of them were gigabytes of it and a dead process. Returns
    the figure; `filename` saves it."""
    n = len(labels)
    kept = []
    for name, colour, values, weight in groups:
        values = np.asarray(values, dtype=float)
        weight = None if weight is None else np.asarray(weight, dtype=float)
        count = len(values)
        if count > draws:
            rng = np.random.default_rng(0)
            pick = np.sort(rng.choice(count, size=int(draws), replace=False,
                                      p=(weight / weight.sum()) if weight is not None and weight.sum() else None))
            values, weight = values[pick], (weight[pick] if weight is not None else None)
        kept.append((name, colour, values, weight))
    groups = kept
    ranges = []
    for k in range(n):
        values = np.concatenate([g[:, k][np.isfinite(g[:, k])] for _, _, g, _ in groups])
        low, high = float(values.min()), float(values.max())
        pad = 0.08 * (high - low) or 0.5
        ranges.append((low - pad, high + pad))
    (width, height), subplots = _corner_layout(n, panel, gap, left, right, bottom, top)
    fig, axes = figure(width, height, n, n)
    fig.subplots_adjust(**subplots)
    for i in range(n):
        for j in range(n):
            ax = axes[i][j]
            if i == j:
                for _, colour, values, weight in groups:
                    x = values[:, j]
                    good = np.isfinite(x)
                    low, high = float(x[good].min()), float(x[good].max())
                    pad = 0.08 * (high - low) or 0.5
                    grid = np.linspace(low - pad, high + pad, 200)
                    density = _marginal(x[good], weight[good] if weight is not None else None, grid, smooth)
                    if density is None:
                        continue
                    ax.plot(grid, density / density.max(), color=colour, lw=1.0)
                name, colour, values, weight = groups[-1]
                x = values[:, j]
                for value in _weighted_quantiles(x, weight, quantiles):
                    ax.axvline(value, ls='--', lw=0.8, color=colour, alpha=0.7)
                ax.set_yticks([])
                ax.set_xlim(*ranges[j])
            elif j < i:
                finest = groups[-1]
                x, y = finest[2][:, j], finest[2][:, i]
                good = np.isfinite(x) & np.isfinite(y)
                w = finest[3][good] if finest[3] is not None else None
                x, y = x[good], y[good]
                low_x, high_x = float(x.min()), float(x.max())
                low_y, high_y = float(y.min()), float(y.max())
                grid_x = np.linspace(low_x - 0.08 * (high_x - low_x), high_x + 0.08 * (high_x - low_x), points)
                grid_y = np.linspace(low_y - 0.08 * (high_y - low_y), high_y + 0.08 * (high_y - low_y), points)
                density = _smoothed(np.column_stack((x, y)), w, grid_x, grid_y, smooth)
                if density is not None:
                    reshaped = density.reshape(points, points)
                    image = ax.imshow(reshaped, origin='lower', extent=(grid_x[0], grid_x[-1], grid_y[0], grid_y[-1]),
                                      aspect='auto', cmap='Blues', vmin=0.0, rasterized=True, alpha=0.85)
                    image.set_clim(0.0, max(reshaped.max(), 1e-300))
                for name, colour, values, weight in groups:
                    x, y = values[:, j], values[:, i]
                    good = np.isfinite(x) & np.isfinite(y)
                    x, y = x[good], y[good]
                    w = weight[good] if weight is not None else None
                    if not len(x):
                        continue
                    low_x, high_x = float(x.min()), float(x.max())
                    low_y, high_y = float(y.min()), float(y.max())
                    grid_x = np.linspace(low_x - 0.08 * (high_x - low_x), high_x + 0.08 * (high_x - low_x), points)
                    grid_y = np.linspace(low_y - 0.08 * (high_y - low_y), high_y + 0.08 * (high_y - low_y), points)
                    density = _smoothed(np.column_stack((x, y)), w, grid_x, grid_y, smooth)
                    if density is None:
                        continue
                    lines = _mass_lines(density.reshape(points, points), ks)
                    ax.contour(grid_x, grid_y, density.reshape(points, points), levels=sorted(lines),
                               colors=colour, linewidths=0.8)
                ax.set_xlim(*ranges[j])
                ax.set_ylim(*ranges[i])
            else:
                ax.set_visible(False)
                continue
            if i == n - 1:
                ax.set_xlabel(labels[j], fontsize=9, labelpad=7)
            if j == 0 and i != 0:
                ax.set_ylabel(labels[i], fontsize=9, labelpad=7)  # the numbers of the axis stay: this corner is read across the levels
            elif i != j:
                ax.tick_params(labelleft=False)
            ax.tick_params(labelsize=7)
            if i != n - 1:
                ax.tick_params(labelbottom=False)
    _plain(fig)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=colour, lw=1.2, label=name) for name, colour, _, _ in groups],
               loc='upper right', fontsize=7, frameon=False)
    if title:
        axes[0][0].set_title(title, fontsize=10)
    if filename:
        save(fig, filename, tight=False)
    return fig


def corner_density(values, labels, weights=None, points=48, draws=4000, ks=(1.0, 2.0, 3.0), smooth=0.08, ranges=None, quantiles=(0.16, 0.5, 0.84),
                   datapoints=True, panel=1.35, gap=0.12, left=0.55, right=0.12, bottom=0.45, top=0.25, filename=None, title=None):
    """The corner of the posterior in the manner of the corner package of Foreman-Mackey: on the diagonal a histogram
    filled, with dashed lines at the `quantiles` of the mass (16/50/84 by default), under it the density of every
    pair, smoothed, with the lines that enclose the mass of one, two and three sigma of a Gaussian and, `datapoints`
    on, the draws themselves beneath the lines (rasterized: thousands of vector paths stall the reader of the PDF).
    The draws are subsampled to `draws` (of their weights, one seed, that two runs draw the same) and the density is
    had on a grid of `points` a side. Returns the figure; `filename` saves it."""
    n = len(values)
    all_values = np.asarray(values, dtype=float)
    good_rows = np.isfinite(all_values).all(axis=0)
    picked = np.flatnonzero(good_rows)
    picked_values, picked_weights = all_values[:, picked], None
    if weights is not None:
        w = np.asarray(weights, dtype=float)[picked]
        w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
        if len(picked) > draws:
            rng = np.random.default_rng(0)
            total = w.sum()
            # the draws without putting back cannot be more than the solutions that carry weight: a
            # posterior spread over fewer of them than the draws asked takes all it has (numpy refuses
            # a `p` with fewer positive entries than `size`)
            size = min(int(draws), int(np.count_nonzero(w))) if total else int(draws)
            choice = rng.choice(len(picked), size=size, replace=False, p=w / total if total else None)
            picked_values, picked_weights = picked_values[:, np.sort(choice)], w[np.sort(choice)]
        else:
            picked_weights = w
    (width, height), subplots = _corner_layout(n, panel, gap, left, right, bottom, top)
    fig, axes = figure(width, height, n, n)
    fig.subplots_adjust(**subplots)
    for i in range(n):
        for j in range(n):
            ax = axes[i][j]
            x = picked_values[j]
            if i == j:
                low, high = float(np.nanmin(x)), float(np.nanmax(x))
                pad = 0.08 * (high - low) or 0.5
                grid = np.linspace(low - pad, high + pad, points)
                marginal = _marginal(x, picked_weights, grid, smooth)
                ax.plot(grid, marginal, color='k', lw=0.9)
                ax.fill_between(grid, marginal, color='k', alpha=0.15, lw=0)
                for value in _weighted_quantiles(x, picked_weights, quantiles):
                    ax.axvline(value, ls='--', lw=0.8, color='k')
                ax.set_yticks([])
            elif j < i:
                y = picked_values[i]
                low_x, high_x = float(np.nanmin(x)), float(np.nanmax(x))
                low_y, high_y = float(np.nanmin(y)), float(np.nanmax(y))
                pad_x = 0.08 * (high_x - low_x) or 0.5
                pad_y = 0.08 * (high_y - low_y) or 0.5
                grid_x = np.linspace(low_x - pad_x, high_x + pad_x, points)
                grid_y = np.linspace(low_y - pad_y, high_y + pad_y, points)
                if datapoints:
                    ax.scatter(x, y, s=1, c='k', alpha=0.25, lw=0, rasterized=True)
                density = _smoothed(np.column_stack((x, y)), picked_weights, grid_x, grid_y, smooth)
                if density is not None:
                    image = ax.imshow(density.reshape(points, points), origin='lower', extent=(grid_x[0], grid_x[-1], grid_y[0], grid_y[-1]),
                                      aspect='auto', cmap='Blues', vmin=0.0, rasterized=True, alpha=0.85)
                    image.set_clim(0.0, max(density.max(), 1e-300))
                    lines = _mass_lines(density.reshape(points, points), ks)
                    ax.contour(grid_x, grid_y, density.reshape(points, points), levels=sorted(lines), colors='k', linewidths=0.7)
            else:
                ax.set_visible(False)
                continue
            if i == n - 1:
                ax.set_xlabel(labels[j], fontsize=9, labelpad=7)
            if j == 0 and i != 0:
                ax.set_ylabel(labels[i], fontsize=9, labelpad=7)
            ax.set_yticks([])
            ax.tick_params(labelsize=7)
            if i != n - 1:
                ax.tick_params(labelbottom=False)
    _plain(fig)
    if title:
        axes[0][0].set_title(title, fontsize=10)
    if filename:
        save(fig, filename, tight=False)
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
