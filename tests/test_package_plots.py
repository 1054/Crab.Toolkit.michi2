"""The figures of a fit (milestone M4): the look of the plotting scripts of michi2 v05, and what the figure of the SED puts where."""

import matplotlib
import matplotlib.image as mpimg
import numpy as np
import pytest

from michi2 import plotting
from michi2.adapters import sed


def test_the_ticks_of_a_logarithmic_axis_as_the_scripts_of_v05_wrote_them():
    """A plain number from 0.001 to 1000, a power of ten beyond; a tick at every power of ten, a small one at 2 to 9 times it."""
    plain = [0.001, 0.01, 0.1, 1, 10, 100, 1000]
    assert [plotting.plain_or_power(value) for value in plain] == ['0.001', '0.01', '0.1', '1', '10', '100', '1000']
    assert plotting.plain_or_power(1e4) == '10$^{4}$' and plotting.plain_or_power(1e-5) == '10$^{-5}$'
    fig, axes = plotting.figure(8.0, 5.0)
    ax = axes[0][0]
    ax.plot([1.0, 2.0], [1.0, 2.0])
    ax.set_xscale('log')
    plotting.logarithmic(ax.xaxis)
    ax.set_xlim(0.1, 1e6)
    fig.canvas.draw()
    inside = [label for label in ax.xaxis.get_majorticklabels() if 0.1 <= label.get_position()[0] <= 1e6]
    assert [label.get_text() for label in inside] == ['0.1', '1', '10', '100', '1000', '10$^{4}$', '10$^{5}$', '10$^{6}$']
    minor = ax.xaxis.get_minorticklocs()
    assert len(minor[(minor >= 0.1) & (minor <= 1e6)]) == 7 * 8  # 2 to 9 times each of the seven powers of ten inside


def test_the_look_is_there_only_where_it_is_asked_for():
    """Computer Modern, the ticks in on the four sides, a grid: in the context, and gone after it."""
    before = dict(matplotlib.rcParams)
    with plotting.look():
        assert matplotlib.rcParams['font.family'][:1] == ['cmr10'] and matplotlib.rcParams['mathtext.fontset'] == 'cm'
        assert matplotlib.rcParams['axes.grid'] and matplotlib.rcParams['xtick.top'] and matplotlib.rcParams['xtick.direction'] == 'in'
    assert dict(matplotlib.rcParams) == before


def test_the_chi2_at_the_top_left():
    """One solution: a row of dots under chi2 and chi2_r., its values under that. More of them: the first, every seventh-ish one and
    the last, each in its own colour, the worst first and a row of dots before the best. No chi2_r. without degrees of freedom."""
    fig, axes = plotting.figure(8.0, 5.0)
    ax = axes[0][0]
    assert plotting.chi2_labels(ax, [(1841.25, 'black')], 83) == pytest.approx(0.25)
    assert [text.get_text() for text in ax.texts] == ['$\\chi^2$:', '$\\chi^2_{r.}$:', '......', '......', '1841.2', '22.18']  # 1841.25 over 83
    assert np.array([text.get_position() for text in ax.texts]) == pytest.approx(np.array([(0.05, 0.95), (0.15, 0.95), (0.09, 0.95), (0.19, 0.95), (0.09, 0.92), (0.19, 0.92)]))
    fig, axes = plotting.figure(8.0, 5.0)
    ax = axes[0][0]
    assert plotting.chi2_labels(ax, [(float(n), '0.5') for n in range(1, 16)], 0) == pytest.approx(0.15)
    assert [(text.get_text(), text.get_color()) for text in ax.texts] == [
        ('$\\chi^2$:', 'black'), ('1.0', '0.5'), ('3.0', '0.5'), ('6.0', '0.5'), ('9.0', '0.5'), ('12.0', '0.5'), ('......', '0.5'), ('15.0', '0.5')]
    assert [text.get_position()[1] for text in ax.texts[1:]] == pytest.approx([0.95, 0.92, 0.89, 0.86, 0.83, 0.80, 0.77])


def test_a_figure_is_saved_as_it_is_laid_out_or_cropped_to_what_it_holds(tmp_path):
    fig, axes = plotting.figure(8.0, 5.0, dpi=300)
    axes[0][0].plot([1.0, 2.0], [1.0, 2.0])
    written = plotting.save(fig, tmp_path / 'as_laid_out', ('png',), tight=False)
    assert [path.name for path in written] == ['as_laid_out.png'] and mpimg.imread(written[0]).shape[:2] == (1500, 2400)
    cropped = plotting.save(fig, tmp_path / 'cropped.png', ('png',))
    assert [path.name for path in cropped] == ['cropped.png'] and mpimg.imread(cropped[0]).shape[0] < 1500


def test_the_range_of_the_flux_and_the_colours_as_the_script_had_them():
    """The flux range of the figure by redshift: the nearer, the more; a component's colour by what it is."""

    class Component:
        """What colour_of needs of a component."""

        def __init__(self, kind, role=None):
            self.kind, self.role = kind, role

    assert [sed.flux_range(z) for z in (0.001, 0.01, 0.05, 0.1, 1.4456)] == [(0.08, 1e8), (0.008, 1e7), (0.0008, 1e6), (1e-6, 1e4), (1e-6, 1e4)]
    assert [sed.colour_of(Component(kind, role)) for kind, role in (('stellar', None), ('agn', None), ('dust', 'warm'), ('dust', 'cold'), ('radio', None))] == [
        'cyan', 'gold', 'red', 'blue', 'purple']
    assert [sed.colour_of(Component('graybody'), n) for n in range(3)] == ['green', 'magenta', 'orange']


def test_the_corner_density_draws_the_lines_of_the_mass(tmp_path):
    """The corner of the posterior in the manner of the corner package: the lines of a panel enclose
    the mass of one, two and three sigma of a Gaussian, and the figure is written."""
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(2)
    first = rng.normal(0.0, 1.0, 2000)
    second = rng.normal(1.0, 2.0, 2000) + 0.3 * first
    lines = plotting._mass_lines(plotting._smoothed(np.column_stack((first, second)), None,
                                                    np.linspace(-4, 5, 48), np.linspace(-7, 9, 48)), (1.0, 2.0, 3.0))
    inside = plotting._smoothed(np.column_stack((first, second)), None,
                                np.linspace(-4, 5, 48), np.linspace(-7, 9, 48)) >= lines[1]
    mass = plotting._smoothed(np.column_stack((first, second)), None,
                              np.linspace(-4, 5, 48), np.linspace(-7, 9, 48))[inside].sum()
    assert 0.80 < mass < 0.93  # two sigma: 0.865 of the mass of a Gaussian
    figure = plotting.corner_density([first, second], ['a', 'b'], weights=None, filename=str(tmp_path / 'corner_density.png'))
    assert len(figure.axes) == 4  # two quantities: a corner of two by two


def test_the_corner_density_of_a_posterior_on_few_of_many(tmp_path):
    """A posterior spread over fewer solutions than the draws the density subsamples to (the single
    fit of the trial of NGC3351 had 16807 combinations and 423 that carry weight): the draws without
    putting back are as many as the solutions that carry weight, and the figure stands."""
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(3)
    first, second = rng.normal(0.0, 1.0, 1000), rng.normal(1.0, 1.0, 1000)
    weights = np.zeros(1000)
    weights[rng.choice(1000, size=79, replace=False)] = 1.0  # few of the many carry the posterior
    figure = plotting.corner_density([first, second], ['a', 'b'], weights=weights, draws=400,
                                     filename=str(tmp_path / 'corner_density_few.png'))
    assert len(figure.axes) == 4


def test_the_rings_of_the_chi2_maps_are_light(tmp_path):
    """A likelihood flat over thousands of solutions (the trial of NGC3351: 9993 of its 10000 draws
    within chi2_min + delta) had a ring of every one of them a vector path of the PDF, and the reader
    of the figure stalled: the rings of a panel are no more than the rings asked, hollow, and one
    raster image of them."""
    import types
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(4)
    chi2 = rng.uniform(2.0, 3.0, 10000)  # every draw within the delta of the lowest
    first = types.SimpleNamespace(values=rng.integers(0, 7, 10000).astype(float), label='x', varied=True)
    second = types.SimpleNamespace(values=rng.integers(0, 7, 10000).astype(float), label='y', varied=True)
    figure = plotting.chisq_maps([first, second], chi2, delta=3.5, title='flat', filename=str(tmp_path / 'chisq.png'))
    rings = [child for child in figure.axes[0].collections if child.get_rasterized() and len(child.get_offsets()) == 5000]
    assert len(rings) == 1 and not rings[0].get_facecolors().any()  # hollow: no more than the rings asked


def test_the_density_corner_has_the_quantiles_and_the_datapoints(tmp_path):
    """In the manner of the corner package: the diagonal says where the mass sits (dashed lines at the
    16/50/84 per cent of it), the lower triangle carries the draws themselves beneath the density, as
    one raster image (thousands of vector paths stall the reader of the PDF)."""
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(5)
    first, second = rng.normal(0.0, 1.0, 500), rng.normal(1.0, 2.0, 500)
    figure = plotting.corner_density([first, second], ['a', 'b'], filename=str(tmp_path / 'corner_density_style.png'))
    diagonal = figure.axes[3]  # two quantities: the [1][1] panel of the corner
    assert sum(1 for line in diagonal.lines if line.get_linestyle() == '--') == 3
    lower = figure.axes[2]  # the [1][0] panel
    assert any(child.get_rasterized() and len(child.get_offsets()) == 500 for child in lower.collections)


def test_the_numbers_of_the_axes_are_said_in_full(tmp_path):
    """Values of the magnitudes of the abundances and the columns (the trial of NGC3351: X ~ 3e-4,
    a column ~ 22.86 a hair apart) had the renderer write a `1e-4` of a multiplier beside the axis and
    a `+2.2e1` of an offset: the abundance axis says the scientific notation now, the multiplier drawn
    by the axis itself and two decimals in it; the column, in the range of [0.01, 1000), says its
    numbers in full -- and an axis a hair wide takes the decimals it needs to tell its ticks apart."""
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(6)
    abundance = 3.477e-4 + rng.normal(0.0, 5.0e-6, 2000)
    column = 22.86 + rng.normal(0.0, 0.02, 2000)
    figure = plotting.corner_density([abundance, column], ['X', 'N'], filename=str(tmp_path / 'corner_density_plain.png'))
    figure.canvas.draw()
    lower = figure.axes[2]  # the [1][0] panel, the one whose x axis is labelled
    assert '10' in lower.xaxis.get_offset_text().get_text()  # the multiplier stands on the axis
    ticks = [tick.get_text() for tick in lower.get_xticklabels() if tick.get_text()]
    assert ticks and all('e' not in tick.lower() for tick in ticks)
    assert all(len(tick.split('.')[-1]) <= 3 for tick in ticks)  # two decimals at the most say it
    column_ticks = [tick.get_text() for tick in figure.axes[1].get_yticklabels() if tick.get_text()]
    assert figure.axes[1].yaxis.get_offset_text().get_text() == ''  # the column lies in [0.01, 1000): in full
    assert column_ticks and all('e' not in tick.lower() for tick in column_ticks)
    narrow = 3.681 + rng.normal(0.0, 0.0015, 2000)  # the n of a cloud of the trial, at the finest level
    narrow_figure = plotting.corner_density([narrow], ['n'], filename=str(tmp_path / 'corner_density_narrow.png'))
    narrow_figure.canvas.draw()
    assert len(set(tick.get_text() for tick in narrow_figure.axes[0].get_xticklabels())) > 1  # the decimals tell the ticks apart


def test_the_density_of_the_smoothed_says_where_its_draw_is():
    """A single draw at (x=8, y=2): the density of `_smoothed` is indexed [the axis of y, the axis of
    x], as the imshow and the contour of the corners draw it. They stood the other way about once,
    and every density of a corner of the trial of NGC3351 was its own mirror in the panel."""
    import numpy as np
    from michi2 import plotting
    grid_x, grid_y = np.linspace(0.0, 10.0, 11), np.linspace(0.0, 10.0, 11)
    density = plotting._smoothed(np.array([[8.0, 2.0]]), None, grid_x, grid_y, smooth=0.01)
    row, column = np.unravel_index(int(np.argmax(density)), density.shape)
    assert abs(grid_y[row] - 2.0) < 0.6 and abs(grid_x[column] - 8.0) < 0.6  # the row of y, the column of x


def test_the_corner_of_the_levels_overlays_the_groups(tmp_path):
    """A fit refined on the cells of its grid, the window of every level about the best of the level
    before it: the corner of the levels draws the marginal of every level on its own window (a curve
    of a level on the diagonal, the finest of them with its quantiles), the finest as the filled
    image under the lines of the mass of every level, and every axis spans the windows all together."""
    import numpy as np
    from michi2 import plotting
    rng = np.random.default_rng(7)
    broad = rng.normal(0.0, 1.0, (2000, 3))
    broad = np.vstack([broad, broad[:600] + 4.0])  # 2600 draws: more than the cap asks for
    weight = np.concatenate([np.ones(2000), np.ones(600)])
    order = np.argsort(np.abs(broad[:, 0]))
    finest = broad[order[:300]] * 0.05  # the same mode, a window fine
    figure = plotting.corner_density_levels([('level 1', 'tab:blue', broad, weight), ('level 2', 'tab:red', finest, None)],
                                            ['a', 'b', 'c'], draws=1000, filename=str(tmp_path / 'corner_levels.png'))
    assert len([line for line in figure.axes[0].lines if line.get_linestyle() == '-']) == 2  # a marginal a level, on the subsampled draws
    assert len(figure.axes) == 9
    assert len([line for line in figure.axes[0].lines if line.get_linestyle() == '-']) == 2  # a marginal a level
    assert len([line for line in figure.axes[0].lines if line.get_linestyle() == '--']) == 3  # the quantiles of the finest
    left = figure.axes[3]  # the [1][0] panel: the corner is read across the levels, its numbers stay
    assert left.get_yticklabels() and left.get_yticklabels()[0].get_visible()
    assert not figure.axes[4].get_yticklabels()  # the diagonal says no numbers of y
