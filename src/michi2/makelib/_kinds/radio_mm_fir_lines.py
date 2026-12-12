"""The kind of library radio_mm_fir_lines: the lines of the radio, the millimetre and the far-infrared that a galaxy of a given
infrared luminosity shows -- each a Gaussian of a given width, with the flux the calibrations of CrabPdBI give it --, on a grid of
the width and of the starburstiness."""

import contextlib
import io
import math

import numpy as np
from scipy.interpolate import interp1d

from ... import pdbi
from .._assemble import COMMON, Parameter, Recipe, _listing, _number, _repeated, _tiled
from .._expression import RecipeError
from .._kind import Kind, Setting
from .._lvg import _axis

C_UM_GHZ = 2.99792458e5
ALL = 'all'


def _crabpdbi(function, *arguments, **keywords):
    """What a function of CrabPdBI gives, with what it prints left out (it prints lines of DEBUG even when not asked to). What it
    cannot read it meets with an error of its own -- it would leave the program, or fail on a name, or on an index --: that is said
    here, as a RecipeError."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            return function(*arguments, **keywords)
    except SystemExit:
        raise RecipeError('CrabPdBI could not read %r and would have left the program' % (arguments[0] if arguments else None)) from None
    except (ValueError, IndexError, UnboundLocalError, TypeError, KeyError) as error:
        raise RecipeError('CrabPdBI has no answer for %r: %s' % (arguments[0] if arguments else None, error)) from None


class RadioMmFirLines(Recipe):
    """The lines of a galaxy of the infrared luminosity `l_ir` at the redshift `redshift`: `lines` names them as CrabPdBI does
    (CO(1-0), [CII](1-0), [OI](3P1-3P2); the brackets may be left out), or is `all`, the lines CrabPdBI has within `range` in um,
    the faint ones left out. Each line is a Gaussian of the full width `linewidth` in km/s, drawn from `velocity` on either side
    of the line in steps of `resolution` km/s, with the flux CrabPdBI gives it for `l_ir`, a starburstiness and the colour
    `ir_color` + starburstiness, in Jy km/s turned into mJy. The lines are put on one array of wavelengths: a point of a line that
    lies within half a resolution of a point already there is not added, the line is interpolated onto the points there and added
    to them; and between the lines there is a grid in log10 of the wavelength (`wavelength`) with no flux, its points too left out
    where a line has one within a hundredth of a step in log10. The wavelengths are divided by 1 + `redshift` and the fluxes too:
    the library is normalised to `l_ir`, and says `redshift` and the distance of CrabPdBI's cosmology as parameters, that the fit
    may undo it. One template for each width and starburstiness: the width is the first parameter and varies fastest, as the first
    parameter of a library does. (The library of 2018, lib.Radio.mm.FIR.lines.SED, had the starburstiness vary fastest with the
    width first, which the format does not allow; with the nineteen lines CrabPdBI had in 2018 the spectra here are those of that
    library, its columns the same and its rows in another order.)"""

    kind = 'radio_mm_fir_lines'
    KEYS = COMMON + ('lines', 'range', 'linewidth', 'starburst', 'ir_color', 'velocity', 'resolution', 'wavelength', 'redshift', 'l_ir')
    FLUX_NOTE = ('S_nu_mJy for L_IR={l_ir:g} at z={z:g} and removed (1.+z) dependency. Note that L^{{\\Prime}}_line = 3.25e7 '
                 '\\int{{S_nu_obs d nu}} * dL^2 * nu_rest^{{-2}} / (1.+z) (Solomon 2005), so fitted model * PAR4^2 / dL^2 * (1.+z) '
                 'to the get physical line spectrum.')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        said = given.get('lines', ALL)
        self.all = said in (ALL, [ALL])
        self.lines = [] if self.all else _listing(said, 'lines')
        if not self.all and (not self.lines or any(not isinstance(name, str) or not name for name in self.lines)):
            raise RecipeError('lines: the names of the lines as CrabPdBI names them, CO(1-0) or [CII](1-0), in a list; or %r; not %r' % (ALL, given.get('lines')))
        if len(set(self.lines)) != len(self.lines):
            raise RecipeError('lines: a line twice in %r' % (self.lines,))
        band = _listing(given.get('range', [30.0, 1e5]), 'range')
        if len(band) != 2:
            raise RecipeError('range: the two wavelengths in um within which the lines are taken when lines is %r; not %r' % (ALL, given.get('range')))
        self.range = [_number(value, 'range', positive=True) for value in band]
        if not self.range[0] < self.range[1]:
            raise RecipeError('range: from a shorter wavelength to a longer one, not %r' % (self.range,))
        self.linewidth = _axis(given.get('linewidth', [300.0, 500.0, 800.0]), 'linewidth')
        if self.linewidth[0] <= 0:
            raise RecipeError('linewidth: widths above 0, not %g km/s' % self.linewidth[0])
        self.starburst = _axis(given.get('starburst', [0.0, 1.0]), 'starburst')
        self.ir_color = _number(given.get('ir_color', 0.6), 'ir_color')
        self.velocity = _number(given.get('velocity', 2500.0), 'velocity', positive=True)
        self.resolution = _number(given.get('resolution', 10.0), 'resolution', positive=True)
        self.log_wave = _axis(given.get('wavelength', {'first': 'log10(30.0)', 'last': 5.01, 'step': 0.01}), 'wavelength')
        self.redshift = _number(given.get('redshift', 3.0), 'redshift', positive=True)
        self.l_ir = _number(given.get('l_ir', 1e12), 'l_ir', positive=True)
        self.lines_of()  # that a line CrabPdBI does not know is said here, before anything is built

    def lines_of(self):
        """(the names of the lines as CrabPdBI names them, their rest frequencies in GHz)."""
        if self.all:
            frequency, names = _crabpdbi(pdbi.find_radio_lines_in_frequency_range, [C_UM_GHZ / self.range[1], C_UM_GHZ / self.range[0]],
                                         Redshift=0.0, set_output_line_names=True, include_faint_lines=False)
            return list(names), list(frequency)
        found = []
        for name in self.lines:
            frequency, canonical = _crabpdbi(pdbi.calc_radio_line_frequencies, name, set_output_line_names=True)
            if isinstance(frequency, (list, np.ndarray, tuple)):
                raise RecipeError('lines: %r names more than one line; name one, CO(1-0)' % (name,))
            found.append((canonical, frequency))
        if len({name for name, _ in found}) != len(found):
            raise RecipeError('lines: a line twice in %r, as CrabPdBI names them: %s' % (self.lines, ', '.join(name for name, _ in found)))
        return [name for name, _ in found], [frequency for _, frequency in found]

    def spectrum(self, lines, linewidth, starburst):
        """The spectrum of a template: (the wavelength in um, the flux in mJy)."""
        waves, fluxes = [], []
        for name, rest in sorted(zip(*lines), key=lambda line: -line[1]):  # the line of the highest frequency first
            observed = rest / (1.0 + self.redshift)
            velocity = np.arange(self.velocity, -self.velocity - self.resolution, -self.resolution)
            frequency = velocity / C_UM_GHZ * observed + observed
            wavelength = C_UM_GHZ / frequency  # increasing: the velocity runs down
            flux = _crabpdbi(pdbi.calc_radio_line_flux_from_IR_luminosity, name, self.l_ir, self.redshift, starburstiness=starburst,
                             IR_color=self.ir_color + starburst, verbose=False)
            sigma = linewidth / (2.0 * math.sqrt(2.0 * math.log(2.0)))  # km/s: the width of a Gaussian from its full width
            spec = 1.0 / (sigma * math.sqrt(2.0 * math.pi)) * np.exp(-(velocity) ** 2 / (2.0 * sigma ** 2)) * flux * 1e3
            if not waves:
                waves, fluxes = wavelength.tolist(), spec.tolist()
                continue
            # a point of this line within half a resolution of a point that is there already is not added: the line is put on those points and added
            tolerance = abs(C_UM_GHZ / observed - C_UM_GHZ / (self.resolution / C_UM_GHZ * observed + observed)) / 2.0
            fresh = ~np.isclose(np.array(waves)[:, None], wavelength, atol=tolerance).any(0)
            waves.extend(wavelength[fresh].tolist())
            fluxes.extend(spec[fresh].tolist())
            if (~fresh).any():
                x, y = np.array(waves), np.array(fluxes)
                x2, y2 = wavelength[~fresh], spec[~fresh]
                within = np.logical_and(x >= np.min(x2), x <= np.max(x2))
                y[within] += interp1d(x2, y2)(x[within])
                waves, fluxes = x.tolist(), y.tolist()
        # between the lines, and beyond them, a grid in log10 of the wavelength with no flux, where no point is within a hundredth of a step
        grid = np.array(self.log_wave)
        fresh = ~np.isclose(np.log10(np.array(waves))[:, None], grid, atol=(grid[1] - grid[0]) / 100.0).any(0)
        waves.extend(np.power(10.0, grid[fresh]).tolist())
        fluxes.extend([0.0] * int(fresh.sum()))
        waves, fluxes = zip(*sorted(zip(waves, fluxes)))
        return np.array(waves) / (1.0 + self.redshift), np.array(fluxes) / (1.0 + self.redshift)

    def build(self):
        lines = self.lines_of()
        made = [self.spectrum(lines, width, burst) for burst in self.starburst for width in self.linewidth]  # the width varies fastest: it is the first parameter
        wave, flux = made[0][0], np.array([spectrum[1] for spectrum in made])
        distance = _crabpdbi(pdbi.cosmo.luminosity_distance, self.redshift).value
        n_width, n_burst = len(self.linewidth), len(self.starburst)
        parameters = [
            (Parameter('linewidth', 'km/s', 'the full width at half maximum of the Gaussian of every line: the first parameter, the one that varies fastest',
                        count=n_width, format='%7.1f'), _tiled(self.linewidth, n_burst)),
            (Parameter('starburst', note='the starburstiness of the calibrations of the lines; their IR colour is %g + it' % self.ir_color,
                        count=n_burst, format='%5.1f'), _repeated(self.starburst, n_width)),
            (Parameter('z', note='the redshift the model was made for, non-independent: the wavelengths and the fluxes are divided by 1 + z', format='%6.3f'),
             np.full(len(made), self.redshift)),
            (Parameter('dL', 'Mpc', 'the luminosity distance of the redshift in the cosmology of CrabPdBI (H0 = 70, Omega_m = 0.27), non-independent', format='%10.3f'),
             np.full(len(made), distance)),
            (Parameter('LIR', 'Lsun', 'the IR luminosity the model was made for, non-independent. Final L_IR = a * PAR4^2 / dL^2 * (1.+z) * PAR5, where a is the fitted '
                                   'normalization of this model, and z and dL are the redshift and luminosity distance of the input source', format='%13.6e'),
             np.full(len(made), self.l_ir)),
        ]
        which = 'every line CrabPdBI has within %g-%g um' % tuple(self.range) if self.all else '%d lines' % len(lines[0])
        return [self.one(wave, flux, parameters, 'mJy', self.FLUX_NOTE.format(l_ir=self.l_ir, z=self.redshift), '%s, each a Gaussian' % which, flux_format='%13.6e', space=' ')]  # every column of one width, as the fixed_width of astropy wrote them


def _count(recipe):
    count = len(recipe.linewidth) * len(recipe.starburst)
    return '%d width%s by %d starburstiness%s: %d template%s' % (
        len(recipe.linewidth), '' if len(recipe.linewidth) == 1 else 's', len(recipe.starburst), '' if len(recipe.starburst) == 1 else 'es',
        count, '' if count == 1 else 's')


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('radio_mm_fir_lines', 'The lines of the radio, the millimetre and the far-infrared of a galaxy of a given infrared luminosity, each a '
            'Gaussian, with the flux the calibrations of CrabPdBI give it, on a grid of the width and of the starburstiness',
            RadioMmFirLines, (), [
    Setting('lines', "the lines, named as CrabPdBI names them -- CO(1-0), CII(1-0) or [CII](1-0) --; or all: every line CrabPdBI has within range",
            form='list', default=ALL),
    Setting('range', 'when the lines are all: the two wavelengths in um within which they are taken', 'um', form='list', default=[30.0, 1e5]),
    Setting('linewidth', 'the full width at half maximum of the Gaussian of every line: the values of it on the grid -- the first parameter of '
            'the library, the one that varies fastest', 'km/s', form='list', default=[300.0, 500.0, 800.0]),
    Setting('starburst', 'the starburstiness of the calibrations of the lines: the values of it on the grid', form='list', default=[0.0, 1.0]),
    Setting('ir_color', 'the IR colour of the calibrations, to which the starburstiness is added, as the script of 2018 had it', form='one', default=0.6),
    Setting('velocity', 'each line is drawn from this velocity on either side of its centre', 'km/s', form='one', default=2500.0),
    Setting('resolution', 'the step of the velocity grid, and of the wavelength grid of the lines', 'km/s', form='one', default=10.0),
    Setting('wavelength', 'between the lines: log10 of the wavelength in um, the values of a grid with no flux',
            default={'first': 'log10(30.0)', 'last': 5.01, 'step': 0.01}),
    Setting('redshift', 'the redshift the model is made for', form='one', default=3.0),
    Setting('l_ir', 'the IR luminosity the model is made for, in Lsun', form='one', default=1e12),
], default='default', count=_count)
