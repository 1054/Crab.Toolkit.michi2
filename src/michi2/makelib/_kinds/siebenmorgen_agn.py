"""The kind of library siebenmorgen_agn: the spectra of the models of Siebenmorgen et al. -- a few of them named one by one, or a
range of the grid of their five parameters --, in mJy normalised to Lbol, as the macros of make.libs made them."""

import math

import numpy as np
from scipy.interpolate import CubicSpline

from .._assemble import COMMON, Parameter, Recipe, _listing, _number
from .._expression import RecipeError
from .._kernel import C_UM_GHZ, integrated
from .._kind import Kind, Setting
from .._lvg import _axis, _mapping, _only
from .._readers import _rows

DIRECTORY = 'siebenmorgen'  # where the models are in the third-party data
# The grid of the models, an axis a line: how `grid` names the axis; how the library names the parameter; what it is; the values
# there are, as the library has them; how a file writes a value -- its format of the value times `scale` --; the format the
# library prints it with; its unit there. A file names a model R<radius>_Vc<filling>_Ac<cloud>_Ad<disk>.th<angle>.
AXES = (
    ('r', 'R', 'the inner radius of the dusty torus', (300.0, 514.0, 772.0, 1000.0, 1545.0), 1, '%04d', '%7.0f', '1e15 cm'),
    ('vc', 'Vc', 'the volume filling factor of the clouds', (1.5, 7.7, 38.5, 77.7), 10, '%03d', '%6.1f', '%'),
    ('ac', 'Ac', 'the optical depth in V of the individual clouds', (0.0, 0.45, 1.35, 4.5), 100, '%04d', '%6.2f', ''),
    ('ad', 'Ad', 'the optical depth in V of the disk midplane', (0.0, 30.0, 100.0, 300.0, 1000.0), 1, '%04d', '%6.0f', ''),
    ('th', 'th', 'the viewing angle, 1 to 9: bins at 86, 80, 73, 67, 60, 52, 43, 33 and 19 degrees', tuple(float(n) for n in range(1, 10)), 1, '%d', '%4.0f', ''),
)


def _file_of(model):
    """The file of a model, of the values of its five parameters as the library has them: R0300_Vc015_Ac0045_Ad0030.th1."""
    return 'R%s_Vc%s_Ac%s_Ad%s.th%s' % tuple(axis[5] % int(round(value * axis[4])) for value, axis in zip(model, AXES))


def _model_of(named):
    """A model named as its file is: the values of its five parameters as the library has them; None when it is not so named."""
    if not isinstance(named, str) or not named.startswith('R') or any(part not in named for part in ('_Vc', '_Ac', '_Ad', '.th')):
        return None
    try:
        radius, rest = named[1:].split('_Vc', 1)
        filling, rest = rest.split('_Ac', 1)
        cloud, rest = rest.split('_Ad', 1)
        disk, angle = rest.split('.th', 1)
        return float(radius), float(filling) / 10.0, float(cloud) / 100.0, float(disk), float(angle)
    except ValueError:  # a part of the name that is not a number
        return None


def _values_of(said, axis, what):
    """The values chosen on an axis: each a number there is, none twice."""
    said = _listing(said, what)
    if not said or any(isinstance(value, bool) or not isinstance(value, (int, float)) or float(value) not in axis[3] for value in said):
        raise RecipeError('%s: the values there are -- %s --; not %r' % (what, ', '.join('%g' % value for value in axis[3]), said))
    if len(set(said)) != len(said):
        raise RecipeError('%s: a value twice, %s' % (what, ', '.join('%g' % value for value in said)))
    return [float(value) for value in said]


def _combinations(chosen):
    """All the combinations of a value of each list, the first list the slowest."""
    if len(chosen) == 1:
        return [(value,) for value in chosen[0]]
    return [(value,) + rest for value in chosen[0] for rest in _combinations(chosen[1:])]


class SiebenmorgenAgn(Recipe):
    """The spectra of the models of Siebenmorgen et al. -- the 3600 of the grid: five radii, four filling factors, four depths of
    the clouds, five of the disk, nine angles -- in mJy normalised to Lbol. The models are named one by one in `spectra`, as their
    files are; or `grid` chooses values on the five axes and the models are all their combinations, the radius the slowest and
    the angle the fastest (`grid: null` is no grid; a recipe that has one chooses on it, whatever `spectra` says). AGN_TYPE is
    the number of the model in that list, the first 1.

    Without `extrapolate` a spectrum is the model on its own wavelengths, a flux that is not positive put at `floor`: the
    library lib.SiebenmorgenAGN.SED of 2018. With it the spectrum is a natural cubic spline of the model in log10 put on
    `wavelength`, a grid in log10 of the wavelength in um; shorter than the model the flux is `floor`, longer it falls from
    the last point of the model as the wavelength to the power `-slope`; and `cut`, when said, keeps of the first model what lies
    within its two wavelengths, as the macro cut its first type (0.02 to 200 um): the library extrapolated of 2018. Lbol is
    the flux integrated over `band` with the step `step`, in Lsun per Mpc^2, and the library is normalised to it."""

    kind = 'siebenmorgen_agn'
    KEYS = COMMON + ('spectra', 'grid', 'extrapolate', 'wavelength', 'floor', 'slope', 'cut', 'band', 'step')
    FLUX_NOTE = 'flux, in unit of mJy, normalized to Lbol (1-1000um) column value.'

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.spectra = self._models_of(given)
        self.extrapolate = given.get('extrapolate', False)
        if not isinstance(self.extrapolate, bool):
            raise RecipeError('extrapolate: true or false, not %r' % (given.get('extrapolate'),))
        self.log_wave = _axis(given.get('wavelength', {'first': -3.0, 'last': 4.0, 'step': 0.025}), 'wavelength')
        self.floor = _number(given.get('floor', 1e-90), 'floor', positive=True)
        self.slope = _number(given.get('slope', 3.8), 'slope')
        cut = _listing(given.get('cut', []), 'cut')
        if len(cut) not in (0, 2):
            raise RecipeError('cut: the two wavelengths in um within which the first model is kept, or nothing; not %r' % (given.get('cut'),))
        self.cut = [_number(value, 'cut', positive=True) for value in cut]
        if self.cut and not self.cut[0] < self.cut[1]:
            raise RecipeError('cut: from a shorter wavelength to a longer one, not %r' % (self.cut,))
        band = _listing(given.get('band', [1.0, 1000.0]), 'band')
        if len(band) != 2:
            raise RecipeError('band: the two wavelengths of Lbol in um, not %r' % (band,))
        self.band = [_number(value, 'band', positive=True) for value in band]
        if not self.band[0] < self.band[1]:
            raise RecipeError('band: from a shorter wavelength to a longer one, not %r' % (self.band,))
        self.step = _number(given.get('step', 0.005), 'step', positive=True)

    @staticmethod
    def _models_of(given):
        """The models of the recipe, each the values of its five parameters as the library has them: chosen on `grid` when the recipe
        has one, else the files named in `spectra`."""
        grid = given.get('grid')
        if grid is not None:
            grid = _mapping(grid, 'grid')
            _only(grid, [axis[0] for axis in AXES], 'grid')
            return _combinations([_values_of(grid.get(axis[0], list(axis[3])), axis, 'grid.%s' % axis[0]) for axis in AXES])
        named = _listing(given.get('spectra'), 'spectra')
        if not named:
            raise RecipeError('the recipe names its models in `spectra` or chooses them on the grid in `grid`: neither is here')
        found = [_model_of(name) for name in named]
        bad = next((name for name, model in zip(named, found) if model is None), None)
        if bad is not None:
            raise RecipeError('spectra: a model is named as its file is -- R0300_Vc015_Ac0045_Ad0030.th1 --; not %r' % (bad,))
        for name, model in zip(named, found):
            n = next((n for n, (axis, value) in enumerate(zip(AXES, model)) if value not in axis[3]), None)
            if n is not None:
                raise RecipeError('spectra: in %s %s is not one of those there are -- %s'
                                  % (name, AXES[n][2], ', '.join('%g' % value for value in AXES[n][3])))
        if len(set(named)) != len(named):
            raise RecipeError('spectra: a model twice in %r' % (named,))
        return found

    def spectrum(self, n, model):
        """The spectrum of the model number `n` of the recipe (the first is 0): (the wavelength in um, the flux in mJy)."""
        named = _file_of(model)
        table = _rows(self.file(DIRECTORY + '/' + named, 'the models of Siebenmorgen et al.'))
        if table.ndim != 2 or table.shape[1] != 2 or table.shape[0] < 8:
            raise RecipeError('%s: a wavelength and a flux on each of at least eight rows' % named)
        order = np.argsort(table[:, 0], kind='stable')  # the files have the longest wavelength first
        wave, flux = table[order, 0], table[order, 1]
        if np.any(np.diff(wave) <= 0) or wave[0] <= 0:
            raise RecipeError('%s: the wavelengths are to climb, from above 0' % named)
        if not self.extrapolate:  # the model on its own wavelengths, a flux that is not positive put at the floor
            return 10.0 ** np.log10(wave), 10.0 ** np.log10(np.where(flux <= 0, self.floor, flux))
        keep = flux > 0
        if n == 0 and self.cut:  # the first model cut to `cut`, as the macro cut its first type
            keep &= (wave >= self.cut[0]) & (wave <= self.cut[1])
        if keep.sum() < 8:
            raise RecipeError('%s: fewer than eight wavelengths with a flux above 0%s'
                              % (named, ' within %g-%g um' % tuple(self.cut) if n == 0 and self.cut else ''))
        log_wave, log_flux = np.log10(wave[keep]), np.log10(flux[keep])
        grid = np.array(self.log_wave)
        value = CubicSpline(log_wave, log_flux, bc_type='natural', extrapolate=False)(np.clip(grid, log_wave[0], log_wave[-1]))
        value = np.where(grid < log_wave[0], math.log10(self.floor), value)  # shorter than the model: the floor
        # longer: from the last point of the model, the flux as the wavelength to the power -slope
        beyond = log_flux[-1] + self.slope * (np.log10(C_UM_GHZ / 10.0 ** grid) - np.log10(C_UM_GHZ / 10.0 ** log_wave[-1]))
        return 10.0 ** grid, 10.0 ** np.where(grid > log_wave[-1], beyond, value)

    def build(self):
        made = []
        for n, model in enumerate(self.spectra):
            spectrum = self.spectrum(n, model)
            if made and not np.array_equal(spectrum[0], made[0][0]):
                raise RecipeError('the models are not all on the same wavelengths')
            made.append(spectrum)
        wave, flux = made[0][0], np.array([spectrum[1] for spectrum in made])
        lbol = [integrated(wave, spectrum, self.band, self.step) for wave, spectrum in made]
        count = len(self.spectra)
        parameters = [(Parameter('AGN_TYPE', note='the type: the number of the model in the list of the recipe, the first is 1', count=count, format='%9d'),
                       np.arange(1, count + 1, dtype=float))]
        for n, axis in enumerate(AXES):
            parameters.append((Parameter(axis[1], axis[7], axis[2], format=axis[6]), np.array([model[n] for model in self.spectra])))
        parameters.append((Parameter('Lbol', 'Lsun/Mpc^2', 'the flux integrated over rest-frame %g-%g um. a*Lbol*4*pi*dL**2 makes the final AGN luminosity in Lsun, '
                                       'where a is the normalization' % tuple(self.band), format='%15.6e' if self.extrapolate else '%11.7g'), np.array(lbol)))
        how = 'a spline of each model on a grid in log10 of the wavelength, extrapolated' if self.extrapolate else 'each model on its own wavelengths'
        return [self.one(wave, flux, parameters, 'mJy', self.FLUX_NOTE, 'the models of Siebenmorgen et al., %s' % how)]


def _count(recipe):
    if len(recipe.spectra) == 1:
        return '1 model, %s: 1 template%s' % (_file_of(recipe.spectra[0]), ', extrapolated' if recipe.extrapolate else '')
    return '%d models: %d templates%s' % (len(recipe.spectra), len(recipe.spectra), ', extrapolated' if recipe.extrapolate else '')


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('siebenmorgen_agn', 'The spectra of the models of Siebenmorgen et al. -- a few of them named one by one, or a range of the grid of their '
            'five parameters --, in mJy normalised to Lbol', SiebenmorgenAgn, ('siebenmorgen',), [
    Setting('spectra', 'the models, named as their files are: R0300_Vc015_Ac0045_Ad0030.th1 has the radius 300, the filling factor 1.5, the cloud '
            'depth 0.45, the disk depth 30 and the angle 1. Setting an axis of the grid below makes the library the whole of that part of the grid, '
            'and these are not read; `grid=null` returns to them', form='list', found=lambda given: given.get('spectra')),
    Setting('extrapolate', 'each spectrum is a spline of the model in log10 on a grid of wavelengths, extrapolated beyond the model, instead of the '
            'model on its own wavelengths', form='flag', default=False),
    Setting('wavelength', 'extrapolated: log10 of the wavelength in um, the values of the grid', default={'first': -3.0, 'last': 4.0, 'step': 0.025}),
    Setting('floor', 'the flux where the model has none: its values that are not positive, and -- extrapolated -- the wavelengths shorter than the model',
            'mJy', form='one', default=1e-90),
    Setting('slope', 'extrapolated: beyond the model the flux falls as the wavelength to the power -slope, from its last point', form='one', default=3.8),
    Setting('cut', 'extrapolated: the first model is kept within these two wavelengths in um, as the macro of 2018 cut its first type (none: all of it)',
            'um', form='list', default=[]),
    Setting('band', 'the band of Lbol: its two wavelengths in um', 'um', form='list', default=[1.0, 1000.0]),
    Setting('step', 'the step of the integral, in dex', 'dex', form='one', default=0.005),
] + [Setting('grid.' + axis[0], '%s [%s]: the values on this axis of the grid, as the library has them (not said: all of them)' % (axis[2], axis[7].strip()),
             form='list', among=axis[3], found=lambda given, key=axis[0]: (given.get('grid') or {}).get(key) if isinstance(given.get('grid'), dict) else None)
     for axis in AXES], default='plain', count=_count)
