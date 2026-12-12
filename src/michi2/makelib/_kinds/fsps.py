"""The kind of library fsps: composite populations of FSPS -- the star formation declining with a time scale -- on a
grid of ages and of E(B-V)."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number, _repeated, _short, _tiled
from .._kind import Kind, Setting
from .._expression import RecipeError
from .._kernel import attenuate
from .._lvg import _axis, _mapping, _only
from .._readers import read_fsps
from .bc03 import Bc03

class FspsCsp(Recipe):
    """Composite populations of FSPS on a grid of ages and of E(B-V): `spectra` are the *.out.spec of runs of FSPS,
    each with its `tau` in Gyr when there are several. Of the ages of a run one in `ages.every` is taken from the
    first, the last one too (`ages.last`); `ages.until` is the age of the system in Gyr: of those, none beyond it
    but the first one past it -- the age of the system as the grid of FSPS has it. Everything is multiplied by `scale`."""

    kind = 'fsps_csp'
    KEYS = COMMON + ('metallicity', 'spectra', 'ages', 'ebv', 'scale')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        self.metallicity = _number(given.get('metallicity'), 'metallicity')
        if not isinstance(given.get('spectra'), list) or not given['spectra']:
            raise RecipeError('spectra: a list, one item a run of FSPS -- {file: ..., tau: ...} --, not %r' % (given.get('spectra'),))
        self.spectra = []
        for n, item in enumerate(given['spectra']):
            what = 'spectra.%d' % n
            item = _mapping(item if isinstance(item, dict) else {'file': item}, what)
            _only(item, ('file', 'tau'), what)
            tau = None if item.get('tau') is None else _number(item['tau'], what + '.tau', positive=True)
            self.spectra.append((item.get('file'), tau))
        if any(tau is None for _, tau in self.spectra) and any(tau is not None for _, tau in self.spectra):
            raise RecipeError('spectra: all have a tau, or none does')
        ages = _mapping(given.get('ages'), 'ages')
        _only(ages, ('every', 'last', 'until'), 'ages')
        if isinstance(ages.get('every'), bool) or not isinstance(ages.get('every'), int) or ages['every'] < 1:
            raise RecipeError('ages.every: a whole number from 1 up, not %r' % (ages.get('every'),))
        self.every, self.last = ages['every'], ages.get('last', True)
        if not isinstance(self.last, bool):
            raise RecipeError('ages.last: true or false, not %r' % (self.last,))
        self.until = None if ages.get('until') is None else _number(ages['until'], 'ages.until')
        self.ebv = _axis(given.get('ebv'), 'ebv')
        self.scale = _number(given.get('scale', 1.0), 'scale', positive=True)

    def selected(self, age_gyr):
        """The numbers of the ages of a run of FSPS that the library takes."""
        indices = list(range(0, len(age_gyr), self.every))
        if self.last and indices[-1] != len(age_gyr) - 1:
            indices.append(len(age_gyr) - 1)
        if self.until is not None:  # the age of the system: nothing beyond it, but for the first age past it, which is that age on the grid
            indices = [index for index in indices if age_gyr[index] <= self.until] + [index for index in indices if age_gyr[index] > self.until][:1]
        return indices

    def build(self):
        wave, rows = None, []
        for n, (file, tau) in enumerate(self.spectra):
            run = read_fsps(self.file(file, 'spectra.%d' % n))
            if wave is not None and not np.array_equal(run['wave_A'], wave):
                raise RecipeError('spectra.%d: not on the wavelengths of the first run' % n)
            wave = run['wave_A']
            for index in self.selected(10.0 ** run['log_age'] / 1e9):
                rows.append((10.0 ** run['log_age'][index] / 1e9, tau, 10.0 ** run['log_mass'][index] * self.scale,
                             10.0 ** run['log_sfr'][index] * self.scale, 10.0 ** run['log_lbol'][index] * self.scale, run['spec'][index] * self.scale))
        n_ebv, n_run = len(self.ebv), len(self.spectra)
        n_age = len(rows) // n_run
        ntpl = n_ebv * len(rows)
        wave_um = wave * 1e-4
        flux = np.concatenate([np.concatenate([attenuate(row[5], wave_um, ebv)[None, :] for row in rows]) for ebv in self.ebv])
        parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15.5f'), np.full(ntpl, self.metallicity)),
                      (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=n_age, format='%13.5e'), _tiled([row[0] for row in rows], n_ebv))]
        if self.spectra[0][1] is not None:
            parameters.append((Parameter('Tau', 'Gyr', 'Tau in unit of Gyr', count=n_run, format='%13.5e'), _tiled([row[1] for row in rows], n_ebv)))
        parameters += [(Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass, Chabrier2003 IMF (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[2] for row in rows], n_ebv)),
                       (Parameter('SFR', 'Msun/yr', 'SFR in unit of solar mass per year, Chabrier2003 IMF (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[3] for row in rows], n_ebv)),
                       (Parameter('Lbol', 'Lsun', 'Lbol in unit of solar luminosity (associated with Age, not independent)', format='%13.5e'),
                        _tiled([row[4] for row in rows], n_ebv)),
                       (Parameter('EBV', note='E(B-V), the attenuation law of Calzetti et al. (2000)', count=n_ebv, format='%7.1f'), _repeated(self.ebv, len(rows)))]
        note = Bc03.FLUX_NOTE if self.scale == 1.0 else (
            'flux density in unit of %s solar luminosity per Hz | (VAR2/%s*3.839e33*1e26/(4*pi*dL**2*9.52140e48)/(1+z)) becomes [mJy], dL is [Mpc].'
            % (_short(self.scale), _short(self.scale)))
        return [self.one(wave_um, flux, parameters, 'Lsun/Hz', note, 'FSPS, composite populations')]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

# the runs of FSPS in the third-party data at the solar metallicity, a time scale each, in Gyr
TAUS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5)
RUN = 'fsps/csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau%.1f.out.spec'


def _taus_of(given):
    """The time scales a recipe has, in Gyr: those of its runs of FSPS, when they all say one."""
    taus = [spectrum.get('tau') if isinstance(spectrum, dict) else None for spectrum in given.get('spectra', [])]
    return taus if taus and all(tau is not None for tau in taus) else None


def _runs(taus):
    """What the recipe takes for time scales in Gyr: the run of FSPS of each."""
    if len(set(taus)) != len(taus):
        raise RecipeError('tau: %s: a time scale twice' % ', '.join('%.10g' % tau for tau in taus))
    return {'spectra': [{'file': RUN % tau, 'tau': tau} for tau in taus]}


KIND = Kind('fsps', 'Composite populations of FSPS, the star formation declining with a time scale, on a grid of ages and of E(B-V)', FspsCsp, ('fsps',), [
    Setting('ebv', 'E(B-V), the attenuation of Calzetti et al. (2000): the values of it on the grid'),
    Setting('tau', 'the time scales of the star formation, among those FSPS was run for', 'Gyr', form='list', among=TAUS, gives=_runs, found=_taus_of),
    Setting('ages.every', 'one age in how many of a run is taken, from the first', form='one'),
    Setting('ages.last', 'the last age of a run is taken too, when one in ages.every is not it', form='flag', default=True),
    Setting('ages.until', 'the age of the system in Gyr: no age beyond it but the one that is it on the grid of FSPS; null: none', 'Gyr', form='one'),
    Setting('scale', 'what every mass, luminosity and rate of FSPS is multiplied by', form='one', default=1.0),
], default='tau_varying')
