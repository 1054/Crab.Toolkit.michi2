"""The kind of library fsps_ssp: simple stellar populations of FSPS at a few ages, on a grid of E(B-V)."""

import numpy as np

from .._assemble import COMMON, Parameter, Recipe, _number, _repeated, _tiled
from .._kind import Kind, Setting
from .._expression import RecipeError
from .._kernel import attenuate
from .._lvg import _axis, _mapping, _only
from .._readers import read_fsps
from .bc03 import Bc03

class FspsSsp(Recipe):
    """Simple stellar populations of FSPS at a few ages, on a grid of E(B-V): `spectra` are the *.out.spec of FSPS,
    each with its `metallicity`. Of the ages of a run one in `ages.every` is taken from the first, and of those the
    ones nearest to the ages in `ages.keep` (in Gyr), each within a per mil of one of them."""

    kind = 'fsps_ssp'
    KEYS = COMMON + ('spectra', 'ages', 'ebv')

    def __init__(self, given, text, base):
        super().__init__(given, text, base)
        if not isinstance(given.get('spectra'), list) or not given['spectra']:
            raise RecipeError('spectra: a list, one item a run of FSPS -- {file: ..., metallicity: ...} --, not %r' % (given.get('spectra'),))
        self.spectra = []
        for n, item in enumerate(given['spectra']):
            what = 'spectra.%d' % n
            item = _mapping(item, what)
            _only(item, ('file', 'metallicity'), what)
            self.spectra.append((item.get('file'), _number(item.get('metallicity'), what + '.metallicity', positive=True)))
        ages = _mapping(given.get('ages'), 'ages')
        _only(ages, ('every', 'keep'), 'ages')
        if isinstance(ages.get('every'), bool) or not isinstance(ages.get('every'), int) or ages['every'] < 1:
            raise RecipeError('ages.every: a whole number from 1 up, not %r' % (ages.get('every'),))
        self.every = ages['every']
        if not isinstance(ages.get('keep'), list):
            raise RecipeError('ages.keep: a list of ages in Gyr, not %r' % (ages.get('keep'),))
        keep = ages['keep']
        if not keep:
            raise RecipeError('ages.keep: a list of ages in Gyr, not %r' % (ages.get('keep'),))
        self.keep = [_number(value, 'ages.keep', positive=True) for value in keep]
        self.ebv = _axis(given.get('ebv'), 'ebv')

    def build(self):
        wave, rows = None, []
        for n, (file, metallicity) in enumerate(self.spectra):
            run = read_fsps(self.file(file, 'spectra.%d' % n))
            if wave is not None and not np.array_equal(run['wave_A'], wave):
                raise RecipeError('spectra.%d: not on the wavelengths of the first run' % n)
            wave = run['wave_A']
            age_gyr = 10.0 ** run['log_age'] / 1e9
            taken = list(range(0, len(age_gyr), self.every))
            for wanted in self.keep:
                near = min(taken, key=lambda index: abs(age_gyr[index] - wanted))
                if abs(age_gyr[near] - wanted) > 1e-3 * wanted:  # the ages are given to a per mil; one in 11 is a factor 1.3 from the next
                    raise RecipeError('ages.keep: of spectra.%d no age one in %d is within a per mil of %g Gyr (the nearest is %g)'
                                      % (n, self.every, wanted, age_gyr[near]))
                rows.append((metallicity, age_gyr[near], 10.0 ** run['log_mass'][near], run['spec'][near]))
        n_ebv = len(self.ebv)
        wave_um = wave * 1e-4
        flux = np.concatenate([np.concatenate([attenuate(row[3], wave_um, ebv)[None, :] for row in rows]) for ebv in self.ebv])
        parameters = [(Parameter('Metal', note='Absolute Metallicity (note that solar metallicity is 0.0190)', format='%15g'), _tiled([row[0] for row in rows], n_ebv)),
                      (Parameter('Age', 'Gyr', 'Age in unit of Gyr', count=len(rows), format='%12.5g'), _tiled([row[1] for row in rows], n_ebv)),
                      (Parameter('Mass', 'Msun', 'Stellar Mass in unit of solar mass (associated with Age, not independent)', format='%12.5g'), _tiled([row[2] for row in rows], n_ebv)),
                      (Parameter('EBV', note='E(B-V), the attenuation law of Calzetti et al. (2000)', count=n_ebv, format='%12g'), _repeated(self.ebv, len(rows)))]
        return [self.one(wave_um, flux, parameters, 'Lsun/Hz', Bc03.FLUX_NOTE, 'FSPS, simple stellar populations')]


# ---- the kind as the command line names it
# ---------------------------------------------------------------------------

KIND = Kind('fsps_ssp', 'Simple stellar populations of FSPS at a few ages, on a grid of E(B-V)', FspsSsp, ('fsps',), [
    Setting('ebv', 'E(B-V), the attenuation of Calzetti et al. (2000): the values of it on the grid'),
    Setting('ages.every', 'one age in how many of a run is a candidate, from the first', form='one'),
    Setting('ages.keep', 'the ages in Gyr kept: of the candidates, the nearest to each of these, within a per mil', 'Gyr', form='list'),
], default='default')
