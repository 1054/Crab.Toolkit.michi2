"""The kind of library dl07_dust: the dust emission of Draine and Li (2007) on the files as they were first
published (DL07spec.tgz), in two components."""

from .._kind import Kind, Setting
from ._dl07 import Dl07

# the models there are, as their directories are named: Umin, and the fraction of the mass of the dust in PAHs with
# the dust-to-gas ratio of the model (Draine et al. 2007, Table 3)
UMIN = ('0.10', '0.15', '0.20', '0.30', '0.40', '0.50', '0.70', '0.80', '1.00', '1.20', '1.50', '2.00', '2.50', '3.00',
        '4.00', '5.00', '7.00', '8.00', '12.0', '15.0', '20.0', '25.0')
QPAH = {0.47: 0.0100, 1.12: 0.0100, 1.77: 0.0101, 2.50: 0.0102, 3.19: 0.0102, 3.90: 0.0103, 4.58: 0.0104}
CODES = ('00', '10', '20', '30', '40', '50', '60')  # how the files name the mixtures, the ones of QPAH in their order
BANDS = {'lgLTIR': [8.0, 1000.0]}


def _qpah(qpahs):
    """What the recipe takes for fractions of the mass in PAHs: them, how the files name the mixtures, and the
    dust-to-gas ratio of each model."""
    return {'qpah': qpahs, 'codes': [CODES[list(QPAH).index(qpah)] for qpah in qpahs], 'dust_to_gas': [QPAH[qpah] for qpah in qpahs]}


def _settings(given):
    """The parameters of the kind for a recipe: the two of the grid, a parameter a band, and the step of the integral."""
    bands = given.get('bands', BANDS) if isinstance(given, dict) else dict(given.bands)
    return [Setting('umin', 'the minimum radiation field of the models, in units of the Mathis field, as their directories name it', form='list', among=UMIN),
            Setting('qpah', 'the fraction of the mass of the dust in PAHs, in per cent: the mixtures there are', '%', form='list', among=QPAH, gives=_qpah)
            ] + [Setting('bands.' + name, 'a band the flux is integrated over: its two wavelengths in um; a parameter of the library', 'um', form='list',
                         found=lambda given, name=name: given.get('bands', BANDS).get(name))
                 for name in bands] + [
            Setting('step', 'the step of the integral, in dex', 'dex', form='one', default=0.005)]


def _count(recipe):
    return '%d Umin by %d mixtures: %d templates in each of the two components' % (len(recipe.umin), len(recipe.qpah), len(recipe.umin) * len(recipe.qpah))


KIND = Kind('dl07_dust', 'The dust emission of Draine and Li (2007) on their files as first published, in two components: over radiation '
            'fields up to the maximum of the model, and at the minimum field Umin alone', Dl07, ('dl07',), settings=_settings, default='default',
            fit=lambda recipe: (str(recipe.get('layout', '2014')) if isinstance(recipe, dict) else recipe.layout) == '2007', count=_count)
