"""The kind of library dl14_dust: the dust emission of Draine and Li (2007) on the files updated in 2014 (as CIGALE
has them), in two components."""

from .._kind import Kind, Setting
from ._dl07 import Dl07

# the models there are, as their directories are named: Umin, and the fraction of the mass in PAHs with the
# dust-to-gas ratio of the model (Draine et al. 2007, Table 3)
UMIN = ('0.100', '0.120', '0.150', '0.170', '0.200', '0.250', '0.300', '0.350', '0.400', '0.500', '0.600', '0.700', '0.800', '1.000',
        '1.200', '1.500', '1.700', '2.000', '2.500', '3.000', '3.500', '4.000', '5.000', '6.000', '7.000', '8.000', '10.00',
        '12.00', '15.00', '17.00', '20.00', '25.00', '30.00', '35.00', '40.00', '50.00')
QPAH = {0.00: 0.0100, 0.01: 0.0100, 0.02: 0.0101, 0.03: 0.0102, 0.04: 0.0102, 0.05: 0.0103, 0.06: 0.0104, 0.07: 0.0105, 0.08: 0.0106,
        0.09: 0.0107, 0.10: 0.0108}
BANDS = {'lgLTIR': [8.0, 1000.0], 'lgLFIR': [40.0, 400.0]}


def _qpah(qpahs):
    """What the recipe takes for fractions of the mass in PAHs: them, and the dust-to-gas ratio of each model."""
    return {'qpah': qpahs, 'dust_to_gas': [QPAH[qpah] for qpah in qpahs]}


def _settings(given):
    """The parameters of the kind for a recipe: those of the grid and of the distribution of the fields, a parameter a band, and the step."""
    bands = given.get('bands', BANDS) if isinstance(given, dict) else dict(given.bands)
    return [Setting('umin', 'the minimum radiation field of the models, in units of the Mathis field, as their directories name it', form='list', among=UMIN),
            Setting('qpah', 'the fraction of the mass of the dust in PAHs: 0 to 0.10 by 0.01', form='list', among=QPAH, gives=_qpah),
            Setting('alpha', 'the exponent of the distribution of the radiation fields above Umin, dN/dU proportional to U^-alpha', form='one', default=2.0),
            Setting('dgr_column', 'the dust-to-gas ratio of a model a parameter of the library (fGDR), as the libraries of v05 have it', form='flag', default=True)
            ] + [Setting('bands.' + name, 'a band the flux is integrated over: its two wavelengths in um; a parameter of the library', 'um', form='list',
                         found=lambda given, name=name: given.get('bands', BANDS).get(name))
                 for name in bands] + [
            Setting('step', 'the step of the integral, in dex', 'dex', form='one', default=0.005)]


def _count(recipe):
    return '%d Umin by %d fractions in PAHs: %d templates in each of the two components' % (len(recipe.umin), len(recipe.qpah), len(recipe.umin) * len(recipe.qpah))


KIND = Kind('dl14_dust', 'The dust emission of Draine and Li (2007) on their files updated in 2014, in two components: over radiation '
            'fields up to the maximum of the model, and at the minimum field Umin alone', Dl07, ('dl14',), settings=_settings, default='default',
            fit=lambda recipe: (str(recipe.get('layout', '2014')) if isinstance(recipe, dict) else recipe.layout) == '2014', count=_count)
