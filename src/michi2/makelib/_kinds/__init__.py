"""The kinds of library, as the command line names them: one kind is one file here, with what builds it (the class a
recipe of the kind is read by), its presets, and its parameters. `michi2.makelib` is the way in."""

from pathlib import Path

from .._lvg import Recipe as Lvg
from ._dl07 import Dl07
from . import bc03, dl07_dust, dl14_dust, fsps, fsps_ssp, lvg, mullaney_agn, radio_powerlaw
from .bc03 import Bc03
from .fsps import FspsCsp
from .fsps_ssp import FspsSsp
from .mullaney_agn import MullaneyAgn
from .radio_powerlaw import RadioPowerlaw

# the kinds, in the order the command line lists them
KINDS = {'lvg': lvg.KIND, 'bc03': bc03.KIND, 'fsps': fsps.KIND, 'fsps_ssp': fsps_ssp.KIND, 'mullaney_agn': mullaney_agn.KIND,
         'dl07_dust': dl07_dust.KIND, 'dl14_dust': dl14_dust.KIND, 'radio_powerlaw': radio_powerlaw.KIND}
# what reads a recipe, by what the recipe says in `kind:`
BUILDERS = {'lvg': Lvg, 'sed.bc03': Bc03, 'sed.fsps_csp': FspsCsp, 'sed.fsps_ssp': FspsSsp, 'sed.dl07': Dl07,
            'sed.mullaney_agn': MullaneyAgn, 'sed.radio_powerlaw': RadioPowerlaw}

for _kind in KINDS.values():
    _kind.find_presets(Path(__file__).resolve().parents[1] / 'presets' / _kind.name)

__all__ = ['KINDS', 'BUILDERS']
