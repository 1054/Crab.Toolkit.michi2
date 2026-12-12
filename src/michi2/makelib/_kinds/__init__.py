"""The kinds of library, as the command line names them: one kind is one file here, with what builds it (the class a
recipe of the kind is read by), its presets, and its parameters. `michi2.makelib` is the way in."""

from pathlib import Path

from .._lvg import Recipe as Lvg
from ._dl07 import Dl07
from . import bc03, dl07_dust, dl14_dust, fir_thick_dust, fsps, fsps_ssp, hfls3_sb, lvg, mbb_dust, mullaney_agn, radio_mm_fir_lines, radio_powerlaw, siebenmorgen_agn
from .bc03 import Bc03
from .fir_thick_dust import FirThickDust
from .fsps import FspsCsp
from .fsps_ssp import FspsSsp
from .hfls3_sb import Hfls3Sb
from .mbb_dust import MbbDust
from .radio_mm_fir_lines import RadioMmFirLines
from .mullaney_agn import MullaneyAgn
from .radio_powerlaw import RadioPowerlaw
from .siebenmorgen_agn import SiebenmorgenAgn

# the kinds, in the order the command line lists them
KINDS = {'lvg': lvg.KIND, 'bc03': bc03.KIND, 'fsps': fsps.KIND, 'fsps_ssp': fsps_ssp.KIND, 'mullaney_agn': mullaney_agn.KIND,
         'dl07_dust': dl07_dust.KIND, 'dl14_dust': dl14_dust.KIND, 'mbb_dust': mbb_dust.KIND, 'fir_thick_dust': fir_thick_dust.KIND,
         'siebenmorgen_agn': siebenmorgen_agn.KIND, 'radio_powerlaw': radio_powerlaw.KIND, 'radio_mm_fir_lines': radio_mm_fir_lines.KIND,
         'hfls3_sb': hfls3_sb.KIND}
# what reads a recipe, by what the recipe says in `kind:`
BUILDERS = {'lvg': Lvg, 'sed.bc03': Bc03, 'sed.fsps_csp': FspsCsp, 'sed.fsps_ssp': FspsSsp, 'sed.dl07': Dl07,
            'sed.mullaney_agn': MullaneyAgn, 'sed.radio_powerlaw': RadioPowerlaw, 'sed.mbb_dust': MbbDust, 'sed.fir_thick_dust': FirThickDust,
            'sed.hfls3_sb': Hfls3Sb, 'sed.siebenmorgen_agn': SiebenmorgenAgn, 'sed.radio_mm_fir_lines': RadioMmFirLines}

for _kind in KINDS.values():
    _kind.find_presets(Path(__file__).resolve().parents[1] / 'presets' / _kind.name)

__all__ = ['KINDS', 'BUILDERS']
