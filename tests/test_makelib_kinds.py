"""The kinds of library and their presets (makelib, step 2): a kind is declared -- what it is, its presets, its
parameters -- and `michi2 makelib <kind>` makes a library of it; `--set` changes a parameter as its form says; the
wizard asks the same step by step. The libraries the presets make are in tests/test_makelib_digests.py; here it is
the machinery, on recipes read and on small inputs."""

import io
import re
from pathlib import Path

import pytest

from michi2 import lib, makelib
from michi2.cli import _command_of, main
from michi2.makelib import _third_party as data
from michi2.makelib._expression import RecipeError
from michi2.makelib._kind import Setting, parts
from michi2.makelib._wizard import run

from test_makelib_sed import bc03_spectrum, data_rows

pytestmark = pytest.mark.filterwarnings('ignore::DeprecationWarning:michi2.pdbi')  # CrabPdBI passes re.IGNORECASE where re.sub takes a count

KINDS = ['lvg', 'bc03', 'fsps', 'fsps_ssp', 'mullaney_agn', 'dl07_dust', 'dl14_dust', 'mbb_dust', 'fir_thick_dust', 'siebenmorgen_agn', 'radio_powerlaw',
         'radio_mm_fir_lines', 'hfls3_sb']


# ---- the kinds, the presets

def test_the_kinds_and_their_presets():
    assert [of_kind.name for of_kind in makelib.kinds()] == KINDS
    for of_kind in makelib.kinds():
        assert of_kind.text and of_kind.presets and (of_kind.default is None or of_kind.default in of_kind.presets)
        assert all(path.parent == Path(makelib.__file__).parent / 'presets' / of_kind.name for path in of_kind.presets.values())
        recipe, path, found = makelib.prepare(of_kind.name)
        assert found is of_kind and isinstance(recipe, of_kind.builder) and path == of_kind.preset()[1]
        assert recipe.command == 'michi2 makelib ' + of_kind.name
        assert of_kind.settings_of(makelib.read(path)[0])  # every kind says what may be changed in its default preset
    assert makelib.presets_text(makelib.kind('bc03')) == 'multiage *, age200myr, age400myr' and makelib.presets_text(makelib.kind('fsps')) == 'tau_varying *, const_50myr, tau_0p1gyr, tau_1gyr'
    assert makelib.presets_text(makelib.kind('mullaney_agn')) == 'default'
    assert makelib.presets_text(makelib.kind('dl14_dust')) == 'default *, fir_40_122um'
    assert makelib.presets_text(makelib.kind('fir_thick_dust')) == 'default *, lambda_eff_100um, lambda_eff_80_100_120um, lambda_eff_80_100_300um'
    assert makelib.presets_text(makelib.kind('siebenmorgen_agn')) == 'plain *, extrapolated, extrapolated_single_hotest, grid, single_hotest'
    assert makelib.presets_text(makelib.kind('radio_mm_fir_lines')) == 'default *, all_lines'
    assert makelib.data_text(makelib.kind('radio_powerlaw'), {'bc03': True}) == 'nothing'
    assert makelib.data_text(makelib.kind('mbb_dust'), {}) == 'nothing' and makelib.data_text(makelib.kind('fir_thick_dust'), {}) == 'nothing'
    assert makelib.data_text(makelib.kind('hfls3_sb'), {'hfls3': True}) == 'hfls3: there' and makelib.data_text(makelib.kind('hfls3_sb'), {}) == 'hfls3: NOT there'
    assert makelib.data_text(makelib.kind('siebenmorgen_agn'), {'siebenmorgen': True}) == 'siebenmorgen: there' and makelib.data_text(makelib.kind('siebenmorgen_agn'), {}) == 'siebenmorgen: NOT there'
    assert makelib.data_text(makelib.kind('radio_mm_fir_lines'), {}) == 'nothing'
    assert makelib.data_text(makelib.kind('dl14_dust'), {'dl14': True}) == 'dl14: there' and makelib.data_text(makelib.kind('lvg'), {}) == 'radex: NOT there'
    assert set(makelib.data_there()) == {group.name for group in data.GROUPS} and set(makelib.data_there().values()) <= {True, False}
    with pytest.raises(RecipeError, match="there is no kind of library called 'bc03s': lvg, bc03"):
        makelib.kind('bc03s')


def test_a_preset_that_is_not_of_the_kind(tmp_path):
    ladders, dust = makelib.kind('lvg').preset('co_ci')[1], makelib.kind('dl07_dust').preset()[1]
    with pytest.raises(RecipeError, match='is a recipe of another kind \\(lvg\\), not of bc03'):
        makelib.prepare('bc03', recipe=ladders)
    with pytest.raises(RecipeError, match='lib.DL07 is not a recipe of the kind dl14_dust'):  # the files as first published, not those updated in 2014
        makelib.prepare('dl14_dust', recipe=dust)
    with pytest.raises(RecipeError, match=re.escape("bc03 has no preset 'nowhere': age200myr, age400myr, multiage")):
        makelib.prepare('bc03', preset='nowhere')
    assert makelib.prepare('bc03', recipe=makelib.kind('bc03').preset('age400myr')[1])[0].command == 'michi2 makelib bc03'
    assert makelib.prepare('bc03', preset='age400myr')[0].command == 'michi2 makelib bc03 --preset age400myr'


# ---- --set: the forms of a parameter

@pytest.mark.parametrize('form, typed, value', [
    ('range', '0,2,0.1', {'first': 0, 'last': 2, 'step': 0.1}),
    ('range', '0.5', [0.5]),
    ('range', 'log10(5),log10(200),0.1', {'first': 'log10(5)', 'last': 'log10(200)', 'step': 0.1}),  # the commas within ( ) are not separators
    ('range', 'sig(1,2),sig(3,4),0.5', {'first': 'sig(1,2)', 'last': 'sig(3,4)', 'step': 0.5}),
    ('list', '3,2,4', [3, 2, 4]),
    ('list', '0.47', [0.47]),
    ('list', 'smc,LMC2', ['smc', 'LMC2']),
    ('one', '0.05', 0.05),
    ('one', 'calc_lumdist', 'calc_lumdist'),
    ('flag', 'false', False),
    ('flag', 'true', True),
])
def test_the_forms_of_a_parameter(form, typed, value):
    setting = Setting('x', 'what it is', form=form)
    assert setting.parse(typed) == {'x': value} and setting.shown(value) == typed  # what is typed is what is shown again


def test_the_edge_of_the_forms():
    one = Setting('until', 'an age', form='one')
    assert one.parse('null') == {'until': None} and Setting('flag', 'a flag', form='flag').parse('0') == {'flag': False}
    assert parts('a,[1, 2],c') == ['a', '[1, 2]', 'c'] and parts('a,{b: 1, c: 2}') == ['a', '{b: 1, c: 2}'] and parts('a,b') == ['a', 'b']
    assert Setting('range', 'x').shown([0.4, 0.7, 1]) == '[0.4, 0.7, 1]'  # three values one by one are written as YAML, not as a line
    assert Setting('range', 'x', default=3).value_of({'a': 1}) == 3 and Setting('a.b', 'x').value_of({'a': {'b': [1]}}) == [1]
    assert Setting('a.b', 'x').value_of({'a': 1}) is None and Setting('a', 'x', found=lambda given: given.get('c')).value_of({'c': 5}) == 5
    with pytest.raises(ValueError, match='form: range, list, one, flag'):
        Setting('x', 'what it is', form='set')


@pytest.mark.parametrize('form, typed, said', [
    ('range', '0,1,', 'nothing between two commas of it, or at an end of it'),
    ('range', '0,,1', 'nothing between two commas'),
    ('range', 'log10(5,log10(200),0.1', 'a bracket is opened in it that is not closed'),
    ('range', '1,2,3)', 'a bracket is closed in it that was not opened'),
    ('one', '1,2', "until: one value, not ['1', '2']"),
    ('flag', 'maybe', 'flag: true or false, not maybe'),
    ('flag', 'true,false', 'flag: true or false'),
])
def test_what_a_form_does_not_take(form, typed, said):
    setting = Setting('until' if form == 'one' else 'flag' if form == 'flag' else 'range', 'what it is', form=form)
    with pytest.raises(RecipeError, match=re.escape(said)):
        setting.parse(typed)


def test_a_parameter_among_those_there_are():
    setting = Setting('umin', 'the minimum field', form='list', among=('0.10', '0.15', '12.0'))
    assert setting.parse('0.1,12') == {'umin': ['0.10', '12.0']}  # a number by the name it has among them
    with pytest.raises(RecipeError, match=re.escape('umin: 0.13 is not one of those there are: 0.10, 0.15, 12.0')):
        setting.parse('0.13')
    assert Setting('tau', 'a time scale', form='list', among=(0.1, 0.5)).parse('0.5') == {'tau': [0.5]}
    assert Setting('tau', 'a time scale', form='list', among=(0.1, 0.5)).parse('1e-1') == {'tau': [0.1]}


# ---- --set: what the parameters of each kind do

def test_what_the_parameters_of_each_kind_do():
    recipe = makelib.prepare('bc03', sets=['ebv=0,2,0.1', 'ages=0.1,0.5,0.9', 'flux_unattenu=false'])[0]
    assert [file for file, _ in recipe.spectra] == ['bc03/out_constant_SFH_wave_flux_at_%dMyr.txt' % age for age in (100, 500, 900)]
    assert [age for _, age in recipe.spectra] == [100.0, 500.0, 900.0] and recipe.table.endswith('age_and_mass_tot.txt') and not recipe.unattenuated
    assert recipe.ebv[:3] == [0.0, 0.1, 0.2] and len(recipe.ebv) == 21
    assert recipe.overrides == ['ebv=0,2,0.1', 'ages=0.1,0.5,0.9', 'flux_unattenu=false']
    recipe = makelib.prepare('bc03', preset='age200myr', sets=['ages=0.002,0.2', 'sfr=2'])[0]  # under 100 Myr the table has no row
    assert recipe.table is None and recipe.by_age and recipe.sfr == 2 and recipe.command == 'michi2 makelib bc03 --preset age200myr'
    recipe = makelib.prepare('fsps', sets=['tau=0.5,1.0', 'ages.every=3', 'ages.until=null', 'ages.last=false', 'scale=1e10'])[0]
    assert [tau for _, tau in recipe.spectra] == [0.5, 1.0] and (recipe.every, recipe.until, recipe.last, recipe.scale) == (3, None, False, 1e10)
    assert [file for file, _ in recipe.spectra] == ['fsps/csp/Z_EQ_1.0_Zsun_tau_varying/CSP_tau%s.out.spec' % tau for tau in ('0.5', '1.0')]
    recipe = makelib.prepare('fsps_ssp', sets=['ages.keep=0.01,0.1', 'ages.every=2'])[0]
    assert recipe.keep == [0.01, 0.1] and recipe.every == 2
    recipe = makelib.prepare('mullaney_agn', sets=['types=4,2', 'band=2,100', 'step=0.001'])[0]
    assert recipe.types == [4, 2] and recipe.band == [2.0, 100.0] and recipe.step == 0.001
    recipe = makelib.prepare('dl07_dust', sets=['umin=0.1,25', 'qpah=4.58,0.47', 'bands.lgLTIR=40,120'])[0]
    assert recipe.umin == ['0.10', '25.0'] and recipe.qpah == [4.58, 0.47] and recipe.codes == ['60', '00'] and recipe.dust_to_gas == [0.0104, 0.01]
    assert recipe.bands == [('lgLTIR', [40.0, 120.0])]
    recipe = makelib.prepare('dl14_dust', sets=['umin=0.100,50', 'qpah=0,0.10', 'alpha=1.8', 'dgr_column=false'])[0]
    assert recipe.umin == ['0.100', '50.00'] and recipe.qpah == [0.0, 0.1] and recipe.dust_to_gas == [0.01, 0.0108]
    assert recipe.alpha == 1.8 and not recipe.dgr_column and recipe.codes == ['000', '100']
    recipe = makelib.prepare('radio_powerlaw', sets=['wavelength=2,4,1', 'normalised_at=1e5'])[0]
    assert recipe.log_wave == [2.0, 3.0, 4.0] and recipe.normalised_at == 1e5
    recipe = makelib.prepare('mbb_dust', sets=['beta=1.8,2.0', 't_dust=20,40,20', 'wavelength=2,3,1', 'kappa_850=2.5', 'band=40,500'])[0]
    assert recipe.beta == [1.8, 2.0] and recipe.t_dust == [20.0, 40.0] and recipe.log_wave == [2.0, 3.0] and recipe.kappa_850 == 2.5 and recipe.band == [40.0, 500.0]
    recipe = makelib.prepare('fir_thick_dust', sets=['lambda_eff=[80, 100]', 'beta=1.8,2.0', 't_dust=1.0,1.5,0.5', 'lambda_0=850'])[0]
    assert recipe.lambda_eff == [80.0, 100.0] and recipe.beta == [1.8, 2.0] and recipe.log_t_dust == [1.0, 1.5] and recipe.lambda_0 == 850.0 and recipe.kappa_250 == 6.0
    recipe = makelib.prepare('fir_thick_dust', preset='lambda_eff_80_100_300um', sets=['lambda_eff=[80, 300]', 't_dust=[1.0, 1.3]'])[0]  # the values one by one, written as YAML
    assert recipe.lambda_eff == [80.0, 300.0] and recipe.log_t_dust == [1.0, 1.3]
    recipe = makelib.prepare('dl14_dust', sets=['bands.lgLFIR122=[40, 122]'])[0]  # a band the preset has not: any other key of the recipe, as YAML
    assert [name for name, _ in recipe.bands] == ['lgLTIR', 'lgLFIR', 'lgLFIR122'] and recipe.bands[2][1] == [40.0, 122.0]
    recipe = makelib.prepare('hfls3_sb', sets=['smooth=1'])[0]
    assert recipe.smooth == 1 and recipe.table == 'hfls3/sed_z101_U101_radio.Riechers.txt'
    recipe = makelib.prepare('siebenmorgen_agn', sets=['spectra=R0300_Vc015_Ac0045_Ad0030.th1,R1000_Vc777_Ac0450_Ad0000.th5', 'extrapolate=true', 'wavelength=-1,1,0.5',
                                              'floor=1e-95', 'slope=2', 'cut=0.1,10', 'band=1,100', 'step=0.01'])[0]
    assert recipe.spectra == [(300.0, 1.5, 0.45, 30.0, 1.0), (1000.0, 77.7, 4.5, 0.0, 5.0)] and recipe.extrapolate and recipe.log_wave == [-1.0, -0.5, 0.0, 0.5, 1.0]
    assert (recipe.floor, recipe.slope, recipe.cut, recipe.band, recipe.step) == (1e-95, 2.0, [0.1, 10.0], [1.0, 100.0], 0.01)
    recipe = makelib.prepare('siebenmorgen_agn', 'grid', sets=['grid.r=300,1000', 'grid.th=1', 'grid.ac=0'])[0]  # on the grid: the radius the slowest, the angle the fastest
    assert len(recipe.spectra) == 40 and recipe.spectra[0] == (300.0, 1.5, 0.0, 0.0, 1.0) and recipe.spectra[1] == (300.0, 1.5, 0.0, 30.0, 1.0) and recipe.spectra[5] == (300.0, 7.7, 0.0, 0.0, 1.0)  # the radius the slowest, the angle the fastest
    assert recipe.spectra[20] == (1000.0, 1.5, 0.0, 0.0, 1.0) and makelib.kind('siebenmorgen_agn').template_count(recipe) == '40 models: 40 templates'
    recipe = makelib.prepare('siebenmorgen_agn', sets=['grid.vc=1.5', 'grid=null'])[0]  # no grid: the models of the preset
    assert len(recipe.spectra) == 4 and 'grid' not in makelib.read(makelib.kind('siebenmorgen_agn').preset()[1])[0]
    recipe = makelib.prepare('radio_mm_fir_lines', sets=['lines=CO(1-0),CII(1-0)', 'linewidth=100,200', 'starburst=0,0.5', 'ir_color=0.8', 'velocity=1000',
                                             'resolution=20', 'redshift=2', 'l_ir=1e11'])[0]
    assert recipe.lines == ['CO(1-0)', 'CII(1-0)'] and recipe.lines_of()[0] == ['CO(1-0)', '[CII](1-0)']  # named as CrabPdBI names them
    assert recipe.linewidth == [100.0, 200.0] and recipe.starburst == [0.0, 0.5] and (recipe.ir_color, recipe.velocity, recipe.resolution, recipe.redshift, recipe.l_ir) == (0.8, 1000.0, 20.0, 2.0, 1e11)
    recipe = makelib.prepare('radio_mm_fir_lines', sets=['lines=all', 'range=100,1e4'])[0]
    assert recipe.all and recipe.range == [100.0, 1e4] and recipe.lines_of()[0] == ['CO(%d-%d)' % (n, n - 1) for n in range(1, 15)] + \
        ['[CII](1-0)', '[OI](3P0-3P1)', '[CI](1-0)', '[CI](2-1)', '[NII](1-0)', 'H2O(3_{1,2}-2_{2,1})']  # every line CrabPdBI has from 100 um to 1 cm, but the faint
    recipe = makelib.prepare('dl14_dust', preset='fir_40_122um', sets=['bands.lgLFIR122=40,100'])[0]
    assert recipe.bands == [('lgLTIR', [8.0, 1000.0]), ('lgLFIR', [40.0, 400.0]), ('lgLFIR122', [40.0, 100.0])] and recipe.name == 'lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122'
    recipe = makelib.prepare('lvg', sets=['grid.X_CICO=0.1,1.0,0.3', 'grid.log_T_kin=log10(5),log10(200),0.1', 'model.dvddr=8.0', 'redshift=0.05'])[0]
    assert [len(axis) for _, axis in recipe.axes] == [4, 41, 17] and recipe.redshift == 0.05
    assert dict(recipe.model)['dvddr'] == 8.0 and recipe.overrides == ['grid.X_CICO=0.1,1.0,0.3', 'grid.log_T_kin=log10(5),log10(200),0.1', 'model.dvddr=8.0', 'redshift=0.05']
    # any other key of a recipe is set as YAML, as before
    recipe = makelib.prepare('bc03', sets=['ebv.last=2', 'name=t'])[0]
    assert recipe.ebv[-1] == 2.0 and recipe.name == 't'
    recipe = makelib.prepare('lvg', sets=['grid.log_n_H2.first=3', 'run.processes=2'])[0]
    assert recipe.axes[1][1][0] == 3.0 and recipe.run['processes'] == 2


@pytest.mark.parametrize('kind, sets, said', [
    ('fsps', ['tau=0.55'], 'tau: 0.55 is not one of those there are: 0.1, 0.2'),
    ('fsps', ['tau=0.5,0.5'], 'tau: 0.5, 0.5: a time scale twice'),
    ('fsps', ['ages.every=2,3'], 'ages.every: one value'),
    ('bc03', ['ages=0.1,0.1'], 'ages: 0.1, 0.1: an age twice'),
    ('bc03', ['ages=5'], 'ages: 5 is not one of those there are'),
    ('bc03', ['flux_unattenu=maybe'], 'flux_unattenu: true or false, not maybe'),
    ('bc03', ['nope=1'], "bc03 has no parameter 'nope': ebv, ages, flux_unattenu, sfr"),
    ('bc03', ['sfr=1,2'], 'sfr: one value'),
    ('bc03', ['ebv=2,1,0.1'], 'ebv: from 2 to 1 by 0.1 is not a line of numbers'),
    ('mullaney_agn', ['types=5'], 'types: 5 is not one of those there are: 2, 3, 4'),
    ('mullaney_agn', ['band=1,2,3'], 'band: the two wavelengths of Lbol in um'),
    ('dl07_dust', ['umin=0.13'], 'umin: 0.13 is not one of those there are: 0.10, 0.15'),
    ('dl14_dust', ['alpha=x'], 'alpha: a number, not'),
    ('radio_powerlaw', ['slopes=0,1,0'], 'slopes: from 0 to 1 by 0 is not a line of numbers'),
    ('mbb_dust', ['band=8'], 'band: the two wavelengths of L_dust in um, not [8]'),
    ('mbb_dust', ['kappa_850=0'], 'kappa_850: a number above 0'),
    ('mbb_dust', ['t_dust=0,10,2'], 't_dust: temperatures above 0, not 0 K'),
    ('mbb_dust', ['nope=1'], "mbb_dust has no parameter 'nope': beta, t_dust, wavelength, kappa_850, band"),
    ('fir_thick_dust', ['t_dust=2,1,0.1'], 't_dust: from 2 to 1 by 0.1 is not a line of numbers'),
    ('fir_thick_dust', ['band=500,8'], 'band: from a shorter wavelength to a longer one, not [500.0, 8.0]'),
    ('hfls3_sb', ['smooth=12'], 'smooth: the width of the running mean in points, an odd number, not 12'),
    ('siebenmorgen_agn', ['grid.r=350'], 'grid.r: 350 is not one of those there are: 300, 514, 772, 1000, 1545'),
    ('siebenmorgen_agn', ['grid.r=300,300'], 'grid.r: a value twice, 300, 300'),
    ('siebenmorgen_agn', ['spectra=nowhere'], "spectra: a model is named as its file is -- R0300_Vc015_Ac0045_Ad0030.th1 --; not 'nowhere'"),
    ('siebenmorgen_agn', ['spectra=R0300_Vc016_Ac0045_Ad0030.th1'], 'spectra: in R0300_Vc016_Ac0045_Ad0030.th1 the volume filling factor of the clouds is not one of those there are -- 1.5, 7.7, 38.5, 77.7'),
    ('siebenmorgen_agn', ['spectra=5'], 'spectra: a model is named as its file is'),
    ('siebenmorgen_agn', ['extrapolate=maybe'], 'extrapolate: true or false, not maybe'),
    ('siebenmorgen_agn', ['cut=0.1'], 'cut: the two wavelengths in um within which the first model is kept, or nothing; not [0.1]'),
    ('siebenmorgen_agn', ['cut=10,0.1'], 'cut: from a shorter wavelength to a longer one, not [10.0, 0.1]'),
    ('siebenmorgen_agn', ['band=1'], 'band: the two wavelengths of Lbol in um, not [1]'),
    ('siebenmorgen_agn', ['grid=[1, 2]'], 'grid: a mapping, not [1, 2]'),
    ('radio_mm_fir_lines', ['lines=CS'], "CrabPdBI has no answer for 'CS': Error! calc_radio_line_frequencies() could not understand line_name"),
    ('radio_mm_fir_lines', ['lines=CO(15-14)'], "CrabPdBI has no answer for 'CO(15-14)': list index out of range"),
    ('radio_mm_fir_lines', ['lines=co'], "lines: 'co' names more than one line; name one, CO(1-0)"),
    ('radio_mm_fir_lines', ['lines=7'], "lines: the names of the lines as CrabPdBI names them, CO(1-0) or [CII](1-0), in a list; or 'all'; not [7]"),
    ('radio_mm_fir_lines', ['lines=CO(1-0),co(1-0)'], 'CrabPdBI has no answer for'),
    ('radio_mm_fir_lines', ['lines=all', 'range=1e4,100'], 'range: from a shorter wavelength to a longer one, not [10000.0, 100.0]'),
    ('radio_mm_fir_lines', ['linewidth=0'], 'linewidth: widths above 0, not 0 km/s'),
    ('dl14_dust', ['bands.lgLFIR122=40,122'], "bands.lgLFIR122: a list, not '40,122'"),
    ('lvg', ['grid.X_CICO=0.1,1,'], 'nothing between two commas of it, or at an end of it'),
    ('lvg', ['model.dvddr=log10(1'], 'a bracket is opened in it that is not closed'),
    ('lvg', ['nope=1'], "lvg has no parameter 'nope': grid.X_CICO, grid.log_n_H2"),
    ('lvg', ['dvddr=1'], "lvg has no parameter 'dvddr': grid.X_CICO"),
])
def test_what_a_parameter_does_not_take(kind, sets, said):
    with pytest.raises(ValueError, match=re.escape(said)):
        makelib.prepare(kind, sets=sets)


def test_a_spectrum_by_its_age_next_to_a_table(tmp_path):
    """A spectrum may say its age next to a table: the row of that age is its row -- what `--set ages=` uses."""
    for name in ('models/BC03/at_100Myr.txt', 'models/BC03/at_300Myr.txt'):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(bc03_spectrum())
    (tmp_path / 'models/BC03/table.txt').write_text('# age mass sfr gas\n   1.000000e+08 8.2e+07 1.0 1.8e+07\n   3.000000e+08 2.3e+08 1.0 7.3e+07\n')
    given = dict(kind='sed.bc03', name='by_age', formats=['ascii'], metallicity=0.019, table='BC03/table.txt', ebv=[0.0, 0.5],
                 spectra=[{'file': 'BC03/at_300Myr.txt', 'age_myr': 300}, {'file': 'BC03/at_100Myr.txt', 'age_myr': 100}])
    library = makelib.make(makelib.of(given, 'x', tmp_path)[0], tmp_path / 'out', models=tmp_path / 'models')['libraries'][0][1]
    assert library.npar == 6 and library.par_name == ['Metal', 'Age', 'Mass', 'SFR', 'Mgas', 'EBV']
    # two values of E(B-V), the slowest: a template is (E(B-V), spectrum)
    assert library.params[:, 1].tolist() == [0.3, 0.1, 0.3, 0.1] and library.params[:, 2].tolist() == [2.3e+08, 8.2e+07] * 2
    assert library.params[:, 4].tolist() == [7.3e+07, 1.8e+07] * 2
    recipe = makelib.of(dict(given, spectra=list(reversed(given['spectra']))), 'x', tmp_path)[0]
    library = makelib.make(recipe, tmp_path / 'out2', models=tmp_path / 'models')['libraries'][0][1]  # in any order
    assert library.params[:, 1].tolist() == [0.1, 0.3, 0.1, 0.3]
    with pytest.raises(RecipeError, match='table: 2 rows of 4 numbers, where there are 3 spectra'):  # no age said: a row a spectrum
        makelib.make(makelib.of(dict(given, spectra=['BC03/at_100Myr.txt'] * 3), 'x', tmp_path)[0], tmp_path / 'no', models=tmp_path / 'models')
    with pytest.raises(RecipeError, match='table: 0 rows are of age 2 Myr, where spectrum 1 wants one'):
        makelib.make(makelib.of(dict(given, spectra=[{'file': 'BC03/at_100Myr.txt', 'age_myr': 100}, {'file': 'BC03/at_100Myr.txt', 'age_myr': 2}]), 'x', tmp_path)[0],
                  tmp_path / 'no', models=tmp_path / 'models')
    with pytest.raises(RecipeError, match='spectra: next to a table, all say their age_myr'):  # half say their age
        makelib.of(dict(given, spectra=[{'file': 'BC03/at_100Myr.txt', 'age_myr': 100}, 'BC03/at_100Myr.txt']), 'x', tmp_path)
    assert data_rows(tmp_path / 'out' / 'by_age.SED')  # and what the table gives is in the library that was made


# ---- the command line

def test_the_kinds_on_the_command_line(tmp_path, capsys, monkeypatch):
    monkeypatch.setenv('COLUMNS', '200')  # the help is not wrapped in the middle of a name
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'out'), '--formats', 'ascii', '--set', 'slopes=0.7,0.8,0.1', '--name', 'two']) == 0
    library = lib.read_library(str(tmp_path / 'out' / 'two.SED'))
    assert library.params[:, 0].tolist() == [0.7, 0.8]
    assert library.header_lines[1].endswith('`michi2 makelib radio_powerlaw`, recipe two (power laws of the radio continuum)')
    assert 'SET = slopes=0.7,0.8,0.1' in library.header_lines
    assert main(['makelib', 'radio_powerlaw', '--out', str(tmp_path / 'no'), '--name', 'a/b']) == 1
    assert 'michi2: --name: the name of the library -- letters, digits, _, - and . -- not' in capsys.readouterr().err
    assert main(['makelib', 'bc03', '--preset', 'nowhere', '--out', str(tmp_path / 'no')]) == 1
    with pytest.raises(SystemExit) as stopped:  # one or the other
        main(['makelib', 'bc03', '--preset', 'multiage', '--recipe', 'x.yaml', '--out', str(tmp_path / 'no')])
    assert stopped.value.code == 2
    assert main(['makelib', 'bc03', '--set', 'ebv', '--out', str(tmp_path / 'no')]) == 1
    assert 'a key, =, and a value are needed' in capsys.readouterr().err
    with pytest.raises(SystemExit) as stopped:
        main(['makelib', '--help'])
    shown = capsys.readouterr().out
    assert stopped.value.code == 0 and all(kind in shown for kind in KINDS), shown
    with pytest.raises(SystemExit) as stopped:
        main(['makelib', 'bc03', '--help'])
    assert stopped.value.code == 0 and 'multiage, age200myr, age400myr' in capsys.readouterr().out


def test_what_the_command_line_reads_before_it_parses():
    """The kinds are subcommands of makelib alone: reading what they are is not done for any other command."""
    assert _command_of(['makelib', 'bc03']) == 'makelib' and _command_of(['makelib']) == 'makelib'
    assert _command_of(['--core', '/x', 'makelib', 'lvg']) == 'makelib' and _command_of(['--core=/x', '--quiet', 'makelib']) == 'makelib'
    assert _command_of(['sed', 'fit', 'makelib']) == 'sed' and _command_of(['lvg', 'fit']) == 'lvg' and _command_of(['--version']) is None


# ---- the wizard

def wizard(answers):
    """The wizard given `answers`, a line each; what it printed and what it gives back."""
    left, printed = list(answers), []
    return run(log=printed.append, read=lambda prompt: left.pop(0) if left else None), '\n'.join(printed)


def test_the_wizard_with_everything_as_it_comes():
    """The answers: the kind, its preset, Enter on the parameters, the name, the directory, the formats, nothing to save, and not to make it."""
    code, printed = wizard(['radio_powerlaw', '', '', '', '', '', '', 'n'])
    assert code == 0 and '11  radio_powerlaw  [nothing]' in printed and re.search(r'\n  slopes += 0,1,0\.2\n', printed)
    assert '8  mbb_dust        [nothing]' in printed and '13  hfls3_sb        [hfls3: NOT there]' in printed
    assert 'The library: 6 slopes: 6 templates.' in printed
    assert '  michi2 makelib radio_powerlaw --out makelib_output --formats ascii,fits' in printed and 'Nothing is made now.' in printed


def test_the_wizard_on_a_kind_that_computes(tmp_path):
    """mbb_dust has one preset and reads nothing: two parameters changed on the keyboard, then the library made."""
    out = tmp_path / 'out'
    code, printed = wizard(['mbb_dust', 'beta 1.8,2.0,0.2', 't_dust 20,40,20', '?', '', 'mine', str(out), 'ascii,fits', '', 'y'])
    assert code == 0, printed
    assert re.search(r'\n  wavelength += log10\(3\.0\),6\.01,0\.01\n', printed) and '  kappa_850        = 1.5' in printed and '  band             = 8,1000' in printed
    assert 'beta = 1.8,2,0.2; 2 slopes by 46 temperatures: 92 templates.' in printed and 't_dust = 20,40,20; 2 slopes by 2 temperatures: 4 templates.' in printed
    assert 'The library: 2 slopes by 2 temperatures: 4 templates, with beta=1.8,2.0,0.2 and t_dust=20,40,20.' in printed
    assert '  michi2 makelib mbb_dust --set beta=1.8,2.0,0.2 --set t_dust=20,40,20 --name mine --out %s --formats ascii,fits' % out in printed
    library = lib.read_library(str(out / 'mine.fits'))
    assert (library.ntpl, library.nchan) == (4, 554) and library.params[:, 0].tolist() == [1.8, 2.0] * 2 and library.params[:, 1].tolist() == [20.0, 20.0, 40.0, 40.0]
    code, printed = wizard(['9', 'lambda_eff_80_100_300um', 'lambda_eff=[80, 300]', '', 'thick', str(out), 'ascii', '', 'n'])
    assert code == 0, printed
    assert 'Its presets: default (the default), lambda_eff_100um, lambda_eff_80_100_120um, lambda_eff_80_100_300um.' in printed
    assert 'lambda_eff = 80,300; 2 lambda_eff by 3 slopes by 15 temperatures: 90 templates.' in printed
    assert "  michi2 makelib fir_thick_dust --preset lambda_eff_80_100_300um --set 'lambda_eff=[80, 300]' --name thick --out %s --formats ascii" % out in printed  # as shlex joins it


def test_the_wizard_quits_or_runs_out_of_answers():
    for answers in ([], ['q'], ['nowhere', 'bc03', '2', ''], ['radio_powerlaw', '', ''], ['radio_powerlaw', '', '', '']):
        code, printed = wizard(answers)
        assert code == 1 and 'Nothing is made' in printed, answers
    assert '`nowhere` is not one of them.' in wizard(['nowhere', 'q'])[1]
    code, printed = wizard(['2', '', '', '', '', '', '', 'n'])  # by its number
    assert code == 0 and 'michi2 makelib bc03 --out makelib_output' in printed
    code, printed = wizard(['radio_powerlaw', '', '', 'a/b', '', '', '', 'n'])
    assert code == 1 and 'michi2: --name: the name of the library' in printed
    code, printed = wizard(['radio_powerlaw', '', '', '', '', 'pdf', '', 'n'])
    assert code == 1 and 'the formats are ascii, fits, fits.gz, hdf5' in printed
    code, printed = wizard(['lvg', '', '', 'tiny', '', 'ascii', '', 'n'])
    assert code == 0 and '6273 runs of RADEX -- about' in printed and 'michi2 makelib lvg --name tiny --out makelib_output --formats ascii' in printed


def test_the_wizard_changes_a_parameter_saves_a_recipe_and_makes_the_library(tmp_path, third_party_data):
    if third_party_data is None or not (third_party_data / 'bc03').is_dir():
        pytest.skip('the BC03 spectra are not in the third-party data (`michi2 makelib setup`)')
    out, saved = tmp_path / 'out', tmp_path / 'saved.yaml'
    code, printed = wizard(['bc03', '1', 'ebv 0,0.4,0.2', 'ebv', 'ages 0.1,0.3', 'slopes 1', 'ebv 1,0,0.1', 'flux_unattenu=maybe', '?', '',
                            'mine', str(out), 'ascii', str(saved), ''])
    assert code == 0, printed
    assert 'ebv = 0,0.4,0.2; 10 spectra at 3 values of E(B-V): 30 templates.' in printed
    assert 'ages = 0.1,0.3; 2 spectra at 3 values of E(B-V): 6 templates.' in printed
    assert 'E(B-V), the attenuation of Calzetti et al. (2000): the values of it on the grid -- now: 0,0.4,0.2' in printed
    assert "There is no parameter 'slopes' here: ebv, ages, flux_unattenu, sfr." in printed
    assert 'Not changed: ebv: from 1 to 0 by 0.1 is not a line of numbers.' in printed and 'Not changed: flux_unattenu: true or false, not maybe.' in printed
    assert len(re.findall(r'\n  ebv += 0,0\.4,0\.2\n', printed)) == 1 and re.search(r'\n  ages += 0\.1,0\.3\n', printed)  # shown again on `?`
    assert 'The library: 2 spectra at 3 values of E(B-V): 6 templates, with ebv=0,0.4,0.2 and ages=0.1,0.3.' in printed
    assert '  michi2 makelib bc03 --set ebv=0,0.4,0.2 --set ages=0.1,0.3 --name mine --out %s --formats ascii' % out in printed
    assert (out / 'mine.SED').is_file() and 'mine: 6 templates of 2023 wavelengths, 7 parameters' in printed
    kept = saved.read_text()
    assert kept.startswith('# BC03 (Padova 1994, BaSeL spectra, a Chabrier IMF)') and 'kind: sed.bc03' in kept and 'name: mine' in kept
    assert 'age_myr: 300.0' in kept and 'age_myr: 100.0' in kept and 'file: bc03/out_constant_SFH_wave_flux_at_300Myr.txt' in kept and '# Changed on the preset: ebv=0,0.4,0.2 and ages=0.1,0.3' in kept
    # the saved recipe makes the same library, and the preset left alone is not touched by it
    assert main(['makelib', 'bc03', '--recipe', str(saved), '--out', str(tmp_path / 'again'), '--formats', 'ascii']) == 0
    assert data_rows(out / 'mine.SED') == data_rows(tmp_path / 'again' / 'mine.SED')
    library = lib.read_library(str(out / 'mine.SED'))
    assert library.params[::2, 5].tolist() == library.params[1::2, 5].tolist() == [0.0, 0.2, 0.4]  # E(B-V) varies fastest
    assert library.params[::2, 1].tolist() == [0.1] * 3 and library.params[1::2, 1].tolist() == [0.3] * 3 and library.npar == 7  # the rows of the table; the flux unattenuated kept


def test_the_wizard_is_what_makelib_alone_runs(monkeypatch, capsys):
    monkeypatch.setattr('sys.stdin', io.StringIO('q\n'))
    assert main(['makelib']) == 1 and 'What library to make?' in capsys.readouterr().out
    monkeypatch.setattr('sys.stdin', io.StringIO('radio_powerlaw\n\n\n\n\n\n\nn\n'))
    assert main(['makelib']) == 0 and 'michi2 makelib radio_powerlaw --out makelib_output --formats ascii,fits' in capsys.readouterr().out


def test_every_preset_can_be_made_whole_with_an_index(tmp_path, capsys, monkeypatch):
    """`michi2 makelib all`: every preset into <out>/<kind>/<preset>/, in FITS unless said else, and an index of the libraries."""
    import hashlib
    # the power laws compute their templates: the others need the third-party data, minutes of RADEX, or both
    only = [found for found in makelib.presets() if found[0] == 'radio_powerlaw']
    monkeypatch.setattr(makelib, 'presets', lambda: only)
    assert main(['makelib', 'all', '--out', str(tmp_path / 'ready'), '--formats', 'fits,hdf5']) == 0
    rows = [line.split('\t') for line in (tmp_path / 'ready' / 'index.tsv').read_text().split('\n') if line]
    assert rows[0] == ['kind', 'preset', 'file', 'templates', 'channels', 'parameters', 'bytes', 'sha256', 'command']
    assert [row[:2] for row in rows[1:]] == [['radio_powerlaw', 'single'], ['radio_powerlaw', 'varied_slope']]
    for row in rows[1:]:
        file = tmp_path / 'ready' / row[2]
        assert row[2].endswith('.fits') and file.is_file() and file.with_suffix('.h5').is_file() and int(row[6]) > 0
        assert int(row[6]) == file.stat().st_size and row[7] == hashlib.sha256(file.read_bytes()).hexdigest()
        assert row[8] == 'michi2 makelib radio_powerlaw --preset %s --formats fits,hdf5' % row[1]
    assert '2 libraries in 2 presets' in capsys.readouterr().out
    found = makelib.every(tmp_path / 'again')
    assert [(kind, preset) for kind, preset, *_ in found] == [('radio_powerlaw', 'single'), ('radio_powerlaw', 'varied_slope')]  # a preset a row, in the order of the command line
    assert all(file == tmp_path / 'again' / kind / preset / (name + '.fits') and file.is_file() for kind, preset, name, _, file in found)
