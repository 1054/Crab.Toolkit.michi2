"""CrabPdBI in the package (`michi2.pdbi`): the functions the kinds of library that make lines call -- the frequencies
of the lines, the lines in a range, and the flux and the luminosities of a line turned into one another -- on numbers
worked out by hand where there is a formula, and on what the calibrations of the author gave when the module was
brought in (2026-12-12): those are pinned, that nothing moves, not checked against the papers.

Three things are as the author wrote them, and are said in the report of the step rather than changed: the flux of
CO(2-1) and CO(3-2) is interpolated between the fluxes of CO(1-0) and CO(4-3), lines of other frequencies, so it is
not L' turned into a flux at its own frequency; the regular expressions pass `re.IGNORECASE` where `re.sub` takes
`count` (a DeprecationWarning on Python 3.13, and no flag); and what cannot be read leaves the program with the
code 0."""

import inspect

import numpy
import pytest
from astropy.cosmology import FlatLambdaCDM

from michi2 import pdbi

pytestmark = pytest.mark.filterwarnings('ignore::DeprecationWarning:michi2.pdbi')  # re.sub(…, re.IGNORECASE): see the page above

CO = [115.2712018, 230.538, 345.7959899, 461.0407682, 576.2679305, 691.4730763, 806.651806, 921.7997, 1036.912393, 1151.985452,
      1267.014486, 1381.995105, 1496.922909, 1611.793518]
# (the flux in Jy km/s, L' in K km/s pc^2) for L_IR = 1e12 Lsun at z = 2, a starburstiness of 0.5 and an IR colour of 0.6
PINNED = {
    'CO(1-0)': (0.05901912223389826, 1.225329101545092e10), 'CO(2-1)': (0.2042596436, 1.030918386e10), 'CO(3-2)': (0.3495001651, 8365076712.0),
    'CO(4-3)': (0.4947406865, 6420969560.0), 'CO(10-9)': (0.1542584605, 320668756.5),
    '[CII](1-0)': (4.580871881, 3498623247.0), '[CI](1-0)': (0.1798096912, 2047863308.0), '[CI](2-1)': (0.1902870142, 801395079.2),
    '[NII](1-0)': (0.1388501772, 179419453.2), '[OI](3P1-3P2)': (1.632148161, 2e8), '[OI](3P0-3P1)': (0.3076747959, 2e8),
    '[OIII](1-0)': (0.7486950435, 179406792.9), '[OIII](2-1)': (2.177178803, 179406792.9),
    'HCN(1-0)': (2.847577529, 1e12), 'H2O(3_{1,2}-2_{2,1})': (0.05152142844, 106889585.5),
}


def test_the_module_is_crabpdbi_whole():
    """Every function of CrabPdBI is here, and the page of the module names it."""
    functions = [name for name, value in vars(pdbi).items() if inspect.isfunction(value) and value.__module__ == pdbi.__name__]
    assert len(functions) == 31 and functions[0] == 'calc_radio_line_frequencies' and functions[-1] == 'calc_radio_line_flux_from_IR_luminosity'
    assert all(name in pdbi.__doc__ for name in functions) and pdbi.__doc__.count('(*)') == 10  # the nine the kinds of library call, and the sentence that says so


def test_the_frequencies_of_the_lines():
    assert pdbi.calc_radio_line_frequencies('CO(1-0)', set_output_line_names=True) == (115.2712018, 'CO(1-0)')
    assert pdbi.calc_radio_line_frequencies(['CO(2-1)', 'CO(10-9)'], set_output_line_names=True) == ([230.538, 1151.985452], ['CO(2-1)', 'CO(10-9)'])
    frequencies, names = pdbi.calc_radio_line_frequencies('co', set_output_line_names=True)
    assert frequencies == CO and names == ['CO(%d-%d)' % (j + 1, j) for j in range(14)]
    frequencies, names = pdbi.calc_radio_line_frequencies('*', set_output_line_names=True)
    table = dict(zip(names, frequencies))
    assert len(table) == 28 and names[:2] == ['CO(1-0)', 'CO(2-1)'] and names[-3:] == ['HCN(4-3)', 'HCN(5-4)', 'H2O(3_{1,2}-2_{2,1})']
    assert table['[CII](1-0)'] == 1900.5369 and table['[CI](1-0)'] == 492.16065 and table['[CI](2-1)'] == 809.34197
    assert table['[NII](1-0)'] == 1461.13141 and table['[OIII](1-0)'] == 3393.0 and table['[OIII](2-1)'] == 5786.0
    assert table['[OI](3P1-3P2)'] == 2.99792458e5 / 63.183705  # 63 um: named by its levels, the lower one first
    assert table['HCN(1-0)'] == 88.6316023 and table['H2O(3_{1,2}-2_{2,1})'] == pdbi.calc_radio_line_frequencies('H2O(3_{1,2}-2_{2,1})')
    with pytest.raises(ValueError, match='could not understand line_name "CS"'):
        pdbi.calc_radio_line_frequencies('CS')


def test_the_lines_in_a_range_of_frequencies():
    # in the order of the table, not of frequency; the frequencies as observed, rest / (1 + z)
    assert pdbi.find_radio_lines_in_frequency_range([80, 120], 0.0) == ([115.2712018, 88.6316023], ['CO(1-0)', 'HCN(1-0)'])
    assert pdbi.find_radio_lines_in_frequency_range([80, 120], 0.0, include_faint_lines=False)[1] == ['CO(1-0)']  # HCN is a faint line here
    found = pdbi.find_radio_lines_in_frequency_range([200, 240], 2.0, include_faint_lines=False)
    assert found[1] == ['CO(6-5)'] and found[0][0] == pytest.approx(691.4730763 / 3)
    assert pdbi.find_radio_lines_in_frequency_range([[80, 120], [220, 240]], 0.0)[1] == ['CO(1-0)', 'HCN(1-0)', 'CO(2-1)']
    assert pdbi.find_radio_lines_in_frequency_range([80, 120], 0.0, set_output_line_names=False) == [115.2712018, 88.6316023]
    assert pdbi.find_radio_lines_in_frequency_range([100, 110], 0.0) == ([], [])
    with pytest.raises(SystemExit) as stopped:  # it says why and leaves the program, as it did in Crab.Toolkit.Python: the code is 0
        pdbi.find_radio_lines_in_frequency_range(100.0, 0.0)
    assert stopped.value.code in (None, 0)


def test_the_flux_of_a_line_and_its_luminosities():
    nu, z, flux = 115.2712018, 2.0, 0.05901912223389826
    dL = pdbi.cosmo.luminosity_distance(z).value
    assert dL == pytest.approx(FlatLambdaCDM(H0=70, Om0=0.27, Tcmb0=2.725).luminosity_distance(z).value)  # the flat universe of the module
    lprm = pdbi.convert_flux2lprm(flux, nu, z, dL)
    assert lprm == pytest.approx(flux * 3.25e7 * dL ** 2 / nu ** 2 / (1 + z), rel=1e-15) and pdbi.convert_lprm2flux(lprm, nu, z, dL) == pytest.approx(flux, rel=1e-12)
    lsun = pdbi.convert_flux2lsun(flux, nu, z, dL)
    assert lsun == pytest.approx(flux * 1.0339577e-3 * dL ** 2 * nu / (1 + z), rel=1e-15) and pdbi.convert_lsun2flux(lsun, nu, z, dL) == pytest.approx(flux, rel=1e-12)
    assert pdbi.convert_lprm2lsun(lprm, nu) == pytest.approx(lsun, rel=1e-6)  # one luminosity in two units: the two constants agree to a part in 3e7
    assert pdbi.convert_lsun2lprm(lsun, nu) == pytest.approx(lprm, rel=1e-6)
    assert pdbi.convert_lprm2lsun(1e9, nu) == pytest.approx(1e9 * 3.1814084e-11 * nu ** 3, rel=1e-15)
    assert pdbi.convert_flux2lprm(flux, nu, z) == pytest.approx(lprm, rel=1e-12)  # no distance given: that of the redshift
    assert pdbi.convert_lprm2flux(1e9, nu, 2.0, 100.0) == pytest.approx(1e9 / 3.25e7 / 100.0 ** 2 * nu ** 2 * 3, rel=1e-15)
    assert numpy.allclose(pdbi.convert_flux2lprm([1.0, 2.0], [nu, 230.538], z), [pdbi.convert_flux2lprm(1.0, nu, z), pdbi.convert_flux2lprm(2.0, 230.538, z)])


@pytest.mark.parametrize('line', sorted(PINNED))
def test_the_flux_of_a_line_from_the_infrared(line):
    flux, lprm = pdbi.calc_radio_line_flux_from_IR_luminosity(line, 1e12, 2.0, 0.5, 0.6, verbose=False, return_lprm=True)
    assert flux == pytest.approx(PINNED[line][0], rel=1e-9) and lprm == pytest.approx(PINNED[line][1], rel=1e-9)
    if line not in ('CO(2-1)', 'CO(3-2)'):  # for 1 < J < 4 the flux is interpolated, not L' turned into a flux: as the author wrote it
        assert flux == pytest.approx(pdbi.convert_lprm2flux(lprm, pdbi.calc_radio_line_frequencies(line), 2.0), rel=1e-12)  # L' at the distance of z = 2
    assert pdbi.calc_radio_line_flux_from_IR_luminosity(line, 1e12, 2.0, 0.5, 0.6, verbose=False) == pytest.approx(flux, rel=1e-12)


def test_what_it_says_and_what_it_does_with_what_it_cannot_read(capsys):
    flux = pdbi.calc_radio_line_flux_from_IR_luminosity('CO(1-0)', 1e12, 2.0, 0.5, 0.6, verbose=True)
    said = capsys.readouterr().out
    assert 'line_name         = "CO(1-0)"' in said and 'line_obsfreq      = 38.4237' in said and 'line_flux_density = 0.05901912    [Jy km s-1]' in said
    assert flux == pytest.approx(PINNED['CO(1-0)'][0], rel=1e-9)
    with pytest.raises(ValueError, match='could not understand line_name "nothing"'):
        pdbi.calc_radio_line_flux_from_IR_luminosity('nothing', 1e12, 2.0)
    with pytest.raises(SystemExit) as stopped:  # not a string: said, and the program is left with the code 0
        pdbi.calc_radio_line_flux_from_IR_luminosity(['CO(1-0)'], 1e12, 2.0)
    assert stopped.value.code in (None, 0) and 'requires the input line_name to be a string' in capsys.readouterr().out
