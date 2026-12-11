"""The Python package (milestone M4): a fit of a spectral energy distribution from one end to the other.

- the photometry is prepared as the SED fitting script of michi2 v05 prepared it: the file the
  package writes is the `fit_5.in` of the Arp220 run, byte for byte;
- on the table of that run, the tables the package writes are the tables the old plotting
  script wrote, byte for byte;
- the same photometry fitted by the new core with one command: every solution of v05 is there
  with its chi2, and the exhaustive fit finds what the sampling of v05 missed;
- every physical quantity of a SED fit is checked against a formula of its own (S2).
"""

import math
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.table import Table

import legacy_commands as L
import table_utils
from michi2 import cli, config
from michi2.adapters import sed
from michi2.core import read_json
from michi2.fit import run_fit

FROZEN = L.BASELINE / 'sed_arp220'
OLD_TABLES = sorted(path.name for path in (FROZEN / 'plot_mac').glob('*.txt'))
DL = 78.74464137491238  # the luminosity distance of the redshift of Arp220, with the cosmology of the toolkit
Z = 0.018126

needs_libraries = pytest.mark.skipif(not L.sed_libs_available(), reason='the libraries of the Arp220 run are not in this checkout')
needs_the_fit = pytest.mark.skipif(not (FROZEN / ('fit_5.%s.out' % L.platform_key())).exists(),
                                   reason='no frozen michi2_v05 output for this platform; run tests/baseline/make_baseline.py sed')


def a_configuration(directory, **more):
    """The configuration of the Arp220 run as `michi2 init --sed` writes it, with `more` over it, written to `directory`/michi2.yaml and validated."""
    path = Path(directory) / 'michi2.yaml'
    assert cli.main(['init', '--sed', '-o', str(path), '--force']) == 0
    given, _ = cli._read(path)
    given.update(more)
    with open(path, 'w') as stream:
        yaml.safe_dump(given, stream, sort_keys=False)
    return config.load(path, 'sed')


def read_yaml(path):
    with open(path) as stream:
        return yaml.safe_load(stream)


@pytest.fixture
def sed_dir(tmp_path):
    """A scratch directory with the photometry, the prepared input and the libraries of the Arp220 run."""
    if not L.sed_libs_available():
        pytest.skip('the libraries of the Arp220 run are not in this checkout')
    L.prepare_sed_dir(tmp_path)
    shutil.copy(L.SED_INPUTS / 'datatable_photometry.txt', tmp_path / 'datatable_photometry.txt')
    return tmp_path


def the_fit_of_v05(directory, redshift=True):
    """The frozen table of the run of v05 and its .info, as `fit_5.out` in `directory` (the .info without its redshift when `redshift` is false)."""
    out = FROZEN / ('fit_5.%s.out' % L.platform_key())
    if not out.exists():
        pytest.skip('no frozen michi2_v05 output for this platform; run tests/baseline/make_baseline.py sed')
    shutil.copy(out, Path(directory) / L.SED_FIT_OUT)
    info = [line for line in Path(str(out) + '.info').read_text().splitlines(keepends=True) if redshift or not line.startswith('REDSHIFT')]
    (Path(directory) / (L.SED_FIT_OUT + '.info')).write_text(''.join(info))


# ---------------------------------------------------------------------------
# The photometry, prepared
# ---------------------------------------------------------------------------
def test_the_photometry_is_prepared_as_the_old_script_prepared_it(sed_dir):
    """datatable_photometry.txt, with the rules of the SED fitting script of michi2 v05: its fit_5.in, the same bytes."""
    rules = a_configuration(sed_dir)['sed']['prepare']
    notes = []
    table = sed.prepare_photometry(sed.read_photometry(sed_dir / 'datatable_photometry.txt'), rules, notes)
    sed.write_photometry(table, sed_dir / 'mine.in')
    assert (sed_dir / 'mine.in').read_bytes() == (L.SED_INPUTS / 'fit_5.in').read_bytes()
    assert len(table) == 88
    said = ' '.join(notes)  # what was done: 15 groups of points of one wavelength averaged, the error of 72 points floored
    assert said.count('averaged') == 15 and '72 points of a signal-to-noise over 10 given the error flux / 10' in said
    assert 'left out' not in said and 'upper limit' not in said  # no weak point in this table
    assert table.colnames == ['wave_um', 'flux_mJy', 'fluxerr_mJy', 'phot_band', 'ref_bibcode']


def the_rules():
    """The rules of `sed.prepare` as they are by default."""
    return config.validate({'observation': {'file': 'x'}, 'components': [{'library': 'x'}], 'sed': {'prepare': True}}, 'sed')['sed']['prepare']


def a_table(rows):
    return Table(rows=[list(row) for row in rows], names=('wave_um', 'flux_mJy', 'fluxerr_mJy', 'phot_band'), dtype=(float, float, float, str))


THE_ROWS = (
    (0.5, 1.0, 1.0, 'UV'),         # optical, 1 sigma: left out
    (1.0, 10.0, 5.0, 'O2'),        # optical, 2 sigma: left out
    (1.5, 12.0, 4.0, 'O3'),        # optical, 3 sigma: kept
    (100.0, 1.5, 1.0, 'IRa'),      # infrared, 1.5 sigma: the flux + 1 error
    (200.0, 0.5, 1.0, 'IRb'),      # infrared, 0.5 sigma: the flux + 2 errors
    (300.0, 5.0, 1.0, 'IRc'),      # infrared, 5 sigma: kept
    (500.0, 100.0, 0.0, 'FIR'),    # no error: a third of the flux
    (700.0, 4.0, 0.5, 'A'),        # two points of one wavelength
    (700.0, 6.0, 1.5, 'B'),
    (1000.0, 1.0, 1.0, 'MMa'),     # millimeter, 1 sigma: the flux + 1 error
    (2000.0, 3.0, 1.0, 'MMb'),     # millimeter, 3 sigma: kept
    (20000.0, 100.0, 1.0, 'RAD'),  # radio, 100 sigma: the error floored at a tenth
    (3000.0, 5.0, 1e11, 'BAD'),    # an error that says the point is not to be fitted
    (-2.0, 1.0, 0.5, 'NEG'),       # a wavelength that is not one
)


def test_the_rules_of_the_preparation():
    """Each rule of `sed.prepare`, on a table made for it."""
    notes = []
    out = sed.prepare_photometry(a_table(THE_ROWS), the_rules(), notes)
    rows = {str(band): (wave, flux, error) for wave, flux, error, band in zip(out['wave_um'], out['flux_mJy'], out['fluxerr_mJy'], out['phot_band'])}
    # sorted by the wavelength; the weak optical points and the invalid rows are gone
    assert [row[0] for row in rows.values()] == [1.5, 100.0, 200.0, 300.0, 500.0, 700.0, 1000.0, 2000.0, 20000.0]
    assert 'UV' not in rows and 'O2' not in rows and 'BAD' not in rows and 'NEG' not in rows
    assert rows['O3'] == (1.5, 12.0, 4.0)
    assert rows['IRa'] == (100.0, 2.5, 1.0) and rows['IRb'] == (200.0, 2.5, 1.0) and rows['IRc'] == (300.0, 5.0, 1.0)
    assert rows['MMa'] == (1000.0, 2.0, 1.0) and rows['MMb'] == (2000.0, 3.0, 1.0)
    assert rows['FIR'] == (500.0, 100.0, 100.0 / 3.0)
    assert rows['RAD'] == (20000.0, 100.0, 10.0)
    # the two points of one wavelength: the mean with the inverse-variance weights, in the first of their rows
    weights = (1.0 / 0.5 ** 2, 1.0 / 1.5 ** 2)
    mean = (4.0 * weights[0] + 6.0 * weights[1]) / sum(weights)
    assert rows['A'] == pytest.approx((700.0, mean, math.sqrt(1.0 / sum(weights)))) and 'B' not in rows
    # what was done is told
    said = ' '.join(notes)
    for word in ('2 points under 3 sigma left out in the optical', '1 upper limit fitted as the flux + 1 error in the infrared',
                 '1 upper limit fitted as the flux + 2 errors in the infrared', '1 upper limit fitted as the flux + 1 error in the millimeter',
                 '2 points at 700 um averaged', '1 point with no error', '1 point of a signal-to-noise over 10'):
        assert word in said, word


def test_the_rules_can_be_changed():
    """Rules of one's own: nothing dropped in the optical, the duplicates kept, no floor on the signal-to-noise, a limit at 3 sigma in the millimeter."""
    rules = dict(the_rules(), optical={'snr': 0.0, 'low': 'keep'}, average_duplicates=False, max_snr=False,
                 millimeter={'snr': 3.0, 'low': 'drop'})
    out = sed.prepare_photometry(a_table(THE_ROWS), config.validate({'observation': {'file': 'x'}, 'components': [{'library': 'x'}], 'sed': {'prepare': rules}},
                                                                'sed')['sed']['prepare'], [])
    assert list(out['wave_um']) == [0.5, 1.0, 1.5, 100.0, 200.0, 300.0, 500.0, 700.0, 700.0, 2000.0, 20000.0]
    assert list(out['flux_mJy'][7:9]) == [4.0, 6.0]  # not averaged
    assert out['fluxerr_mJy'][10] == 1.0  # no floor on the signal-to-noise
    assert out['fluxerr_mJy'][6] == 100.0 / 3.0  # a point with no error always gets a third of its flux
    assert out['flux_mJy'][3:5].tolist() == [2.5, 2.5]  # the infrared upper limits as by default
    assert len(out) == 11  # less the two invalid rows and the point of the millimeter under 3 sigma
    with pytest.raises(config.ConfigError):
        config.validate({'observation': {'file': 'x'}, 'components': [{'library': 'x'}], 'sed': {'prepare': {'max_snr': 0.5}}}, 'sed')


def test_the_file_of_the_photometry_is_read_and_written_as_v05_did(tmp_path):
    """A table with a comment and texts: written with one header line that starts with '#', read back the same."""
    table = a_table(THE_ROWS[:3])
    sed.write_photometry(table, tmp_path / 'obs.txt')
    text = (tmp_path / 'obs.txt').read_text()
    assert text.startswith('#') and len(text.splitlines()) == 4  # one line of names, three of data
    back = sed.read_photometry(tmp_path / 'obs.txt')
    assert back.colnames == table.colnames and list(back['wave_um']) == list(table['wave_um']) and str(back['phot_band'][0]) == 'UV'
    assert list(back['flux_mJy']) == list(table['flux_mJy'])
    (tmp_path / 'bad.txt').write_text('wave flux\n1 2\n')
    with pytest.raises(ValueError, match='at least three columns'):
        sed.read_photometry(tmp_path / 'bad.txt')


# ---------------------------------------------------------------------------
# The tables of michi2 v05
# ---------------------------------------------------------------------------
@needs_libraries
@needs_the_fit
def test_the_old_tables_of_a_fit_of_v05_are_those_of_the_old_script(sed_dir):
    """The 36 tables of the Arp220 run, from its fit table: the same bytes as the frozen tables the old plotting script wrote."""
    the_fit_of_v05(sed_dir)
    assert cli.main(['sed', 'postprocess', str(sed_dir / L.SED_FIT_OUT), '--out', str(sed_dir / 'elsewhere')]) == 0
    tables = sed_dir / 'elsewhere' / 'tables'
    written = sorted(path.name for path in tables.glob('best-fit_param_*.txt')) + sorted(path.name for path in tables.glob('chi-square_table_*.txt'))
    assert written == OLD_TABLES
    for name in OLD_TABLES:
        assert (tables / name).read_bytes() == (FROZEN / 'plot_mac' / name).read_bytes(), name
    table_utils.assert_tables_equal(tables, FROZEN / 'plot_mac')
    for name in ('parameters', 'templates', 'samples', 'channels'):
        assert (tables / (name + '.txt')).is_file() and (tables / (name + '.fits')).is_file(), name
    for name in ('sed', 'chisq'):
        assert (sed_dir / 'elsewhere' / 'plots' / (name + '.pdf')).stat().st_size > 1000
    assert not (sed_dir / 'elsewhere' / 'plots' / 'corner.pdf').exists()  # 601 solutions drawn at random: the posterior is on a few


@needs_libraries
@needs_the_fit
def test_postprocess_with_a_configuration(sed_dir):
    """A configuration names the components, and a distance takes the place of the one the redshift gives."""
    the_fit_of_v05(sed_dir)
    a_configuration(sed_dir, **{'observation': {'file': 'fit_5.in', 'redshift': Z, 'distance_mpc': 2 * DL}})
    assert cli.main(['sed', 'postprocess', str(sed_dir / L.SED_FIT_OUT), '--config', str(sed_dir / 'michi2.yaml'), '--out', str(sed_dir / 'twice'),
                     '--no-plots']) == 0
    twice = table_utils.numeric_rows(sed_dir / 'twice' / 'tables' / 'best-fit_param_LIR_total.txt')
    had = table_utils.numeric_rows(FROZEN / 'plot_mac' / 'best-fit_param_LIR_total.txt')
    assert twice[0][1] - had[0][1] == pytest.approx(2.0 * math.log10(2.0), abs=1e-6)  # twice as far: the luminosity four times
    resolved = read_yaml(sed_dir / 'twice' / 'run.resolved.yaml')
    assert [component['name'] for component in resolved['components']] == ['stellar', 'agn', 'warm_dust', 'cold_dust', 'radio']
    assert resolved['observation']['distance_mpc'] == 2 * DL


@needs_libraries
@needs_the_fit
def test_postprocess_without_a_redshift(sed_dir):
    """The .info names no redshift and no distance is given: the luminosities are not computed, and it is said."""
    the_fit_of_v05(sed_dir, redshift=False)
    assert cli.main(['sed', 'postprocess', str(sed_dir / L.SED_FIT_OUT), '--out', str(sed_dir / 'noz'), '--no-plots']) == 0
    resolved = read_yaml(sed_dir / 'noz' / 'run.resolved.yaml')
    assert any('No redshift and no distance' in note for note in resolved['provenance']['notes'])
    assert not (sed_dir / 'noz' / 'tables' / 'best-fit_param_LIR_total.txt').exists()
    # what needs no distance is there, as the old script made it with the redshift
    assert (sed_dir / 'noz' / 'tables' / 'best-fit_param_AGN_TYPE.txt').read_bytes() == (FROZEN / 'plot_mac' / 'best-fit_param_AGN_TYPE.txt').read_bytes()
    assert (sed_dir / 'noz' / 'tables' / 'best-fit_param_Age.txt').read_bytes() == (FROZEN / 'plot_mac' / 'best-fit_param_Age.txt').read_bytes()
    # and the redshift is an option
    assert cli.main(['sed', 'postprocess', str(sed_dir / L.SED_FIT_OUT), '--out', str(sed_dir / 'withz'), '--redshift', str(Z)]) == 0
    assert (sed_dir / 'withz' / 'tables' / 'best-fit_param_LIR_total.txt').read_bytes() == (FROZEN / 'plot_mac' / 'best-fit_param_LIR_total.txt').read_bytes()


# ---------------------------------------------------------------------------
# What the libraries are
# ---------------------------------------------------------------------------
@needs_libraries
def test_what_the_libraries_are(sed_dir):
    components = sed.components_of(a_configuration(sed_dir), sed_dir)
    assert [(component.kind, component.role) for component in components] == [
        ('stellar', None), ('agn', None), ('dust', 'warm'), ('dust', 'cold'), ('radio', None)]
    # what the configuration says goes
    told = a_configuration(sed_dir, **{'constraints': [], 'components': [{'name': 'a', 'library': L.SED_LIBS[0], 'kind': 'other'},
                                                                           {'name': 'b', 'library': L.SED_LIBS[2], 'role': 'cold'}]})
    assert [(component.kind, component.role) for component in sed.components_of(told, sed_dir)[:2]] == [('other', None), ('dust', 'cold')]


@needs_libraries
def test_filter_curves(sed_dir, tmp_path):
    """`sed.filters: auto`: a row a point, with the curve of the band where the package has one that runs over the wavelength."""
    full = a_configuration(sed_dir, **{'sed': {'prepare': True, 'filters': 'auto'}})
    notes = []
    table = sed.prepare_photometry(sed.read_photometry(sed_dir / 'datatable_photometry.txt'), full['sed']['prepare'])
    path = tmp_path / 'filters.list'
    assert sed.filter_list(table, path, full, sed_dir, sed.components_of(full, sed_dir), notes) == str(path)
    rows = [line.split() for line in path.read_text().splitlines() if not line.startswith('#')]
    assert len(rows) == len(table) == 88
    used = [str(band) for (wave, curve), band in zip(rows, table['phot_band']) if curve != 'none']
    assert used == ['IRAC_I1', 'IRAC_I2', 'IRAC_I3', 'IRAC_I4', 'MIPS_M1', 'PACS_70', 'PACS_160',
                    'SPIRE_250', 'SPIRE_250', 'SPIRE_350', 'SPIRE_350', 'SPIRE_500', 'SPIRE_500']  # the SPIRE bands twice: two references
    assert all(Path(curve).is_file() and float(wave) > 0 for wave, curve in rows if curve != 'none')
    assert any('13 of 88 points fitted through the filter curve' in note for note in notes)
    absent = [note for note in notes if note.startswith('No curve file found for the band')]
    assert len(absent) == 1 and 'wise_w4' in absent[0] and 'sdss_g' in absent[0]  # known bands whose curve is not in this filters/
    assert sed.filter_list(table, tmp_path / 'none.list', a_configuration(sed_dir), sed_dir, [], notes) is None  # the default: none
    # a file of one's own is added: the 100 um point through the PACS 100 curve
    mine = tmp_path / 'mine.yaml'
    mine.write_text('iras_100: Herschel/PACS_100.dat\n')
    full = a_configuration(sed_dir, **{'sed': {'prepare': True, 'filters': str(mine)}})
    sed.filter_list(table, tmp_path / 'mine.list', full, sed_dir, sed.components_of(full, sed_dir), notes)
    rows = [line.split() for line in (tmp_path / 'mine.list').read_text().splitlines() if not line.startswith('#')]
    assert [str(band) for (wave, curve), band in zip(rows, table['phot_band']) if curve != 'none'] == used[:6] + ['IRAS_100'] + used[6:]


def test_the_spline_is_the_natural_cubic_spline():
    scipy = pytest.importorskip('scipy.interpolate')
    rng = np.random.default_rng(1)
    x = np.sort(rng.uniform(0.0, 10.0, 25))
    y = rng.normal(size=25)
    at = np.linspace(-1.0, 11.0, 301)
    inside = (at >= x[0]) & (at <= x[-1])
    np.testing.assert_allclose(sed.natural_spline(x, y, at)[inside], scipy.CubicSpline(x, y, bc_type='natural')(at[inside]), atol=1e-12)
    assert np.all(sed.natural_spline(x, y, at)[~inside] == 0.0)  # 0 off the curve, as the core has it: no extrapolation
    with pytest.raises(ValueError):
        sed.natural_spline([0.0, 1.0, 1.0], [0.0, 1.0, 2.0], [0.5])
    assert sed.read_curve(Path(__file__).with_name('not-a-curve.dat')) is None


# ---------------------------------------------------------------------------
# The physical quantities, each against a formula of its own
# ---------------------------------------------------------------------------
def test_stellar_mass():
    """Mstar = a / (Lsun 1e26 / (4 pi dL^2 9.52140e48)) * Mass / (1 + z): the coefficient of a stellar library is in solar
    luminosities per Hz, the template for a population of `Mass` solar masses. The constant with astropy's units."""
    from astropy import units as u
    a, mass = 1.01804e17, 0.566239  # the best solution of the table of v05, as it prints them
    flux = (1.0 * u.Lsun / u.Hz / (4.0 * np.pi * (DL * u.Mpc) ** 2)).to(u.mJy).value
    assert sed.flux_of_a_solar_luminosity(DL) == pytest.approx(flux, rel=0.003)  # v05 has Lsun = 3.839e33 erg/s, the IAU 3.828e33
    assert (1.0 * u.Mpc ** 2).to(u.cm ** 2).value == pytest.approx(sed.MPC2_CM2, rel=1e-5)
    assert (1.0 * u.mJy).to(u.erg / u.s / u.Hz / u.cm ** 2).value == pytest.approx(1e-26, rel=1e-5)
    assert sed.stellar_mass(a, mass, DL, Z) == pytest.approx(a * mass / sed.flux_of_a_solar_luminosity(DL) / (1.0 + Z), rel=1e-12)
    assert np.log10(sed.stellar_mass(a, mass, DL, Z)) == pytest.approx(11.03909767, rel=1e-7)  # the frozen table of v05
    assert sed.stellar_mass(a, mass, 2.0 * DL, Z) == pytest.approx(4.0 * sed.stellar_mass(a, mass, DL, Z), rel=1e-12)
    assert sed.stellar_mass(a, mass, DL, 0.0) == pytest.approx(sed.stellar_mass(a, mass, DL, Z) * (1.0 + Z), rel=1e-12)


@needs_libraries
def test_dust_mass_and_ir_luminosity_by_integrating_a_template(sed_dir):
    """Mdust = a dL^2 / (1 + z), and LIR = a 10^lgLTIR 4 pi dL^2 / (1 + z). On its own, from the template: 10^lgLTIR is the template
    integrated over frequency, for a solar mass of dust at a Mpc^2, in Lsun and without the 4 pi (so the library is made); the
    luminosity is 4 pi dL^2 times the flux integrated -- here 4 pi a integral dL^2, the units turned by astropy --; and the
    coefficient is the mass of dust over dL^2."""
    from astropy import constants as const
    from astropy import units as u
    library = sed_dir / L.SED_LIBS[3]
    x, y, parameters = sed.read_template(library, sed.peek_library(library), 22)
    lg = float(parameters[0, 2])
    frequency = (const.c / (x * u.um)).to(u.GHz).value
    order = np.argsort(frequency)
    integral = np.trapezoid(y[order], frequency[order])  # mJy GHz, of a solar mass of dust at a Mpc^2
    one = (1.0 * u.mJy * u.GHz * u.Mpc ** 2).to(u.Lsun).value  # v05 has Lsun = 3.839e33 erg/s, the IAU 3.828e33: 0.3 per cent
    assert integral * one == pytest.approx(10 ** lg, rel=0.01)  # lgLTIR, to the grid the library was integrated on
    a = 120722.19666293818  # the cold dust of the best solution of the exhaustive fit
    luminosity = 4.0 * math.pi * a * integral * one * DL ** 2  # Lsun, at z = 0
    assert sed.ir_luminosity(a, lg, DL, Z) * (1.0 + Z) == pytest.approx(luminosity, rel=0.01)
    assert sed.ir_luminosity(a, lg, DL, Z) == pytest.approx(a * 10 ** lg * 4.0 * math.pi * DL ** 2 / (1.0 + Z), rel=1e-12)
    assert np.log10(sed.ir_luminosity(a, lg, DL, Z)) == pytest.approx(11.74, abs=0.01)  # Arp220: log L_IR of the cold dust
    # the mass of dust: the library is in mJy per solar mass of dust and Mpc^2, less the (1 + z) of its header
    assert sed.dust_mass(a, DL, Z) == pytest.approx(a * DL ** 2 / (1.0 + Z), rel=1e-12)
    assert np.log10(sed.dust_mass(a, DL, Z)) == pytest.approx(8.86643, abs=2e-5)  # and 8.871 for the warm and the cold dust together


def test_agn_luminosity():
    """LAGN = a Lbol 4 pi dL^2 / (1 + z): the AGN library is normalised to the Lbol of its template."""
    assert sed.agn_luminosity(1.0, 1.0, DL, 0.0) == pytest.approx(4.0 * math.pi * DL ** 2, rel=1e-12)
    a = 11.619551345957758  # the AGN of the best solution of the exhaustive fit: a type 3, of the Lbol 5627.326
    assert sed.agn_luminosity(a, 5627.326, DL, Z) == pytest.approx(5.0043e9, rel=1e-4)  # its own Lbol
    assert sed.agn_luminosity(a, sed.LBOL_OF_TYPE2, DL, Z) == pytest.approx(4.5655e9, rel=1e-4)  # what v05 computes: 9 per cent less
    assert sed.agn_luminosity(2.0, 3.0, DL, 1.0) == pytest.approx(0.5 * 6.0 * sed.agn_luminosity(1.0, 1.0, DL, 0.0), rel=1e-12)
    assert sed.LBOL_OF_TYPE2 == pytest.approx(5133.913101)


def test_pdr_fraction_and_mean_radiation():
    """fPDR = Mdust_warm / (Mdust_warm + Mdust_cold); Umean = (1 - fPDR) Umin_cold + fPDR Umin_warm ln(Umax / Umin_warm) / (1 - Umin_warm / Umax)."""
    warm, cold = 1.138e7, 8.73e8
    assert sed.pdr_fraction(warm, cold) == pytest.approx(warm / (warm + cold), rel=1e-12)
    assert sed.pdr_fraction(0.0, cold) == 0.0 and np.isnan(sed.pdr_fraction(0.0, 0.0))
    for umin_warm, umin_cold, umax in ((4.0, 4.0, 1e7), (5.0, 0.5, 1e6), (25.0, 1.5, 1e7)):
        for f in (0.0, 0.01286, 0.3, 1.0):
            on_its_own = (1.0 - f) * umin_cold + f * umin_warm * math.log(umax / umin_warm) / (1.0 - umin_warm / umax)
            assert float(sed.mean_radiation(f, umin_warm, umin_cold, umax)) == pytest.approx(on_its_own, rel=1e-12)
    assert sed.mean_radiation(0.0, 4.0, 2.0) == 2.0
    assert float(sed.mean_radiation(1.0, 4.0, 2.0, 4.0 * (1.0 + 1e-9))) == pytest.approx(4.0, rel=1e-8)  # a field from Umin to hardly more
    assert float(sed.mean_radiation(0.01286, 4.0, 4.0, 1e7)) == pytest.approx(4.7063, rel=1e-4)  # the best solution of the table of v05


@needs_libraries
def test_the_two_definitions_of_the_agn_luminosity(sed_dir):
    """v05 took the Lbol of the type 2 of the Mullaney library for every type; `template` takes that of the solution's own template."""
    def fitted(how):
        full = a_configuration(sed_dir, **{'run': {'output_dir': 'run_' + how}, 'sed': {'agn_luminosity': how},
                                           'constraints': ['stellar_INDEX EQ 8', 'warm_dust_INDEX EQ 22', 'agn_INDEX EQ 0'],
                                           'outputs': {'old_tables': False, 'plots': False}, 'solver': {'type': 'enumerate'}})
        return run_fit(full, base=str(sed_dir), log=lambda *a: None).fit
    v05, own = fitted('v05'), fitted('template')
    assert v05.solutions.parameter[v05.best, 1, 0] == 1.0  # the type 1, of the Lbol 4519.702: the constraint leaves only it
    lbol = v05.solutions.parameter[v05.best, 1, 1]
    assert lbol == pytest.approx(4519.702)
    assert own.quantity('LAGN').raw[own.best] / v05.quantity('LAGN').raw[v05.best] == pytest.approx(lbol / sed.LBOL_OF_TYPE2, rel=1e-12)


# ---------------------------------------------------------------------------
# A fit by the new core, in one command
# ---------------------------------------------------------------------------
@needs_libraries
def test_sed_fit_one_command(sed_dir):
    """The Arp220 photometry, from its table. The file the core reads is the fit_5.in of v05; every solution of v05 is there with its
    chi2 where the fit of v05 did not stop short (it did where a coefficient stood at 0: M1); and the exhaustive fit finds what the
    sampling of v05 missed."""
    full = a_configuration(sed_dir, **{'run': {'output_dir': 'run'}, 'outputs': {'old_tables': False}})
    outcome = run_fit(full, base=str(sed_dir), log=lambda *a: None)
    fit, solutions = outcome.fit, outcome.fit.solutions
    # the constraints by the names of the components, as michi2-run-SED-fitting-v5 writes them for the core
    assert fit.context.constraints == list(L.SED_CONSTRAINTS)
    # the observation as v05 prepared it, each point at its wavelength
    given = read_json(outcome.directory / 'run.json')['observation']
    assert list(given) == ['file', 'redshift'] and given['redshift'] == Z
    assert Path(given['file']).read_text() == (L.SED_INPUTS / 'fit_5.in').read_text()
    # every combination, and the best of them
    assert solutions.complete and len(solutions) == 60 * 3 * 396 * 6
    assert list(solutions.index[fit.best]) == [8, 2, 22, 22, 2] and fit.best_chi2 == pytest.approx(587.4494541190669, rel=1e-9)
    # the model made here is the core's, and the residuals make the chi2
    assert not any('differ' in note for note in fit.context.notes)
    columns = {column[0]: np.asarray(column[1], dtype=float) for column in fit.channels if column[2] != 'str'}
    assert len(columns['observed']) == 88 and np.sum(columns['residual'] ** 2) == pytest.approx(fit.best_chi2, rel=1e-9)
    assert [column[0] for column in fit.channels][:6] == ['wave_um', 'observed', 'error', 'band', 'model_stellar', 'model_agn']
    # the quantities at the best solution, by their functions
    k = fit.best
    np.testing.assert_allclose(fit.quantity('Mstar').values[k], np.log10(sed.stellar_mass(solutions.coefficient[k, 0], solutions.parameter[k, 0, 2], DL, Z)), rtol=1e-12)
    np.testing.assert_allclose(fit.quantity('LIR_cold').values, np.log10(sed.ir_luminosity(solutions.coefficient[:, 3], solutions.parameter[:, 3, 2], DL, Z)), rtol=1e-12)
    np.testing.assert_allclose(fit.quantity('LIR_total').raw, fit.quantity('LIR_warm').raw + fit.quantity('LIR_cold').raw, rtol=1e-12)
    np.testing.assert_allclose(fit.quantity('Mdust_total').values, np.log10(sed.dust_mass(solutions.coefficient[:, 2], DL, Z) + sed.dust_mass(solutions.coefficient[:, 3], DL, Z)), rtol=1e-12)
    np.testing.assert_allclose(fit.quantity('fPDR_total').raw, sed.pdr_fraction(fit.quantity('Mdust_warm').raw, fit.quantity('Mdust_cold').raw), rtol=1e-12)
    np.testing.assert_allclose(fit.quantity('Umean_total').values, sed.mean_radiation(fit.quantity('fPDR_total').raw, fit.quantity('Umin_warm').values,
                                                                                     fit.quantity('Umin_cold').values, 1e7), rtol=1e-12)
    assert fit.quantity('AGN_TYPE').values[k] == 3.0 and fit.quantity('LAGN').values[k] == pytest.approx(np.log10(4.5655e9), rel=1e-4)
    assert fit.quantity('LFIR_warm').legacy is None and fit.quantity('LIR_warm').legacy == {'delta_chisq': sed.SED_DELTA}
    assert fit.quantity('SFR') is not None and fit.quantity('POWER_INDEX') is not None  # every other parameter of a template
    # what the run left
    names_of = sorted(path.name for paths in outcome.files['tables'].values() for path in paths)
    for name in ('parameters.txt', 'parameters.fits', 'templates.txt', 'samples.fits', 'channels.txt', 'minima.txt'):
        assert name in names_of, name
    assert not outcome.files['old_tables'] and 'samples.txt' not in names_of  # 427680 rows: not in ASCII
    assert [path.name for path in outcome.files['plots']] == ['sed.pdf', 'chisq.pdf']
    assert 'core_sha256:' in (outcome.directory / 'run.resolved.yaml').read_text()


@needs_libraries
@needs_the_fit
def test_the_solutions_of_v05_are_fitted_with_their_chi2(sed_dir):
    """The 601 solutions of the table of v05: the same chi2 and coefficients where its fit did not stop short, a lower chi2 where it
    did (a coefficient at 0); and none of them near the best, which the exhaustive fit finds."""
    the_fit_of_v05(sed_dir)
    full = a_configuration(sed_dir, **{'run': {'output_dir': 'run'}, 'outputs': {'old_tables': False, 'plots': False}})
    solutions = run_fit(full, base=str(sed_dir), log=lambda *a: None).fit.solutions
    indices, coefficients, chi2 = table_utils.fit_out_rows(sed_dir / L.SED_FIT_OUT)
    coefficients, chi2 = np.array(coefficients), np.array(chi2)
    nchan = [sed.peek_library(sed_dir / library).nchan for library in L.SED_LIBS]
    rows = [tuple(index // nchan[j] for j, index in enumerate(row)) for row in indices]  # i<k> of v05: the first row of the template
    at = {tuple(int(v) for v in row): n for n, row in enumerate(solutions.index)}
    assert all(row in at for row in rows)
    got = np.array([at[row] for row in rows])
    stopped = (coefficients[:, :4] <= 0.0).any(axis=1)  # v05 stopped with a coefficient at 0
    assert 0.8 * len(stopped) < stopped.sum() < len(stopped)
    np.testing.assert_allclose(solutions.chi2[got[~stopped]], chi2[~stopped], rtol=5e-5)  # v05 prints six digits
    for j in range(5):
        np.testing.assert_allclose(solutions.coefficient[got[~stopped], j], coefficients[~stopped, j], rtol=5e-5)
    assert np.all(solutions.chi2[got] <= chi2 * (1.0 + 1e-4))
    assert np.mean(chi2[stopped] - solutions.chi2[got[stopped]] > 1e-5 * chi2[stopped]) > 0.95
    assert chi2.min() > solutions.chi2.min() + sed.SED_DELTA  # the sampling of v05 did not come near the best
    assert np.count_nonzero(solutions.chi2 <= solutions.chi2.min() + sed.SED_DELTA) == 4


@needs_libraries
def test_sed_fit_through_filter_curves(sed_dir):
    """`sed.filters: auto`: the points of the bands the package has curves for are fitted through them, and the model made here is
    the core's there too."""
    rules = the_rules()
    full = a_configuration(sed_dir, **{'run': {'output_dir': 'run'}, 'outputs': {'old_tables': False, 'plots': False},
                                       'sed': {'filters': 'auto', 'prepare': rules}, 'solver': {'type': 'enumerate'},
                                       'constraints': L.SED_CONSTRAINTS + ('stellar_INDEX EQ 8', 'warm_dust_INDEX EQ 22')})
    outcome = run_fit(full, base=str(sed_dir), log=lambda *a: None)
    fit = outcome.fit
    given = read_json(outcome.directory / 'run.json')['observation']
    assert given['filters'] == str(outcome.directory / 'input' / 'filters.list')
    assert sum(1 for line in Path(given['filters']).read_text().splitlines()[1:] if not line.endswith('none')) == 13
    assert any('13 of 88 points fitted through the filter curve' in note for note in fit.context.notes)
    assert not any('differ' in note for note in fit.context.notes)
    assert fit.best_chi2 < 587.0 and np.sum(np.asarray(fit.channels[-1][1]) ** 2) == pytest.approx(fit.best_chi2, rel=1e-9)
    plain = a_configuration(sed_dir, **{'run': {'output_dir': 'plain'}, 'outputs': {'old_tables': False, 'plots': False}, 'solver': {'type': 'enumerate'},
                                       'constraints': L.SED_CONSTRAINTS + ('stellar_INDEX EQ 8', 'warm_dust_INDEX EQ 22')})
    outcome = run_fit(plain, base=str(sed_dir), log=lambda *a: None)
    assert outcome.fit.best_chi2 == pytest.approx(587.4494541190669, rel=1e-9)
    assert 'filters' not in read_json(outcome.directory / 'run.json')['observation']


@needs_libraries
def test_sed_fit_marginal(sed_dir):
    """The coefficients integrated out, with the prior from the profile's best coefficients: a fit of few combinations, so that it is quick."""
    extra = ('stellar_INDEX EQ 8', 'warm_dust_INDEX EQ 22')
    full = a_configuration(sed_dir, **{'run': {'output_dir': 'run'}, 'coefficients': {'mode': 'marginal'}, 'constraints': L.SED_CONSTRAINTS + extra,
                                       'outputs': {'old_tables': False, 'plots': False}, 'solver': {'type': 'enumerate'}})
    outcome = run_fit(full, base=str(sed_dir), log=lambda *a: None)
    assert outcome.run.marginal and (outcome.directory / 'profile' / 'core' / 'bestfit.json').is_file()
    profile = read_json(outcome.directory / 'profile' / 'core' / 'bestfit.json')
    given = read_json(outcome.directory / 'run.json')['coefficients']
    assert given['prior_max'] == [pytest.approx(10.0 * profile['components'][k]['coefficient']) for k in range(4)] + [1.0]  # the radio: tied
    assert outcome.fit.log_z is not None and outcome.fit.log_z < -250
    assert (outcome.directory / 'tables' / 'parameters.txt').is_file()


@needs_libraries
def test_the_command_line_fits(sed_dir, capsys):
    path = sed_dir / 'michi2.yaml'
    a_configuration(sed_dir)
    more = L.SED_CONSTRAINTS + ('stellar_INDEX EQ 8', 'warm_dust_INDEX EQ 22')
    assert cli.main(['sed', 'fit', str(path), '--out', str(sed_dir / 'cli'), '--set', 'outputs.old_tables=false', '--set', 'outputs.plots=false',
                     '--set', 'constraints=[%s]' % ', '.join('"%s"' % c for c in more)]) == 0
    out = capsys.readouterr().out
    assert 'chi2 = 587.449' in out and 'Mstar' in out and 'LIR_total' in out and 'Umean_total' in out
    assert (sed_dir / 'cli' / 'tables' / 'parameters.txt').is_file()
    # what is wrong is told
    assert cli.main(['sed', 'fit', str(path), '--set', 'observation.redshift=null', '--out', str(sed_dir / 'noz')]) == 1
    assert 'needs observation.redshift' in capsys.readouterr().err
    assert cli.main(['sed', 'postprocess', str(sed_dir / 'fit_5.in')]) == 1  # not a table of a fit
