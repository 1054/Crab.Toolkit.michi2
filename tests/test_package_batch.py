"""Fitting many pixels (F5): a table of fluxes with a row a pixel, or cubes; every pixel a fit
with one configuration, in parallel; what the pixels came to as a table and as maps.
"""

import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import ascii as asciitable, fits
from astropy.table import Table

import legacy_commands as L
from michi2 import batch, cli, config, postprocess
from michi2.batch import fit_pixels, read_pixels
from michi2.core import CoreError
from michi2.fit import run_fit

needs_libraries = pytest.mark.skipif(not L.sed_libs_available(), reason='the libraries of the Arp220 run are not in this checkout')


def write_config(path, kind, **more):
    """The configuration `michi2 init` writes, with `more` over it, in `path`; validated. The tables as the tests read them -- IPAC --
    where `more` does not say else."""
    assert cli.main(['init', '--' + kind, '-o', str(path), '--force']) == 0
    given, _ = cli._read(path)
    given.update(more)
    given['outputs'] = dict({'tables': ['ascii', 'fits']}, **given['outputs'])
    with open(path, 'w') as stream:
        yaml.safe_dump(given, stream, sort_keys=False)
    return config.load(path, kind)


def a_lvg_batch(tmp_path, **batch):
    """The LVG demo as a table of five pixels: the demo itself, its fluxes times 0.5 and times 2 (their errors too), one with no
    error (not fitted), and one with a point missing."""
    L.prepare_lvg_dir(tmp_path)
    code, flux, error = np.loadtxt(tmp_path / 'lines.txt', usecols=(0, 1, 2), unpack=True)
    rows = []
    for k, scale in enumerate((1.0, 0.5, 2.0)):
        rows.append([k, 0] + [value for point in zip(flux * scale, error * scale) for value in point])
    rows.append([3, 0] + [value for point in zip(flux, error * 0.0) for value in point])
    missing = np.array(flux)
    missing[0] = np.nan
    rows.append([4, 0] + [value for point in zip(missing, error) for value in point])
    Table(rows=rows, names=['x', 'y'] + [name for k in range(4) for name in ('f%d' % k, 'e%d' % k)]).write(tmp_path / 'pixels.txt', format='ascii.basic')
    bands = [{'wave': float(c), 'flux': 'f%d' % k, 'error': 'e%d' % k} for k, c in enumerate(code)]
    return write_config(tmp_path / 'michi2.yaml', 'lvg', run={'output_dir': 'batch'}, outputs={'old_tables': False},
                        batch=dict({'file': 'pixels.txt', 'bands': bands, 'processes': 2, 'draws': 0}, **batch))


def fitted_alone(tmp_path, table, number):
    """The same pixel fitted as one observation, with the same configuration."""
    config_ = config.load(tmp_path / 'michi2.yaml', 'lvg')
    table.write(tmp_path / ('lines%d.txt' % number), format='ascii.no_header')
    config_['observation']['file'] = 'lines%d.txt' % number
    config_['run']['output_dir'] = 'alone%d' % number
    config_['outputs'] = dict(config_['outputs'], old_tables=False, plots=False, tables=['fits'])
    return run_fit(config_, base=str(tmp_path), log=lambda *a: None).fit


def test_a_batch_of_pixels_from_a_table(tmp_path):
    full = a_lvg_batch(tmp_path)
    assert cli.main(['batch', str(tmp_path / 'michi2.yaml'), '--out', str(tmp_path / 'batch')]) == 0
    table = Table.read(tmp_path / 'batch' / 'pixels.fits')
    # five pixels fitted, in the order of their coordinates; the one with no error left out
    assert list(zip(table['x'], table['y'])) == [(0, 0), (1, 0), (2, 0), (4, 0)]
    assert list(table['n_points']) == [4, 4, 4, 3]
    assert 'error' not in table.colnames
    # the first pixel is the demo: what its fit as one observation gives, chi2 for chi2
    alone = fitted_alone(tmp_path, read_pixels(full['batch'], str(tmp_path)).tables[0], 0)
    np.testing.assert_allclose(table['chi2'][0], alone.best_chi2, rtol=1e-9)
    for name in ('Tkin', 'nH2', 'N_H2', 'MH2', 'XCICO', 'Aeff'):
        quantity = alone.quantity(name)
        assert table[name][0] == pytest.approx(quantity.values[alone.best], rel=1e-9)
        low, high = postprocess.dchi2_interval(quantity.values, alone.solutions.chi2, 1.0)
        assert table[name + '_lo'][0] == pytest.approx(low, rel=1e-9) and table[name + '_hi'][0] == pytest.approx(high, rel=1e-9)
    assert table['log_evidence'][0] == pytest.approx(alone.log_z, rel=1e-9)
    # a pixel of the fluxes times 0.5 (the errors too): the same solution, the mass and the area less by 0.301 dex
    assert table['chi2'][1] == pytest.approx(table['chi2'][0], rel=1e-9) and table['Tkin'][1] == table['Tkin'][0]
    assert table['MH2'][1] == pytest.approx(table['MH2'][0] - np.log10(2.0), rel=1e-9) and table['MH2'][2] == pytest.approx(table['MH2'][0] + np.log10(2.0), rel=1e-9)
    assert table['Aeff'][2] == pytest.approx(table['Aeff'][0] + np.log10(2.0), rel=1e-9)  # and the area: the coefficient times s
    # a pixel with a point missing is another fit; a pixel of lines the library has not is told of, and the batch goes on
    assert table['n_points'][3] == 3 and table['chi2'][3] != pytest.approx(table['chi2'][0])
    assert table['MH2_p16'][0] <= table['MH2_p50'][0] <= table['MH2_p84'][0]
    # the maps: on the whole numbers of the table, NaN where a pixel was not fitted
    maps = fits.open(tmp_path / 'batch' / 'maps.fits')
    assert maps['CHI2'].data.shape == (1, 5) and np.isnan(maps['CHI2'].data[0, 3]) and maps['CHI2'].data[0, 2] == pytest.approx(table['chi2'][0])
    assert maps['CHI2'].header['NAXIS'] == 2 and 'BUNIT' in maps['CHI2'].header
    assert {hdu.name.lower() for hdu in maps} == {name.lower() for name in table.colnames} - {'x', 'y'}
    assert len(asciitable.read(tmp_path / 'batch' / 'pixels.txt')) == 4  # in ASCII too
    # nothing of the pixels' own runs is left, and the run says what became of the batch
    assert not list((tmp_path / 'batch' / 'pixels').iterdir())
    resolved = yaml.safe_load((tmp_path / 'batch' / 'run.resolved.yaml').read_text())
    assert any('4 pixels fitted' in note for note in resolved['provenance']['notes'])
    assert list(resolved['provenance']['files']) == [str(tmp_path / 'pixels.txt')]


def test_a_pixel_that_cannot_be_fitted_does_not_end_the_batch(tmp_path, monkeypatch):
    full = a_lvg_batch(tmp_path, processes=1, draws=300)
    pixels = read_pixels(full['batch'], str(tmp_path))
    assert len(pixels) == 5 and pixels.tables[3] is None  # no error above 0: not a pixel to fit
    # the core fails on one pixel: told of in its row, and the batch goes on
    real = batch.run_core

    def failing(args, cwd=None, timeout=None, core=None):
        if '/000004/' in str(args[-1]):
            raise CoreError('michi2-core failed (exit 1): a made-up failure')
        return real(args, cwd=cwd, timeout=timeout, core=core)
    monkeypatch.setattr(batch, 'run_core', failing)
    table, _, directory = fit_pixels(full, base=str(tmp_path), log=lambda *a: None, processes=1)
    assert len(table) == 4 and np.isnan(table['chi2'][3]) and table['error'][3].startswith('CoreError: michi2-core failed')
    assert [bool(value) for value in np.isfinite(table['chi2'])] == [True, True, True, False]
    assert not list((directory / 'pixels').iterdir())  # a pixel's directory goes, fitted or not
    # with draws kept, the best solution is the one of every solution, and the quantiles near theirs
    assert table['chi2'][0] == pytest.approx(52.37931225032459, rel=1e-9) and table['Tkin'][0] == pytest.approx(199.054, rel=1e-6)
    assert abs(table['MH2_p84'][0] - 1.4414) < 0.02
    assert any('3 pixels fitted and 1 not (CoreError)' in note for note in yaml.safe_load((directory / 'run.resolved.yaml').read_text())['provenance']['notes'])


@needs_libraries
def test_a_batch_of_pixels_from_cubes(tmp_path):
    """The Arp220 photometry in cubes (band, y, x): every pixel a fit of few combinations, two processes at a time."""
    if not L.sed_libs_available():
        pytest.skip('the libraries of the Arp220 run are not in this checkout')
    L.prepare_sed_dir(tmp_path)
    points = asciitable.read(tmp_path / 'fit_5.in')
    bands = len(points)
    flux = np.zeros((bands, 2, 3))
    error = np.zeros((bands, 2, 3))
    for k, scale in enumerate((1.0, 0.3, 2.0, 1.7, 1.0, 1.0)):
        iy, ix = divmod(k, 3)
        flux[:, iy, ix] = np.asarray(points[points.colnames[1]], dtype=float) * scale
        error[:, iy, ix] = np.asarray(points[points.colnames[2]], dtype=float) * scale
    flux[:, 0, 2] = np.nan  # the pixel (2, 0): nothing measured
    error[:, 1, 2] = 0.0  # the pixel (2, 1): no errors
    header = fits.Header({'CTYPE1': 'RA---TAN', 'CRVAL1': 150.0, 'CRPIX1': 1.0, 'CDELT1': -1e-4, 'CTYPE2': 'DEC--TAN', 'CRVAL2': 20.0,
                          'CTYPE3': 'WAVE', 'CRVAL3': 100.0, 'CD1_3': 0.0, 'OBJECT': 'a cube'})
    fits.PrimaryHDU(flux, header=header).writeto(tmp_path / 'flux.fits')
    fits.PrimaryHDU(error, header=header).writeto(tmp_path / 'error.fits')
    fits.PrimaryHDU(np.asarray(points[points.colnames[0]], dtype=float)).writeto(tmp_path / 'wave.fits')
    names = [str(name) for name in points[points.colnames[3]]]  # the bands of fit_5.in: by them the filter curves are found
    full = write_config(tmp_path / 'michi2.yaml', 'sed', run={'output_dir': 'batch'}, outputs={'old_tables': False},
                        batch={'flux': 'flux.fits', 'error': 'error.fits', 'wave': 'wave.fits', 'band': names, 'processes': 2, 'draws': 200},
                        constraints=list(L.SED_CONSTRAINTS) + ['stellar_INDEX EQ 8', 'cold_dust_INDEX EQ 22'])
    said = []
    table, pixels, directory = fit_pixels(full, base=str(tmp_path), log=said.append)
    assert len(pixels) == 6 and pixels.shape == (2, 3)
    assert list(zip(table['x'], table['y'])) == [(0, 0), (1, 0), (0, 1), (1, 1)] and 'error' not in table.colnames
    assert list(table['n_points']) == [88] * 4
    # the points of a pixel are those of fit_5.in, through the filter curves of their bands: the chi2 of the fit of one observation
    np.testing.assert_allclose(table['chi2'], [575.707994625] * 4, rtol=1e-9)
    assert any('13 of 88 points fitted through the filter curve' in line for line in said)
    assert table['AGN_TYPE'][0] == 1.0 and table['AGN_TYPE_p84'][0] == 3.0
    # the best solution has no AGN, and most of what the pixels kept has none either: log L_AGN is -inf in the table of the pixels --
    # the best, the 16 and the 50 per cent --, in ASCII and in FITS; NaN on the map
    assert table['LAGN'][0] == -np.inf and table['LAGN_p16'][0] == -np.inf and table['LAGN_p50'][0] == -np.inf
    assert Table.read(tmp_path / 'batch' / 'pixels.fits')['LAGN'][0] == -np.inf and asciitable.read(tmp_path / 'batch' / 'pixels.txt')['LAGN'][0] == -np.inf
    # the fluxes and the errors times s: the luminosities times s, the rest the same
    # (the rows are in the order (y, x): the pixels of the scales 1.0, 0.3, 1.7 and 1.0)
    for k, scale in ((1, 0.3), (2, 1.7)):
        assert table['LIR_total'][k] == pytest.approx(table['LIR_total'][0] + np.log10(scale), rel=1e-9)
        assert table['Mstar'][k] == pytest.approx(table['Mstar'][0] + np.log10(scale), rel=1e-9)
        assert table['Mdust_total'][k] == pytest.approx(table['Mdust_total'][0] + np.log10(scale), rel=1e-9)
    assert table['LIR_total'][3] == pytest.approx(table['LIR_total'][0], rel=1e-9)
    assert table['LIR_total_lo'][0] <= table['LIR_total'][0] <= table['LIR_total_hi'][0]
    assert table['LIR_total_p16'][0] <= table['LIR_total_p50'][0] <= table['LIR_total_p84'][0]
    # the maps: an image a column, on the cube, with the WCS of the sky and without the third axis; NaN where nothing was fitted
    maps = fits.open(directory / 'maps.fits')
    assert maps[0].name == 'N_POINTS' and len(maps) == len(table.colnames) - 2  # an image a column but the coordinates
    assert maps['CHI2'].data.shape == (2, 3) and np.isnan(maps['CHI2'].data[0, 2]) and np.isnan(maps['CHI2'].data[1, 2])
    assert maps['CHI2'].data[1, 0] == pytest.approx(table['chi2'][0])
    for keyword in ('CTYPE1', 'CRVAL1', 'CTYPE2', 'CRVAL2', 'OBJECT'):
        assert maps['CHI2'].header[keyword] == header[keyword]
    assert 'CTYPE3' not in maps['CHI2'].header and 'CD1_3' not in maps['CHI2'].header and maps['CHI2'].header['NAXIS'] == 2
    assert (tmp_path / 'batch' / 'pixels.txt').is_file()
    assert np.isnan(maps['LAGN'].data).all()  # no AGN in the best solution of any pixel
    assert any('4 pixels fitted and 0 not' in note for note in yaml.safe_load((directory / 'run.resolved.yaml').read_text())['provenance']['notes'])
    # without the names of the bands the points of the cubes have none: delta functions, and the chi2 of the fit at the tabulated wavelengths
    full['batch'].pop('band')
    said = []
    table, _, _ = fit_pixels(full, base=str(tmp_path), log=said.append, limit=1, directory=tmp_path / 'unnamed')
    assert table['chi2'][0] == pytest.approx(587.4494541190669, rel=1e-9)
    assert any('88 points that have no band' in line for line in said)
    with pytest.raises(ValueError, match='2 names of bands for the 88 bands'):
        read_pixels(dict(full['batch'], band=names[:2]), str(tmp_path))
    with pytest.raises(config.ConfigError, match='batch.band: a list'):
        config.validate(dict(full, batch=dict(full['batch'], band='wave.fits')), 'sed')


def test_what_a_batch_needs(tmp_path):
    """A batch is told by its table (with its bands) or by its cubes; what is not that is refused."""
    full = write_config(tmp_path / 'michi2.yaml', 'lvg', observation={'file': 'lines.txt', 'redshift': 0.0}, components=[{'library': 'x.lvg'}])
    with pytest.raises(ValueError, match='either a table'):
        fit_pixels(full, base=str(tmp_path), log=lambda *a: None)
    assert cli.main(['batch', str(tmp_path / 'none.yaml')]) == 1
    given = {'fit_type': 'lvg', 'observation': {'file': 'lines.txt'}, 'components': [{'library': 'x.lvg'}]}
    with pytest.raises(config.ConfigError, match='either a table'):
        config.validate(dict(given, batch={'flux': 'a.fits'}), 'lvg')
    with pytest.raises(config.ConfigError, match='either a table'):
        config.validate(dict(given, batch={'file': 'pixels.txt', 'bands': [{'wave': 1.0, 'flux': 'f', 'error': 'e'}], 'flux': 'a.fits'}), 'lvg')
    Table(rows=[[0, 0]], names=('x', 'y')).write(tmp_path / 'pixels.txt', format='ascii.basic')
    table = config.validate(dict(given, batch={'file': 'pixels.txt', 'bands': [{'wave': 1.0, 'flux': 'f0', 'error': 'e0'}]}), 'lvg')['batch']
    with pytest.raises(ValueError, match='has no column f0'):
        read_pixels(table, str(tmp_path))
    fits.PrimaryHDU(np.zeros((3, 2))).writeto(tmp_path / 'a.fits')
    with pytest.raises(ValueError, match='cubes'):
        read_pixels({'flux': 'a.fits', 'error': 'a.fits', 'wave': [1.0, 2.0]}, str(tmp_path))  # of two axes
    fits.PrimaryHDU(np.zeros((3, 2, 2))).writeto(tmp_path / 'a.fits', overwrite=True)
    with pytest.raises(ValueError, match='wavelengths'):
        read_pixels({'flux': 'a.fits', 'error': 'a.fits', 'wave': [1.0, 2.0]}, str(tmp_path))  # two for three bands
    pixels = read_pixels({'flux': 'a.fits', 'error': 'a.fits', 'wave': [1.0, 2.0, 3.0]}, str(tmp_path))
    assert len(pixels) == 4 and all(table is None for table in pixels.tables)  # nothing measured: no point with an error above 0
    full['batch'] = config.validate(dict(given, batch={'flux': 'a.fits', 'error': 'a.fits', 'wave': [1.0, 2.0, 3.0]}), 'lvg')['batch']
    with pytest.raises(ValueError, match='no pixel has 1 points'):
        fit_pixels(full, base=str(tmp_path), log=lambda *a: None)
