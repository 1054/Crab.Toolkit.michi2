"""The adapter of a fit of a spectral energy distribution.

An observation is a table of photometry: the wavelength in um, the flux density
in mJy and its error, then (as a rule) the band and the reference. Before the
fit the points are dealt with as the SED fitting script of michi2 v05 dealt
with them (`sed.prepare`): a point of a low signal-to-noise is left out or
made an upper limit, an error is not below the flux over 10, points of one
wavelength are averaged; the file is written as `fit_<n>.in` was written.
Each point is fitted at its wavelength, or through the curve of its band when
`sed.filters` says so.

The components are what the libraries say they are: a stellar population, an
AGN, dust (warm or cold), radio. The quantities are those the SED script of
michi2 v05 made, with the definitions it gave them -- dL the luminosity
distance in Mpc, z the redshift:

    Mstar   a / (Lsun 1e26 / (4 pi dL^2 9.52140e48)) * Mass / (1 + z)
            The stellar library is in solar luminosities per Hz for a
            population of `Mass` solar masses; 3.839e33 is Lsun in erg/s, 1e26
            turns a Jy into erg/s/Hz/cm^2, 9.52140e48 is a Mpc^2 in cm^2.
    LIR     a 10^lgLTIR 4 pi dL^2 / (1 + z)
            lgLTIR is the 8-1000 um integral of the template over 4 pi, for a
            solar mass of dust at a Mpc^2.
    Mdust   a dL^2 / (1 + z)
    LAGN    a Lbol 4 pi dL^2 / (1 + z)
    fPDR    Mdust_warm / (Mdust_warm + Mdust_cold)
    Umean   (1 - fPDR) Umin_cold + fPDR Umin_warm ln(Umax / Umin_warm) / (1 - Umin_warm / Umax)
"""

import copy
import math
from pathlib import Path

import matplotlib
import numpy as np
import yaml

from .. import plotting
from ..config import translate_constraints
from .base import (
    Adapter, Component, Context, FitResult, Preparation, Quantity, column_name, core_spec, legacy_setup, logged, luminosity_distance_mpc,
    near_the_table, peek_library, profile_weights, read_fit_info, read_table, read_template, register, resolved, solutions_from_core,
    solutions_from_fit_out, standard_plots, write_points,
)

SED_DELTA = 5.89  # the delta chi2 the SED script of v05 used: 5 parameters of interest, 68.3 per cent
LSUN_ERG_S = 3.839e33  # what v05 has (the IAU has 3.828e33 since 2015)
MJY_TO_ERG = 1e26  # 1 mJy is 1e-26 erg/s/Hz/cm^2
MPC2_CM2 = 9.52140e48  # a Mpc^2 in cm^2
LBOL_OF_TYPE2 = 5133.913101  # the Lbol of the type 2 AGN of the Mullaney library: what v05 took for every type
UMAX = 1e6  # the mean radiation field of the dust: the field runs from Umin to this (1e7 for the DL07.2010.03.18 libraries)

# (the name of the quantity, the parameter of the library it is, tabulated as log10, whether the SED script of v05 made a table of it)
STELLAR = (
    ('Mstar', 'Mass', True, True),
    ('Age', 'Age', True, True),
    ('Tau', 'Tau', True, True),
    ('EBV', 'EBV', False, True),
)
DUST = (
    ('LIR', 'lgLTIR', True, True),
    ('LFIR', 'lgLFIR', True, False),  # v05 made a table of the total only
    ('LFIR122', 'lgLFIR122', True, False),
    ('Umin', 'Umin', False, True),
    ('qPAH', 'qPAH', False, True),
)

# the wavelength ranges of `sed.prepare`, in um
RANGES = (('optical', None, 8.0), ('infrared', 8.0, 1000.0), ('millimeter', 1000.0, 10000.0), ('radio', 10000.0, None))


# ---------------------------------------------------------------------------
# The physical quantities, each a function of its own
# ---------------------------------------------------------------------------
def to_luminosity(coefficient, per_coefficient, dL, redshift):
    """A coefficient times what one of it is in Lsun (the 10^lgLTIR or the Lbol of the template), over 4 pi dL^2, dL in Mpc, less
    the (1 + z): a luminosity in Lsun. The operations are in the order of michi2 v05, so that a table made from its fit table is
    its table digit for digit."""
    return coefficient * per_coefficient * 4.0 * np.pi * dL ** 2 / (1.0 + redshift)


def flux_of_a_solar_luminosity(dL):
    """The flux in mJy at dL of a source of one solar luminosity per Hz: Lsun 1e26 / (4 pi dL^2 9.52140e48)."""
    return LSUN_ERG_S * MJY_TO_ERG / (4.0 * np.pi * dL ** 2 * MPC2_CM2)


def stellar_mass(coefficient, mass, dL, redshift):
    """The stellar mass in solar masses: the coefficient, in solar luminosities per Hz, over what a solar mass of the template is."""
    return coefficient / flux_of_a_solar_luminosity(dL) * mass / (1.0 + redshift)


def dust_mass(coefficient, dL, redshift):
    """The mass of dust in solar masses: the dust library is in mJy per solar mass of dust and Mpc^2."""
    return coefficient * np.asarray(dL, dtype=float) ** 2 / (1.0 + redshift)


def ir_luminosity(coefficient, lg_lir, dL, redshift):
    """The infrared luminosity in Lsun of a dust component (8-1000 um; 40-400 um with lgLFIR)."""
    return to_luminosity(coefficient, np.power(10.0, np.asarray(lg_lir, dtype=float)), dL, redshift)


def agn_luminosity(coefficient, lbol, dL, redshift):
    """The bolometric luminosity of an AGN component in Lsun (1-1000 um): the library is normalised to the Lbol of its template."""
    return to_luminosity(coefficient, np.asarray(lbol, dtype=float), dL, redshift)


def pdr_fraction(warm, cold):
    """The share of the dust mass that is in the photodissociation regions (the warm component)."""
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.asarray(warm, dtype=float) / (np.asarray(warm, dtype=float) + np.asarray(cold, dtype=float))


def mean_radiation(fraction, umin_warm, umin_cold, umax=UMAX):
    """The radiation field the dust is in on average, weighted by mass: the cold component at Umin_cold, the warm one over Umin_warm to `umax`."""
    with np.errstate(invalid='ignore', divide='ignore'):
        return (1.0 - fraction) * umin_cold + fraction * umin_warm * (np.log(umax / umin_warm) / (1.0 - umin_warm / umax))


# ---------------------------------------------------------------------------
# The photometry: read, prepared, written
# ---------------------------------------------------------------------------
def read_photometry(path):
    """A table of photometry as the first three columns have the wavelength, the flux and its error."""
    table = read_table(path)
    if len(table.colnames) < 3:
        raise ValueError('%s: a table of photometry has at least three columns: the wavelength, the flux density and its error' % path)
    for name in table.colnames[:3]:
        if not np.issubdtype(np.asarray(table[name]).dtype, np.number):
            raise ValueError('%s: the column %s is not a number' % (path, name))
    return table


def prepare_photometry(table, rules, notes=None):
    """What `sed.prepare` does with the points of a photometry table, as michi2_filter_flux.py of v05 did it, in the order of its
    SED fitting variant: the points of an invalid wavelength or error are left out; in a range a point under its `snr` is left out
    (`drop`) or made an upper limit (`upper_limit`: the flux + 1 error when its signal-to-noise is 1 to 2, + 2 errors under 1); the
    points of one wavelength are averaged with the inverse-variance weights; an error of 0 becomes a third of the flux; no
    signal-to-noise over `max_snr`. Sorted by the wavelength. What was done is told in `notes`."""
    if not rules:
        raise ValueError('sed.prepare is false: nothing is done with the points of the photometry')
    notes = [] if notes is None else notes
    names = table.colnames
    wave, flux, error = (np.array(table[name], dtype=float) for name in names[:3])
    keep = np.ones(len(table), dtype=bool)

    def left(mask, what):
        count = int(np.count_nonzero(mask & keep))
        if count:
            notes.append('%d %s' % (count, what))

    keep &= ~((wave <= 0.0) | (error >= 1e10))
    for name, low, high in RANGES:
        rule = rules[name]
        in_range = np.ones(len(wave), dtype=bool)
        if low is not None:
            in_range &= wave >= low
        if high is not None:
            in_range &= wave < high
        weak = keep & in_range & (flux < rule['snr'] * error)
        if rule['low'] == 'drop':
            left(weak, 'point%s under %g sigma left out in the %s' % ('s' if np.count_nonzero(weak) > 1 else '', rule['snr'], name))
            keep &= ~weak
        elif rule['low'] == 'upper_limit':
            once = weak & (flux >= error) & (flux < 2.0 * error)
            twice = weak & (flux < error)
            flux[once] = flux[once] + 1.0 * error[once]
            flux[twice] = flux[twice] + 2.0 * error[twice]
            left(once, 'upper limit%s fitted as the flux + 1 error in the %s' % ('s' if np.count_nonzero(once) > 1 else '', name))
            left(twice, 'upper limit%s fitted as the flux + 2 errors in the %s' % ('s' if np.count_nonzero(twice) > 1 else '', name))
    if rules['average_duplicates']:
        for i in np.flatnonzero(keep & (wave > 0.0)):
            same = keep & (wave == wave[i])
            if np.count_nonzero(same) < 2:
                continue
            flux[i] = np.sum(flux[same] / error[same] ** 2) / np.sum(1.0 / error[same] ** 2)
            error[i] = np.sqrt(1.0 / np.sum(error[same] ** (-2)))
            keep[same] = False
            keep[i] = True
            notes.append('%d points at %g um averaged' % (int(np.count_nonzero(same)), wave[i]))
    zero = keep & (error == 0.0)
    error[zero] = flux[zero] / 3.0
    left(zero, 'point%s with no error given a third of the flux' % ('s' if np.count_nonzero(zero) > 1 else ''))
    if rules['max_snr']:
        sharp = keep & (error < flux / rules['max_snr'])
        error[sharp] = flux[sharp] / rules['max_snr']
        left(sharp, 'point%s of a signal-to-noise over %g given the error flux / %g' % ('s' if np.count_nonzero(sharp) > 1 else '', rules['max_snr'], rules['max_snr']))
    out = table[np.flatnonzero(keep)]
    out[names[0]] = wave[keep]
    out[names[1]] = flux[keep]
    out[names[2]] = error[keep]
    return out[np.argsort(wave[keep], kind='stable')]


def write_photometry(table, path):
    """A table of photometry in the format of the `fit_<n>.in` of michi2 v05 (write_points): the core reads the first three columns."""
    write_points(table, path)


# ---------------------------------------------------------------------------
# Filter curves
# ---------------------------------------------------------------------------
def known_filters():
    """The filter curves the package knows: {the name of a band, in small letters: the file of its curve}."""
    with open(Path(__file__).with_name('sed_filters.yaml')) as stream:
        return {str(band).lower(): curve for band, curve in yaml.safe_load(stream).items()}


def filters_directory(config, base, components):
    """Where the filter curves are: `sed.filters_dir`, else the filters/ directory next to the libraries, else that of a checkout."""
    given = config['sed']['filters_dir']
    if given:
        return Path(resolved(given, base))
    for component in components:
        if (component.library.parent / 'filters').is_dir():
            return component.library.parent / 'filters'
    from ..core import repository_root
    root = repository_root()
    return root / 'data' / 'deploy_SED' / 'filters' if root is not None else None


def read_curve(path, notes=None):
    """A filter curve: (the wavelength in um, the transmission), or None when the file is not a curve of two numbers a row. Rows of
    one wavelength -- a curve printed to few decimals has them -- are one row, the mean of their transmissions (said in `notes`), as
    the core reads it; a curve whose wavelengths decrease is refused, as the core refuses it."""
    try:
        rows = np.loadtxt(str(path), comments='#', ndmin=2, usecols=(0, 1))
    except (OSError, ValueError, IndexError):
        return None
    if rows.shape[0] < 2 or not np.all(np.isfinite(rows)):
        return None
    if np.any(np.diff(rows[:, 0]) < 0.0):
        raise ValueError('%s: the wavelengths of a filter curve must not decrease' % path)
    wavelengths, transmissions, count = [], [], []
    for wavelength, transmission in rows[:, :2].tolist():  # the same mean, step by step, as the core's
        if wavelengths and wavelength == wavelengths[-1]:
            count[-1] += 1.0
            transmissions[-1] += (transmission - transmissions[-1]) / count[-1]
        else:
            wavelengths.append(wavelength)
            transmissions.append(transmission)
            count.append(1.0)
    if len(wavelengths) < 2:
        return None
    if notes is not None and len(wavelengths) < len(rows):
        notes.append('The curve %s prints %d of its wavelengths more than once: one row of each, the mean of their transmissions.'
                     % (path, len(rows) - len(wavelengths)))
    return np.array(wavelengths), np.array(transmissions)


def natural_spline(x, y, at):
    """The natural cubic spline through (x, y), with x strictly increasing, at `at`: 0 outside x. As the core interpolates a filter
    curve on the grid of a library (Burden & Faires, Algorithm 3.4)."""
    x, y, at = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(at, dtype=float)
    n = len(x) - 1
    h = np.diff(x)
    if n < 1 or np.any(h <= 0.0):
        raise ValueError('a filter curve needs its wavelengths strictly increasing')
    # the tridiagonal system of the second derivatives (c) of the spline
    lower, diagonal, upper = np.zeros(n + 1), np.ones(n + 1), np.zeros(n + 1)
    right = np.zeros(n + 1)
    diagonal[1:n] = 2.0 * (h[1:] + h[:-1])
    upper[1:n] = h[1:]
    lower[1:n] = h[:-1]
    right[1:n] = 3.0 * (np.diff(y[1:]) / h[1:] - np.diff(y[:-1]) / h[:-1])
    for i in range(1, n + 1):  # forward sweep
        factor = lower[i] / diagonal[i - 1]
        diagonal[i] -= factor * upper[i - 1]
        right[i] -= factor * right[i - 1]
    c = np.zeros(n + 1)
    c[n] = right[n] / diagonal[n]
    for i in range(n - 1, -1, -1):  # back substitution
        c[i] = (right[i] - upper[i] * c[i + 1]) / diagonal[i]
    b = np.diff(y) / h - h * (c[1:] + 2.0 * c[:-1]) / 3.0
    d = np.diff(c) / (3.0 * h)
    out = np.zeros(len(at))
    inside = (at >= x[0]) & (at <= x[-1])
    i = np.clip(np.searchsorted(x, at[inside], side='right') - 1, 0, n - 1)
    dx = at[inside] - x[i]
    out[inside] = y[i] + b[i] * dx + c[i] * dx ** 2 + d[i] * dx ** 3
    return out


FILTERS = {}  # of a list of filter curves written: the curve of every point of the photometry (None where there is none)


def filter_list(table, path, config, base, components, notes):
    """The list of filter curves the core takes: one row a point of the photometry, with the file of the curve of its band or
    `none` (`sed.filters`: auto, the curves the package knows; or a YAML file of one's own, added to them -- a band set to null
    there is a delta function). None when no curve is to be taken. A band that is not known, or whose curve does not run over its
    wavelength, is fitted at its wavelength, and said. The curve of every point is kept (FILTERS) for the model made here."""
    how = config['sed']['filters']
    if not how or how == 'none':
        return None
    mapping = known_filters()
    if how != 'auto':
        with open(resolved(how, base)) as stream:
            for band, curve in (yaml.safe_load(stream) or {}).items():
                if curve is None:
                    mapping.pop(str(band).lower(), None)  # said to be a delta function
                else:
                    mapping[str(band).lower()] = curve
    where = filters_directory(config, base, components)
    names = table.colnames
    bands = [str(band).strip().lower() for band in table[names[3]]] if len(names) > 3 else [''] * len(table)
    waves = np.asarray(table[names[0]], dtype=float)
    rows, curves, used, no_band = [], [], 0, 0
    listed, unlisted = set(), set()  # the bands fitted at the tabulated wavelength: their name in the list of the curves or not
    read, of_curves = {}, []  # the curves read here, a file once; what was said of them
    for band, wave in zip(bands, waves):
        curve = mapping.get(band) if band else None
        file = Path(where) / curve if curve and where is not None else None
        if file is not None and str(file) not in read:
            read[str(file)] = read_curve(file, of_curves)
        points = read.get(str(file)) if file is not None else None
        if points is not None and points[0].min() <= wave <= points[0].max():
            rows.append('%s %s\n' % (wave, file))
            curves.append(points)
            used += 1
        else:  # a delta function at the wavelength of the point
            rows.append('%s none\n' % wave)
            curves.append(None)
            if not band:
                no_band += 1
            elif curve is None:
                unlisted.add(band)
            else:
                listed.add(band)
    Path(path).write_text('# wavelength_um filter_curve\n' + ''.join(rows))
    FILTERS[str(path)] = curves
    notes.append('%d of %d points fitted through the filter curve of their band (%s); the others as delta functions at their wavelength.'
                 % (used, len(table), 'sed.filters: ' + how))
    notes.extend(of_curves)
    if where is None:
        notes.append('No directory of filter curves was found (sed.filters_dir; or the filters/ next to the libraries; or the '
                     'data/deploy_SED/filters of a checkout): every point is a delta function at its wavelength.')
    elif listed:
        notes.append('No curve of the band %s in %s that runs over the wavelength of its point: fitted at the tabulated wavelength.'
                     % (', '.join(sorted(listed)), where))
    said = []
    if unlisted:
        said.append('the band %s, whose names are not in the list of the curves' % ', '.join(sorted(unlisted)))
    if no_band:
        said.append('%d points that have no band' % no_band)
    if said:
        notes.append('Fitted at the tabulated wavelength, as a delta function: %s.' % '; '.join(said))
    return str(path)


# ---------------------------------------------------------------------------
# What the libraries are
# ---------------------------------------------------------------------------
def kind_of(component):
    """What a library is, from what the configuration says, else from its header: stellar, agn, dust, radio, graybody, other."""
    if component.kind:
        return component.kind
    names = [name.upper() for name in component.info.par_name]
    text = ' '.join(component.info.header_lines).lower().replace('|', ' ')
    name = component.library.name.lower()
    if 'POWER_INDEX' in names or 'radiopowerlaw' in name:
        return 'radio'
    if 'AGN_TYPE' in names or 'normalized to lbol' in text or 'mullaneyagn' in name or 'siebenmorgenagn' in name:
        return 'agn'
    if 'dust mass' in text or ('UMIN' in names and ('QPAH' in names or 'LGLTIR' in names)):
        return 'dust'
    if 'solar luminosity per hz' in text or (len(component.info.column_unit) > 1 and component.info.column_unit[1] == 'Lsun/Hz'):
        return 'stellar'
    if 'graybody' in name or '.mbb.' in name:
        return 'graybody'
    return 'other'


def role_of(component):
    """Of a dust library: warm or cold, from the configuration, else from its name as michi2 v05 told them (.HiExCom, .LoExCom)."""
    if component.role:
        return component.role
    name = component.library.name
    if '.HiExCom' in name:
        return 'warm'
    if '.LoExCom' in name:
        return 'cold'
    return None


def components_of(config, base):
    """The components of a configuration, their libraries' headers read, and what they are."""
    components = []
    for number, given in enumerate(config['components'], start=1):
        path = Path(resolved(given['library'], base))
        component = Component(given.get('name') or 'component%d' % number, number, path, peek_library(path), given.get('kind'), given.get('role'))
        component.kind = kind_of(component)
        component.role = role_of(component)
        components.append(component)
    return components


def context_of(config, components, base, observation, notes=None):
    """What a SED fit was: the components, the distance, the constraints as the core reads them, the observation; what was done with
    the photometry is in `notes` (given by prepare), and what could not be computed is added."""
    config = copy.deepcopy(config)
    given = config.setdefault('observation', {})
    redshift = given.get('redshift')
    notes = [] if notes is None else notes
    distance = luminosity_distance_mpc(redshift, given.get('distance_mpc'))
    if not np.isfinite(distance):
        distance = np.nan
        notes.append('No redshift and no distance: the stellar mass, the luminosities and the masses of dust are not computed '
                     '(observation.redshift, or observation.distance_mpc).')
    config['constraints'] = translate_constraints(config['constraints'], [component.name for component in components],
                                                   [component.info.par_name for component in components])
    if config['sed']['agn_luminosity'] == 'v05' and with_lbol(components):
        notes.append('L_AGN as michi2 v05 computed it: the Lbol of the type 2 of the Mullaney library for every type; sed.agn_luminosity: '
                     'template takes the Lbol of the own template of each solution (the default of a new fit).')
    return Context('sed', config, components, redshift if redshift is not None else 0.0, distance, config['constraints'], observation, notes)


def with_lbol(components):
    """The AGN components whose library has a Lbol column: theirs is the L_AGN of two definitions (sed.agn_luminosity)."""
    return [component for component in components if component.kind == 'agn' and 'Lbol' in component.values()[0]]


def observation_of(config, base, notes):
    """The table of photometry as it is fitted: prepared when `sed.prepare` says so."""
    file = resolved(config['observation']['file'], base)
    rules = config['sed']['prepare']
    observation = {'file': file, 'table': None}
    table = read_photometry(file)
    if rules:
        table = prepare_photometry(table, rules, notes)
    observation['table'] = table
    return observation


PRIMARY = ('Mstar', 'LIR_total', 'LAGN', 'Mdust_total', 'Age')  # the pairs of the chi2 maps: every pair of these, that the fit has


# ---------------------------------------------------------------------------
# The quantities of every solution
# ---------------------------------------------------------------------------
def quantities_of(solutions, context, varying=True):
    """The quantities of a SED fit: of every component those the script of michi2 v05 made, the totals of the dust, and every other
    parameter of the libraries that is a property of the template (those that vary over the solutions, unless `varying` is false)."""
    config = context.config
    dL, z = context.distance_mpc, context.redshift
    quantities = []

    def add(name, values, component, log, legacy, label, unit, description):
        tabulated, raw = logged(values) if log else (np.asarray(values, dtype=float), None)
        quantities.append(Quantity(name, label, unit, tabulated, component.name if component else None, log, legacy, description, raw))

    told = {'delta_chisq': SED_DELTA}
    dust = {'warm': {}, 'cold': {}}
    warm_library = ''
    for k, component in enumerate(context.components):
        names = component.info.par_name
        a = solutions.coefficient[:, k]
        params = solutions.parameter[:, k]
        kind = component.kind
        text = component.library.name

        def par(name):
            return params[:, names.index(name)]

        taken = set()
        if kind == 'stellar':
            for name, parameter, log, tabulated in STELLAR:
                if parameter in names and (name != 'Age' or 'Tau' not in names):
                    add(name, stellar_mass(a, par('Mass'), dL, z) if parameter == 'Mass' else par(parameter), component, log, dict(told) if tabulated else None,
                        {'Mstar': r'$\log_{10} M_*\ [\mathrm{M}_\odot]$', 'Age': r'$\log_{10} \mathrm{Age}\ [\mathrm{Gyr}]$', 'Tau': r'$\log_{10} \tau\ [\mathrm{Gyr}]$',
                         'EBV': 'E(B-V)'}[name], {'Mstar': 'Msun', 'Age': 'Gyr', 'Tau': 'Gyr', 'EBV': 'mag'}[name],
                        'the stellar mass' if name == 'Mstar' else 'the parameter %s of the library' % parameter)
                    taken.add(parameter)
        elif kind == 'dust' and component.role in dust:
            role = component.role
            for name, parameter, log, tabulated in DUST:
                if parameter not in names:
                    continue
                label = {'LIR': r'$\log_{10} L_{\mathrm{IR}}$ (warm) [$\mathrm{L}_\odot$]', 'LFIR': r'$\log_{10} L_{\mathrm{FIR}}$ (warm) [$\mathrm{L}_\odot$]',
                         'LFIR122': r'$\log_{10} L_{\mathrm{FIR}}\ 40\mathrm{-}122\,\mu m$ (warm) [$\mathrm{L}_\odot$]', 'Umin': r'$U_{\mathrm{min}}$ (warm)',
                         'qPAH': r'$q_{\mathrm{PAH}}$ (warm)'}[name].replace('warm', role)
                dust[role][parameter] = ir_luminosity(a, par(parameter), dL, z) if parameter.startswith('lgL') else par(parameter)
                warm_library = warm_library or text
                add(name + '_' + role, dust[role][parameter], component, log, dict(told) if tabulated else None, label, 'Lsun' if log else '',
                    'the luminosity of the dust' if parameter.startswith('lgL') else 'the parameter %s of the library' % parameter)
                taken.add(parameter)
            if 'Umin' in names:  # as v05: the mass of dust goes with Umin
                dust[role]['mass'] = dust_mass(a, dL, z)
                add('Mdust_' + role, dust[role]['mass'], component, True, dict(told), r'$\log_{10} M_{\mathrm{dust}}$ (%s) [$\mathrm{M}_\odot$]' % role, 'Msun', 'the mass of dust')
        elif kind == 'agn':
            if 'Lbol' in names:
                # v05: the Lbol of the type 2 of the Mullaney library for every type; else that of the solution's own template, as the
                # library has it (the table of a fit of v05 prints the parameters of a solution to six digits)
                own = component.values()[2][solutions.index[:, k], names.index('Lbol')]
                lbol = np.full(len(a), LBOL_OF_TYPE2) if config['sed']['agn_luminosity'] == 'v05' and 'mullaneyagn' in text.lower() else own
                add('LAGN', agn_luminosity(a, lbol, dL, z), component, True, dict(told), r'$\log_{10} L_{\mathrm{AGN}}$ [$\mathrm{L}_\odot$]', 'Lsun',
                    'the bolometric luminosity of the AGN')
                taken.add('Lbol')
            for name in names:
                if name.upper() == 'AGN_TYPE':
                    add('AGN_TYPE', par(name), component, False, dict(told, nbin=3), 'AGN type', '', 'the parameter %s of the library' % name)
                    taken.add(name)
        # every other parameter that is a property of the template
        for n, parameter in enumerate(names):
            if parameter in taken or not component.template_level()[n]:
                continue
            add(column_name(parameter), params[:, n], component, False, None, parameter, component.info.par_unit[n], 'the parameter %s of the library' % parameter)

    warm, cold = dust['warm'], dust['cold']
    if 'lgLTIR' in warm and 'lgLTIR' in cold:
        add('LIR_total', warm['lgLTIR'] + cold['lgLTIR'], None, True, dict(told), r'$\log_{10} L_{\mathrm{IR}}$ [$\mathrm{L}_\odot$]', 'Lsun',
            'the luminosity of the dust, warm and cold together (8-1000 um)')
    if 'lgLFIR' in warm and 'lgLFIR' in cold:
        add('LIR_total_40_400', warm['lgLFIR'] + cold['lgLFIR'], None, True, dict(told), r'$\log_{10} L_{\mathrm{FIR}}$ [$\mathrm{L}_\odot$]', 'Lsun',
            'the luminosity of the dust, warm and cold together (40-400 um)')
    if 'lgLFIR122' in warm and 'lgLFIR122' in cold:
        add('LIR_total_40_122', warm['lgLFIR122'] + cold['lgLFIR122'], None, True, dict(told), r'$\log_{10} L_{\mathrm{FIR}}\ 40\mathrm{-}122\,\mu m$ [$\mathrm{L}_\odot$]',
            'Lsun', 'the luminosity of the dust, warm and cold together (40-122 um)')
    if 'mass' in warm and 'mass' in cold:
        add('Mdust_total', warm['mass'] + cold['mass'], None, True, dict(told), r'$\log_{10} M_{\mathrm{dust}}$ [$\mathrm{M}_\odot$]', 'Msun', 'the mass of dust, warm and cold together')
        if 'Umin' in warm and 'Umin' in cold:
            fraction = pdr_fraction(warm['mass'], cold['mass'])
            add('fPDR_total', fraction, None, True, dict(told), r'$\log_{10} f_{\mathrm{PDR}}$', '', 'the share of the dust that is in the photodissociation regions')
            umax = 1e7 if 'DL07.2010.03.18' in warm_library else UMAX
            add('Umean_total', mean_radiation(fraction, warm['Umin'], cold['Umin'], umax), None, False, dict(told, step=2.5), r'$\left<U\right>$ (total)', '',
                'the radiation field the dust is in on average, weighted by mass')
    # two components of one kind: every quantity of a name that is not unique says its component
    counts = {}
    for quantity in quantities:
        counts[quantity.name] = counts.get(quantity.name, 0) + 1
    for quantity in quantities:
        if counts[quantity.name] > 1 and quantity.component is not None:
            quantity.name = '%s_%s' % (quantity.name, quantity.component)
    return [quantity for quantity in quantities if quantity.varied] if varying else quantities


# ---------------------------------------------------------------------------
# What was observed against the model
# ---------------------------------------------------------------------------
_cache = {}


def template_of(component, index):
    """(x, y) of a template, read once."""
    key = (str(component.library), int(index))
    if key not in _cache:
        if len(_cache) > 2000:
            _cache.clear()
        x, y, _ = read_template(component.library, component.info, int(index))
        _cache[key] = (np.asarray(x, dtype=float), np.asarray(y, dtype=float))
    return _cache[key]


def spectra_of(context, solutions, row):
    """The components of a solution as spectra on one grid -- the union of the grids of the libraries, in their rest frame:
    (the grid, one array per component: the template interpolated on the grid, 0 off its own grid, times the coefficient)."""
    parts = []
    for k, component in enumerate(context.components):
        x, y = template_of(component, solutions.index[row, k])
        parts.append((x, y, solutions.coefficient[row, k]))
    grid = np.unique(np.concatenate([part[0] for part in parts]))
    out = []
    for x, y, coefficient in parts:
        value = np.zeros(len(grid))
        inside = (grid >= x[0]) & (grid <= x[-1])
        value[inside] = np.interp(grid[inside], x, y) * coefficient
        out.append(value)
    return grid, out


def model_of(context, solutions, row):
    """The model of one solution at the points of the photometry: a list, one array per component. A point is the template
    interpolated between the points of its grid at the wavelength in the frame of the library, times the coefficient (0 off the
    grid); through a filter curve (FILTERS), the template under the curve on the points of the grid it covers, weighted by the
    spline of the curve -- as the core makes a channel of a point."""
    return [solutions.coefficient[row, k] * channel_values(*template_of(component, solutions.index[row, k]), context)
            for k, component in enumerate(context.components)]


def channel_values(x, y, context):
    """The value of a template at the points of the photometry, per point: by the wavelength, or through the filter curve."""
    table = context.observation['table']
    wave = np.asarray(table[table.colnames[0]], dtype=float) / (1.0 + context.redshift)
    curves = FILTERS.get(context.observation.get('filters'))
    values = np.zeros(len(wave))
    plain = np.ones(len(wave), dtype=bool)
    if curves:
        for k, curve in enumerate(curves):
            if curve is None:
                continue
            plain[k] = False
            if not (x[0] <= wave[k] <= x[-1]):
                continue  # the point is off the grid: the core gives it the value 0
            rest = curve[0] / (1.0 + context.redshift)  # the curve in the frame of the library
            on = (x >= rest.min()) & (x <= rest.max())
            response = natural_spline(rest, curve[1], x[on])
            total = np.sum(response)
            values[k] = np.sum(y[on] * response) / total if total > 0.0 else 0.0
    values[plain] = np.interp(wave[plain], x, y, left=0.0, right=0.0)
    return values


def channels_of(fit, model=None):
    """The table of what was observed against the model of the best solution: the points of the photometry, the model of every
    component at them, the total, the residual. `model`: the model of the core, when the fit comes from one, to be agreed with."""
    context = fit.context
    table = context.observation.get('table')
    if table is None or not len(fit.solutions):
        return None
    names = table.colnames
    observed = np.asarray(table[names[1]], dtype=float)
    error = np.asarray(table[names[2]], dtype=float)
    columns = [('wave_um', np.asarray(table[names[0]], dtype=float), 'f8', 'the wavelength of the point, um'),
               ('observed', observed, 'f8', 'the flux density, mJy'),
               ('error', error, 'f8', 'its error')]
    if len(names) > 3:
        columns.append(('band', [str(band) for band in table[names[3]]], 'str', 'the band'))
    total = np.zeros(len(table))
    for component, here in zip(context.components, model_of(context, fit.solutions, fit.best)):
        columns.append(('model_%s' % column_name(component.name), here, 'f8', 'the model of %s in the best solution' % component.name))
        total += here
    columns.append(('model', total, 'f8', 'the model of the best solution'))
    columns.append(('residual', (observed - total) / error, 'f8', '(observed - model) / error'))
    if model is not None and len(model) == len(total):
        if not np.allclose(model, total, rtol=1e-6, atol=1e-12 * max(1.0, np.abs(total).max())):
            context.notes.append('The model of the core and the model made here of the best solution differ by up to %g' % np.max(np.abs(model - total)))
    return columns


@register
class SedAdapter(Adapter):
    """The adapter of 'sed'."""

    name = 'sed'
    legacy_delimiter = None  # how the old script of this fit writes its IPAC tables: with '|' (None), or with four spaces

    def components(self, config, base='.'):
        return components_of(config, base)

    def quantities(self, solutions, context, varying=True):
        return quantities_of(solutions, context, varying)

    def points(self, config, table, directory, base, components, notes):
        """The points of one observation (an astropy Table) as they are fitted: the file for the core (prepared when `sed.prepare`
        says so), and what the `observation` block of the core says of them besides the file."""
        if config['sed']['prepare']:
            table = prepare_photometry(table, config['sed']['prepare'], notes)
        path = Path(directory) / 'observation.txt'
        write_photometry(table, path)
        extra = {'filters': filter_list(table, Path(directory) / 'filters.list', config, base, components, notes)}
        return str(path), {key: value for key, value in extra.items() if value}, table

    def prepare(self, config, directory, base='.'):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        components = components_of(config, base)
        given = config['observation']
        if given['redshift'] is None and given['stretch'] is None:
            raise ValueError('a SED fit needs observation.redshift (or observation.stretch): the libraries are in the rest frame')
        notes = []
        observation = observation_of(config, base, notes)
        if config['sed']['prepare']:
            observation['file'] = str(directory / 'observation.txt')
            write_photometry(observation['table'], observation['file'])
        observation['filters'] = filter_list(observation['table'], directory / 'filters.list', config, base, components, notes)
        context = context_of(config, components, base, observation, notes)
        for_the_core = {key: observation[key] for key in ('file', 'filters') if observation.get(key)}
        for key in ('redshift', 'stretch'):
            if given[key] is not None:
                for_the_core[key] = given[key]
        return Preparation(core_spec(context.config, components, for_the_core), context, directory)

    def interpret(self, run, preparation):
        context = preparation.context
        solutions = solutions_from_core(run, context.components)
        fit = FitResult(context, solutions, quantities_of(solutions, context), run.evidence, run.diagnostics, run.solver, run.log_z, run.evidence.get('log_z_error'))
        points = run.bestfit.get('points', {})
        fit.channels = channels_of(fit, np.array(points.get('model', []), dtype=float) if points else None)
        return fit

    def best_spectrum(self, fit):
        """The model of the best solution as a spectrum, on the union of the grids of the libraries: (the wavelength in um in the
        observed frame, the flux density of the model in mJy, one array per component -- its template on the grid, 0 off its own
        grid, times its coefficient)."""
        grid, spectra = spectra_of(fit.context, fit.solutions, fit.best)
        return grid * (1.0 + fit.context.redshift), np.sum(spectra, axis=0), spectra

    def interpret_legacy(self, fit_out, config, info_path=None, base='.'):
        """A fit made by michi2 v05 as a FitResult (legacy_setup). The points as they were fitted are those of the observation the
        .info names; without it there is no table of what was observed against the model."""
        config, _, info = legacy_setup('sed', fit_out, config, info_path, base)
        components = components_of(config, base)
        observation = {'file': '', 'table': None, 'filters': None}
        fitted = near_the_table(fit_out, info.get('OBS'), base)
        if fitted is not None:
            observation['file'] = str(fitted)
            observation['table'] = read_photometry(fitted)  # the points as they were fitted
        context = context_of(config, components, base, observation)
        if config['sed']['agn_luminosity'] == 'template' and with_lbol(components):
            context.notes.append('L_AGN by the Lbol of the own template of each solution (sed.agn_luminosity: template). From the table of a fit '
                                 'of michi2 v05, which computed it with the Lbol of its type 2 for every type: the tables of L_AGN are not '
                                 'those of its old plotting script.')
        solutions = solutions_from_fit_out(fit_out, components)
        fit = FitResult(context, solutions, quantities_of(solutions, context))
        fit.channels = channels_of(fit)
        profile_weights(fit)
        return fit

    def plot(self, fit, directory, config, formats=('pdf',)):
        return standard_plots(fit, directory, config, formats, sed, 'sed', SED_DELTA, PRIMARY, as_v05=True)


COLOURS = {'stellar': 'cyan', 'agn': 'gold', 'warm': 'red', 'cold': 'blue', 'radio': 'purple'}  # a component, by what it is
OTHER_COLOURS = ('green', 'magenta', 'orange', 'brown', 'pink', 'navy')  # a library that is none of these: the next one, in order


def colour_of(component, others=0):
    """The colour a component is drawn in, as the SED plotting script of michi2 v05 had it: cyan for a stellar population, gold for
    an AGN, red for the warm and blue for the cold dust, purple for the radio. A library that is none of these takes the next of
    OTHER_COLOURS (`others`: how many of them came before it)."""
    what = component.role if component.kind == 'dust' and component.role in ('warm', 'cold') else component.kind
    return COLOURS.get(what) or OTHER_COLOURS[others % len(OTHER_COLOURS)]


def flux_range(redshift):
    """The range of the flux axis of the figure of the SED, as the plotting script of michi2 v05 had it by redshift: the nearer,
    the more flux."""
    if redshift < 0.01:
        return 0.8e-1, 1e8
    if redshift < 0.05:
        return 0.8e-2, 1e7
    if redshift < 0.1:
        return 0.8e-3, 1e6
    return 1e-6, 1e4


def within(fit, delta, at_most):
    """The solutions within chi2_min + `delta` but the best one, from the worst to the best, at most `at_most` of them spread over
    the range. Those of one chi2 to a digit are one: a component that a solution does without makes as many solutions as the library
    has templates."""
    solutions = fit.solutions
    close = np.flatnonzero(np.isfinite(solutions.chi2) & (solutions.chi2 <= fit.best_chi2 + delta))
    close = close[close != fit.best]
    order = close[np.argsort(solutions.chi2[close], kind='stable')]
    if not len(order):
        return order
    sorted_chi2 = solutions.chi2[order]
    order = order[np.concatenate(([True], np.diff(sorted_chi2) > 1e-9 * sorted_chi2[1:]))]
    return order[np.linspace(0, len(order) - 1, min(len(order), at_most)).round().astype(int)][::-1]


def sed(fit, delta=SED_DELTA, at_most=15):
    """The spectral energy distribution as the SED plotting script of michi2 v05 drew it: the photometry in blue circles, the model
    of the best solution as a black line with its components dashed in the colours of what they are, and under them the same of the
    solutions within chi2_min + `delta` (at most `at_most` of them, grey by their chi2); chi2, chi2_r. and z at the top left, the name
    of the source (observation.name) at the top right. On log axes from 0.1 um to 1 mm, the flux range by redshift as the script had
    it, widened where a point would fall outside. Made in the look of v05 (plotting.look), which is to stay open until the figure
    is saved."""
    with plotting.look():
        return _sed(fit, delta, at_most)


def _sed(fit, delta, at_most):
    columns = {column[0]: column[1] for column in fit.channels}
    wave = np.asarray(columns['wave_um'], dtype=float)
    flux, error = np.asarray(columns['observed'], dtype=float), np.asarray(columns['error'], dtype=float)
    context, solutions, best, z = fit.context, fit.solutions, fit.best, fit.context.redshift
    fig, axes = plotting.figure(8.0, 5.0, dpi=300)
    ax = axes[0][0]
    fig.subplots_adjust(left=0.12, right=0.96, bottom=0.16, top=0.92)
    drawn = list(within(fit, delta, at_most)) + [best]  # the best last: on top
    chi2 = solutions.chi2[drawn]
    # grey by chi2, as the script: black to the best, a middle grey to the worst within delta
    span = math.log10(chi2.max()) - math.log10(chi2.min())
    grey = matplotlib.colors.LogNorm(vmin=chi2.min() * 10 ** (-0.05 * span), vmax=chi2.max() * 10 ** (0.85 * span)) if span > 0.0 else None
    others, colours = 0, []
    for component in context.components:  # the colour of every component, once
        colours.append(colour_of(component, others))
        others += int(colours[-1] in OTHER_COLOURS)
    labels = []
    for n, row in enumerate(drawn):
        colour = matplotlib.colormaps['gray'](grey(chi2[n])) if grey is not None else 'black'
        labels.append((float(chi2[n]), colour))
        grid, spectra = spectra_of(context, solutions, row)
        x = grid * (1.0 + z)
        for k, spectrum in enumerate(spectra):
            shown = np.ones(len(x), dtype=bool)
            if context.components[k].kind == 'stellar':
                shown = x < 50.0  # as the script: the stellar component to 50 um, the radio one from 2 mm
            elif context.components[k].kind == 'radio':
                shown = x >= 2000.0
            ax.plot(np.where(shown, x, np.nan), np.where(shown & (spectrum > 0.0), spectrum, np.nan), '--', lw=0.5, color=colours[k], alpha=0.5, zorder=2)
        ax.plot(x, np.sum(spectra, axis=0), '-', lw=1.0, color=colour, zorder=8)
    ax.errorbar(wave, flux, yerr=error, fmt='o', color='#1b81e5', markersize=6, markeredgewidth=1.5, alpha=0.6, capsize=4, linestyle='none', zorder=10)
    ax.set_xscale('log')
    ax.set_yscale('log')
    for axis in (ax.xaxis, ax.yaxis):
        plotting.logarithmic(axis)
    low, high = flux_range(z)
    positive = flux[flux > 0]
    top = np.nanmax([np.nanmax(flux + error), np.nanmax(columns['model'])])
    if positive.size:
        low = min(low, positive.min() * 0.5)
    if np.isfinite(top):
        high = max(high, 2.0 * top)
    ax.set_ylim(low, high)
    # from 0.1 um to 1 mm as the script had it, further only where a point is outside
    ax.set_xlim(wave.min() / 1.6 if wave.min() < 0.1 else 0.1, wave.max() * 1.6 if wave.max() > 1e6 else 1e6)
    ax.set_xlabel(r'Observed-frame wavelength [$\mu$m]', fontsize=16)
    ax.set_ylabel('Flux density [mJy]', fontsize=16)
    ax.tick_params(axis='both', which='major', labelsize=12)
    given = context.config['observation']
    end = plotting.chi2_labels(ax, labels, len(wave) - len(context.components))
    if given.get('redshift') is not None:
        ax.text(end, 0.95, '$z$ = %s' % given['redshift'], transform=ax.transAxes)
    if given.get('name'):
        ax.text(0.97, 0.90, str(given['name']), transform=ax.transAxes, fontsize=16, horizontalalignment='right')
    return fig
