"""The adapter of a fit of molecular line ladders with libraries of
large-velocity-gradient (LVG) models.

An observation is a table of lines: the code of the line (the species and
the transition, as the library codes them), the flux and its error. Every
component is one cloud, a template of an LVG library. The quantities are
those the LVG script of michi2 v05 made -- Tkin, nH2, N_H2, MH2, XCICO, XCSCO,
XHCNCO, XHCOPCO --, the effective emitting area A_eff, and what the library
has besides.

M_H2 = a * N_H2 * (dL / 10 Mpc)^2 / (1 + z) * 1.602e-14 * helium_factor, in
solar masses: 1.602e-14 is 1 kpc^2 in cm^2 times the mass of an H2 molecule
in solar masses, the library being normalised to 1 kpc^2 at 10 Mpc; H2 only
with helium_factor = 1, with helium (1.36) by default. A_eff = a * (dL / 10
Mpc)^2 / (1 + z) in kpc^2.
"""

import copy
from pathlib import Path

import numpy as np

from .. import plotting
from ..config import translate_constraints
from ..lib import library_format
from .base import (
    Adapter, Component, Context, FitResult, Preparation, Quantity, column_name, core_spec, library_of, line_texts, logged, near_the_table, legacy_setup, peek_library,
    profile_weights, read_fit_info, read_template, register, resolved, standard_plots, template_parameters, write_points, solutions_from_core, solutions_from_fit_out,
)

LVG_DELTA = 3.505883  # the delta chi2 the LVG script of v05 used: 3 parameters of interest, 68.3 per cent
M_H2_FACTOR = 1.602e-14
DEFAULT_DISTANCE_MPC = 10.0  # the LVG library is normalised at 10 Mpc; v05 used it when no distance was given

# (name of the table, the parameter of the library it is (None: computed), tabulated as log10,
#  the range the script of v05 binned, the label, the unit)
LEGACY = (
    ('Tkin', 'T_{kin}', False, (5.0, 300.0), r'$T_{\mathrm{kin}}\ [\mathrm{K}]$', 'K'),
    ('nH2', 'n_{H_2}', True, (1e2, 10 ** 6.5), r'$\log_{10} n_{\mathrm{H_2}}\ [\mathrm{cm^{-3}}]$', 'cm-3'),
    ('N_H2', 'N_{H_2}', True, (1e19, 10 ** 25.5), r'$\log_{10} N_{\mathrm{H_2}}\ [\mathrm{cm^{-2}}]$', 'cm-2'),
    ('MH2', None, True, (1e-2, 10 ** 12.5), r'$\log_{10} M_{\mathrm{H_2}}\ [\mathrm{M}_\odot]$', 'Msun'),
    ('XCICO', 'X_{CICO}', False, (0.0, 3.0), r'$X_{\mathrm{C\,I}} / X_{\mathrm{CO}}$', ''),
    ('XCSCO', 'X_{CSCO}', False, (0.0, 0.01), r'$X_{\mathrm{CS}} / X_{\mathrm{CO}}$', ''),
    ('XHCNCO', 'X_{HCNCO}', False, (0.0, 0.01), r'$X_{\mathrm{HCN}} / X_{\mathrm{CO}}$', ''),
    ('XHCOPCO', 'X_{HCOPCO}', False, (0.0, 0.01), r'$X_{\mathrm{HCO}^{+}} / X_{\mathrm{CO}}$', ''),
)

# how the library names a line: the code is ID_species * 10^6 + J_upper * 10^3 + J_lower
CODE = {'species': 'ID_{species}', 'name': 'Name_{species}', 'upper': 'J_{upper}', 'lower': 'J_{lower}'}


def molecular_mass(coefficient, n_h2, distance_mpc, redshift=0.0, helium_factor=1.36):
    """The mass of molecular hydrogen of a component, in solar masses."""
    return coefficient * n_h2 * (distance_mpc / 10.0) ** 2 / (1.0 + redshift) * M_H2_FACTOR * helium_factor


def effective_area(coefficient, distance_mpc, redshift=0.0):
    """The effective emitting area of a component, in kpc^2."""
    return coefficient * (distance_mpc / 10.0) ** 2 / (1.0 + redshift)


def components_of(config, base):
    """The components of a configuration, their libraries' headers read."""
    components = []
    for number, given in enumerate(config['components'], start=1):
        path = Path(resolved(given['library'], base))
        components.append(Component(given['name'], number, path, peek_library(path)))
    return components


def context_of(config, components, base):
    """What a LVG fit was: the components, the distances, the constraints as
    the core reads them."""
    config = copy.deepcopy(config)
    redshift = config['observation']['redshift'] or 0.0
    distance = config['lvg']['distance_mpc'] if config['lvg']['distance_mpc'] is not None else config['observation']['distance_mpc']
    notes = []
    if distance is None:
        distance = DEFAULT_DISTANCE_MPC
        notes.append('No distance given: M_H2 and A_eff are for %.1f Mpc, at which the LVG library is normalised (lvg.distance_mpc).' % distance)
    config['constraints'] = translate_constraints(config['constraints'], [component.name for component in components],
                                                   [component.info.par_name for component in components])
    observation = {'file': resolved(config['observation']['file'], base)}
    return Context('lvg', config, components, redshift, float(distance), config['constraints'], observation, notes)


def observe(context, path=None):
    """Read the lines of the observation into the context (what the tables and the plots need); they are read once."""
    context.observation['lines'] = read_observation(path or context.observation['file'])
    return context.observation['lines']


def quantities_of(solutions, context, varying=True):
    """The quantities of every component of a LVG fit, and the total of M_H2 (those that vary over the solutions, unless `varying` is false)."""
    config = context.config
    helium = config['lvg']['helium_factor']
    dL, z = context.distance_mpc, context.redshift
    several = len(context.components) > 1
    quantities, masses = [], []
    for k, component in enumerate(context.components):
        names = component.info.par_name
        suffix = '_%d' % (k + 1) if several else ''
        for name, parameter, log, within, label, unit in LEGACY:
            if parameter is None:
                if 'N_{H_2}' not in names:
                    continue
                values = molecular_mass(solutions.coefficient[:, k], solutions.parameter[:, k, names.index('N_{H_2}')], dL, z, helium)
                description = 'the mass of H2'
            else:
                if parameter not in names:
                    continue
                values = solutions.parameter[:, k, names.index(parameter)]
                description = 'the parameter %s of the library' % parameter
            tabulated, raw = logged(values) if log else (values, None)
            quantities.append(Quantity(name + suffix, label + (r'$_{%d}$' % (k + 1) if several else ''), unit, tabulated, component.name, log,
                                       {'delta_chisq': LVG_DELTA, 'range': within}, description, raw))
            if name == 'MH2':
                masses.append(values)
        if 'N_{H_2}' in names:
            area = effective_area(solutions.coefficient[:, k], dL, z)
            tabulated, raw = logged(area)
            quantities.append(Quantity('Aeff' + suffix, r'$\log_{10} A_{\mathrm{eff}}\ [\mathrm{kpc^2}]$', 'kpc2', tabulated, component.name, True, None,
                                       'the effective emitting area', raw))
        # what the library has besides -- a property of the template, not of one of its lines --, when it is not the same in every template
        for n, parameter in enumerate(names):
            if any(parameter == entry[1] for entry in LEGACY) or parameter in CODE.values() or not component.template_level()[n]:
                continue
            values = solutions.parameter[:, k, n]
            quantities.append(Quantity(column_name(parameter) + suffix, parameter, component.info.par_unit[n], values, component.name, False, None,
                                       'the parameter %s of the library' % parameter))
    if len(masses) > 1:
        total = np.sum(masses, axis=0)
        tabulated, raw = logged(total)
        quantities.append(Quantity('MH2_total', r'$\log_{10} M_{\mathrm{H_2}}\ (\mathrm{total})\ [\mathrm{M}_\odot]$', 'Msun', tabulated, None, True,
                                   {'delta_chisq': LVG_DELTA, 'range': LEGACY[3][3]}, 'the mass of H2 of every component together', raw))
    return [quantity for quantity in quantities if quantity.varied] if varying else quantities


def read_observation(path):
    """The lines of an observation: (codes, fluxes, errors, names)."""
    codes, fluxes, errors, names = [], [], [], []
    with open(path, encoding='utf-8', errors='replace') as stream:
        for line in stream:
            words = line.split()
            if not words or words[0].startswith('#'):
                continue
            try:
                code, flux, error = float(words[0]), float(words[1]), float(words[2])
            except (ValueError, IndexError):
                continue
            codes.append(code)
            fluxes.append(flux)
            errors.append(error)
            names.append(' '.join(words[3:]))
    if not codes:
        raise ValueError('%s: no line in it (a code, a flux and an error per row)' % path)
    return np.array(codes), np.array(fluxes), np.array(errors), names


# a library of version 1 of the FITS or the HDF5 format keeps the parameters of the first line of every template only (docs/library_format.md);
# version 2 keeps those that are not the same on every line of a template for every line, and is read as the ASCII format is
OTHER_FORMAT = ('fits', 'fits.gz', 'hdf5')
ONLY_THE_FIRST_LINE = ('%s is in version 1 of the FITS or the HDF5 format, which keeps the parameters of the first line of every template only: '
                       'what the library says of the other lines (tau, T_ex, T_RJ) is not given here. The ASCII library has it, and so has version 2 '
                       'of the format.')


def line_label(code, species):
    """The name of a line from its code -- ID_species * 10^6 + J_upper * 10^3 + J_lower -- and the names of the species by
    their id; the id itself for a species that is not known."""
    identifier, rest = divmod(int(round(float(code))), 1000000)
    upper, lower = divmod(rest, 1000)
    return '%s(%d-%d)' % (species.get(identifier, '%d' % identifier), upper, lower)


def species_of(component):
    """The names of the species of a library by their id, for a library of version 1 of the FITS or the HDF5 format, which says of a line
    its code alone: from the record of its header ('SPECIES = 101 CO, 102 C_atom', which `michi2 makelib` writes), and from the first
    line of its first template."""
    found = {}
    for piece in str(component.info.header.get('SPECIES', '')).split(','):
        words = piece.split()
        if len(words) == 2 and words[0].isdigit():
            found[int(words[0])] = words[1]
    names = component.info.par_name
    if CODE['species'] in names and CODE['name'] in names:
        _, _, values, texts = template_parameters(component.library, component.info)
        if len(values):
            at_id, at_name = names.index(CODE['species']), names.index(CODE['name'])
            found.setdefault(int(values[0, at_id]), texts[0][at_name] or '%d' % int(values[0, at_id]))
    return found


def line_names(component, codes):
    """A label for every code of the observation, from what the library says
    of its lines: 'CO(1-0)', 'C_atom(1-0)'; the code itself when the library
    does not say. Every template of a library has the same lines in the same
    order, so the first tells. A library of version 1 of the FITS or the HDF5
    format has what a line is from its code alone."""
    names = component.info.par_name
    if not all(CODE[key] in names for key in CODE):
        return ['%d' % code for code in codes]
    if library_format(str(component.library)) in OTHER_FORMAT and not library_of(component.library).has_rows():
        species, x = species_of(component), np.array(library_of(component.library).x, dtype=float)
        return [line_label(code, species) if np.any(x == code) else '%d' % code for code in codes]
    x, _, parameters = read_template(component.library, component.info, 0)
    species = line_texts(component.library, component.info, 0, CODE['name'])
    upper, lower = names.index(CODE['upper']), names.index(CODE['lower'])
    at_name = names.index(CODE['name'])
    by_code = {}
    for i, code in enumerate(x):
        name = species[i] if i < len(species) and species[i] else '%d' % parameters[i, at_name]
        by_code.setdefault(float(code), '%s(%d-%d)' % (name, parameters[i, upper], parameters[i, lower]))
    return [by_code.get(float(code), '%d' % code) for code in codes]


def line_fluxes(component, index):
    """The flux of every line of a template of an LVG library: (the code of the line, the flux for a coefficient of 1)."""
    x, y, _ = read_template(component.library, component.info, int(index))
    return np.asarray(x, dtype=float), np.asarray(y, dtype=float)


def model_of(context, solutions, row):
    """The model of one solution of a LVG fit: a list, one array per component, of the flux it gives every observed line."""
    observation = context.observation['lines']
    out = []
    for k, component in enumerate(context.components):
        x, y = line_fluxes(component, solutions.index[row, k])
        at = [int(np.argmin(np.abs(x - code))) if x.size else -1 for code in observation[0]]
        out.append(solutions.coefficient[row, k] * y[at] if x.size else np.zeros(len(observation[0])))
    return out


def channels_of(fit, model=None):
    """The table of what was observed against the model of the best solution: the lines, the fluxes, the model of every component, the
    residual, and what the library says of every line for the best template (the optical depth, the excitation temperature). `model`: the
    model of the core, when the fit comes from one, to be agreed with."""
    context = fit.context
    codes, fluxes, errors, _ = context.observation['lines']
    components = context.components
    best = fit.best
    columns = [('line', line_names(components[0], codes), 'str', 'the line, as the library names it')]
    columns += [('x', codes, 'f8', 'the code of the line: ID_species * 10^6 + J_upper * 10^3 + J_lower'), ('observed', fluxes, 'f8', 'the flux density of the line, Jy km/s'),
                ('error', errors, 'f8', 'its error')]
    per_component = [np.zeros(len(codes)) for component in components]
    if best >= 0:
        per_component = model_of(context, fit.solutions, best)
    total = np.sum(per_component, axis=0)
    for k, component in enumerate(components):
        columns.append(('model_%s' % component.name, per_component[k], 'f8', 'the line of %s in the best model' % component.name))
    if best >= 0 and components[0].info.npar:
        # what the library says of each line in the best template, when it is not the same for every line; a library of version 1 of the
        # FITS or the HDF5 format has the first line of every template only, and says so
        x, _, parameters = read_template(components[0].library, components[0].info, int(fit.solutions.index[best, 0]))
        if parameters.ndim != 2:
            note = ONLY_THE_FIRST_LINE % Path(components[0].library).name
            if note not in context.notes:
                context.notes.append(note)
        else:
            at = np.array([int(np.argmin(np.abs(x - code))) for code in codes])
            for n, name in enumerate(components[0].info.par_name):
                column = parameters[at, n]
                if name in CODE.values() or np.allclose(column, column[0]):
                    continue
                columns.append((column_name(name), column, 'f8', '%s of the line in the best template of %s' % (name, components[0].name)))
    columns += [('model', total, 'f8', 'the line of the best model'), ('residual', (fluxes - total) / errors, 'f8', '(observed - model) / error')]
    if model is not None and len(model) == len(codes):
        if not np.allclose(model, total, rtol=1e-6, atol=1e-12 * max(1.0, np.abs(total).max())):
            context.notes.append('The model of the core and the model made here of the best solution differ by up to %g' % np.max(np.abs(model - total)))
    return columns


@register
class LvgAdapter(Adapter):
    """The adapter of 'lvg'."""

    name = 'lvg'
    legacy_delimiter = '    '

    def components(self, config, base='.'):
        return components_of(config, base)

    def quantities(self, solutions, context, varying=True):
        return quantities_of(solutions, context, varying)

    def points(self, config, table, directory, base, components, notes):
        """The points of one observation (an astropy Table: the code of a line, its flux, its error) as they are fitted: the file
        for the core, and nothing more for its `observation` block."""
        path = Path(directory) / 'observation.txt'
        write_points(table, path)
        return str(path), {}, table

    def prepare(self, config, directory, base='.'):
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        components = components_of(config, base)
        context = context_of(config, components, base)
        observation = {'file': context.observation['file']}
        spec = core_spec(context.config, components, observation)
        return Preparation(spec, context, directory)

    def interpret(self, run, preparation):
        context = preparation.context
        solutions = solutions_from_core(run, context.components)
        fit = FitResult(context, solutions, quantities_of(solutions, context), run.evidence, run.diagnostics, run.solver, run.log_z,
                        run.evidence.get('log_z_error'))
        points = run.bestfit.get('points', {})
        observe(context)
        fit.channels = channels_of(fit, np.array(points.get('model', []), dtype=float) if points else None)
        return fit

    def interpret_legacy(self, fit_out, config, info_path=None, base='.'):
        """A fit made by michi2 v05 as a FitResult (legacy_setup). The observation as the .info names it gives the table of the lines
        against the model; without it there is no such table."""
        config, _, info = legacy_setup('lvg', fit_out, config, info_path, base)
        components = components_of(config, base)
        context = context_of(config, components, base)
        # the observation as the .info names it, where it is (none: no table of what was observed against the model)
        context.observation['file'] = str(near_the_table(fit_out, info.get('OBS'), base) or '')
        solutions = solutions_from_fit_out(fit_out, components)
        fit = FitResult(context, solutions, quantities_of(solutions, context))
        if context.observation['file']:
            observe(context)
            fit.channels = channels_of(fit)
        profile_weights(fit)
        return fit

    def plot(self, fit, directory, config, formats=('pdf',)):
        return standard_plots(fit, directory, config, formats, sled, 'sled', LVG_DELTA, PRIMARY)


PRIMARY = ('Tkin', 'nH2', 'N_H2', 'MH2', 'XCICO')  # the pairs of the chi2 maps: every pair of these, that the fit has


def sled(fit, delta=LVG_DELTA, at_most=200):
    """The spectral line energy distribution: every observed line with its error, the model of the best solution with its components
    stacked, and the models of the solutions within chi2_min + `delta` as thin lines (at most `at_most` of them)."""
    columns = {column[0]: column[1] for column in fit.channels}
    labels = list(columns['line'])
    x = np.arange(len(labels))
    observed, error = columns['observed'], columns['error']
    fig, axes = plotting.figure(max(5.0, 1.1 * len(labels) + 2.0), 4.6)
    ax = axes[0][0]
    solutions = fit.solutions
    close = np.flatnonzero(np.isfinite(solutions.chi2) & (solutions.chi2 <= fit.best_chi2 + delta))
    close = close[close != fit.best]
    if len(close):
        every = np.linspace(0, len(close) - 1, min(len(close), at_most)).round().astype(int)
        for row in close[every]:
            ax.plot(x, np.sum(model_of(fit.context, solutions, row), axis=0), '-', color='0.55', lw=0.5, alpha=0.6, zorder=2)
        ax.plot([], '-', color='0.55', lw=0.8, label='within $\\chi^2_{\\mathrm{min}}$ + %g: %d models' % (delta, len(close)))
    bottom = np.zeros(len(x))
    for component in fit.context.components:
        here = columns['model_%s' % component.name]
        ax.bar(x, here, bottom=bottom, width=0.55, alpha=0.5, label='best model: %s' % component.name, zorder=3)
        bottom += here
    ax.errorbar(x, observed, yerr=error, fmt='o', color='k', ms=6, capsize=3, label='observed', zorder=5)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=60, ha='right')
    ax.set_ylabel('Integrated flux density [Jy km s$^{-1}$]')
    ax.set_yscale('log')
    low = np.minimum(observed, bottom)
    positive = low[low > 0]
    if positive.size:
        ax.set_ylim(positive.min() * 0.5, max(np.max(observed + error), np.max(bottom)) * 2.0)
    ax.legend(fontsize=8)
    ax.set_title('%s: the lines and the best model ($\\chi^2$ = %.4g)' % (fit.context.config['run']['name'], fit.best_chi2), fontsize=10)
    return fig
