"""The configurations `michi2 init` writes: one of each kind of fit, with
its keys explained -- as it is (`SED`, `LVG`), or with what was given or
asked for in place of what it has (`sed`, `lvg`)."""

import re
from pathlib import Path

SED = """# A fit of a spectral energy distribution with michi2 (written by `michi2 init --sed`).
# Every path is relative to this file. `michi2 sed fit <this file>` runs it.

fit_type: sed                          # `michi2 sed fit` runs it; `michi2 lvg fit` refuses it
run: {name: sed, output_dir: output, seed: 1, threads: 0}   # threads 0: every thread there is
observation:
  file: datatable_photometry.txt        # the wavelength in um, the flux in mJy, its error, the band, the reference
  redshift: 0.018126
  # distance_mpc: 80.0                  # instead of the luminosity distance the redshift gives
  # name: Arp220                        # written at the top right of the figure

components:                            # numbered LIB1, LIB2, ... in this order; unpack them with `michi2 lib deploy SED`
  - {name: stellar,    library: lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED}
  - {name: agn,        library: lib.MullaneyAGN.SED}
  - {name: warm_dust,  library: lib.DL07.2010.03.18.spec.2.0.HiExCom.SED}    # warm: .HiExCom in the name (or role: warm)
  - {name: cold_dust,  library: lib.DL07.2010.03.18.spec.2.0.LoExCom.SED}    # cold: .LoExCom in the name (or role: cold)
  - {name: radio,      library: lib.RadioPowerlaw.Varied.Slope.SED}

constraints:                           # a component by its name, a parameter by its name or by PAR<number>. = and EQ assign
                                       # (that component is not searched), and its INDEX or NORM in one constraint only: to fix a
                                       # tied component assign the one it is tied to ('cold_dust_INDEX EQ 22'). GE GT LE LT NE
                                       # are conditions on what is searched
  - 'warm_dust_INDEX = cold_dust_INDEX'          # the warm and the cold dust share one grid point
  - 'radio_NORM = ((warm_dust_NORM*(10^warm_dust_lgLTIR))+(cold_dust_NORM*(10^cold_dust_lgLTIR)))*40.31970/3750/10^2.4'   # qIR = 2.4
  # - 'warm_dust_Umin GE 0.1'                    # the smallest radiation field
  # - 'stellar_EBV GE 0.0'

coefficients: {non_negative: true, mode: profile}    # marginal: integrate the coefficients out over a flat prior
# adaptive: {max_levels: 4, min_chi2_gain: 0.1}      # the levels of the grid: about the best of the fit, the
#                                                    # libraries refined (`makelib --refine`) and the fit run
#                                                    # again, while the chi2 falls; 1 (the default): off
                                                    # (prior_max: auto by default, ten times the profile's best coefficients; of a
                                                    #  component whose best coefficient is 0, ten times its largest over that fit)
solver: {type: auto, budget_seconds: 60}             # auto: every combination when it costs less than the budget, else chains;
                                                    # evidence: true for nested sampling; or type: enumerate, mcmc, nested; or
                                                    # type: legacy, the search of michi2 v05 (solver.legacy.sampling trials)
outputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}
                     # tables: csv (the names of the columns in a line, then a row a line), ascii (IPAC, as michi2 v05 wrote its
                     #          tables), fits -- any of them, in a list
                     # legacy_compat: the table of michi2 v05 for the old scripts
                     # old_tables: the tables of v05 by name, best-fit_param_* and chi-square_table_*. false: none (the parameters
                     #          table has all that the best-fit tables have); true: always; a number: the chi-square tables of a fit
                     #          of at most so many solutions (a row a solution), over it only the best-fit ones, and it is said

sed:
  # what is done with the points of the photometry table before the fit, as the SED fitting script of michi2 v05 did it;
  # false: the file is fitted as it is
  prepare:
    optical:    {snr: 3.0, low: drop}           # below 8 um: a point under 3 sigma is left out
    infrared:   {snr: 2.0, low: upper_limit}    # 8 to 1000 um: under 2 sigma it is an upper limit (the flux + 1 error
    millimeter: {snr: 2.0, low: upper_limit}    #          from 1 to 2 sigma, + 2 errors under 1 sigma)
    radio:      {snr: 2.0, low: upper_limit}    # 10000 um and above
    max_snr: 10                                 # the error is not below the flux over 10
    average_duplicates: true                    # points of one wavelength are averaged
  filters: auto                     # the bands the package knows are fitted through their filter curves; a point of another
                                    # band, or whose curve does not cover its wavelength, is a delta function at its wavelength.
                                    # none: every point at its wavelength (what michi2 v05 fitted in practice); or a YAML file
                                    # mapping band names to curves of one's own (a band set to null there is a delta function)
  # filters_dir: filters           # where the curves are; not given: the filters/ next to the libraries, then a checkout's
  agn_luminosity: template          # L_AGN of a Mullaney library: the Lbol of the solution's own template;
                                    # v05: the Lbol of its type 2 for every type (what michi2 v05 computed)

# many pixels with this configuration: `michi2 batch <this file>`. A table with a row a pixel
# (ASCII or FITS), or cubes (band, y, x) of the fluxes and of the errors; every pixel a fit, as many
# at a time as `processes`; its points as `sed.prepare` and `sed.filters` say; pixels.txt and
# maps.fits in the run directory.
# batch:
#   file: pixels.txt                    # its columns: x, y, and for every band the flux and its error
#   bands: [{wave: 3.6, flux: F360, error: E360, band: IRAC_I1}, {wave: 4.5, flux: F450, error: E450, band: IRAC_I2}]
#   # or cubes: {flux: flux.fits[0], error: error.fits[0], wave: [3.6, 4.5, 5.8, 8.0], band: [IRAC_I1, IRAC_I2, IRAC_I3, IRAC_I4]}
#   #                                band: the name of every band of the cubes -- without it their points are delta functions
#   processes: 8
"""

LVG = """# A fit of molecular line ladders with large-velocity-gradient libraries (written by `michi2 init --lvg`).
# Every path is relative to this file. `michi2 lvg fit <this file>` runs it.

fit_type: lvg                          # `michi2 lvg fit` runs it; `michi2 sed fit` refuses it
run: {name: lvg, output_dir: output, seed: 1, threads: 0}   # threads 0: every thread there is
observation:
  file: lines.txt                       # the code of every line, its flux and its error
  redshift: 0.0                         # enters M_H2 and A_eff only: the library is for this redshift

components:                            # every component is one cloud; as many as the data hold
  - {name: cloud, library: lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg}
  # - {name: cloud2, library: <another LVG library>}

constraints: []                        # e.g. 'cloud2_PAR1 LE cloud_PAR1' (the second cloud not the warmer)
                                       # -- a parameter by PAR<number> in the order of the library's header

coefficients: {non_negative: true, mode: profile}    # marginal: integrate the coefficients out over a flat prior
# adaptive: {max_levels: 4, min_chi2_gain: 0.1}      # the levels of the grid: about the best of the fit, the
#                                                    # libraries refined (`makelib --refine`) and the fit run
#                                                    # again, while the chi2 falls; 1 (the default): off
                                                    # (prior_max: auto by default, ten times the profile's best coefficients; of a
                                                    #  component whose best coefficient is 0, ten times its largest over that fit)
solver: {type: auto, budget_seconds: 60}             # auto: every template when it costs less than the budget, else chains;
                                                    # or type: legacy, the search of michi2 v05 (solver.legacy.sampling trials)
outputs: {tables: [csv, fits], plots: true, legacy_compat: false, old_tables: false}
                     # tables: csv, ascii (IPAC, as michi2 v05 wrote its tables), fits -- any of them, in a list
                     # old_tables: the tables of v05 by name, best-fit_param_* and chi-square_table_*: false, true, or the most solutions
                     #          a fit may have for its chi-square tables

lvg:
  distance_mpc: 4.5e-4                 # 450 pc; M_H2 = a N_H2 (dL / 10 Mpc)^2 / (1 + z) 1.602e-14 * helium_factor
  helium_factor: 1.36                  # with helium; 1.0 for H2 only

# many pixels with this configuration: `michi2 batch <this file>`. A table with a row a pixel
# (ASCII or FITS), or cubes (band, y, x) of the values and of the errors; every pixel a fit, as many
# at a time as `processes`; pixels.txt and maps.fits in the run directory.
# batch:
#   file: pixels.txt                    # its columns: x, y, and for every point the value and its error
#   bands: [{wave: 101001000, flux: CO10, error: e_CO10}, {wave: 101002001, flux: CO21, error: e_CO21}]
#   # or cubes: {flux: flux.fits, error: error.fits, wave: [101001000, 101002001]}
#   min_points: 2                       # a pixel is fitted with at least so many points
#   processes: 4
#   draws: 1000                         # the draws of a pixel's posterior kept for its intervals; 0: every fitted solution
"""


# What a SED fit is made of, as `michi2 init` offers it: the libraries of stars, by number, and the file of each of the
# other components.
STELLAR = (
    'lib.FSPS.CSP.tau.1Gyr.Padova.BaSeL.Z0.0190.EBV.SED',
    'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED',
    'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.Age200Myr.EBV.SED',
    'lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.Age400Myr.EBV.SED',
    'lib.FSPS.CSP.tau.0p1Gyr.Padova.BaSeL.Z0.0190.EBV.SED',
)
AGN, RADIO = 'lib.MullaneyAGN.SED', 'lib.RadioPowerlaw.Varied.Slope.SED'
WARM, COLD = 'lib.DL07.2010.03.18.spec.2.0.HiExCom.SED', 'lib.DL07.2010.03.18.spec.2.0.LoExCom.SED'
LVG_LIBRARY = 'lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg'
# what the templates have, which is what Enter keeps when `michi2 init` asks
DEFAULTS = {'SED': {'file': 'datatable_photometry.txt', 'redshift': '0.018126'},
            'LVG': {'file': 'lines.txt', 'redshift': '0.0', 'distance': '4.5e-4'}}
SHARED = 'warm_dust_INDEX = cold_dust_INDEX'
FOLLOWING = 'radio_NORM = ((warm_dust_NORM*(10^warm_dust_lgLTIR))+(cold_dust_NORM*(10^cold_dust_lgLTIR)))*40.31970/3750/10^2.4'
_COLUMN = {rule: line.find('#') for rule, line in zip((SHARED, FOLLOWING), [line for line in SED.split('\n') if line.startswith("  - '")])}
# ^ where the comment of each constraint stands, as in SED


def following(qir=2.4):
    """The radio following the infrared, at the `qIR` of the asker: the constraint of FOLLOWING with another power."""
    return FOLLOWING.replace('10^2.4', '10^%s' % qir)
# ^ where the comment of each constraint stands, as in SED


def stellar_library(said):
    """The library of stars that `said` names: its number in `STELLAR`, 1 up, or the file itself. None: the first."""
    if said is None:
        return STELLAR[0]
    said = str(said).strip()
    if said.isdigit():
        if not 1 <= int(said) <= len(STELLAR):
            raise ValueError('the library of stars: 1 to %d, not %s' % (len(STELLAR), said))
        return STELLAR[int(said) - 1]
    return said


def read_from(where, library, local=()):
    """How a configuration names a library: as given; a file of one directory alone -- not one that is next to the
    configuration (`local`) -- by its full path in `where`, a directory where one copy of the libraries is for every
    working directory."""
    return str(Path(where) / library) if where is not None and library not in local and Path(library).name == library else library


def sed_components(stellar=None, agn=None, dust=None, radio=None, where=None, local=()):
    """The components of a SED fit: (how a configuration names it, the file of its library, a note). What is None is as in
    `SED`; a component said not to be fitted is left out. `where` and `local`: `read_from`."""
    return ([('stellar', read_from(where, stellar_library(stellar), local), '')] + ([('agn', read_from(where, AGN, local), '')] if agn is None or agn else [])
            + ([('warm_dust', read_from(where, WARM, local), 'warm: .HiExCom in the name (or role: warm)'),
               ('cold_dust', read_from(where, COLD, local), 'cold: .LoExCom in the name (or role: cold)')] if dust is None or dust else [])
            + ([('radio', read_from(where, RADIO, local), '')] if radio is None or radio else []))


def sed_libraries(stellar=None, agn=None, dust=None, radio=None):
    """The files of the libraries of a SED fit, by their names: `stellar_library`, AGN, WARM, COLD, RADIO -- those of the
    components there are."""
    return ([stellar_library(stellar)] + ([AGN] if agn is None or agn else []) + ([WARM, COLD] if dust is None or dust else [])
            + ([RADIO] if radio is None or radio else []))


def sed_constraints(dust=None, radio=None, stellar=None, umin=None, qpah=None, minebv=None, free_radio=False, qir=None):
    """The constraints that follow from the components of a SED fit: (the expression, its note). The warm and the cold dust
    share one grid point; the radio follows the infrared with qIR = 2.4 -- only when there is dust to follow, and not when
    the asker freed the radio (`free_radio`: the normalization of the radio is searched then) -- `qir` another power there.
    Then the bounds the command line asked for: the smallest radiation field and the largest fraction of PAHs of the dust,
    the smallest attenuation of the stars."""
    rules = []
    if dust is None or dust:
        rules.append((SHARED, 'the warm and the cold dust share one grid point'))
        if (radio is None or radio) and not free_radio:
            rules.append((following(qir if qir is not None else 2.4), 'qIR = %s' % (qir if qir is not None else 2.4)))
        if umin is not None:
            rules.append(('warm_dust_Umin GE %s' % umin, 'the smallest radiation field, as asked'))
        if qpah is not None:
            rules.append(('warm_dust_qPAH LE %s' % qpah, 'the largest fraction of PAHs, as asked'))
    if minebv is not None and (stellar is None or stellar):
        rules.append(('stellar_EBV GE %s' % minebv, 'the smallest attenuation, as asked'))
    return rules


def _with(line, value):
    """A line of a template with `value` for the one it has; what follows it -- a comment, where it stood -- stays."""
    at = line.find('#')
    comment, left = (line[at:], line[:at]) if at >= 0 else ('', line)
    said = (left[:left.index(': ') + 2] + str(value)).rstrip()
    return said.ljust(max(at, len(said) + 2)) + comment if comment else said


def _component(role, library, note=''):
    return '  - {name: %-11s library: %s}%s' % (role + ',', library, '    # ' + note if note else '')


def _constraint(rule, note):
    return ("  - '%s'" % rule).ljust(_COLUMN.get(rule, _COLUMN[SHARED])) + '# ' + note


def sed(file=None, redshift=None, name=None, stellar=None, agn=None, dust=None, radio=None, where=None, local=(),
        umin=None, qpah=None, minebv=None, free_radio=False, qir=None):
    """The configuration of a SED fit (`SED`) with what is given in place of what it has: the photometry `file`, the
    `redshift`, the `name` of the source (written on the figure), the library of stars (`stellar`: `stellar_library`), and
    whether the AGN, the dust -- warm and cold -- and the radio are fitted; the constraints follow the components, with the
    bounds asked for (`umin`, `qpah`, `minebv`), the radio freed of the infrared (`free_radio`) or tied at another power
    (`qir`); `where` and `local`: `read_from`. What is None is as in `SED`."""
    lines = SED.split('\n')
    for key, value in (('file', file), ('redshift', redshift)):
        if value is not None:
            lines = [_with(line, value) if line.startswith('  %s: ' % key) else line for line in lines]
    if name is not None:
        at = next(n for n, line in enumerate(lines) if line.startswith('  # name: '))
        comment = lines[at][lines[at].rfind('#'):]
        lines[at] = ('  name: %s' % name).ljust(len(lines[at]) - len(comment)) + comment
    if where is not None or any(given is not None for given in (stellar, agn, dust, radio, umin, qpah, minebv)) or free_radio or qir is not None:
        at = next(n for n, line in enumerate(lines) if line.startswith('components:'))
        end = at + 1
        while lines[end].strip():
            end += 1
        lines[at + 1:end] = [_component(*component) for component in sed_components(stellar, agn, dust, radio, where, local)]
        at = next(n for n, line in enumerate(lines) if line.startswith('constraints:'))
        end = at + 1
        while lines[end].strip():
            end += 1
        kept = [line for line in lines[at + 1:end] if not line.startswith("  - '")]
        head = sum(1 for line in kept if line.lstrip().startswith('#') and not line.lstrip().startswith("# - '"))
        rules = sed_constraints(dust, radio, stellar, umin, qpah, minebv, free_radio, qir)
        if not rules:
            column = lines[at].find('#')
            lines[at] = 'constraints: []'.ljust(column) + lines[at][column:]
        lines[at + 1:end] = kept[:head] + [_constraint(rule, note) for rule, note in rules] + kept[head:]
    return '\n'.join(lines)


def with_outputs(text, tables=None, old_tables=None):
    """A configuration with `tables` (among csv, ascii, fits) and `old_tables` (true, false or a number) in its `outputs:` line, where
    they are given; the rest as it was."""
    lines = text.split('\n')
    at = next(n for n, line in enumerate(lines) if line.startswith('outputs: {'))
    if tables is not None:
        lines[at] = re.sub(r'tables: \[[^\]]*\]', 'tables: [%s]' % ', '.join(tables), lines[at], count=1)
    if old_tables is not None:
        lines[at] = re.sub(r'old_tables: [^}]*', 'old_tables: %s' % (str(old_tables).lower() if isinstance(old_tables, bool) else str(old_tables)),
                           lines[at], count=1)
    return '\n'.join(lines)


def with_sets(text, sets):
    """A configuration with the `--set` texts said on it: a block appended at the end, the WHOLE top-level section
    that every key belongs to -- of duplicate keys the YAML reader takes the whole last one, so a section stands in
    the block complete, with what was said on it; the comments of the template stay as they are."""
    if not sets:
        return text
    import copy
    import yaml
    from .config import set_value
    given = yaml.safe_load(text) or {}
    made = {}
    for option in sets:
        key, separator, value = option.partition('=')
        if not separator:
            raise ValueError('--set says KEY=VALUE, not %r' % option)
        key = key.strip()
        top, _, rest = key.partition('.')
        branch = copy.deepcopy(given.get(top, {}))
        if rest:
            set_value(branch, rest, yaml.safe_load(value))
        else:
            branch = yaml.safe_load(value)
        made[top] = branch
    return text + ('\n\n# -- what `init --set` said: of the keys said twice, the whole last block wins --\n'
                   + yaml.safe_dump(made, sort_keys=False, default_flow_style=False))


def lvg(file=None, redshift=None, library=None, distance=None):
    """The configuration of a fit of line ladders (`LVG`) with what is given in place of what it has: the file of the lines,
    the redshift, the library, the distance in Mpc. What is None is as in `LVG`."""
    lines = LVG.split('\n')
    for key, value in (('file', file), ('redshift', redshift), ('distance_mpc', distance)):
        if value is not None:
            lines = [_with(line, value) if line.startswith('  %s: ' % key) else line for line in lines]
    if library is not None:
        lines = [('  - {name: cloud, library: %s}' % library) if line.startswith('  - {name: cloud, library: ') else line for line in lines]
    return '\n'.join(lines)
