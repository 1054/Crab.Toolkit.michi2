"""The configurations `michi2 init` writes: one of each kind of fit, with
its keys explained."""

SED = """# A fit of a spectral energy distribution with michi2 (written by `michi2 init --sed`).
# Every path is relative to this file. `michi2 sed fit <this file>` runs it.

fit_type: sed                          # `michi2 sed fit` runs it; `michi2 lvg fit` refuses it
run: {name: sed, output_dir: output/sed, seed: 1, threads: 0}   # threads 0: every thread there is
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
                                                    # (prior_max: auto by default, ten times the profile's best coefficients; of a
                                                    #  component whose best coefficient is 0, ten times its largest over that fit)
solver: {type: auto, budget_seconds: 60}             # auto: every combination when it costs less than the budget, else chains;
                                                    # evidence: true for nested sampling; or type: enumerate, mcmc, nested
outputs: {tables: [ascii, fits], plots: true, legacy_compat: false, old_tables: 20000}
                     # legacy_compat: the table of michi2 v05 for the old scripts
                     # old_tables: the two tables of v05 by name. true: always; false: never; a number: the chi-square_table_* of a
                     # fit of at most so many solutions (a row a solution); over it only best-fit_param_*, and it is said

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
run: {name: lvg, output_dir: output/lvg, seed: 1, threads: 0}   # threads 0: every thread there is
observation:
  file: lines.txt                       # the code of every line, its flux and its error
  redshift: 0.0                         # enters M_H2 and A_eff only: the library is for this redshift

components:                            # every component is one cloud; as many as the data hold
  - {name: cloud, library: lib_z_0.000_with_CO_and_C_atom_dV_5_vary_XCICO.lvg}
  # - {name: cloud2, library: <another LVG library>}

constraints: []                        # e.g. 'cloud2_PAR1 LE cloud_PAR1' (the second cloud not the warmer)
                                       # -- a parameter by PAR<number> in the order of the library's header

coefficients: {non_negative: true, mode: profile}    # marginal: integrate the coefficients out over a flat prior
                                                    # (prior_max: auto by default, ten times the profile's best coefficients; of a
                                                    #  component whose best coefficient is 0, ten times its largest over that fit)
solver: {type: auto, budget_seconds: 60}             # auto: every template when it costs less than the budget, else chains
outputs: {tables: [ascii, fits], plots: true, legacy_compat: false, old_tables: 20000}
                     # old_tables: the two tables of v05 by name: true, false, or the most solutions a fit may have for its chi-square_table_*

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
