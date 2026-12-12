# makelib: the scripts with which the libraries of michi2 v05 were made

This is what is left in the repository of `Crab.Toolkit.michi2.make.libs`,
the directory in which the libraries were made before they had recipes: the
SuperMongo macros, the programs in IDL, the scripts in Python and in the
shell, and the notes kept with them. They are frozen. To make a library, use
`michi2 makelib` with a recipe in YAML (the user guide, sections 9 and 10);
the scripts here are the record of how the libraries that v05 shipped were
made, and they have absolute paths of the machines they ran on.

## What is here, and what is not

Here: 142 text files, 0.64 MB in all -- 60 macros of SuperMongo, 9 programs
in IDL, 10 scripts in Python, 25 in the shell, the notes and the readmes, and
the few input files that were kept with the models (under
`make_lib_SED/01_SED_Models/`). The paths are those of the original
directory, so that a script still points at where its input was.

Not here:

- **The models and the codes of others** -- RADEX and RADMC-3D, BC03 and
  what it computed, FSPS and what it computed, the files of Draine & Li, the
  table of Mullaney et al., the models of Siebenmorgen et al. They are not
  redistributed with michi2; [docs/models.md](../docs/models.md) says where
  each comes from and how it is built.
- **The libraries that were made** (3 GB in ASCII, FITS and zip): a data
  release, not the code.
- **What the runs left**: the logs, the inputs and the outputs of RADEX, the
  histories of SuperMongo (`.smhist`), the figures, the papers.
- **Tables of data** that happened to be text: a photometry catalogue, the
  templates of two papers, the output tables of BC03.
- **Code written by others**, even where it was edited to run here:
  `read_spec.pro` (it comes with FSPS), `radex_grid.py` and `radex_column.py`
  (they come with RADEX), the scripts that run BC03 with a reduced number of
  options, the code that reads the output of BC03 by Moustakas.
- **The test scripts** (`test_*.py` and `test_*/`: eight in Python, one in
  the shell; three of them read photometry kept on a shared drive), and
  **three notes**: two that say of whom templates were got, one with the
  paths of that drive.

What was changed in the copies: the 35 scripts that begin with a shebang are
executable in the repository and every other file is 644 (in the original
two of them were executable); and one macro is renamed -- `make_lib_LVG/02_Make_Lib_LVG/makeliblvg_z_with_CO_and_C_atom_varying_abundance_for_the_demo.sm`
-- with two of its lines changed with the name: the name it gave its output
is not kept. Nothing else differs from the original, byte for byte.

One of the scripts kept is a stub of three lines that was never finished,
`a_dzliu_code_plot_BC03_single_SED.py` (it opens a file and stops): it does
not run, and the test of the old scripts,
`tests/test_legacy_scripts_compile.py`, has it in its list of what does not
compile.

## What each script made, and the recipe that makes it now

| the scripts here | the library | the recipe (`michi2 makelib ...`) |
|---|---|---|
| `make_lib_SED/02_Make_Lib_SED/BC03_Constant_SFH_at_each_age/` | `lib.BC03...ConstSFH.Age200Myr.EBV`, `...Age400Myr.EBV` | `sed bc03_const_sfh_age200myr`, `sed bc03_const_sfh_age400myr` |
| `.../BC03_Constant_SFH_at_multiple_ages/` | `lib.BC03...ConstSFH.MultiAge.EBV` | `sed bc03_const_sfh_multiage` |
| `.../FSPS_CSP_tau_SFH_various_ages_apply_EBV/` | `lib.FSPS.CSP.tau.1Gyr...` (its earlier version), `lib.FSPS.CSP.tau.varying...` (2025) | `sed fsps_csp_tau_1gyr`, `sed fsps_csp_tau_varying` |
| `.../FSPS_CSP_tau_0p1_SFH_various_ages_apply_EBV/` | `lib.FSPS.CSP.tau.0p1Gyr...` | `sed fsps_csp_tau_0p1gyr` |
| `.../FSPS_CSP_const_age_50Myr_apply_EBV/` | `lib.FSPS.CSP.const.50Myr...` | `sed fsps_csp_const_50myr` |
| `.../FSPS_SSP/` | `lib.FSPS.SSP...` | `sed fsps_ssp` |
| `.../DL07/` | `lib.DL07.HiExCom`, `lib.DL07.LoExCom` | `sed dl07_duocom` |
| `.../DL07_2014_updates/` | `lib.DL07UPD2010.HiExCom`, `lib.DL07UPD2010.LoExCom` | `sed dl07_up2010_duocom` |
| `make_lib_SED/02_Make_Lib_SED/makelibSED_MullaneyAGN.sm` | `lib.MullaneyAGN` | `sed mullaney_agn` |
| `.../makelibSED_RadioPowerlaw_Varied_Slope.sm` | `lib.RadioPowerlaw.Varied.Slope` | `sed radio_powerlaw` |
| `.../makelibSED_RadioPowerlaw_Single.sm` | `lib.RadioPowerlaw.Single` | `sed radio_powerlaw_single` |
| `make_lib_LVG/02_Make_Lib_LVG/makeliblvg_z_with_CO_and_C_atom.sm` | the library of CO and C I at fixed abundances, z = 2.125 | `lvg co_ci` |
| `.../makeliblvg_z_with_CO_and_C_atom_varying_abundance.sm`, `.../makeliblvg_z_with_CO_and_C_atom_varying_abundance_for_the_demo.sm` | the library of the demo, CO and C I with [C I]/[CO] on a grid | `lvg co_ci_varying_abundance` |
| `make_lib_SED/02_Make_Lib_SED/a_dzliu_code_convert_ascii_lib_to_fits.py` | a library in FITS | `michi2 lib convert` |
| `make_lib_LVG/02_Make_Lib_LVG/makeliblvg_z_with_CO_HCN_CS_HCOP.sm` | CO, HCN, CS and HCO⁺ | the last recipe of M5, to be made |
| `.../BC03_Constant_SFH_from_plang/`, `.../BC03_Exponential_SFH_from_plang/`, `.../FSPS_CSP_tau_age_grid/`, `.../makelibSED_SiebenmorgenAGN*.sm`, `.../HFLS-3_SB_Template/`, `.../ModifiedBlackbody/`, `.../ModifiedBlackbodyFIROpticallyThick/`, `.../Radio_mm_FIR_Lines/` | libraries that stay as they were shipped | none planned: they are frozen with their libraries |
| `make_lib_LVG/02_Make_Lib_LVG/makeliblvg_one_zone_model_577*.sm`, `.../makeliblvg_subbeam_modeling*.sm`, `.../obsolete_since_20190128/` | libraries of other models, and the macros before 2019 | none |

The Python that replaces them is in `src/michi2/makelib/` and its recipes in
`src/michi2/makelib/recipes/`. What the recipes keep of these scripts -- the
law of Calzetti as the macros wrote it, the integral of `calc_ltir`, the
numbers written with ten significant digits into RADEX -- is said in the user
guide, and how far each recipe gives its library back is said there too.

## Reading the notes

The notes are those of the author of the scripts, as they were written
(`a_dzliu_note_*.txt`, the `ReadMe` files): they say how BC03 and FSPS were
run and where each model was got from. [docs/models.md](../docs/models.md)
puts it in order. The macros of SuperMongo are run with a macro file whose
first line is the name of the macro:

```bash
printf 'macro read makelibSED_RadioPowerlaw_Varied_Slope.sm makelibSED_RadioPowerlaw_Varied_Slope\n' | sm
```
