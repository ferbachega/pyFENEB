# Changelog

## 0.2.0 (2026-12-29)

The release that accompanies the manuscript "Assessing Convergence and Restraint
Effects in Free-Energy Nudged Elastic Bands" (manuscript submitted for publication).

### Added
- `paper/feneb_convergence_2026`: scripts, inputs and campaign design to reproduce that paper
  (`run_feneb.py`, `make_campaign.py`, `fetch_data.py` for the Zenodo dataset).
- `FENEBConvergence`: stopping rule on the barrier and the reaction free energy
  (window of 30 iterations; R <= 1.5, |drift| <= 0.5 kcal/mol per 10 iterations,
  eps <= 0.5 kcal/mol), quality checks Q1-Q5 and configuration checks, text and
  JSON reports. Limits in `FENEBConvergence_limits.json` (calibrated on 160 runs
  of 9 systems). Command line: `python3 -m addOns.pyFENEB.FENEBConvergence <run>`.
- `FENEBProtocol` (`Protocols.py`): band-operator presets `feneb_fire`,
  `semelak_paper`, `semelak_fortran` and `semelak_historical`.
- `FENEB_Optimize`: `removeRotationTranslation` (default True) and `spacingMode`
  options; `alignImages` now refuses systems with fixed atoms.
- pip installation (`pyproject.toml`, package `pyFENEB`); the examples accept
  `addOns.pyFENEB` and `pyFENEB`.
- `install_pyfeneb.py`: `--link`, `--uninstall`, `--version`, default path from
  `$PDYNAMO3_HOME`, `INSTALLED` marker; `--check` is a short smoke test.
- Continuous integration against the pDynamo3 `main` branch.
- Step-by-step tutorials for the examples (`examples/addOns/pyFENEB/tutorials`).

### Changed
- Default `forceTolerance` is 2.5 kcal mol-1 A-1 (atom_rms), as in the original
  formulation. It is a diagnostic; use `FENEBConvergence` to decide convergence.
- MALBECC step rule: thresholds are inclusive, as in `opt.f90`.
- `FENEBAnalysis.ProfileStatistics`: block bootstrap resamples whole profiles,
  with the block length from the barrier series (option `blockLength`).
- Example 01 (cyclohexane): 27 images, aligned, fixed number of iterations,
  convergence report at the end.

## 0.1.0 (2026-12-03)

First public version: FENEB with internal and Cartesian reaction coordinates,
FIRE and paper optimizers, restart, analysis, cyclohexane and alanine dipeptide
examples.
