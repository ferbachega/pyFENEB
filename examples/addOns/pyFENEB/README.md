# pyFENEB examples

Examples of the FENEB add-on (`addOns.pyFENEB`). Each script is listed in
`__scripts__.yaml`, so the pDynamo test runner can run them. The header of each
script documents the method, the parameters you can change and the expected
output.

## Before running

The standard pDynamo on this machine is the EasyHybrid fork, `src/pdynamo3-eh`.
Its environment script sets everything (`PDYNAMO3_HOME`, `PDYNAMO3_PARAMETERS`,
`PDYNAMO3_SCRATCH`, `PYTHONPATH`) and is loaded by `~/.bashrc`. For another
installation, source that installation's `installation/shellScripts/environment_bash.com`.

Outside this machine, set the same variables by hand:

```bash
export PDYNAMO3_HOME=/path/to/pDynamo3
export PDYNAMO3_PARAMETERS=$PDYNAMO3_HOME/parameters
export PDYNAMO3_SCRATCH=/path/to/scratch
export PYTHONPATH=$PDYNAMO3_HOME
```

Run a script from its own folder, for example:

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u FENEBCyclohexane.py
```

The FENEB runs print one line per iteration to the terminal while they go on
(max force, averaged force, displacement, free energies). The same lines go to
`output.log`. To silence the terminal, set `progress=False` in the script.

Input files are read from `data/`. Generated files go to
`$PDYNAMO3_SCRATCH/examples-3.1.2/addOns/pyFENEB/generatedFiles/<folder>/`
(`outPath` in `Definitions.py`). Each script writes its own `output.log`.

## Scripts and run order

The scripts are grouped by test case. Within a group, run them in the order
shown. Groups are independent of each other.

### 1. Cyclohexane, chair to twist-boat (OPLS, vacuum)

| Order | Script | Needs | Output folder | Approx. time |
|---|---|---|---|---|
| 1 | `FENEBCyclohexane.py` | `data/cyclohexane/` | `feneb/` | ~1 min (15 cores) |
| 2 | `FENEBCyclohexaneHarmonic.py` | nothing | `reference/` | minutes |

- `FENEBCyclohexane.py` is the **quick test** (the only entry in `Scripts`).
  It converges in 28 iterations. The barrier is 88.5 ± 0.7 kJ/mol and the
  twist-boat is 60.3 ± 0.7 kJ/mol.
- `FENEBCyclohexaneHarmonic.py` is a reference computation (NEB and harmonic
  free energies). **Not validated with OPLS yet**: the transition state it
  finds is not a saddle point (0 imaginary modes). Do not use its numbers as a
  reference until this is fixed.
- `FENEBCyclohexaneCommon.py` is a helper module imported by both scripts. It
  is not run directly.

### 2. Alanine dipeptide in vacuo (AMBER, case 1)

Start with `FENEBALADVacuumDefault.py`, then the others.

| Order | Script | Needs | Output folder | Approx. time |
|---|---|---|---|---|
| 1 | `FENEBALADVacuumDefault.py` | `data/alad_vacuum/` | `easyhybrid_default_s<seed>/` | a few minutes |
| 2 | `FENEBALADVacuumBarrier.py` | the output of step 1 (seed 1) | printed | seconds |
| – | `FENEBALADVacuumPaper.py` | `data/alad_vacuum/` | `paper<tag>/` | ~10 min |
| – | `FENEBALADVacuumExtremes.py` | `data/alad_solution/` | `alad_vacuum_phipsi_scan.ptGeo/` | long (18 × 18 minimizations) |

- `FENEBALADVacuumDefault.py` uses the EasyHybrid window defaults (FIRE,
  improved tangent, full projection, component RMS force). Arguments: `--seed`,
  `--images`, `--iterations`, `--production-ps`, `--collision`, `--tolerance`,
  `--window`, `--no-align`, `--tag`. It has no endpoint optimization. Seed 1
  gives a barrier of 8.38 ± 0.68 kcal/mol (mean of the last 20 iterations).
- `FENEBALADVacuumBarrier.py` recomputes the free energy profile from the
  restraint data of a run. Set `RUN_FOLDER` to choose the run (default:
  `easyhybrid_default_s1`, so run step 1 with seed 1 first).
- `FENEBALADVacuumPaper.py` reproduces the protocol of Semelak et al. (2023):
  endpoint optimization, paper optimizer, per-atom projection, and the
  authors' step rule. Arguments include `--seed`, `--align-images`,
  `--force-metric`, `--tangent`, `--projection`, `--step-rule`, `--iterations`.
  It does not depend on the other scripts.
- `FENEBALADVacuumExtremes.py` maps the (φ, ψ) surface and locates the C7eq and
  C7ax minima. The result is already in `data/alad_vacuum/`
  (`c7eq_frame.pkl`, `c7ax_frame.pkl`), so you only need this script to
  reproduce that step. It is slow.

### 3. Alanine dipeptide in water (OPLS, periodic 28 Å box)

Run the build step first.

| Order | Script | Needs | Output folder | Approx. time |
|---|---|---|---|---|
| 1 | `FENEBALADSolutionBuild.py` | `data/alad_solution/` | `alad_solution_build/` | several minutes (not timed) |
| 2 | `FENEBALADSolution.py` | step 1 and `data/alad_vacuum/c7ax_frame.pkl` | `alad_solution_<protocol>_s<seed>/` | **very long; not validated** |

- `FENEBALADSolutionBuild.py` solvates the ALAD in a water box and equilibrates
  it with the solute's Ramachandran atoms tethered. It writes
  `alad_solvated_eq.pkl`, which the next script reads.
- `FENEBALADSolution.py` runs FENEB in solution. Arguments: `--protocol default|paper`,
  `--seed`, `--images`, `--iterations`, `--production-ps`. The first run
  builds and caches the product structure (about 10 ps of relaxation).
  **Not finished**: with 15 images and 5 ps of production per image, no
  iteration had completed after about 1.5 h, so the 100-iteration protocol is
  impractical on one workstation. Run it on a cluster, or reduce
  `--production-ps` and `--iterations` first.

## Run order at a glance

1. Cyclohexane: `FENEBCyclohexane.py`, then `FENEBCyclohexaneHarmonic.py` (reference, not validated).
2. Alanine in vacuo: `FENEBALADVacuumDefault.py`, then `FENEBALADVacuumBarrier.py`.
   Independent: `FENEBALADVacuumPaper.py`, `FENEBALADVacuumExtremes.py`.
3. Alanine in water: `FENEBALADSolutionBuild.py`, then `FENEBALADSolution.py` (not validated).

## Notes

- Scripts in `Scripts` run in the test suite, and those in `Long Scripts` run
  only when long tests are enabled.
- Some scripts read the output of others (see the tables). The test runner
  runs the entries in the order of `__scripts__.yaml`, so keep the order
  shown above.
- The DYFF model is no longer used here; all examples use the OPLS
  (`bookSmallExamples`) force field.
