# pyFENEB examples

For a step-by-step guide to each example, and to analysing the results in the
EasyHybrid **FENEB Analysis** window, see [tutorials/README.md](tutorials/README.md).

Examples of the FENEB add-on (`addOns.pyFENEB`). Each script is named `0X_name.py`
and is listed in `__scripts__.yaml`, so the pDynamo test runner can run them. The
header of each script documents the method, the parameters you can change and the
expected output.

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
python3 -u 01_cyclohexane_feneb.py
```

The FENEB runs print one line per iteration to the terminal while they go on
(max force, averaged force, displacement, free energies). The same lines go to
`output.log`. To silence the terminal, set `progress=False` in the script.

Input files are read from `data/`. Generated files go to
`$PDYNAMO3_SCRATCH/examples-3.1.2/addOns/pyFENEB/generatedFiles/<folder>/`
(`outPath` in `Definitions.py`). Each script writes its own `output.log`.

## Scripts and run order

Run the scripts in the order below. The number is the order; the `__scripts__.yaml`
file lists them in the same order. Groups are independent of each other, except
where a step says it reads an earlier output.

| Order | Script | System | What it computes | Needs | Output folder | Approx. time |
|---|---|---|---|---|---|---|
| 01 | `01_cyclohexane_feneb.py` | cyclohexane, OPLS, vacuum | FENEB chair to twist-boat | `data/cyclohexane/` | `feneb/` | ~1 min (15 cores) |
| 02 | `02_cyclohexane_harmonic_reference.py` | same | NEB and harmonic reference | nothing | `reference/` | minutes |
| 03 | `03_alad_vacuum_default.py` | alanine dipeptide, AMBER, vacuum | FENEB with the EasyHybrid defaults | `data/alad_vacuum/` | `easyhybrid_default_s<seed>/` | ~2 min |
| 04 | `04_alad_vacuum_barrier.py` | same | free-energy profile of run 03 | output of 03 (seed 1) | printed | seconds |
| 05 | `05_alad_vacuum_paper.py` | same | FENEB with the protocol of Semelak et al. (2023) | `data/alad_vacuum/` | `paper<tag>/` | ~2 min |
| 06 | `06_alad_vacuum_extremes.py` | same | (phi, psi) scan to locate C7eq and C7ax | `data/alad_solution/` | `alad_vacuum_phipsi_scan/` | long (18 x 18 minimizations) |
| 07 | `07_alad_solution_build.py` | alanine dipeptide in water, OPLS, 28 Å box | solvation and equilibration | `data/alad_solution/` | `alad_solution_build/` | ~8 min |
| 08 | `08_alad_solution_feneb.py` | same | FENEB in solution | 07 and `data/alad_vacuum/c7ax_frame.pkl` | `alad_solution_<protocol>_s<seed>/` | very long; **not validated** |

Script 02 is a reference, and its numbers are **not validated** with OPLS yet.
Script 08 is not validated, and one workstation cannot finish its protocol (see below).
`FENEBCyclohexaneCommon.py` is a helper module imported by 01 and 02. It is not run directly.

## The systems and the expected results

### Cyclohexane, chair to twist-boat (01, 02)

Cyclohexane in vacuum, OPLS (`bookSmallExamples`). The band runs from the chair
to the twist-boat; the barrier is the highest point of the free-energy profile.

Expected with script 01 (default settings, several runs):
- converges in 18 to 28 iterations (values from different runs of the same script);
- barrier (image 9): 88.4 to 89.1 kJ/mol (documented value 88.5 ± 0.7 kJ/mol);
- twist-boat: 60.2 to 60.6 kJ/mol.

Script 02 is only a reference. Its Baker saddle point is not a saddle with OPLS
(0 imaginary modes, 123.5 kJ/mol above the chair), so do not use its numbers yet.

### Alanine dipeptide in vacuo (03, 04, 05, 06)

Alanine dipeptide (AMBER) in vacuo. The reaction coordinate is the pair of
backbone dihedrals (phi, psi) as Cartesian restraints. The two relevant minima
are C7eq (phi about -90, psi about 70) and C7ax (phi about 68, psi about -55).
The profile goes from C7eq (reactant) to C7ax (product).

- **03** (EasyHybrid defaults, seed 1, 100 iterations). Expected: the run does not
  converge in 100 iterations, with a barrier of 8.80 kcal/mol at the last
  iteration and 8.38 ± 0.68 kcal/mol as the mean of the last 20 (image 8).
- **04** reads the output of 03 and prints the profile statistics. Expected: the
  same numbers as 03, 8.80 kcal/mol (last iteration) and 8.38 ± 0.20 kcal/mol
  (profile over the last 20 iterations).
- **05** (paper protocol, seed 1). Expected: it does not converge in 100
  iterations, with a barrier of about
  10.1 ± 2.1 kcal/mol over the last 20 iterations (image 7). Those values come from
  an earlier run, so repeat it before comparing.
- **06** scans the (phi, psi) surface. Expected: the deepest cell is (4, 12),
  phi -90, psi 70, at -111.4 kJ/mol (C7eq, restraint off). The stored C7ax frame
  (`data/alad_vacuum/c7ax_frame.pkl`) is a real minimum that relaxes to phi 68.5,
  psi -55.0, at -105.6 kJ/mol (C7eq -116.2 kJ/mol with the same free minimization).
  The scan alone does not identify C7ax; see the script docstring.

### Alanine dipeptide in water (07, 08)

The same molecule in a periodic 28 Å box of OPLS water.

- **07** builds the box, solvates the molecule and equilibrates it with the
  Ramachandran atoms tethered. Expected: 722 waters and 22 solute atoms, density
  994.8 kg/m³, about 8 minutes on one workstation.
- **08** runs FENEB in solution from the C7eq structure of 07 to the C7ax frame.
  **Not finished**: with 15 images and 5 ps of production per image, no iteration
  had completed after about 1.5 h. Run it on a cluster, or reduce
  `--production-ps` and `--iterations` first. The first run caches the product
  structure (about 10 ps of relaxation).

## Notes

- Scripts in `Scripts` run in the test suite, and those in `Long Scripts` run
  only when long tests are enabled.
- Some scripts read the output of others (see the table). Keep the order above.
- The DYFF model is no longer used here; all examples use the OPLS
  (`bookSmallExamples`) force field.
- The FENEB runs print one line per iteration to the terminal while they go on
  (max force, averaged force, displacement, free energies). The same lines go to
  `output.log`. To silence the terminal, set `progress=False` in the script.
- Input files are read from `data/`. Generated files go to
  `$PDYNAMO3_SCRATCH/examples-3.1.2/addOns/pyFENEB/generatedFiles/<folder>/`.
  Each script writes its own `output.log`.
