# FENEB tutorials

One tutorial per example script, in run order. Each one explains the system,
how to run the script, what it writes, and how to read the results in the
EasyHybrid **FENEB Analysis** window.

| Tutorial | Script | System |
|---|---|---|
| [01 cyclohexane FENEB](01_cyclohexane_feneb.md) | `01_cyclohexane_feneb.py` | cyclohexane, chair to twist-boat |
| [02 cyclohexane reference](02_cyclohexane_harmonic_reference.md) | `02_cyclohexane_harmonic_reference.py` | same, NEB and harmonic reference (not validated) |
| [03 alanine vacuum, default](03_alad_vacuum_default.md) | `03_alad_vacuum_default.py` | alanine dipeptide in vacuo, EasyHybrid defaults |
| [04 alanine vacuum, barrier](04_alad_vacuum_barrier.md) | `04_alad_vacuum_barrier.py` | barrier of the run of 03 |
| [05 alanine vacuum, paper](05_alad_vacuum_paper.md) | `05_alad_vacuum_paper.py` | alanine dipeptide in vacuo, protocol of Semelak et al. (2023) |
| [06 alanine vacuum, extremes](06_alad_vacuum_extremes.md) | `06_alad_vacuum_extremes.py` | (phi, psi) scan for C7eq and C7ax |
| [07 alanine solution, build](07_alad_solution_build.md) | `07_alad_solution_build.py` | alanine dipeptide in water, system build |
| [08 alanine solution, FENEB](08_alad_solution_feneb.md) | `08_alad_solution_feneb.py` | FENEB in water (not validated) |

## Analysing a run in EasyHybrid

The steps are the same for every tutorial:

1. Open **Analysis > FENEB Analysis**.
2. **File > Open run folder...** (`Ctrl+O`) and choose the run folder, the one that
   contains `feneb_history.jsonl` (or `output.log` and `feneb.restart` for older runs).
3. Read the tabs from left to right: **Summary**, **Convergence**, **Profile**,
   **Path**, **Images** and **Compare**.
4. **View > Energy unit** switches between kcal/mol and kJ/mol.
5. **File > Export report...**, **Export profile (CSV)...** and **Export images...**
   save the results.

The analysis window also reads a run while it is still going: enable
**View > Follow a running job**.

Run folders are created under
`$PDYNAMO3_SCRATCH/examples-3.1.2/addOns/pyFENEB/generatedFiles/<folder>/`.
