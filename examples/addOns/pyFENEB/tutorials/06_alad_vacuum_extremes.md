# 06 · Locating the C7eq and C7ax extremes (phi, psi scan)

Script: `06_alad_vacuum_extremes.py`. It is a **long** script: 18 × 18
minimizations.

## What it does

Instead of trusting literature values for the two minima, the script maps the
(phi, psi) potential energy surface of this system and force field. For each grid
point, phi and psi are restrained to the grid values and the structure is
minimized. The two deepest basins are read off the grid.

The result is already in `data/alad_vacuum/` (`c7eq_frame.pkl`, `c7ax_frame.pkl`),
which tutorials 03 to 05 use. The script is kept for reproducibility.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 06_alad_vacuum_extremes.py
```

Parameters at the top of the script: the grid (`DMIN`, `DINCRE`, `NSTEPS`), the
restraint constant `KSCAN` (kJ mol⁻¹ deg⁻², period 360) and the minimization
settings.

Output: `generatedFiles/alad_vacuum_phipsi_scan/`, with `energies.dat` and one
frame per grid point (`frame<i>_<j>.pkl`). The grid index `(i, j)` maps to
phi = DMIN + i·DINCRE and psi = DMIN + j·DINCRE.

## Expected result (OPLS, default grid)

- Cell **(4, 12)**, phi -90, psi 70, is the deepest minimum: **C7eq, -111.4 kJ/mol**
  with the restraint off.
- The stored C7ax frame relaxes freely to phi 68.5, psi -55.0, at
  **-105.6 kJ/mol**. With the same free minimization, C7eq is -116.2 kJ/mol.
- The scan alone does not identify C7ax. Cell (12, 5), phi 70, psi -70, is not a
  minimum of the restrained scan; its frame relaxes to another basin. That is why
  the C7ax frame was taken from a free minimization.

## Analysing in EasyHybrid

The scan does not write a FENEB run, so **FENEB Analysis** does not apply to it.
To inspect the frames, open them in EasyHybrid as structures, for example the
C7eq frame `c7eq_frame.pkl` from `data/alad_vacuum/`, and compare the energies in
`energies.dat` with the values above.
