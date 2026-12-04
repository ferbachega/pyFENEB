# 03 · Alanine dipeptide in vacuo, EasyHybrid defaults

Script: `03_alad_vacuum_default.py`.

## The system

Alanine dipeptide (AMBER) in vacuo, the case-1 system of Semelak et al. (2023).
The reaction goes from C7eq (reactant) to C7ax (product). The reaction
coordinate is the Cartesian x, y, z of the five Ramachandran atoms (AMBER mask
`5 7 9 15 17`).

This script uses the settings the EasyHybrid FENEB window opens with:

- initial band linear in the RCS, other atoms from the reactant;
- optimizer FIRE with automatic step;
- improved tangent, full projection, component RMS force;
- Langevin dynamics at 300 K, 1 fs step, collision frequency 25 ps⁻¹;
- 5 ps equilibration and 5 ps production per image and iteration;
- force tolerance 2.0 kJ/(mol Å), convergence window of 10 iterations, up to 100
  iterations; the profile is averaged over the last 20 iterations.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 03_alad_vacuum_default.py --seed 1
```

Options: `--seed`, `--images` (15), `--iterations` (100), `--production-ps` (5),
`--collision`, `--tolerance`, `--window`, `--no-align`, `--tag`.

It takes about 2 minutes. The folder is `generatedFiles/easyhybrid_default_s1/`.

## Expected result

- The run does **not** converge in 100 iterations.
- Barrier at the last iteration: **8.80 kcal/mol** (image 8).
- Mean barrier over the last 20 iterations: **8.38 ± 0.68 kcal/mol**.

## Analysing in EasyHybrid

Open **Analysis > FENEB Analysis** and open `easyhybrid_default_s1/`. Set
**View > Energy unit** to kcal/mol.

- **Summary**: the run is not converged; check the final force and the barrier.
- **Convergence**: the force and the displacement should fall over the first
  iterations and then level off around the tolerance. A level that stays above
  the tolerance means the run did not converge.
- **Profile**: the default range is the last 20 iterations. Use **Suggest start**
  to check whether the barrier is still drifting. Its error is the statistical
  one from the block bootstrap.
- **Path**: the band in the RCS. The product end should be near C7ax, with phi
  about 68 and psi about -55.
- **Images**: the barrier is at image 8. Check the overlap column: low overlap
  between neighbouring windows means the spacing is too coarse.
- **Compare**: add tutorial 05's run with **File > Add run to compare...** to
  compare the two protocols on the same physics.

## Notes

The run is not converged, so use the mean over the last 20 iterations and its
error, not a single value.
