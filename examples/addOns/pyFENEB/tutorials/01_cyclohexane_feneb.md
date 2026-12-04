# 01 · Cyclohexane, chair to twist-boat (FENEB)

Script: `01_cyclohexane_feneb.py` (from the `examples/addOns/pyFENEB` folder).

## The system

Cyclohexane in vacuo, OPLS-AA force field (`bookSmallExamples`), at 300 K. The
reaction goes from the chair to the twist-boat conformation.

The reaction coordinate space (RCS) is the Cartesian x, y, z of the six ring
carbons, so the band has 18 dimensions (`FENEBCoordinate.MultipleTether`). The
initial band is a linear interpolation between the chair and the twist-boat.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 01_cyclohexane_feneb.py
```

It takes about a minute on 15 cores. The terminal shows one line per iteration
(max image force, averaged force, displacement, free energies). The same lines
go to `output.log`.

Parameters at the top of the script:

- `MAXIT` (300): maximum number of iterations.
- `K_TETHER` (1000): tether force constant in kJ mol⁻¹ Å⁻². Keep it near 1000.
  With 200 the barrier comes out about 12 kJ/mol too low.

## Output

The run folder is `generatedFiles/feneb/` (under the scratch path). It contains:

- `feneb_history.jsonl`: one record per iteration, read by the analysis window;
- `output.log`: the same information as text;
- `feneb.restart`: the state to continue the run;
- `summary.pkl` and the trajectories.

## Expected result

- Convergence in **18 to 28 iterations** (depends on the run; the default
  criterion is 1.5 kJ mol⁻¹ Å⁻¹ over a window of 10).
- Barrier at image 9: **88.4 to 89.1 kJ/mol** relative to the chair (documented:
  88.5 ± 0.7 kJ/mol).
- Twist-boat: **60.2 to 60.6 kJ/mol**.

## Analysing in EasyHybrid

Open **Analysis > FENEB Analysis** and open the run folder `feneb/`.

- **Summary**: the number of iterations, the convergence status, and the final
  barrier. The barrier should be near 88 to 89 kJ/mol.
- **Convergence**: the perpendicular force, the RMS displacement and the band
  length. The force should fall below the tolerance line and then level off.
  If the force keeps rising, the band is not converging.
- **Profile**: the free-energy profile along the band, averaged over a range of
  iterations. The default is the last 20. Use **Last 20** to reset the range, or
  **Suggest start** to find the first iteration after which the barrier no longer
  drifts beyond its error. Only the stationary part should be averaged.
- **Path**: the band in the RCS at the last iteration, and the distance travelled
  by each image.
- **Images**: one row per image, with its position `s`, free energy `A`, its
  standard error, the 95% interval, the overlap with the next window, and the
  force. The barrier is the highest image (9).
- **Compare**: add other runs with **File > Add run to compare...** to compare
  the barriers and the last forces.

To view the band as structures, select images in the **Images** tab and use
**Import structures...**. The window imports them as an EasyHybrid object,
where you can check the path visually.

## Notes

- The tether constant, the band scheme and the tolerance were tuned for the
  former DYFF surface. They still work with OPLS, but check them if you change
  the force field (see tutorial 02).
- The twist-boat endpoint is a minimum of this force field.
