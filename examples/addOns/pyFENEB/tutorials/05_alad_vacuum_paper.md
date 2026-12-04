# 05 · Alanine dipeptide in vacuo, paper protocol

Script: `05_alad_vacuum_paper.py`. It uses the authors' own AMBER inputs.

## The system

The same case as tutorial 03: alanine dipeptide in vacuo, C7eq to C7ax, with the
five Ramachandran atoms as the RCS. The inputs are the tutorial files of the
MALBECC FENEB repository (`data/alad_vacuum/amber_tutorial/`).

Settings that follow the paper (Semelak et al., 2023):

- the bias is `½ kref Δx²`; with pDynamo3's convention `k = kref/2`. The band
  uses kref = 500 kcal/(mol Å²);
- Langevin dynamics, γ = 5 ps⁻¹, 300 K, 1 fs step, velocities redrawn each segment;
- 10 ps per iteration, the first 5 ps discarded;
- the two extremes are free-energy minimized first, until the gradient is below
  2.5 kcal/(mol Å);
- 15 images, linear interpolation between the optimized extremes;
- the paper's optimizer and the per-atom projection, with the step rule and tangent
  of the paper.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 05_alad_vacuum_paper.py --seed 1
```

It takes about 2 minutes. The folder is `generatedFiles/paper<tag>/`. Use `--tag`
to keep several runs apart.

## Expected result

- The run does **not** converge in 100 iterations.
- Barrier over the last 20 iterations: about **10.1 ± 2.1 kcal/mol** (image 7).
  These values come from an earlier run; repeat it before comparing.

## Analysing in EasyHybrid

Open **Analysis > FENEB Analysis** and open the run folder.

- **Convergence**: compare the force curve with tutorial 03. The paper protocol
  takes a different path to the same barrier region, so its curves differ.
- **Profile**: check whether the barrier still drifts; use **Suggest start**.
- **Path**: the band should move from C7eq to C7ax. Check the endpoints.
- **Compare**: add the run of tutorial 03 with **File > Add run to compare...**.
  Compare the barriers and their errors, not single values.
- **Images**: the overlap column shows how well neighbouring windows sample each
  other.

Use **View > Energy unit** to switch the unit.
