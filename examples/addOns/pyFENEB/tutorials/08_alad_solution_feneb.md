# 08 · FENEB of alanine dipeptide in water

Script: `08_alad_solution_feneb.py`. Run it **after** tutorial 07.

> **Not validated, and very long.** With 15 images and 5 ps of production per
> image, no iteration had finished after about 1.5 hours on one workstation. Run
> it on a cluster, or reduce `--production-ps` and `--iterations` first.

## The system and the protocols

The same RCS as the vacuum cases: the Cartesian x, y, z of the five Ramachandran
atoms. The reactant is the solvated C7eq system from tutorial 07. The product is
the vacuum C7ax frame placed in the solvated system, with the water relaxed and
the solute frozen.

Two protocols:

- `--protocol default`: the EasyHybrid window defaults (tutorial 03): FIRE,
  improved tangent, full projection, alignment on, no endpoint optimization.
- `--protocol paper`: the closest to the original formulation (tutorial 05):
  endpoints optimized on the free-energy surface first, paper optimizer, per-atom
  projection.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 08_alad_solution_feneb.py --protocol default --seed 1
```

Output: `generatedFiles/alad_solution_<protocol>_s<seed>/`. For a quick test, use
fewer iterations and less production time:

```bash
python3 -u 08_alad_solution_feneb.py --protocol default --seed 1 --iterations 5 --production-ps 0.5
```

The first run caches the product structure, which takes about 10 ps of relaxation.

## Expected result

No validated numbers yet.

## Analysing in EasyHybrid

Analyse it the same way as tutorial 03: **Analysis > FENEB Analysis**, open the
run folder, and read **Convergence** first. Water makes the force noisier, so
expect larger error bars in **Profile** and use **Suggest start** before you
trust the barrier. The **Compare** tab helps to put the two protocols side by side.
