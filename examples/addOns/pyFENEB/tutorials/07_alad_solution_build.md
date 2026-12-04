# 07 · Alanine dipeptide in water, system build

Script: `07_alad_solution_build.py`. It builds the solvated system used by tutorial 08.

## The system

Alanine dipeptide in water with OPLS-AA, in a periodic 28 Å box, built with the
pDynamo3 solvation tools (the same steps as the `aSmallProtein` example):

1. a 28 Å cubic box of water, minimized and equilibrated for 10 ps Langevin;
2. solvation by superposition of the vacuum alanine dipeptide
   (`data/alad_solution/bALA_eq_OPLS.pkl`);
3. minimization of the water with the solute frozen, then of the whole system;
4. 20 ps Langevin equilibration at 300 K, with the solute free.

## Running it

```bash
cd $PDYNAMO3_HOME/examples/addOns/pyFENEB
python3 -u 07_alad_solution_build.py
```

It takes about 8 minutes on one workstation. The folder is
`generatedFiles/alad_solution_build/`. The file to keep is
`alad_solvated_eq.pkl`, the starting point of tutorial 08.

## Expected result

- **722 waters** and 22 solute atoms.
- Density **994.8 kg/m³**.

## Differences from the paper

The paper uses 1469 waters, 100 ps of heating and 50 ps of NPT. This script
uses no periodic boundary and no NPT density relaxation, because the solvation
tools build a finite droplet. The density is reported as a check.

## Analysing in EasyHybrid

The build does not write a FENEB run. To check the system, open
`alad_solvated_eq.pkl` in EasyHybrid, and check that the water fills the
droplet and that the solute is in the centre.
