# pyFENEB

Implementation of the FENEB (Free Energy Nudged Elastic Band) method for
pDynamo3: reaction paths optimized in a reaction-coordinate space with
restrained Langevin dynamics per image.

Based on Semelak, Zeida, Foglia & Estrin, J. Chem. Theory Comput. (2023).

## Contents

- `addOns/pyFENEB/`: the package (`FENEBCoordinate`, `Band`, `ImageSampler`,
  `FIREOptimizer`, `FENEBOptimize`, `MeanForce`, `FENEBAnalysis`). It depends
  only on the pDynamo3 core (`pCore`, `pBabel`, `pMolecule`, `pSimulation`,
  `pScientific`).
- `examples/addOns/pyFENEB/`: runnable examples (cyclohexane and alanine
  dipeptide in vacuo and in water), with input data and a README that gives the
  run order. Listed in `__scripts__.yaml` for the pDynamo test runner.

## Installation

Copy both folders into a pDynamo3 tree, keeping the layout:

```
pDynamo3/addOns/pyFENEB/             <- addOns/pyFENEB
pDynamo3/examples/addOns/pyFENEB/    <- examples/addOns/pyFENEB
```

The EasyHybrid repository uses this package as a submodule of `pdynamo3-eh`.

## License

GPL-3.0-or-later (see `LICENSE`), the same license as pDynamo3 and EasyHybrid.

## Status

Under development. The cyclohexane and alanine (vacuum) examples run; the FENEB
run in solution is not yet validated for production (see the examples README).
