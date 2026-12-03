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

The package runs on a pDynamo3 tree. Install it into one with the included
script (it copies both folders and, with `--check`, runs a quick test):

```bash
# with the pDynamo3 environment variables already set (PDYNAMO3_HOME, PDYNAMO3_PARAMETERS,
# PDYNAMO3_SCRATCH, PYTHONPATH)
python3 install_pyfeneb.py /path/to/pDynamo3 --check
```

The script installs into:

```
<pDynamo3>/addOns/pyFENEB/             <- addOns/pyFENEB
<pDynamo3>/examples/addOns/pyFENEB/    <- examples/addOns/pyFENEB
```

Files of the same names in those folders are replaced; nothing else in the tree is touched.
The `--check` run takes about one minute and prints a barrier of about 88 kJ/mol
(values change with the random seed; the example is converged when the window criterion is met).

The EasyHybrid repository uses this package from `src/pdynamo3-eh`.

## License

GPL-3.0-or-later (see `LICENSE`), the same license as pDynamo3 and EasyHybrid.

## Status

Version 0.1.0. The cyclohexane and alanine (vacuum) examples run; the FENEB run in
solution is not yet validated for production (see the examples README).
