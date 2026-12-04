#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 2 (ALAD in aqueous solution, OPLS-AA + TIP3P-type water), built with
pDynamo3's own solvation tools (the same steps as examples/aSmallProtein):

  1. water box: 28 A cubic box of water.mol, minimized and 10 ps Langevin
     (as aSmallProtein/MakeSolventBox.py);
  2. solvation by superposition of the vacuum ALAD (data/alad_solution/bALA_eq_OPLS.pkl);
  3. minimization of the water with the solute frozen, then of everything;
  4. 20 ps Langevin equilibration at 300 K, solute free.

Result: a solvated system of about 700 waters, written to
outPath/alad_solution_build/alad_solvated_eq.pkl. It is the starting point of
the FENEB runs in 08_alad_solution_feneb.py.

Deviations from the paper's protocol (paper: 1469 waters, 100 ps heating and
50 ps NPT): no periodic boundary and no NPT density relaxation, because the
pDynamo solvation tools build a finite droplet (as the aSmallProtein example
does). The density of the droplet is reported as a check.
"""
import os

import pBabel                                           # . before pMolecule
from pBabel     import ImportSystem
from pCore      import Clone, Pickle, Selection, TextLogFileWriter, Unpickle
from pMolecule  import RestraintEnergyModel, RestraintModel, RestraintMultipleTether
from pMolecule.MMModel  import MMModelOPLS
from pMolecule.NBModel  import NBModelCutOff
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pScientific.Symmetry      import CrystalSystemCubic, SymmetryParameters
from pSimulation import (BuildSolventBox, ConjugateGradientMinimize_SystemGeometry,
                         LangevinDynamics_SystemGeometry, SolvateSystemBySuperposition, SystemDensity)

from Definitions import dataPath, outPath

WATER  = os.path.join(dataPath, "alad_solution", "water.mol")
SOLUTE = os.path.join(dataPath, "alad_solution", "bALA_eq_OPLS.pkl")
OUT    = os.path.join(outPath, "alad_solution_build")
os.makedirs(OUT, exist_ok=True)

BOX      = 28.0
DENSITY  = 1000.0
MD       = dict(collisionFrequency=25.0, temperature=300.0, timeStep=0.001)

log = TextLogFileWriter.WithOptions(path=os.path.join(OUT, "build.log"))
log.Header()

# . 1. Water box.
mmWater = MMModelOPLS.WithParameterSet("bookSmallExamples")
nbModel = NBModelCutOff.WithDefaults()
molecule = ImportSystem(WATER)
symmetry = SymmetryParameters()
symmetry.SetCrystalParameters(BOX, BOX, BOX, 90.0, 90.0, 90.0)
solvent = BuildSolventBox(CrystalSystemCubic(), symmetry, molecule, DENSITY)
solvent.label = "Water box"
solvent.DefineMMModel(mmWater)
solvent.DefineNBModel(nbModel)
ConjugateGradientMinimize_SystemGeometry(solvent, maximumIterations=200, logFrequency=1, rmsGradientTolerance=10.0)
ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed(517151))
LangevinDynamics_SystemGeometry(solvent, logFrequency=100, normalDeviateGenerator=ndg, steps=10000, **MD)
solvent.Energy()
log.Paragraph("Water box: {} molecules, density {:.1f} kg m^-3.".format(
    len(solvent.atoms) // 3, SystemDensity(solvent)))

# . 2. Solute: the vacuum ALAD with its OPLS model (no counter-ions: neutral).
solute = Unpickle(SOLUTE)
solute.DefineRestraintModel(None)   # . the saved solute carries an empty restraint model that breaks the merge
solute.Energy()
solute.DefineNBModel(nbModel)

# . 3. Solvation by superposition.
solution = SolvateSystemBySuperposition(solute, solvent, reorientSolute=False)
solution.label = "Solvated ALAD"
solution.DefineNBModel(nbModel)
nSolute = len(solute.atoms)
nWater  = (len(solution.atoms) - nSolute) // 3
log.Paragraph("Solvated system: {} atoms ({} waters + {} solute).".format(len(solution.atoms), nWater, nSolute))

# . 4. Minimization: water first with the solute frozen, then everything.
fixedAtoms = Selection.FromIterable(range(nSolute))
solution.freeAtoms = fixedAtoms.Complement(upperBound=len(solution.atoms))
ConjugateGradientMinimize_SystemGeometry(solution, maximumIterations=200, logFrequency=1, rmsGradientTolerance=10.0)
solution.freeAtoms = None
ConjugateGradientMinimize_SystemGeometry(solution, maximumIterations=200, logFrequency=1, rmsGradientTolerance=10.0)

# . 5. Equilibration at 300 K. The five Ramachandran atoms (the RCS) are tethered to their
#    starting positions, so the solute stays in the C7eq basin while the water relaxes.
#    Without this, a 20 ps free run drifted psi from +68 to -8 degrees (checked).
RCS = [4, 6, 8, 14, 16]
restraintModel = RestraintModel()
solution.DefineRestraintModel(restraintModel)
restraintModel["RCS"] = RestraintMultipleTether.WithOptions(
    selection=Selection.FromIterable(RCS), reference=Clone(solution.coordinates3),
    energyModel=RestraintEnergyModel.Harmonic(0.0, 1046.0))
ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed(517152))
LangevinDynamics_SystemGeometry(solution, logFrequency=1000, normalDeviateGenerator=ndg, steps=20000, **MD)
energy = solution.Energy()
solution.DefineRestraintModel(None)   # . keep only the water-relaxed structure; the band restrains later
log.Paragraph("Final energy {}; droplet density {:.1f} kg m^-3 (periodic density not relaxed).".format(
    energy, SystemDensity(solution)))
Pickle(os.path.join(OUT, "alad_solvated_eq.pkl"), solution)
log.Footer()
log.Close()
print("written", os.path.join(OUT, "alad_solvated_eq.pkl"))
