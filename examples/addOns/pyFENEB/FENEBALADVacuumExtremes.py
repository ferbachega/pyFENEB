#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""FENEB example, case 1 (ALAD in vacuo): locate the C7eq and C7ax extremes.

The paper (Semelak et al. 2023) cites literature values for the two minima.
Rather than trust a possibly force-field-dependent literature number, this
script maps the (phi, psi) potential energy surface of THIS system and force
field with a coarse relaxed 2D scan: for each grid point, the phi and psi
dihedrals are restrained to the grid values and the structure is minimized.
The two deepest basins are then read off the grid.

The result of this scan (c7eq_frame.pkl, c7ax_frame.pkl) is already in
data/alad_vacuum/, which the other ALAD examples read. This script is kept for
reproducibility; it does 18 x 18 minimizations, so it is a Long Script.

Parameters you can change (below): the scan grid (DMIN, DINCRE, NSTEPS), the
restraint force constant (KSCAN, in kJ mol-1 deg-2, period 360) and the
minimization settings.

Output: outPath/alad_vacuum_phipsi_scan/ (energies.dat and one frame per grid
point, frame<i>_<j>.pkl). The grid index i, j maps to phi = DMIN + i*DINCRE and
psi = DMIN + j*DINCRE.

Result with the default grid (OPLS, bookSmallExamples), checked 2026-12-03:
  * cell (4, 12), phi -90, psi 70, is the deepest minimum (C7eq, -111 kJ/mol
    with the restraint off).
  * cell (12, 5), phi 70, psi -70, is NOT a minimum of the restrained scan: its
    frame relaxes freely to phi -67, psi -42 (a different basin). So this scan
    does not identify C7ax by itself.
  * the C7ax frame in data/alad_vacuum/c7ax_frame.pkl is a real minimum: it
    relaxes freely to phi 68.5, psi -55.0, with E = -105.6 kJ/mol (C7eq:
    -116.2 kJ/mol). The other examples use that frame.
"""
import os

import pBabel  # noqa: F401  (pBabel before pMolecule, as in the other examples)
from pCore          import Clone, Pickle, Unpickle
from pMolecule      import RestraintDihedral, RestraintEnergyModel, RestraintModel
from pSimulation    import ConjugateGradientMinimize_SystemGeometry

from Definitions import dataPath, outPath

# . Parameters you can change.
DMIN   = -170.0
DINCRE = 20.0
NSTEPS = 18
KSCAN  = 4000.0
PHI    = (4, 6, 8, 14)      # . C-N-CA-C (0-based atoms)
PSI    = (6, 8, 14, 16)     # . N-CA-C-N

folder = os.path.join(outPath, "alad_vacuum_phipsi_scan")
os.makedirs(folder, exist_ok=True)

system = Unpickle(os.path.join(dataPath, "alad_solution", "bALA_eq_OPLS.pkl"))
system.DefineRestraintModel(None)
start = Clone(system.coordinates3)

energies = open(os.path.join(folder, "energies.dat"), "w")
energies.write("# i j phi_target psi_target energy_kJ_mol\n")
for i in range(NSTEPS):
    system.coordinates3 = Clone(start)                 # . each row starts from the reactant
    for j in range(NSTEPS):
        phiT = DMIN + i * DINCRE
        psiT = DMIN + j * DINCRE
        restraints = RestraintModel()
        system.DefineRestraintModel(restraints)
        restraints["phi"] = RestraintDihedral.WithOptions(
            point1=PHI[0], point2=PHI[1], point3=PHI[2], point4=PHI[3],
            energyModel=RestraintEnergyModel.Harmonic(phiT, KSCAN, period=360.0))
        restraints["psi"] = RestraintDihedral.WithOptions(
            point1=PSI[0], point2=PSI[1], point3=PSI[2], point4=PSI[3],
            energyModel=RestraintEnergyModel.Harmonic(psiT, KSCAN, period=360.0))
        ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=1000, logFrequency=0,
                                                 rmsGradientTolerance=0.1, log=None)
        E = system.Energy(log=None)
        # . Energy without the restraints, for the basin depths.
        system.DefineRestraintModel(None)
        Eu = system.Energy(log=None)
        system.DefineRestraintModel(restraints)
        energies.write("{} {} {:.1f} {:.1f} {:.4f}\n".format(i, j, phiT, psiT, Eu))
        Pickle(os.path.join(folder, "frame{}_{}.pkl".format(i, j)), Clone(system.coordinates3))
    energies.flush()
energies.close()
system.DefineRestraintModel(None)

print("Scan written to", folder)
print("Read energies.dat and find the two deepest, well-separated minima.")
print("With the default grid, cell (4, 12) (phi -90, psi 70) is the C7eq minimum.")
print("Cell (12, 5) is not a minimum of this restrained scan; to identify C7ax, minimize")
print("freely from the frames of the candidate cells (see the docstring). The frame used")
print("by the other examples is data/alad_vacuum/c7ax_frame.pkl. To use the C7eq frame from")
print("this scan instead of the stored one:")
print("  cp {}/frame4_12.pkl c7eq_frame.pkl".format(folder))
