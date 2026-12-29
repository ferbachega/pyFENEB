"""Shared set-up for the cyclohexane chair -> twist-boat FENEB examples:
system (OPLS-AA, bookSmallExamples), endpoints and initial band. Deterministic (minimizations
only), so 01_cyclohexane_feneb.py and 02_cyclohexane_harmonic_reference.py see identical
structures.

Why the twist-boat is NOT read from data/cyclohexane/cyclohexane_twistboat.xyz
directly: that file's hydrogens are labelled differently from the chair's
(axial/equatorial swapped on some carbons), so interpolating between the two
files drags hydrogens through each other. It is only used for its ring-torsion
targets; the twist-boat itself is grown from the chair by restrained
minimization, keeping the chair's labelling.

The force field is OPLS (parameter set "bookSmallExamples", the same one used
for the solvated ALAD case), a standard pDynamo3 parameter set shipped with the
code (parameters/forceFields/opls). Change OPLS_PARAMETER_SET below to use
another set.
"""
import os
from pathlib import Path

import numpy

import pBabel                                     # . before pMolecule (circular import)
from pBabel      import ImportSystem
from pCore       import Clone, Selection
from pMolecule   import RestraintModel, RestraintDihedral, RestraintEnergyModel, RestraintMultipleTether
from pMolecule.MMModel import MMModelOPLS
from pMolecule.NBModel import NBModelCutOff
from pSimulation import ConjugateGradientMinimize_SystemGeometry

from Definitions import dataPath, outPath

# . Force field parameter set (OPLS).
OPLS_PARAMETER_SET = "bookSmallExamples"
CYCLOHEXANE = Path(dataPath) / "cyclohexane"

RING     = [0, 3, 6, 9, 12, 15]       # . ring carbons of the chair (indices in cyclohexane_chair.mol)
NIMAGES  = 27                         # . images in the band (endpoints included); 15 leaves steps > 4 kT on the barrier (check Q3a)


def OutputDirectory(name):
    """outPath/<name>: created on demand."""
    path = Path(outPath) / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def RingTorsions(c):
    return [ c.Dihedral(RING[i], RING[(i+1)%6], RING[(i+2)%6], RING[(i+3)%6]) for i in range(6) ]


def _ToNumpy(c):
    return numpy.array([ [c[i, k] for k in range(3)] for i in range(c.rows) ])


def _FromNumpy(c, x):
    for i in range(c.rows):
        for k in range(3): c[i, k] = float(x[i, k])


def _Minimize(system, iterations=2000, tolerance=0.05):
    ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=iterations, logFrequency=0,
                                              rmsGradientTolerance=tolerance, log=None)


def BuildSystem():
    system = ImportSystem(str(CYCLOHEXANE / "cyclohexane_chair.mol"), log=None)
    system.label = "Cyclohexane"
    system.DefineMMModel(MMModelOPLS.WithParameterSet(OPLS_PARAMETER_SET), log=None)
    system.DefineNBModel(NBModelCutOff.WithDefaults())
    return system


def BuildEndpointsAndBand(system):
    """Returns (chair, twistBoat, initialCoordinates). `system` is left at
    the minimized chair. The twist-boat is superimposed on the chair
    (Kabsch on the ring carbons); interior images are tethered
    minimizations to linearly interpolated carbon positions, each started
    from the previous image."""
    _Minimize(system)
    chair = Clone(system.coordinates3)

    # . Twist-boat in the chair's own labelling.
    reference  = ImportSystem(str(CYCLOHEXANE / "cyclohexane_twistboat.xyz"), log=None)
    tbTorsions = RingTorsions(reference.coordinates3)
    work = Clone(system)
    for step in range(1, 11):
        restraints = RestraintModel(); work.DefineRestraintModel(restraints)
        for i, (t0, t1) in enumerate(zip(RingTorsions(chair), tbTorsions)):
            restraints["T%d" % i] = RestraintDihedral.WithOptions(
                point1=RING[i], point2=RING[(i+1)%6], point3=RING[(i+2)%6], point4=RING[(i+3)%6],
                energyModel=RestraintEnergyModel.Harmonic(t0 + (step / 10.0) * (t1 - t0), 0.5, period=360.0))
        _Minimize(work, iterations=500, tolerance=0.5)
    work.DefineRestraintModel(None)
    _Minimize(work)
    twistBoat = Clone(work.coordinates3)

    # . Superimpose on the chair.
    X = _ToNumpy(chair); Y = _ToNumpy(twistBoat)
    cx = X[RING].mean(0); cy = Y[RING].mean(0)
    U, S, Vt = numpy.linalg.svd((Y[RING] - cy).T @ (X[RING] - cx))
    D = numpy.diag([1, 1, numpy.sign(numpy.linalg.det(Vt.T @ U.T))])
    Y = (Y - cy) @ (Vt.T @ D @ U.T).T + cx
    _FromNumpy(twistBoat, Y)

    # . Initial band.
    initialCoordinates = [ Clone(chair) ]
    work = Clone(system)
    for n in range(1, NIMAGES - 1):
        t = n / (NIMAGES - 1.0)
        target = Clone(chair); _FromNumpy(target, (1 - t) * X + t * Y)
        restraints = RestraintModel(); work.DefineRestraintModel(restraints)
        restraints["tether"] = RestraintMultipleTether.WithOptions(
            selection=Selection.FromIterable(RING), reference=target,
            energyModel=RestraintEnergyModel.Harmonic(0.0, 2000.0))
        work.coordinates3 = Clone(initialCoordinates[-1])
        _Minimize(work, iterations=1000, tolerance=0.1)
        initialCoordinates.append(Clone(work.coordinates3))
    work.DefineRestraintModel(None)
    initialCoordinates.append(Clone(twistBoat))
    return chair, twistBoat, initialCoordinates
