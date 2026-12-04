#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""FENEB example: cyclohexane chair -> twist-boat (OPLS-AA, vacuum, 300 K).

The reaction coordinate space (RCS) is the Cartesian x, y, z of the six ring
carbons (FENEBCoordinate.MultipleTether, 18 dimensions), the formalism of
Semelak et al. (2023). The band starts from a linear interpolation between the
chair and the twist-boat, and FENEB_Optimize relaxes it with restrained
Langevin dynamics per image.

Typical result (OPLS, bookSmallExamples): about 1 minute on 15 cores, converged in
28 iterations (the default tolerance criterion, 1.5 kJ/mol/A, window 10).
  barrier (image 9)  88.5 +/- 0.7 kJ/mol relative to the chair
  twist-boat         60.3 +/- 0.7 kJ/mol
The twist-boat endpoint is a true minimum of this force field (61.99 kJ/mol above
the chair minimum, unchanged by an unrestrained minimization).
Note: the tether constant, the band scheme and the tolerance below were tuned
for the former DYFF surface (barrier 57 kJ/mol); they are kept, but should be
re-checked for OPLS (see 02_cyclohexane_harmonic_reference.py).

Parameters you can change (below):
  MAXIT     maximum number of FENEB iterations.
  K_TETHER  tether force constant, kJ mol-1 A-2 (pDynamo E = k r^2). With k = 200
            the half-chair window is bimodal and the barrier comes out ~12 kJ/mol
            too low, so keep k near 1000.

Other settings that matter:
  * improved tangent; with bandScheme="coupled" also springForceConstant = 300
    (with the bisector tangent the images drain out of the barrier region);
  * FIRE step settings are automatic (AutomaticFIREOptions);
  * forceTolerance 1.5 with convergenceWindow 10 and displacementTolerance 0.002.

Output: outPath/feneb (output.log, summary.pkl, feneb.restart, trajectories).
"""
from FENEBCyclohexaneCommon import BuildEndpointsAndBand, BuildSystem, NIMAGES, OutputDirectory, RING, RingTorsions

from pCore          import Pickle, TextLogFileWriter
from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize

# . Parameters you can change.
MAXIT    = 300
K_TETHER = 1000.0

out    = OutputDirectory("feneb")
system = BuildSystem()
chair, twistBoat, initialCoordinates = BuildEndpointsAndBand(system)

coordinate = FENEBCoordinate.MultipleTether("RC1", RING, K_TETHER, chair)
images     = [ coordinate.ValueFromCoordinates(c) for c in initialCoordinates ]

log = TextLogFileWriter.WithOptions(path=str(out / "output.log"))
log.Header()

report = FENEB_Optimize(system, [coordinate], images, progress=True, initialCoordinates=initialCoordinates,
                         maxIterations=MAXIT, equilibrationSteps=1000, productionSteps=10000,
                         timeStep=0.001, temperature=300.0, collisionFrequency=25.0,
                         springForceConstant=300.0, forceTolerance=1.5,
                         convergenceWindow=10, displacementTolerance=0.002, profileAveragingIterations=20,
                         restartFile=str(out / "feneb.restart"), trajectoryDirectory=str(out),
                         ptGeoFrequency=100, numberOfProcesses=NIMAGES, log=log)

profile = report["profile"]

log.Paragraph("Final images (A relative to the chair, kJ/mol):")


for i in range(NIMAGES):
    log.Paragraph("image {:2d}  s = {:6.3f} A  A = {:7.2f} +- {:5.2f}   ring torsions: {}".format(
        i, profile["s"][i], profile["A"][i], profile["AStd"][i],
        " ".join("{:7.1f}".format(v) for v in RingTorsions(report["imageSystems"][i].coordinates3))))

iTS = max(range(NIMAGES), key=lambda i: profile["A"][i])


summary = { "converged": report["converged"], "iterations": len(report["history"]),
            "barrier": profile["A"][iTS], "barrierStd": profile["AStd"][iTS], "barrierImage": iTS,
            "twistBoat": profile["A"][-1], "twistBoatStd": profile["AStd"][-1], "profile": profile }

Pickle(str(out / "summary.pkl"), summary)


log.Paragraph("SUMMARY converged = {}  iterations = {}  barrier = {:.1f} +- {:.1f} (image {})  "
              "twist-boat = {:.1f} +- {:.1f} kJ/mol".format(summary["converged"], summary["iterations"],
              summary["barrier"], summary["barrierStd"], iTS, summary["twistBoat"], summary["twistBoatStd"]))

log.Footer(); log.Close()

print("Output:", out)
