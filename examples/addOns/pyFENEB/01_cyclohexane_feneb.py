#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""FENEB example: cyclohexane chair -> twist-boat (OPLS-AA, vacuum, 300 K).

The reaction coordinate space (RCS) is the Cartesian x, y, z of the six ring
carbons (FENEBCoordinate.MultipleTether, 18 dimensions), the formalism of
Semelak et al. (2023). The band starts from a linear interpolation between the
chair and the twist-boat, and FENEB_Optimize relaxes it with restrained
Langevin dynamics per image.

The run has a fixed number of iterations (MAXIT); the force is logged as a
diagnostic only. At the end the stopping rule of FENEBConvergence (preset
"standard": window of 30 iterations, R <= 1.5, |drift| <= 0.5 kcal/mol per 10
iterations, eps <= 0.5 kcal/mol, for the barrier and for dA) and the quality
checks Q1-Q5 are applied to feneb_history.jsonl, and the report is written to
outPath/feneb/convergence/. The same analysis runs from the command line:
  python3 -m addOns.pyFENEB.FENEBConvergence <run folder>

Typical result (OPLS, bookSmallExamples, 27 images): about 2 minutes on 32 cores
(the time grows as 27 / cores). The stopping rule is met at about iteration 30 and
all quality checks pass:
  barrier (image 16)  about 89.5 kJ/mol (21.4 kcal/mol) relative to the chair
  twist-boat          about 59.8 kJ/mol (14.3 kcal/mol)
With 15 images the steepest step on the barrier exceeds 4 kT and check Q3a fails.

Command line: --iterations N changes MAXIT (install_pyfeneb.py --check uses a few
iterations as a smoke test; the rule then reports INSUFFICIENT, as expected).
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
  * forceTolerance 0: no stop on the force; the run does MAXIT iterations;
  * alignImages=True: the images are superposed on image 0 (Kabsch) after each
    step, which removes rigid-body drift of the Cartesian band (isolated system,
    no fixed atoms, so the alignment is valid; quality check P1).

Output: outPath/feneb (output.log, summary.pkl, feneb.restart, trajectories).
"""
import argparse
import os

from FENEBCyclohexaneCommon import BuildEndpointsAndBand, BuildSystem, NIMAGES, OutputDirectory, RING, RingTorsions

from pCore          import Pickle, TextLogFileWriter
try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
    from addOns.pyFENEB import FENEBConvergence, FENEBCoordinate, FENEB_Optimize
except ImportError:                    # . pip install / PYTHONPATH to the clone
    from pyFENEB import FENEBConvergence, FENEBCoordinate, FENEB_Optimize

# . Parameters you can change.
MAXIT    = 50
K_TETHER = 1000.0

parser = argparse.ArgumentParser(description="FENEB cyclohexane chair -> twist-boat")
parser.add_argument("--iterations", type=int, default=MAXIT, help="number of FENEB iterations")
MAXIT = parser.parse_args().iterations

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
                         springForceConstant=300.0, forceTolerance=0.0,
                         profileAveragingIterations=30, alignImages=True,
                         restartFile=str(out / "feneb.restart"), trajectoryDirectory=str(out),
                         ptGeoFrequency=100, numberOfProcesses=min(NIMAGES, os.cpu_count() or 1), log=log)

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


log.Paragraph("SUMMARY iterations = {}  barrier = {:.1f} +- {:.1f} (image {})  "
              "twist-boat = {:.1f} +- {:.1f} kJ/mol".format(summary["iterations"],
              summary["barrier"], summary["barrierStd"], iTS, summary["twistBoat"], summary["twistBoatStd"]))

# . Stopping rule and quality checks (FENEBConvergence) on the iteration history.
result, files = FENEBConvergence.Analyse(str(out))
log.Paragraph("CONVERGENCE (preset standard): {}. {} {}".format(result["status"], result["message"],
              result.get("qualityVerdict", "")))

log.Footer(); log.Close()

print(FENEBConvergence.ReportText(result).split("\nDefinitions")[0])
print("Output:", out)
