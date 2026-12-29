#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 1 (ALAD in vacuo) with the EasyHybrid DEFAULT FENEB settings, on the
same AMBER system and RCS as 05_alad_vacuum_paper.py, so the two protocols
can be compared on identical physics.

The defaults are those the FENEB window opens with (feneb_window.py):
  * RCS: Cartesian x,y,z of the same 5 Ramachandran atoms (mask 5 7 9 15 17);
    bias k = 1046 kJ/(mol A^2) = 250 kcal/(mol A^2) (pDynamo k dx^2, so
    kref = 500 kcal/(mol A^2) in the paper's 1/2 kref convention);
  * initial band: linear in the RCS, other atoms from the reactant (no
    endpoint optimization: the window's "Optimize the reactant and product"
    box is off by default);
  * optimizer: "Standard: FIRE with automatic step" (optimizer="fire");
    band scheme: re-spacing (redistribute); tangent: improved
    (Henkelman-Jonsson); projection: whole space; force metric: method
    default, component RMS for FIRE; image alignment on for a non-periodic
    Cartesian RCS;
  * MD: Langevin 300 K, dt 1 fs, collision frequency 25 ps^-1 (window
    default; the paper uses 5 ps^-1), 5 ps equilibration and 5 ps production
    per image and iteration (same as the paper protocol);
  * stopping: force tolerance 2.0 (kJ/mol/A, window default), averaged over
    a window of 10 iterations, up to 100 iterations (the paper's length);
    profile averaged over the last 20 iterations.

Usage: python 03_alad_vacuum_default.py --seed 1
Output: outPath/easyhybrid_default_s<seed>/ (outPath is $PDYNAMO3_SCRATCH/.../addOns/pyFENEB).
"""
import argparse
import os

import numpy

import pBabel                                           # . before pMolecule
from pBabel            import AmberCrdFileReader, AmberTopologyFileReader
from pCore             import Clone, Pickle, TextLogFileWriter
from pMolecule.NBModel import NBModelFull

try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
    from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, PaperStepRule
except ImportError:                    # . pip install / PYTHONPATH to the clone
    from pyFENEB import FENEBCoordinate, FENEB_Optimize, PaperStepRule

from Definitions import dataPath, outPath

AMBER  = os.path.join(dataPath, "alad_vacuum", "amber_tutorial")
KCAL   = 4.184
RCS    = [4, 6, 8, 14, 16]                              # . AMBER mask 5 7 9 15 17
PHI    = (4, 6, 8, 14)
PSI    = (6, 8, 14, 16)

parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--images", type=int, default=15)
parser.add_argument("--iterations", type=int, default=100)
parser.add_argument("--production-ps", type=float, default=5.0)
parser.add_argument("--collision", type=float, default=25.0, help="Langevin collision frequency (ps-1)")
parser.add_argument("--tolerance", type=float, default=2.0, help="force tolerance, kJ/(mol A)")
parser.add_argument("--window", type=int, default=10, help="convergence window (iterations)")
parser.add_argument("--no-align", action="store_true", help="switch off image alignment")
parser.add_argument("--tag", default="")
args = parser.parse_args()

out = os.path.join(outPath, "easyhybrid_default_s{}{}".format(args.seed, args.tag))
os.makedirs(out, exist_ok=True)

MD = dict(equilibrationSteps=5000, timeStep=0.001, temperature=300.0, collisionFrequency=args.collision)


def BuildSystem():
    system = AmberTopologyFileReader.PathToSystem(os.path.join(AMBER, "1-REACTANTS_ALAD.prmtop"), log=None)
    system.DefineNBModel(NBModelFull.WithDefaults())
    return system


if __name__ == "__main__":
    seed = numpy.random.SeedSequence(args.seed).entropy
    start = AmberCrdFileReader.PathToCoordinates3(os.path.join(AMBER, "1-REACTANTS_start_ALAD_r_1.rst7"), log=None)
    end   = AmberCrdFileReader.PathToCoordinates3(os.path.join(AMBER, "2-PRODUCTS_start_ALAD_r_1.rst7"), log=None)

    # . Cartesian RCS: x,y,z of the five atoms, flattened.
    zR = numpy.array([start[a, k] for a in RCS for k in range(3)], dtype=float)
    zP = numpy.array([end[a, k] for a in RCS for k in range(3)], dtype=float)

    # . Linear interpolation in the RCS; every other atom comes from the reactant.
    images, initialCoordinates = [], []
    for i in range(args.images):
        t = i / (args.images - 1.0)
        z = (1.0 - t) * zR + t * zP
        c = Clone(start)
        for j, atom in enumerate(RCS):
            for k in range(3):
                c[atom, k] = float(z[3 * j + k])
        images.append(z.tolist()); initialCoordinates.append(c)

    system = BuildSystem()
    system.coordinates3 = Clone(start)
    # . pDynamo k = 1046 kJ/(mol A^2) on each Cartesian component (window default)
    tether = FENEBCoordinate.MultipleTether("RCS", RCS, 1046.0, start)

    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "output.log"))
    log.Header()
    log.Paragraph("EasyHybrid default FENEB settings on the AMBER ALAD system (vacuum). Seed {}, {} images, "
                  "{} iterations max, tolerance {} kJ/(mol A) over {} iterations, collision {} ps-1.".format(
                  args.seed, args.images, args.iterations, args.tolerance, args.window, args.collision))

    report = FENEB_Optimize(system, [tether], images, progress=True, initialCoordinates=initialCoordinates,
                            maxIterations=args.iterations, productionSteps=int(1000 * args.production_ps),
                            optimizer="fire", bandScheme="redistribute", tangent="improved", projection="full",
                            forceMetric="component_rms", alignImages=not args.no_align,
                            stepRule=PaperStepRule, seed=seed,
                            forceTolerance=args.tolerance, convergenceWindow=args.window,
                            profileAveragingIterations=20, restartFile=os.path.join(out, "feneb.restart"),
                            trajectoryDirectory=out, ptGeoFrequency=100, numberOfProcesses=args.images,
                            log=log, **MD)

    last = numpy.array(report["history"][-1]["freeEnergies"]) / KCAL
    prof = report["profile"]
    A    = numpy.array(prof["A"]) / KCAL; AStd = numpy.array(prof["AStd"]) / KCAL
    iTS  = int(numpy.argmax(A))
    log.Paragraph("SUMMARY seed = {}; iterations run = {}; converged = {}; barrier (last iteration) = {:.2f} kcal/mol; "
                  "barrier (mean of last {}) = {:.2f} +- {:.2f} kcal/mol (image {}).".format(
                  seed, len(report["history"]), report.get("converged"), float(numpy.max(last)),
                  prof["iterations"], A[iTS], AStd[iTS], iTS))
    Pickle(os.path.join(out, "summary.pkl"), { "profileLast": last.tolist(), "profileMean": A.tolist(),
                                               "profileStd": AStd.tolist(), "seed": seed,
                                               "converged": report.get("converged"),
                                               "history": [ h.get("metric") for h in report["history"] ] })
    log.Footer(); log.Close()
    print("Output:", out)
