#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 2 (ALAD in aqueous solution): FENEB with the same RCS (Cartesian x,y,z
of the five Ramachandran atoms) and the same two protocols as case 1, on the
solvated system built by 07_alad_solution_build.py.

  --protocol default  EasyHybrid window defaults (03_alad_vacuum_default.py):
                      FIRE, improved tangent, full projection, component RMS,
                      alignment on, no endpoint optimization.
  --protocol paper    closest to the original formulation (05_alad_vacuum_paper.py
                      with --projection per_atom --step-rule code --tangent central
                      --align-images): endpoints optimized on the free-energy
                      surface first, paper optimizer, per-atom projection.

Product structure: the vacuum C7ax frame (data/alad_vacuum/c7ax_frame.pkl) placed in
the solvated system, water relaxed with the solute frozen. Reactant: the solvated
C7eq system from 07_alad_solution_build.py.

Usage: python 08_alad_solution_feneb.py --protocol default --seed 1
Output: outPath/alad_solution_<protocol>_s<seed>/
"""
import argparse
import multiprocessing
import os

import numpy

import pBabel                                           # . before pMolecule
from pBabel     import ImportCoordinates3
from pCore      import Clone, Pickle, Selection, TextLogFileWriter, Unpickle
from pMolecule  import RestraintEnergyModel, RestraintModel, RestraintMultipleTether
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pSimulation import ConjugateGradientMinimize_SystemGeometry, LangevinDynamics_SystemGeometry

try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
    from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, MalbeccStepRule, PaperStepRule
except ImportError:                    # . pip install / PYTHONPATH to the clone
    from pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, MalbeccStepRule, PaperStepRule

from Definitions import dataPath, outPath

BUILT   = os.path.join(outPath, "alad_solution_build", "alad_solvated_eq.pkl")
C7AX    = os.path.join(dataPath, "alad_vacuum", "c7ax_frame.pkl")
KCAL    = 4.184
RCS     = [4, 6, 8, 14, 16]
NSOLUTE = 22
KBAND   = 1046.0                       # . kJ/(mol A^2) per component (pDynamo k dx^2)

parser = argparse.ArgumentParser()
parser.add_argument("--protocol", choices=("default", "paper"), required=True)
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--images", type=int, default=15)
parser.add_argument("--iterations", type=int, default=100)
parser.add_argument("--production-ps", type=float, default=5.0)
args = parser.parse_args()

out = os.path.join(outPath, "alad_solution_{}_s{}".format(args.protocol, args.seed))
os.makedirs(out, exist_ok=True)

if args.protocol == "default":
    MD = dict(equilibrationSteps=5000, timeStep=0.001, temperature=300.0, collisionFrequency=25.0)
else:
    MD = dict(equilibrationSteps=5000, timeStep=0.001, temperature=300.0, collisionFrequency=5.0)


def BuildSystem():
    system = Unpickle(BUILT)
    system.DefineRestraintModel(None)
    # . The system keeps its periodic box (28 A water box): its energy includes the image terms.
    return system


def Tether(system_coordinates3):
    return FENEBCoordinate.MultipleTether("RCS", RCS, KBAND, system_coordinates3)


def _ProductStructure():
    """Product solvent structure: the solvated reactant with the solute replaced by the
    vacuum C7ax frame, then a 10 ps Langevin run with the RCS tethered to the C7ax
    positions, so the water relaxes around the product solute. (A plain minimization of
    the vacuum C7ax placed in the water left clashes of ~1e7 kJ/mol/A, which made the
    first band iteration explode.) Cached once, shared by both protocols."""
    cache = os.path.join(outPath, "alad_solution_build", "product_solvated_eq.pkl")
    if os.path.exists(cache):
        return Unpickle(cache)
    c7ax = Unpickle(C7AX)
    system = BuildSystem()
    for i in range(NSOLUTE):
        for k in range(3):
            system.coordinates3[i, k] = c7ax[i, k]
    # . Remove the clashes of the placed solute: minimize the water with the solute frozen.
    system.freeAtoms = Selection.FromIterable(range(NSOLUTE, len(system.atoms))).Complement(upperBound=len(system.atoms))
    ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=500, logFrequency=100, rmsGradientTolerance=10.0)
    system.freeAtoms = None
    restraintModel = RestraintModel()
    system.DefineRestraintModel(restraintModel)
    restraintModel["RCS"] = RestraintMultipleTether.WithOptions(
        selection=Selection.FromIterable(RCS), reference=Clone(system.coordinates3),
        energyModel=RestraintEnergyModel.Harmonic(0.0, KBAND))
    ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed(517153))
    LangevinDynamics_SystemGeometry(system, logFrequency=2000, normalDeviateGenerator=ndg, steps=10000,
                                    collisionFrequency=25.0, temperature=300.0, timeStep=0.001)
    system.DefineRestraintModel(None)
    coordinates3 = Clone(system.coordinates3)
    Pickle(cache, coordinates3)
    return coordinates3


def _Endpoint(job):
    name, seed, endpointIndex, start3 = job
    system = BuildSystem()
    system.coordinates3 = Clone(start3)
    tether = Tether(start3)
    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "endpoint_{}.log".format(name)))
    log.Header()
    result = FENEB_OptimizeEndpoint(system, [tether], tether.ValueFromCoordinates(start3), startCoordinates=start3,
                                    seed=seed, endpointIndex=endpointIndex, progress=True, maxIterations=60,
                                    productionSteps=int(1000 * 5.0), forceTolerance=2.5 * KCAL,
                                    forceMetric="atom_max", stepRule=MalbeccStepRule, log=log, **MD)
    log.Footer(); log.Close()
    return name, result


if __name__ == "__main__":
    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "output.log"))
    log.Header()
    seed = numpy.random.SeedSequence(args.seed).entropy
    reactant3 = Unpickle(BUILT).coordinates3
    product3  = _ProductStructure()

    if args.protocol == "paper":
        jobs = [("reactant", seed, 0, reactant3), ("product", seed, 1, product3)]
        with multiprocessing.Pool(2) as pool:
            endpoints = dict(pool.map(_Endpoint, jobs))
        zR = numpy.array(endpoints["reactant"]["reference"]); zP = numpy.array(endpoints["product"]["reference"])
        startR = endpoints["reactant"]["coordinates3"]
        for label in ("reactant", "product"):
            r = endpoints[label]
            log.Paragraph("Extreme {}: converged = {} after {} iteration(s), final |grad A|max = {:.3f} kcal/(mol A)".format(
                label, r["converged"], len(r["history"]), r["history"][-1]["metric"] / KCAL))
    else:
        zR = numpy.array([reactant3[a, k] for a in RCS for k in range(3)], dtype=float)
        zP = numpy.array([product3[a, k] for a in RCS for k in range(3)], dtype=float)
        startR = reactant3

    images, initialCoordinates = [], []
    for i in range(args.images):
        t = i / (args.images - 1.0)
        z = (1.0 - t) * zR + t * zP
        c = Clone(startR)
        for j, atom in enumerate(RCS):
            for k in range(3):
                c[atom, k] = float(z[3 * j + k])
        images.append(z.tolist()); initialCoordinates.append(c)

    system = BuildSystem()
    system.coordinates3 = Clone(startR)
    tether = Tether(startR)

    # . Image alignment (rigid superposition) is not allowed with a periodic box; the EasyHybrid window
    # . switches it off for periodic systems (checkbox_align_images = not periodic), and so do we.
    if args.protocol == "paper":
        opts = dict(optimizer="paper", bandScheme="redistribute", tangent="central", projection="per_atom",
                    forceMetric="atom_max", alignImages=False, stepRule=MalbeccStepRule,
                    spacingTolerance=0.001, spacingIterations=50000, forceTolerance=-1.0, convergenceWindow=1)
    else:
        opts = dict(optimizer="fire", bandScheme="redistribute", tangent="improved", projection="full",
                    forceMetric="component_rms", alignImages=False, stepRule=PaperStepRule,
                    forceTolerance=2.0, convergenceWindow=10)

    log.Paragraph("Protocol {}: {} images, {} iterations max, seed {}, collision {} ps-1.".format(
                  args.protocol, args.images, args.iterations, args.seed, MD["collisionFrequency"]))
    report = FENEB_Optimize(system, [tether], images, progress=True, initialCoordinates=initialCoordinates,
                            maxIterations=args.iterations, productionSteps=int(1000 * args.production_ps),
                            seed=seed, profileAveragingIterations=20,
                            restartFile=os.path.join(out, "feneb.restart"), trajectoryDirectory=out,
                            ptGeoFrequency=100, numberOfProcesses=args.images, log=log, **dict(MD, **opts))

    last = numpy.array(report["history"][-1]["freeEnergies"]) / KCAL
    prof = report["profile"]
    A    = numpy.array(prof["A"]) / KCAL; AStd = numpy.array(prof["AStd"]) / KCAL
    iTS  = int(numpy.argmax(A))
    log.Paragraph("SUMMARY protocol = {}, seed = {}; iterations run = {}; converged = {}; barrier (last iteration) = {:.2f} kcal/mol; "
                  "barrier (mean of last {}) = {:.2f} +- {:.2f} kcal/mol (image {}).".format(
                  args.protocol, seed, len(report["history"]), report.get("converged"), float(numpy.max(last)),
                  prof["iterations"], A[iTS], AStd[iTS], iTS))
    Pickle(os.path.join(out, "summary.pkl"), {"profileLast": last.tolist(), "profileMean": A.tolist(),
                                              "profileStd": AStd.tolist(), "seed": seed})
    log.Footer(); log.Close()
    print("Output:", out)
