#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Case 1 (ALAD in vacuo) with the paper's own protocol and the authors'
own AMBER inputs (Semelak, Zeida, Foglia & Estrin, JCTC 2023; tutorial of
https://github.com/MALBECC/feneb, files in ./amber_tutorial/).

What is reproduced literally (paper section 2.3 + the authors' tutorial):
  * system / force field: the tutorial's ALAD.prmtop (AMBER), in vacuo,
    no cut-off (ntb=0, cut=999);
  * RCS: Cartesian x,y,z of the 5 Ramachandran atoms, AMBER mask
    "5 7 9 15 17" (0-based 4 6 8 14 16: C, N, CA, C, N), no alignment;
  * bias: the paper's E = 1/2 kref dx^2; pDynamo3's Harmonic is k dx^2,
    so k = kref/2 here. kref = 100 kcal/(mol A^2) for the extremes,
    500 for the band (paper text; the tutorial uses 1000);
  * MD: Langevin, gamma 5 ps^-1, 300 K, dt 1 fs, velocities redrawn each
    segment (ntx=1), every segment starts from the previous last frame;
    10 ps per iteration with the first 5 ps discarded (tutorial: nstlim
    10000, skip 500 frames of ntwx 10);
  * extremes: free-energy minimized first (FENEB_OptimizeEndpoint), from
    the tutorial's starting structures, until |grad A|max < 2.5
    kcal/(mol A) (paper, cases 1-3);
  * initial band: 15 images, linear interpolation of the RCS atoms
    between the optimized extremes, every other atom copied from the
    reactant (the tutorial's bandbuilder);
  * optimization: optimizer="paper" -- the uncoupled scheme (eqs. 9-10):
    images to the sampled means, a steepest-descent step with the
    perpendicular force (lambda 0.005/0.002/0.0001 A by |grad_perp A|max),
    then re-spacing to equal arc length; 100 iterations (the paper runs a
    fixed 100; |grad_perp A|max plateaus at ~5 +- 2 kcal/(mol A), Fig. 4);
  * profile: trapezoidal integration of the mean force along the means.

Paper (Fig. 5/6): barrier 8.0 kcal/mol (10 ps), 7.9 (200 ps) after 100 steps.

Result (2026-11-25, after the review fixes: seeded independent noise per
image, integrator-failure checks, unified force metric, iterative spacing):
with --align-images, seeds 1 / 2 give barriers 8.40 / 7.69 kcal/mol (last
iteration), 8.45 +- 0.36 / 7.91 +- 0.54 (mean of last 20), band 1.4 A,
|grad_perp A|max plateau 4.7-4.8 kcal/(mol A) per-atom RMS, 6.8-7.0 as the
largest per-atom norm. Reproducing the authors' executable instead
(--projection per_atom --step-rule code --tangent central --align-images):
8.16 / 8.59 (last), 8.31 +- 0.32 / 8.25 +- 0.34 (mean of 20) and a plateau
of 4.9 / 5.3 kcal/(mol A) in the Fortran's metric -- the Fig. 4 value.
Without alignment the band drifts rigidly and the
barrier is biased high (10.73 / 9.48 / 8.21 for seeds 1-3).

Usage: python 05_alad_vacuum_paper.py [--seed N] [--align-images] [--tag TEXT]
Output: outPath/paper<tag>/ (output.log, summary.pkl, feneb.restart, trajectories).
"""
import argparse
import multiprocessing
import os

import numpy

import pBabel                                           # . before pMolecule
from pBabel            import AmberCrdFileReader, AmberTopologyFileReader, ExportTrajectory
from pCore             import Clone, Pickle, TextLogFileWriter
from pMolecule.NBModel import NBModelFull

try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
    from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, MalbeccStepRule, PaperStepRule
except ImportError:                    # . pip install / PYTHONPATH to the clone
    from pyFENEB import FENEBCoordinate, FENEB_Optimize, FENEB_OptimizeEndpoint, MalbeccStepRule, PaperStepRule

from Definitions import dataPath, outPath

AMBER  = os.path.join(dataPath, "alad_vacuum", "amber_tutorial")
KCAL   = 4.184
RCS    = [4, 6, 8, 14, 16]                              # . AMBER mask 5 7 9 15 17
PHI    = (4, 6, 8, 14)
PSI    = (6, 8, 14, 16)

parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, default=None, help="master seed for the band and both endpoints")
parser.add_argument("--force-metric", default="atom_max", choices=("atom_max", "atom_rms", "component_rms"),
                    help="convergence/step metric; atom_max = largest per-atom force norm, as in the authors' "
                         "Fortran (opt.f90), atom_rms = RMS over atoms of the atomic norms")
parser.add_argument("--iterations",    type=int,   default=100)
parser.add_argument("--images",        type=int,   default=15)
parser.add_argument("--production-ps", type=float, default=5.0,  help="sampled ps per iteration (after 5 ps discarded)")
parser.add_argument("--endpoint-production-ps", type=float, default=5.0)
parser.add_argument("--kref-band",     type=float, default=500.0, help="kcal/(mol A^2), paper convention 1/2 k dx^2")
parser.add_argument("--kref-endpoint", type=float, default=100.0)
parser.add_argument("--align-endpoints", action="store_true",
                    help="superimpose the optimized product on the reactant (Kabsch on the RCS atoms) before interpolating; "
                         "not in the paper's protocol (its Fig. S1 tests aligning the band references instead)")
parser.add_argument("--align-images", action="store_true",
                    help="superimpose every image on the reactant image after each band update (alignImages; the "
                         "variant of the paper's Fig. S1) to remove the rigid-body drift of the laboratory-frame band")
parser.add_argument("--tangent", default="central", choices=("central", "bisector", "improved"),
                    help="central = the paper's eq. 6 and the Fortran default (tangoption=0) until Dec 2022")
parser.add_argument("--projection", default="full", choices=("full", "per_atom"),
                    help="full = the paper's eqs. 5-7; per_atom = what the authors' Fortran computes (neb.f90)")
parser.add_argument("--step-rule", default="text", choices=("text", "code"),
                    help="text = the paper's 5/2.5 kcal/(mol A) thresholds; code = the Fortran smartstep (11.5/2.3/0.23)")
parser.add_argument("--tag", default="", help="suffix of the output folder")
args = parser.parse_args()

out = os.path.join(outPath, "paper" + args.tag)
os.makedirs(out, exist_ok=True)

MD = dict(equilibrationSteps=5000, timeStep=0.001, temperature=300.0, collisionFrequency=5.0)


def BuildSystem():
    system = AmberTopologyFileReader.PathToSystem(os.path.join(AMBER, "1-REACTANTS_ALAD.prmtop"), log=None)
    system.DefineNBModel(NBModelFull.WithDefaults())
    return system


def Tether(kref, reference):
    # . paper 1/2 kref dx^2  ->  pDynamo k dx^2 with k = kref/2 (kJ)
    return FENEBCoordinate.MultipleTether("RCS", RCS, 0.5 * kref * KCAL, reference)


def _Endpoint(job):
    name, seed, endpointIndex = job
    system = BuildSystem()
    start  = AmberCrdFileReader.PathToCoordinates3(os.path.join(AMBER, name), log=None)
    system.coordinates3 = Clone(start)
    tether = Tether(args.kref_endpoint, start)
    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "endpoint_{}.log".format(name.split("_")[0])))
    log.Header()
    result = FENEB_OptimizeEndpoint(system, [tether], tether.ValueFromCoordinates(start), startCoordinates=start,
                                     seed=seed, endpointIndex=endpointIndex, progress=True, maxIterations=60, productionSteps=int(1000 * args.endpoint_production_ps),
                                     forceTolerance=2.5 * KCAL, forceMetric=args.force_metric,
                                     stepRule=MalbeccStepRule if args.step_rule == "code" else PaperStepRule, log=log, **MD)
    log.Footer(); log.Close()
    return name, result


if __name__ == "__main__":
    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "output.log"))
    log.Header()
    log.Paragraph("Paper protocol, AMBER tutorial inputs; kref band = {} / endpoints = {} kcal/(mol A^2) "
                  "(pDynamo k = kref/2); {} images; {} ps sampled per iteration after 5 ps.".format(
                  args.kref_band, args.kref_endpoint, args.images, args.production_ps))

    # . 1. Free-energy optimization of the two extremes (in parallel).
    seed = numpy.random.SeedSequence(args.seed).entropy
    jobs = [(name, seed, i) for i, name in enumerate(("1-REACTANTS_start_ALAD_r_1.rst7", "2-PRODUCTS_start_ALAD_r_1.rst7"))]
    with multiprocessing.Pool(2) as pool:
        endpoints = dict(pool.map(_Endpoint, jobs))
    reactant = endpoints["1-REACTANTS_start_ALAD_r_1.rst7"]
    product  = endpoints["2-PRODUCTS_start_ALAD_r_1.rst7"]
    for label, r in (("reactant (C7eq)", reactant), ("product (C7ax)", product)):
        log.Paragraph("Extreme {}: converged = {} after {} iteration(s), final |grad A|max = {:.3f} kcal/(mol A); "
                      "phi/psi of last frame = {:.1f} / {:.1f}".format(label, r["converged"], len(r["history"]),
                      r["history"][-1]["metric"] / KCAL, r["coordinates3"].Dihedral(*PHI), r["coordinates3"].Dihedral(*PSI)))

    # . 2. Initial band: RCS atoms interpolated, all other atoms from the reactant.
    zR = numpy.array(reactant["reference"]); zP = numpy.array(product["reference"])
    if args.align_endpoints:
        X = zR.reshape(-1, 3); Y = zP.reshape(-1, 3)
        cx, cy = X.mean(0), Y.mean(0)
        U, S, Vt = numpy.linalg.svd((Y - cy).T @ (X - cx))
        D = numpy.diag([1.0, 1.0, numpy.sign(numpy.linalg.det(Vt.T @ U.T))])
        R = Vt.T @ D @ U.T
        zP = ((Y - cy) @ R.T + cx).reshape(-1)
        log.Paragraph("Product superimposed on the reactant (RCS atoms): RMSD-type distance {:.3f} -> {:.3f} A.".format(
            float(numpy.linalg.norm(Y - X)), float(numpy.linalg.norm(zP.reshape(-1, 3) - X))))
    images, initialCoordinates = [], []
    for i in range(args.images):
        t = i / (args.images - 1.0)
        z = (1.0 - t) * zR + t * zP
        c = Clone(reactant["coordinates3"])
        for j, atom in enumerate(RCS):
            for k in range(3):
                c[atom, k] = float(z[3 * j + k])
        images.append(z.tolist()); initialCoordinates.append(c)

    # . 3. FENEB, uncoupled scheme as in the paper.
    system = BuildSystem()
    system.coordinates3 = Clone(reactant["coordinates3"])
    tether = Tether(args.kref_band, reactant["coordinates3"])
    report = FENEB_Optimize(system, [tether], images, progress=True, initialCoordinates=initialCoordinates,
                             maxIterations=args.iterations, productionSteps=int(1000 * args.production_ps),
                             optimizer="paper", seed=seed, tangent=args.tangent, forceMetric=args.force_metric, alignImages=args.align_images,
                             projection=args.projection,
                             stepRule=MalbeccStepRule if args.step_rule == "code" else PaperStepRule,
                             **(dict(spacingTolerance=0.001, spacingIterations=50000) if args.projection == "per_atom" else {}),
                             forceTolerance=-1.0, convergenceWindow=1,
                             profileAveragingIterations=20, restartFile=os.path.join(out, "feneb.restart"),
                             trajectoryDirectory=out, ptGeoFrequency=100, numberOfProcesses=args.images,
                             log=log, **MD)

    last = numpy.array(report["history"][-1]["freeEnergies"]) / KCAL
    prof = report["profile"]
    A    = numpy.array(prof["A"]) / KCAL; AStd = numpy.array(prof["AStd"]) / KCAL
    iTS  = int(numpy.argmax(A))
    log.Paragraph("Final band (phi, psi of each image's last frame; A in kcal/mol, last iteration | mean of last {}):".format(prof["iterations"]))
    for i, s in enumerate(report["imageSystems"]):
        c = s.coordinates3
        log.Paragraph("image {:2d}  phi {:7.1f}  psi {:7.1f}   A_last {:6.2f}   A_mean {:6.2f} +- {:4.2f}".format(
            i, c.Dihedral(*PHI), c.Dihedral(*PSI), last[i], A[i], AStd[i]))
    # . |grad_perp A|max of every iteration in all three definitions, from the
    # . stored perpendicular forces (max over images), in kcal/(mol A).
    try:                                   # . installed into pDynamo3 (install_pyfeneb.py)
        from addOns.pyFENEB.FENEBOptimize import AtomGroups, PerAtomMaximum, PerAtomRMS
    except ImportError:                    # . pip install / PYTHONPATH to the clone
        from pyFENEB.FENEBOptimize import AtomGroups, PerAtomMaximum, PerAtomRMS
    groups = AtomGroups([tether])
    definitions = { "atom_max"     : lambda f: PerAtomMaximum(f, groups),
                    "atom_rms"     : lambda f: PerAtomRMS(f, groups),
                    "component_rms": lambda f: float(numpy.sqrt(numpy.mean(numpy.asarray(f) ** 2))) }
    metrics = { name: [ max(fn(v) for v in h["imageForces"].values()) / KCAL for h in report["history"] ]
                for name, fn in definitions.items() }
    metric  = metrics[args.force_metric]
    plateau = "; ".join("{} {:.2f} +- {:.2f}".format(name, float(numpy.mean(m[-10:])), float(numpy.std(m[-10:])))
                        for name, m in metrics.items())
    log.Paragraph("SETTINGS tangent = {}, projection = {}, step rule = {}, align = {}".format(
        args.tangent, args.projection, args.step_rule, args.align_images))
    log.Paragraph("SUMMARY seed = {}; metric = {}; barrier (last iteration) = {:.2f} kcal/mol; barrier (mean of last {}) = {:.2f} +- {:.2f} "
                  "kcal/mol (image {}); |grad_perp A|max last 10 iterations, kcal/(mol A): {}. Paper: 8.0 (10 ps) / 7.9 (200 ps); "
                  "plateau 5 +- 2 (Fig. 4).".format(
                  seed, args.force_metric, float(numpy.max(last)), prof["iterations"], A[iTS], AStd[iTS], iTS, plateau))
    Pickle(os.path.join(out, "summary.pkl"), { "profileLast": last.tolist(), "profileMean": A.tolist(), "profileStd": AStd.tolist(),
                                               "metric": metric, "metrics": metrics, "seed": seed,
                                               "forceMetric": args.force_metric, "endpoints": { "reactant": reactant["history"], "product": product["history"] } })
    log.Footer(); log.Close()
    print("Output:", out)
