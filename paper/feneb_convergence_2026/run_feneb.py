"""Run one FENEB calculation of the 2026 FENEB convergence paper with pDynamo3 + pyFENEB only.

    python3 run_feneb.py <system folder> [--out DIR] [--align 0|1] [--production STEPS]
                         [--equilibration STEPS] [--iterations N] [--seed N] [--processes N]
                         [--resume DIR]

<system folder> is one folder of the systems archive (fetch_data.py): system.pkl, band.ptGeo
and protocol.json. The options override the protocol, as the calibration campaign did
(make_campaign.py writes one command per run). The run folder receives what EasyHybrid
writes for the same calculation: output.log, feneb_history.jsonl, feneb.restart, the image
trajectories, and at the end the stopping report of FENEBConvergence (folder convergence/).

Importing pyFENEB: either installed into pDynamo3 (addOns.pyFENEB, install_pyfeneb.py) or as
a package (pip install, import pyFENEB). Use OMP_NUM_THREADS=1 when the images run in parallel.
"""
import argparse
import json
import os
import sys

try:
    from addOns.pyFENEB import FENEBCoordinate, FENEB_Optimize, LoadResume, MalbeccStepRule, PaperStepRule
    from addOns.pyFENEB import FENEBConvergence
except ImportError:
    from pyFENEB import FENEBCoordinate, FENEB_Optimize, LoadResume, MalbeccStepRule, PaperStepRule
    from pyFENEB import FENEBConvergence

from pBabel import ImportSystem, ImportTrajectory
from pCore import TextLogFileWriter

STEP_RULES = {"text": PaperStepRule, "code": MalbeccStepRule}


def build_coordinates(protocol, system):
    coordinates = []
    for n, c in enumerate(protocol["coordinates"]):
        label = "RC{}".format(n + 1)
        if c["type"] != "cartesian_tether":
            raise ValueError("Only cartesian_tether coordinates are used in the paper ({}).".format(c["type"]))
        coordinates.append(FENEBCoordinate.MultipleTether(label, c["atoms"], float(c["force_constant"]),
                                                          system.coordinates3))
    return coordinates


def read_band(path, system, coordinates):
    """ One image per frame: the tether references are the RCS positions of each frame. """
    trajectory = ImportTrajectory(path, system, format="ptGeo")
    images, frames = [], []
    for i in range(len(trajectory)):
        frame = trajectory.ReadFrame(frame=i)
        c3 = frame[0] if isinstance(frame, tuple) else frame
        images.append([v for c in coordinates for v in c.ValueFromCoordinates(c3)])
        frames.append(c3)
    return images, frames


def linear_band(path, system, coordinates, n):
    """ The initial band of the enzyme runs (EasyHybrid "Reactant / Product", linear_rcs): the RCS
        interpolated linearly between the two endpoint structures; every image starts from the reactant
        structure with the RCS atoms moved to their interpolated positions. """
    import numpy
    from pCore import Clone
    endpoints, frames = read_band(path, system, coordinates)
    zR, zP = numpy.array(endpoints[0]), numpy.array(endpoints[-1])
    images, structures = [], []
    for i in range(n):
        z = zR + (i / (n - 1.0)) * (zP - zR)
        c3 = Clone(frames[0])
        offset = 0
        for coordinate in coordinates:
            for j, atom in enumerate(coordinate.atomIndices):
                for k in range(3):
                    c3[atom, k] = float(z[offset + 3 * j + k])
            offset += coordinate.dimension
        images.append(z.tolist())
        structures.append(c3)
    return images, structures


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("system", help="system folder (system.pkl, band.ptGeo, protocol.json)")
    parser.add_argument("--out", help="run folder (default: runs/<system>_al<a>_n<prod>_s<seed>)")
    parser.add_argument("--align", type=int, choices=(0, 1), help="align the images (1) or not (0)")
    parser.add_argument("--production", type=int, help="production MD steps per image and iteration")
    parser.add_argument("--equilibration", type=int, help="equilibration MD steps per image and iteration")
    parser.add_argument("--iterations", type=int, help="iterations (fixed budget: forceTolerance stays 0)")
    parser.add_argument("--seed", type=int, help="random seed (default: the protocol's)")
    parser.add_argument("--replica", type=int, default=0,
                        help="replica index r: seed = protocol seed + 100000 r (the campaign's convention)")
    parser.add_argument("--processes", type=int, default=None, help="parallel images (default: one per image, "
                                                                    "limited to the CPUs)")
    parser.add_argument("--images", type=int, help="rebuild the band with N images by linear RCS interpolation "
                                                    "between the endpoint structures (enzyme systems only)")
    parser.add_argument("--atoms", help="comma-separated RCS atom indices replacing the protocol's (RCS-size scan)")
    parser.add_argument("--resume", help="continue the run in this folder (its feneb.restart) for --iterations more "
                                         "iterations; the other settings come from the checkpoint")
    args = parser.parse_args(argv)

    folder = os.path.abspath(args.system)
    protocol = json.load(open(os.path.join(folder, "protocol.json")))
    settings = dict(protocol["feneb"])
    if args.align is not None:
        settings["alignImages"] = bool(args.align)
    if args.production is not None:
        settings["productionSteps"] = args.production
    if args.equilibration is not None:
        settings["equilibrationSteps"] = args.equilibration
    if args.iterations is not None:
        settings["maxIterations"] = args.iterations
    if args.atoms:
        protocol["coordinates"][0]["atoms"] = [int(a) for a in args.atoms.split(",")]
        protocol["coordinates"][0].pop("atom_names", None)
    seed = args.seed if args.seed is not None else int(settings["seed"]) + 100000 * args.replica
    settings["seed"] = seed

    out = args.out or os.path.join("runs", "{}{}{}_al{}_n{}_it{}_s{}".format(
        protocol["name"], "_r{:02d}".format(len(protocol["coordinates"][0]["atoms"])) if args.atoms else "",
        "_i{}".format(args.images) if args.images else "", int(settings["alignImages"]), settings["productionSteps"], settings["maxIterations"],
        args.replica if args.seed is None else seed))
    out = os.path.abspath(out)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "run.json"), "w") as handle:
        json.dump({"system": folder, "protocol": protocol["name"], "settings": settings,
                   "command": " ".join([os.path.basename(sys.argv[0])] + (argv or sys.argv[1:]))}, handle, indent=1)

    system = ImportSystem(os.path.join(folder, protocol["system"]))
    coordinates = build_coordinates(protocol, system)
    processes = args.processes or min(args.images or protocol["images"], os.cpu_count() or 1)
    log = TextLogFileWriter.WithOptions(path=os.path.join(out, "output.log"))
    log.Header()
    system.Summary(log=log)
    common = dict(
        restartFile=os.path.join(out, "feneb.restart"), trajectoryDirectory=out,
        ptResFrequency=int(settings.get("ptResFrequency", 1)), ptGeoFrequency=int(settings.get("ptGeoFrequency", 100)),
        writeGeometryTrajectory=bool(settings.get("writeGeometryTrajectory", True)),
        numberOfProcesses=processes, log=log)
    if args.resume:
        # . band, sampling and optimizer settings come from the checkpoint; the history is carried along
        import shutil
        restart = os.path.join(os.path.abspath(args.resume), "feneb.restart")
        resumed, options, info = LoadResume(restart)
        history = os.path.join(os.path.abspath(args.resume), "feneb_history.jsonl")
        if os.path.exists(history) and os.path.abspath(args.resume) != out:
            shutil.copyfile(history, os.path.join(out, "feneb_history.jsonl"))
        log.Paragraph("Continuing the FENEB run of {} after iteration {:d}.".format(args.resume, info["iteration"]))
        report = FENEB_Optimize(system, resumed, None, resumeFrom=restart,
                                maxIterations=int(args.iterations or settings["maxIterations"]),
                                forceTolerance=float(settings["forceTolerance"]), **common, **options)
    else:
        if args.images:
            if not protocol.get("endpoints"):
                parser.error("--images needs a system with endpoint structures (endpoints.ptGeo)")
            images, frames = linear_band(os.path.join(folder, protocol["endpoints"]), system, coordinates, args.images)
        else:
            images, frames = read_band(os.path.join(folder, protocol["band"]), system, coordinates)
        report = FENEB_Optimize(
            system, coordinates, images, initialCoordinates=frames,
            maxIterations=int(settings["maxIterations"]), equilibrationSteps=int(settings["equilibrationSteps"]),
            productionSteps=int(settings["productionSteps"]), timeStep=float(settings["timeStep"]),
            temperature=float(settings["temperature"]), collisionFrequency=float(settings["collisionFrequency"]),
            springForceConstant=float(settings["springForceConstant"]), forceTolerance=float(settings["forceTolerance"]),
            seed=seed, forceMetric=settings.get("forceMetric"), alignImages=bool(settings.get("alignImages")),
            projection=settings.get("projection", "full"), stepRule=STEP_RULES[settings.get("stepRule", "text")],
            tangent=settings.get("tangent"), convergenceWindow=int(settings.get("convergenceWindow", 1)),
            profileAveragingIterations=int(settings.get("profileAveragingIterations", 10)),
            bandScheme=settings.get("bandScheme", "redistribute"), optimizer=settings.get("optimizer", "fire"),
            **common)
    log.Footer()
    log.Close()
    # . the stopping rule and quality checks of the paper (same as EasyHybrid's Criterion tab)
    try:
        result, _ = FENEBConvergence.Analyse(out)
        print(FENEBConvergence.ReportText(result).split("\nDefinitions")[0])
    except Exception as error:
        print("FENEBConvergence: {}".format(error))
    print("finished {} ({} iterations)".format(out, len(report["history"])))


if __name__ == "__main__":
    main()
