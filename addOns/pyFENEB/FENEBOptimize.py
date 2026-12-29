"""Top-level driver for FENEB (free-energy nudged elastic band) on vanilla
pDynamo3 -- the single public entry point, playing the same role as
addOns.pyCPR's ConjugatePeakRefinementOptimizePath.

Vanilla pDynamo3 only (pCore, pMolecule) -- no EasyHybrid import.
"""

import multiprocessing
import os
import tempfile

import numpy

from pBabel    import ExportTrajectory
from pCore     import Clone, logFile, LogFileActive, Pickle, Unpickle
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pMolecule import RestraintModel

from .Band             import FENEBBand
from . import FENEBAnalysis
from .FENEBCoordinate  import FENEBCoordinate, FlattenCoordinateDimensions, FlattenPeriods
from .FIREOptimizer    import FIREOptimizer
from .ImageSampler     import SampleImage

_DefaultRestartFile = "feneb.restart"


def _Generator(seed, stream, iteration, image):
    sequence = numpy.random.SeedSequence(seed, spawn_key=(stream, iteration, image))
    rng = RandomNumberGenerator.WithSeed(int(sequence.generate_state(1)[0]))
    return NormalDeviateGenerator.WithRandomNumberGenerator(rng)


def LoadResume(restartPath):
    """Everything needed to continue a run from its checkpoint (feneb.restart).

    Returns (coordinates, options, info): the FENEBCoordinate list, the keyword
    arguments of FENEB_Optimize that must be identical to the original run
    (pass them together with resumeFrom=restartPath, and any of the free ones:
    maxIterations, forceTolerance, numberOfProcesses, trajectory options), and
    a summary dict: iteration, nextIteration, numberOfImages, optimizer,
    rmsForce, averagedForce, atomicNumbers, temperature.
    """
    checkpoint = Unpickle(restartPath)
    if "settings" not in checkpoint:
        raise ValueError("{} was written by an old FENEB version: it does not hold the settings of the run, "
                         "so it cannot be continued.".format(restartPath))
    settings = checkpoint["settings"]
    (_sampleAll, optimizer, tangent, bandScheme, fixedTerminalImages, forceMetric, definitions, atomicNumbers,
     equilibrationSteps, productionSteps, timeStep, temperature, collisionFrequency, springForceConstant,
     fireSettings, stepRule, spacingTolerance, spacingIterations, convergenceWindow,
     profileAveragingIterations) = settings[:20]
    coordinates = []
    for label, kind, atomIndices, points, distances, forceConstant, period in definitions:
        if kind == "RestraintMultipleTether":
            coordinate = FENEBCoordinate.MultipleTether(label, atomIndices, forceConstant, checkpoint["coordinates"][0])
        elif kind == "RestraintDistance":
            coordinate = FENEBCoordinate.Distance(label, points[0], points[1], forceConstant)
        elif kind == "RestraintDihedral":
            coordinate = FENEBCoordinate.Dihedral(label, *points[:4], forceConstant)
        elif kind == "RestraintAngleDotProduct":
            coordinate = FENEBCoordinate.AngleDotProduct(label, *points[:3], forceConstant)
        elif kind == "RestraintMultipleDistance":
            coordinate = FENEBCoordinate.MultipleDistance(label, distances, forceConstant)
        else:
            raise ValueError("Unknown reaction coordinate type in the checkpoint: {}.".format(kind))
        coordinates.append(coordinate)
    options = {
        "optimizer": optimizer, "tangent": tangent, "bandScheme": bandScheme,
        "fixedTerminalImages": fixedTerminalImages, "forceMetric": forceMetric,
        "equilibrationSteps": equilibrationSteps, "productionSteps": productionSteps, "timeStep": timeStep,
        "temperature": temperature, "collisionFrequency": collisionFrequency,
        "springForceConstant": springForceConstant, "fireOptions": dict(fireSettings), "stepRule": stepRule,
        "spacingTolerance": spacingTolerance, "spacingIterations": spacingIterations,
        "convergenceWindow": convergenceWindow, "profileAveragingIterations": profileAveragingIterations,
        "alignImages": True in settings[20:], "projection": "per_atom" if "per_atom" in settings[20:] else "full" }
    if "retain_rt" in settings[20:]:
        options["removeRotationTranslation"] = False
    if "mixed_spacing" in settings[20:]:
        options["spacingMode"] = "full" if options["projection"] == "per_atom" else "per_atom"
    history = checkpoint.get("history", [])
    info = { "iteration": checkpoint["iteration"], "nextIteration": checkpoint["iteration"] + 1,
             "numberOfImages": len(checkpoint["images"]), "optimizer": optimizer, "temperature": temperature,
             "atomicNumbers": atomicNumbers, "productionSteps": productionSteps,
             "equilibrationSteps": equilibrationSteps,
             "rmsForce": history[-1].get("rmsForce") if history else None,
             "averagedForce": history[-1].get("averagedForce") if history else None }
    return coordinates, options, info


def _WriteCheckpoint(path, checkpoint):
    with tempfile.NamedTemporaryFile(dir=os.path.dirname(os.path.abspath(path)), delete=False) as temporary:
        name = temporary.name
    try:
        Pickle(name, checkpoint)
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def _SampleImageJob(job):
    """Sample an image in serial or in a worker, returning geometry and velocities."""
    (image, imageSystem, coordinates, referenceVector,
     equilibrationSteps, productionSteps, timeStep, temperature, collisionFrequency,
     restraintTrajectoryPaths, restraintTrajectoryFrequency,
     geometryTrajectoryPaths, geometryTrajectoryFrequency, workerSetup, seed, iteration, velocities, removeRotationTranslation) = job
    if workerSetup is not None:
        workerSetup(imageSystem, image)
    imageSystem.scratch.velocities = velocities
    try:
        sampled = SampleImage(imageSystem, coordinates, referenceVector,
                              equilibrationSteps=equilibrationSteps,
                               productionSteps=productionSteps, timeStep=timeStep,
                               temperature=temperature, collisionFrequency=collisionFrequency,
                               removeRotationTranslation=removeRotationTranslation,
                               normalDeviateGenerator=_Generator(seed, 0, iteration, image),
                               log=None, restraintTrajectoryPaths=restraintTrajectoryPaths,
                               restraintTrajectoryFrequency=restraintTrajectoryFrequency,
                               geometryTrajectoryPaths=geometryTrajectoryPaths,
                               geometryTrajectoryFrequency=geometryTrajectoryFrequency)
    except Exception as error:
        raise RuntimeError(f"FENEB image {image}, iteration {iteration}: {error}") from error
    return image, sampled, imageSystem.coordinates3, imageSystem.scratch.velocities


_MolarGasConstant = 8.314462618e-3   # . kJ mol^-1 K^-1


def AutomaticFIREOptions(coordinates, springForceConstant, temperature):
    """FIRE time step and maximum step chosen from the band's own stiffness.

    With pDynamo3's Harmonic restraint E = k (xi - z)^2, the Hessian of the
    tethered free energy A(z) is 2k - (2k)^2 beta Cov(xi) <= 2k for every
    coordinate, and a chain of springs adds at most ~4 k_spring: so
    lambdaMax <= 2 kMax + 4 k_spring, and FIRE's velocity-Verlet ("mass" 1)
    is stable only for dt < 2 / sqrt(lambdaMax). Here maximumTimeStep is
    0.7 of that limit and the initial timeStep half of it.

    maximumStep is half the thermal width of the stiffest restraint,
    sigma = sqrt(kT / 2k): a window never moves by more than about half
    its own sampling spread per iteration (0.018 A for a k = 1000 tether at
    300 K; 2.5 degrees for a k = 0.05 kJ mol^-1 deg^-2 dihedral).

    minimumTimeStep (half the initial timeStep) stops FIRE's dt from
    collapsing under noisy forces (see FIREOptimizer)."""
    kMax = max(float(c.forceConstant) for c in coordinates)
    lambdaMax = 2.0 * kMax + 4.0 * max(float(springForceConstant), 0.0)
    limit = 2.0 / numpy.sqrt(lambdaMax)
    sigma = numpy.sqrt(_MolarGasConstant * float(temperature) / (2.0 * kMax))
    return { "maximumTimeStep": 0.7 * limit, "timeStep": 0.35 * limit, "minimumTimeStep": 0.175 * limit,
             "maximumStep": 0.5 * sigma }


# . Semelak et al. 2023 step-size heuristic (section 2.2.2): lambda (in the
# . band's coordinate units, Angstrom for a Cartesian RCS) chosen from the
# . current |grad A|max; thresholds converted from kcal/(mol A) to kJ.
_KCAL = 4.184
PaperStepRule = ( ( 5.0 * _KCAL, 0.005 ), ( 2.5 * _KCAL, 0.002 ), ( 0.0, 0.0001 ) )
# . The authors' executable (MALBECC feneb, opt.f90 "smartstep", unchanged since
# . 2021) uses different thresholds and four step lengths.
MalbeccStepRule = ( ( 11.5 * _KCAL, 0.005 ), ( 2.3 * _KCAL, 0.002 ), ( 0.23 * _KCAL, 0.001 ), ( 0.0, 0.0001 ) )


def AtomGroups(coordinates):
    """Index groups of the flat band vector that form one "atom" for the
    paper's per-atom metrics: x,y,z triplets of a MultipleTether
    coordinate, single components of every scalar coordinate."""
    groups, offset = [], 0
    for coordinate in coordinates:
        if coordinate.dimension > 1:
            groups.extend([ list(range(offset + 3 * j, offset + 3 * j + 3)) for j in range(coordinate.dimension // 3) ])
        else:
            groups.append([ offset ])
        offset += coordinate.dimension
    return groups


def PerAtomRMS(vector, groups):
    """sqrt(mean over atoms of |v_atom|^2) -- the paper's "root mean square
    of the atomic free energy gradients"."""
    vector = numpy.asarray(vector, dtype=float)
    return float(numpy.sqrt(numpy.mean([ numpy.sum(vector[g] ** 2) for g in groups ])))


def PerAtomMaximum(vector, groups):
    vector = numpy.asarray(vector, dtype=float)
    return float(max(numpy.sqrt(numpy.sum(vector[g] ** 2)) for g in groups))


def _ForceNorm(metric, coordinates):
    groups = AtomGroups(coordinates)
    if metric == "atom_max":
        return lambda force: PerAtomMaximum(force, groups)
    if metric == "atom_rms":
        return lambda force: PerAtomRMS(force, groups)
    if metric == "component_rms":
        return lambda force: float(numpy.sqrt(numpy.mean(force ** 2)))
    raise ValueError("Unknown FENEB force metric: " + str(metric))


def PaperStepLength(metric, rule=PaperStepRule):
    # MALBECC opt.f90 selects the upper interval at each exact threshold.
    inclusive = isinstance(rule, tuple) and rule == MalbeccStepRule
    for threshold, step in rule:
        if metric > threshold or (inclusive and metric == threshold):
            return step
    return rule[-1][1]


def _FlatMeans(coordinates, sampled, reference, periods):
    """Sampled mean of every flat component, unwrapped next to `reference`
    for periodic components."""
    mean = numpy.array([ v for c in coordinates for v in sampled[c.label]["mean"] ])
    if periods is not None:
        mask = periods > 0.0
        d = mean[mask] - reference[mask]
        mean[mask] = reference[mask] + (d + 0.5 * periods[mask]) % periods[mask] - 0.5 * periods[mask]
    return mean


def FENEB_OptimizeEndpoint(system, coordinates, reference, startCoordinates=None, maxIterations=50,
                            equilibrationSteps=5000, productionSteps=5000, timeStep=0.001,
                            temperature=300.0, collisionFrequency=5.0, forceTolerance=2.5 * _KCAL,
                            stepRule=PaperStepRule, log=logFile, seed=None, endpointIndex=0, forceMetric="atom_rms",
                            progress=False, removeRotationTranslation=True):
    """Free-energy minimization of one band extreme, Semelak et al. 2023
    section 2.2.2: restrained MD at `reference`, mean <q> and gradient
    grad A(<q>) = -2k(<q> - q_ref) (pDynamo E = k dx^2), then
    q_ref,new = <q> - lambda grad A / |grad A|_atom,max, lambda from
    `stepRule` on the per-atom RMS |grad A|max. Converged when that RMS
    <= forceTolerance (kJ/mol per coordinate unit). The output is <q>.

    `system` must not have a RestraintModel yet (a clone is restrained).
    Returns { "reference": final <q> (flat list), "coordinates3": last MD
    frame, "converged": bool, "history": [ { "metric", "step", "mean" } ] }."""
    seed = numpy.random.SeedSequence(seed).entropy
    norm = _ForceNorm(forceMetric, coordinates)
    if LogFileActive(log):
        log.Paragraph(f"FENEB endpoint {endpointIndex}, seed = {seed}.")
    work = Clone(system)
    if startCoordinates is not None:
        work.coordinates3 = Clone(startCoordinates)
    restraintModel = RestraintModel()
    work.DefineRestraintModel(restraintModel)
    for coordinate in coordinates:
        restraintModel[coordinate.label] = Clone(coordinate.restraint)
    groups  = AtomGroups(coordinates)
    periods = numpy.array([ (p if p else 0.0) for p in FlattenPeriods(coordinates) ], dtype=float)
    periods = periods if numpy.any(periods) else None
    z = numpy.array(reference, dtype=float)
    history, converged, mean = [], False, z.copy()
    for iteration in range(maxIterations):
        try:
            sampled = SampleImage(work, coordinates, z, equilibrationSteps=equilibrationSteps,
                               productionSteps=productionSteps, timeStep=timeStep, temperature=temperature,
                               collisionFrequency=collisionFrequency, log=None,
                               removeRotationTranslation=removeRotationTranslation,
                               normalDeviateGenerator=_Generator(seed, 1, iteration, endpointIndex))
        except Exception as error:
            raise RuntimeError(f"FENEB endpoint {endpointIndex}, iteration {iteration}: {error}") from error
        mean  = _FlatMeans(coordinates, sampled, z, periods)
        force = numpy.array([ v for c in coordinates for v in sampled[c.label]["dedvMean"] ])   # . -grad A
        metric = norm(force)
        step   = PaperStepLength(metric, stepRule)
        history.append({ "iteration": iteration, "metric": metric, "step": step, "mean": mean.tolist() })
        if LogFileActive(log):
            log.Paragraph("FENEB endpoint iteration {:d}: |grad A|max ({}) = {:.4f} ({:.4f} kcal/(mol unit)), step = {:g}".format(
                iteration, forceMetric, metric, metric / _KCAL, step))
        if progress:
            print("FENEB endpoint {:d} iteration {:d}: |grad A|max ({}) = {:.4f} ({:.4f} kcal/(mol unit)), step = {:g}".format(
                endpointIndex, iteration, forceMetric, metric, metric / _KCAL, step), flush=True)
        if metric <= forceTolerance:
            converged = True
            break
        z = mean + step * force / max(PerAtomMaximum(force, groups), 1.0e-12)
    return { "reference": mean.tolist(), "coordinates3": Clone(work.coordinates3),
             "converged": converged, "history": history, "seed": seed }


def _TetherSlices(coordinates):
    """Flat-vector index arrays (n atoms x 3) of every Cartesian
    (MultipleTether) coordinate, stacked into one rigid body."""
    rows = []
    for coordinate, section in zip(coordinates, FlattenCoordinateDimensions(coordinates)):
        if coordinate.dimension > 1:
            indices = numpy.arange(section.start, section.stop).reshape(-1, 3)
            rows.extend(indices.tolist())
    return numpy.array(rows, dtype=int) if rows else None


def _Superposition(positions, reference):
    """Rotation R and translation t with positions @ R.T + t ~ reference (Kabsch)."""
    cP, cQ = positions.mean(axis=0), reference.mean(axis=0)
    U, S, Vt = numpy.linalg.svd((positions - cP).T @ (reference - cQ))
    D = numpy.diag([1.0, 1.0, numpy.sign(numpy.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, cQ - cP @ R.T


def _AlignImage(image, reference, slices, band, imageSystem=None, fireState=None):
    """Superimpose band image `image` on `reference` (flat vector) through
    its Cartesian RCS atoms, applying the same rigid motion to the image's
    reference vector, its whole structure, its MD velocities and (FIRE) its
    optimizer position and velocity. Rigid motions leave the free energy of
    an isolated system unchanged, so this only removes the rotational and
    translational drift a laboratory-frame Cartesian band accumulates when
    the images have independent noise. Returns the rms displacement."""
    z = band.images[image]
    P = z[slices]
    R, t = _Superposition(P, numpy.asarray(reference)[slices])
    moved = P @ R.T + t
    displacement = float(numpy.sqrt(numpy.mean(numpy.sum((moved - P) ** 2, axis=1))))
    band.images[image][slices] = moved
    if imageSystem is not None:
        c3 = imageSystem.coordinates3
        X = numpy.array([ [c3[i, k] for k in range(3)] for i in range(c3.rows) ]) @ R.T + t
        for i in range(c3.rows):
            for k in range(3):
                c3[i, k] = float(X[i, k])
        velocities = imageSystem.scratch.Get("velocities", None)
        if velocities is not None and len(velocities) % 3 == 0:
            V = numpy.array([ velocities[j] for j in range(len(velocities)) ]).reshape(-1, 3) @ R.T
            for j, value in enumerate(V.reshape(-1)):
                velocities[j] = float(value)
    if fireState is not None:
        fireState.x = band.images[image].copy()
        fireState.v[slices] = fireState.v[slices] @ R.T
    return displacement


def _WriteBandTrajectory(path, carrierSystem, imageSystems):
    """Write one ".ptGeo" trajectory (vanilla pDynamo3's own
    SystemGeometryTrajectory) with one frame per band image, in image
    order -- the band's own path as a sequence of structures, exactly the
    same representation pDynamo3's energy-only chain-of-states/NEB code
    uses for its "imageTrajectory". `carrierSystem` is only used to carry
    `coordinates3` frame by frame; it is never read back by the caller."""
    trajectory = ExportTrajectory(path, carrierSystem, log=None)
    trajectory.WriteHeader()
    for imageSystem in imageSystems:
        trajectory.owner.coordinates3 = imageSystem.coordinates3
        trajectory.WriteOwnerData()
    trajectory.WriteFooter()
    trajectory.Close()


def FENEB_Optimize(system, coordinates, initialImages, initialCoordinates=None, maxIterations=200,
                    equilibrationSteps=2000, productionSteps=5000, timeStep=0.001,
                    temperature=300.0, collisionFrequency=25.0,
                    springForceConstant=10.0, forceTolerance=2.5 * _KCAL,  # kJ/mol/A = 2.5 kcal/mol/A (original formulation)
                    fixedTerminalImages=True, restartFile=_DefaultRestartFile,
                    trajectoryDirectory=None, writeTrajectoriesEveryIteration=False,
                    ptResFrequency=1, ptGeoFrequency=100, writeGeometryTrajectory=True,
                    numberOfProcesses=1, workerSetup=None, fireOptions=None, tangent=None,
                    convergenceWindow=1, displacementTolerance=None,
                    profileAveragingIterations=10, bandScheme="redistribute",
                    optimizer="fire", stepRule=PaperStepRule,
                    log=logFile, seed=None, forceMetric=None, resumeFrom=None,
                    spacingTolerance=0.0001, spacingIterations=1000, alignImages=False,
                    projection="full", progress=False, spacingMode=None,
                    removeRotationTranslation=True):
    """Optimize a FENEB band.

    system          -- a pMolecule.System with its MM/QC/NB model(s) already
                        defined (no RestraintModel yet -- this function
                        attaches one).
    coordinates     -- a list of FENEBCoordinate objects (the band's
                        reaction coordinates/collective variables).
    initialImages   -- a list/array of reference vectors, one per image,
                        each of length len(coordinates).
    initialCoordinates -- optional list of Coordinates3, one per image
                        (None entries allowed): the starting geometry for
                        that image's clone, instead of `system`'s own
                        current structure. Use this when real per-image
                        structures are available (e.g. interpolated via
                        pSimulation.GrowingStringInitialPath between a
                        reactant and a product, or taken from an existing
                        scan/trajectory) rather than relying on restrained
                        MD alone to drag every image there from one shared
                        starting point. Default None: every image clones
                        `system`'s current structure, unchanged from
                        earlier versions of this function.
    forceTolerance  -- convergence threshold on the maximum per-image force norm (same units as the restraint
                        energy model's derivative, e.g. kJ mol^-1 unit^-1).
    restartFile     -- path a checkpoint (band reference vectors + each
                        image's current coordinates3) is written to after
                        every iteration; None disables checkpointing.
    trajectoryDirectory -- if given, after every iteration this directory
                        gets: "band.ptGeo" at the top level (one frame per
                        image, the band's current structures -- so
                        whatever is on disk when the run stops, converged
                        or not, is the final band); and, inside it, a
                        "data_collection/" subfolder with one
                        "window<N>.ptRes" per active image (the production
                        restrained-MD trajectory from that image's *last*
                        sampling call, WHAM-ready: feed these paths to
                        vanilla pDynamo3's own pSimulation.WHAM for the
                        free-energy profile) -- the same folder name and
                        "window<N>[.ptRes|.ptGeo]" naming EasyHybrid's own
                        Umbrella Sampling tool uses for its data-collection
                        windows, so a FENEB run's output folder can be
                        opened directly in EasyHybrid's Umbrella Sampling
                        Browser. All are overwritten each iteration -- only
                        the latest iteration's data is kept by default.
    writeGeometryTrajectory -- if True (default) and trajectoryDirectory is
                        set, also write a companion "data_collection_traj/
                        window<N>.ptGeo" per image -- the actual MD
                        geometries from the same production run as the
                        .ptRes above (same two-writer pattern Umbrella
                        Sampling's own data-collection MD call uses).
    ptResFrequency, ptGeoFrequency -- how often (in production MD steps) a
                        frame is saved to the .ptRes / .ptGeo trajectories
                        above; the mean-force estimate itself always uses
                        every step regardless of these.
    writeTrajectoriesEveryIteration -- if True (and trajectoryDirectory is
                        set), additionally keep one numbered copy per
                        iteration ("band_iter_<NNN>.ptGeo" at the top level,
                        "data_collection/iterations/window<N>_iter_<NNN>.ptRes",
                        "data_collection_traj/iterations/window<N>_iter_<NNN>.ptGeo")
                        from the same sampling runs, at no extra sampling
                        cost -- useful to inspect/visualize the band's
                        evolution, but normally unnecessary (and far more
                        disk use) for a production run. Kept in their own
                        "iterations" subfolder (not directly beside the
                        plain "window<N>.ptRes"/".ptGeo" files) so they
                        never get picked up by the Umbrella Sampling
                        Browser's own "window<N>.ptRes" window listing.
    numberOfProcesses -- if > 1, the images in one iteration are sampled in
                        parallel, each in its own worker process (a
                        multiprocessing.Pool, created once and reused for
                        every iteration): within a single iteration, every
                        image's restrained-MD sampling depends only on
                        that image's own current band position (the band's
                        inter-image distances used for the FIRE step are
                        computed once, before any image in that iteration
                        is sampled), so this is embarrassingly parallel --
                        the same result as sampling sequentially, just
                        batched, mirroring how EasyHybrid's own Umbrella
                        Sampling already parallelizes its independent
                        windows. Default 1: sequential, unchanged from
                        earlier versions of this function.
    workerSetup       -- optional callable `workerSetup(imageSystem, image)`,
                        called once per image right before it is sampled
                        (in whichever process -- the main one, or a pool
                        worker -- actually samples it). Lets a caller that
                        knows about a particular QC engine isolate its
                        scratch files per image (addOns.pyFENEB itself has
                        no such engine-specific knowledge); ignored when
                        None (default).

    fireOptions       -- optional dict of FIREOptimizer keyword options.
                        timeStep, maximumTimeStep and maximumStep default
                        to AutomaticFIREOptions (stability limit from the
                        stiffest restraint and the springs; maximumStep
                        from its thermal width); any key given here
                        overrides the automatic value. maximumStep is in
                        the band's own coordinate units (Angstrom,
                        degrees, ...).

    tangent           -- "improved" (FIRE default): Henkelman-Jonsson improved
                        tangent driven by the free-energy profile obtained
                        each iteration by integrating the mean force along
                        the band (FENEBBand.FreeEnergyProfile); this needs
                        the terminal images' mean forces too, so they are
                        always sampled. "bisector" (paper default) weights each unit secant equally.
                        "central" uses the chord between adjacent images (MALBECC option 0).

    convergenceWindow -- number of most recent iterations W used by the
                        convergence tests (default 1: the instantaneous
                        force, as before). With W > 1 the per-image NEB
                        force VECTORS are averaged over the last W
                        iterations before evaluating the chosen force norm that is
                        compared with `forceTolerance`: sampling noise in
                        the mean force averages down ~1/sqrt(W), whereas a
                        real residual force does not. The noise level of a
                        single iteration is logged ("noise") to help pick
                        forceTolerance.
    displacementTolerance -- optional stagnation test: converged when no
                        active image has moved more than this (RMS over its
                        components, band coordinate units) over the last
                        `convergenceWindow` iterations. None disables it.
    profileAveragingIterations -- the final free-energy profile
                        (report["profile"]) is the mean (and standard
                        deviation) of the per-iteration profiles over the
                        last N iterations -- a single iteration's profile
                        fluctuates by a few kJ/mol.

    bandScheme        -- "coupled": Henkelman-Jonsson NEB, the
                        perpendicular mean force plus a spring force along
                        the tangent, in one FIRE step. "redistribute" (default): the
                        paper's "uncoupled" scheme (Semelak et al. 2023,
                        section 2.2.4) in string-method form -- a FIRE step
                        on the perpendicular force only, then the interior
                        images are moved back to equal arc length along the
                        band (FENEBBand.Redistribute); springForceConstant
                        is ignored. Avoids the spring-force plateau a noisy,
                        curved band can get stuck on (alanine dipeptide);
                        converged faster on both validation cases
                        (cyclohexane 17 vs 33 iterations, alanine
                        dipeptide 68 vs not converged in 150).

    optimizer         -- "fire" (default): FIRE steps on the reference
                        vectors z, the mean force assigned to z. "paper":
                        Semelak et al. 2023 uncoupled scheme
                        (section 2.2.4, eqs. 9-10): the band is evaluated at
                        the sampled means <q> (using the selected tangent), each
                        image moves to <q> + lambda F_perp / |F_perp|_atom,max
                        with lambda from `stepRule` on the selected force metric,
                        then tangential springs relax the adjacent gap differences.
                        In this mode the logged/converged force is the
                        selected metric (per-atom RMS by default), and the profile is
                        integrated along the means.

    spacingTolerance, spacingIterations -- maximum adjacent gap difference and inner step limit (paper).
    projection -- "full" (default): tangent, perpendicular projection and
                  spacing in the full RCS space, as the paper's eqs. 5-7 are
                  written. "per_atom" (optimizer="paper" and Cartesian RCS
                  only): every atom gets its own tangent, projection and
                  spring, as the authors' Fortran (MALBECC neb.f90) actually
                  computes them; the spacing relaxation is then MALBECC's
                  per-atom spring loop (step 0.001 per cycle;
                  spacingTolerance/spacingIterations as its maxdist/nscycle,
                  e.g. 0.001 and 50000).
    removeRotationTranslation -- Forward the pDynamo rigid-body removal flag to
                  equilibration and production. Default True preserves legacy runs.
                  Set False to sample absolute Cartesian tethers without RT projection.
    spacingMode -- Optional paper-mode spacing operator ("full" or "per_atom").
                  Defaults to projection for compatibility.
    progress   -- True prints one line per iteration (max force, averaged force,
                  displacement, free energies) to the terminal while the run
                  goes on. The same lines are always written to the log.
    alignImages -- superimpose every image on image 0 (Kabsch on the Cartesian
                  RCS atoms) before the run and after every band update,
                  moving its reference, structure and velocities rigidly
                  (the variant of the paper's Fig. S1). Removes the rigid-body
                  drift of a laboratory-frame Cartesian band, which grows when
                  the images have independent noise. Isolated systems only
                  (no periodic box or fixed atoms). Requires a MultipleTether
                  coordinate to have an effect.
    seed -- master seed for independent per-image and per-iteration MD streams.
    forceMetric -- atom_rms (paper default), component_rms (FIRE default), or atom_max.
    resumeFrom -- checkpoint path. maxIterations counts additional iterations.
                  Legacy geometry-only checkpoints start fresh MD and optimizer state.
                  Use the same molecular system, Hamiltonian and RC definitions when resuming.
    Returns a report dict:
        { "band": FENEBBand, "history": [ per-iteration dicts ], "converged": bool,
          "imageSystems": [ one System per image, final state ],
          "profile": { "s", "A", "AStd", "iterations" } or None }
    """
    if spacingTolerance <= 0 or spacingIterations < 1:
        raise ValueError("Spacing tolerance and iteration limit must be positive.")
    if maxIterations < 1:
        raise ValueError("maxIterations must be positive.")
    if alignImages:
        if getattr(system, "symmetry", None) is not None:
            raise ValueError("alignImages rotates whole structures and is only valid without a periodic box.")
        free = getattr(system, "freeAtoms", None)
        if free is not None and len(free) < len(system.atoms):
            raise ValueError("alignImages rotates whole structures, including fixed atoms. Set alignImages=False.")
    defaultTangent = tangent is None
    if defaultTangent:
        tangent = "bisector" if optimizer == "paper" else "improved"
    checkpoint = Unpickle(resumeFrom) if resumeFrom is not None else {}
    if checkpoint:
        initialImages = checkpoint["images"]
        initialCoordinates = checkpoint["coordinates"]
        if "seed" in checkpoint:
            if seed is not None and seed != checkpoint["seed"]:
                raise ValueError("The requested seed differs from the checkpoint.")
            seed = checkpoint["seed"]
    seed = numpy.random.SeedSequence(seed).entropy
    if forceMetric is None:
        forceMetric = "atom_rms" if optimizer == "paper" else "component_rms"
    norm = _ForceNorm(forceMetric, coordinates)
    restraintModel = RestraintModel()
    system.DefineRestraintModel(restraintModel)
    for coordinate in coordinates:
        restraintModel[coordinate.label] = coordinate.restraint

    if optimizer not in ("fire", "paper"):
        raise ValueError("optimizer must be 'fire' or 'paper'.")
    if projection not in ("full", "per_atom"):
        raise ValueError("projection must be 'full' or 'per_atom'.")
    if spacingMode is None:
        spacingMode = projection
    elif spacingMode not in ("full", "per_atom") or optimizer != "paper":
        raise ValueError("spacingMode requires optimizer='paper' and 'full' or 'per_atom'.")
    if "per_atom" in (projection, spacingMode):
        if optimizer != "paper":
            raise ValueError("projection='per_atom' is implemented for optimizer='paper' only.")
        if any(c.dimension == 1 for c in coordinates):
            raise ValueError("projection='per_atom' needs Cartesian (MultipleTether) coordinates only: "
                             "a per-'atom' projection of a scalar coordinate removes its whole force.")
    if optimizer == "paper":
        bandScheme = "redistribute"
    if bandScheme not in ("coupled", "redistribute"):
        raise ValueError("bandScheme must be 'coupled' or 'redistribute'.")
    if bandScheme == "redistribute":
        springForceConstant = 0.0
    band = FENEBBand(initialImages, fixedTerminalImages=fixedTerminalImages,
                      springForceConstant=springForceConstant,
                      periods=FlattenPeriods(coordinates))
    if band.dimension != sum(c.dimension for c in coordinates):
        raise ValueError("Band image dimensions do not match the reaction coordinates.")
    if initialCoordinates is not None and len(initialCoordinates) != band.numberOfImages:
        raise ValueError("Expected one initial geometry per band image.")
    activeImages = band.ActiveImages()

    # Keep an independent geometry and MD velocity vector for each image.
    imageSystems = [ Clone(system) for _ in range(band.numberOfImages) ]
    if initialCoordinates is not None:
        for image, coordinates3 in enumerate(initialCoordinates):
            if coordinates3 is not None:
                imageSystems[image].coordinates3 = Clone(coordinates3)

    tetherSlices = _TetherSlices(coordinates) if alignImages else None
    if tetherSlices is not None and not checkpoint:
        for image in range(1, band.numberOfImages):
            _AlignImage(image, band.images[0], tetherSlices, band, imageSystem=imageSystems[image])

    if trajectoryDirectory is not None:
        os.makedirs(trajectoryDirectory, exist_ok=True)
        dataCollectionDirectory     = os.path.join(trajectoryDirectory, "data_collection")
        dataCollectionTrajDirectory = os.path.join(trajectoryDirectory, "data_collection_traj")
        os.makedirs(dataCollectionDirectory, exist_ok=True)
        if writeGeometryTrajectory:
            os.makedirs(dataCollectionTrajDirectory, exist_ok=True)
        if writeTrajectoriesEveryIteration:
            # . Own subfolder, not directly beside the plain "window<N>.ptRes"/
            # . ".ptGeo" files -- those alone are what the Umbrella Sampling
            # . Browser's "window<N>.*" glob is meant to pick up.
            dataCollectionIterationsDirectory = os.path.join(dataCollectionDirectory, "iterations")
            os.makedirs(dataCollectionIterationsDirectory, exist_ok=True)
            if writeGeometryTrajectory:
                dataCollectionTrajIterationsDirectory = os.path.join(dataCollectionTrajDirectory, "iterations")
                os.makedirs(dataCollectionTrajIterationsDirectory, exist_ok=True)
        # . A dedicated clone, used only to carry coordinates3 frame-by-frame
        # . when writing "band.ptGeo" -- never touched for anything else,
        # . so writing to it can never affect the real per-image systems.
        trajectoryCarrierSystem = Clone(system)

    fireSettings = AutomaticFIREOptions(coordinates, springForceConstant, temperature)
    fireSettings.update(fireOptions or {})
    fireOptimizers = { image: FIREOptimizer(**fireSettings) for image in activeImages }
    fireStates     = { image: fireOptimizers[image].NewState(band.images[image]) for image in activeImages }

    coordinateDefinitions = []
    for c in coordinates:
        restraint = c.restraint
        points = tuple(getattr(restraint, key, None) for key in ("point1", "point2", "point3", "point4"))
        coordinateDefinitions.append((c.label, type(restraint).__name__, c.atomIndices, points,
                                      getattr(restraint, "distances", None), c.forceConstant, c.period))
    sampleAll = defaultTangent or (trajectoryDirectory is not None) or (tangent == "improved")
    settings = (sampleAll, optimizer, tangent, bandScheme, fixedTerminalImages, forceMetric,
                coordinateDefinitions, tuple(a.atomicNumber for a in system.atoms),
                equilibrationSteps, productionSteps, timeStep, temperature, collisionFrequency,
                springForceConstant, fireSettings, stepRule, spacingTolerance, spacingIterations,
                convergenceWindow, profileAveragingIterations) + ((True,) if alignImages else ()) \
               + (("per_atom",) if projection == "per_atom" else ())
    if not removeRotationTranslation:
        settings += ("retain_rt",)
    if spacingMode != projection:
        settings += ("mixed_spacing",)
    if "settings" in checkpoint and checkpoint["settings"] != settings:
        raise ValueError("Incompatible band or optimizer settings in checkpoint.")
    fireStates = checkpoint.get("fireStates", fireStates)
    velocities = checkpoint.get("velocities", [None] * band.numberOfImages)
    start = checkpoint.get("iteration", -1) + 1
    history = checkpoint.get("history", [])
    converged = False

    historyPath = FENEBAnalysis.HistoryPath(trajectoryDirectory) if trajectoryDirectory is not None else None
    if historyPath is not None and (start == 0 or not os.path.exists(historyPath)):
        _forceConstants = [ c.forceConstant for c in coordinates for _ in range(c.dimension) ]
        open(historyPath, "w").close()
        FENEBAnalysis.AppendHistory(historyPath, {
            "type": "header", "optimizer": optimizer, "tangent": tangent, "bandScheme": bandScheme, "forceMetric": forceMetric,
            "projection": projection, "spacingMode": spacingMode if optimizer == "paper" else None,
            "stepRule": stepRule if optimizer == "paper" else None, "alignImages": alignImages,
            "collisionFrequency": collisionFrequency, "temperature": temperature, "seed": str(seed), "forceTolerance": forceTolerance,
            "removeRotationTranslation": removeRotationTranslation,
            "spacingIterations": spacingIterations, "spacingTolerance": spacingTolerance,
            "atomIndices": [ c.atomIndices for c in coordinates ],
            "numberOfImages": band.numberOfImages, "dimension": band.dimension, "springForceConstant": springForceConstant,
            "labels": [ c.label for c in coordinates ], "dimensions": [ c.dimension for c in coordinates ],
            "forceConstants": _forceConstants, "periods": [ (p if p else 0.0) for p in FlattenPeriods(coordinates) ],
            "productionSteps": productionSteps, "equilibrationSteps": equilibrationSteps, "timeStep": timeStep,
            "convergenceWindow": convergenceWindow, "profileAveragingIterations": profileAveragingIterations })

    if LogFileActive(log):
        if checkpoint and "settings" not in checkpoint:
            log.Paragraph("Legacy checkpoint: starting fresh velocity, optimizer and averaging state.")
        log.Paragraph("FENEB: {:d} images ({:d} active), {:d} reaction coordinate(s) "
                      "({:d} flat dimension(s) total), force tolerance {:.3f}.".format(
                          band.numberOfImages, len(activeImages), len(coordinates), band.dimension, forceTolerance))
        log.Paragraph(f"FENEB optimizer = {optimizer}, band scheme = {bandScheme}, force metric = {forceMetric}, "
                      f"tangent = {tangent}, projection = {projection}, step rule = {stepRule}, seed = {seed}.")
        if optimizer == "fire": log.Paragraph("FENEB FIRE settings: " + ", ".join("{} = {:.4g}".format(key, value)
                                                         for key, value in sorted(fireSettings.items())))

    # . A free energy *profile* along the whole band needs sampling at
    # . every image, including the fixed terminal ones (an umbrella-sampling
    # . PMF needs continuous window coverage end to end) -- but there is no
    # . reason to pay for that sampling unless trajectories are actually
    # . being written, since fixed images contribute nothing to the band
    # . optimization itself.
    if tangent not in ("improved", "bisector", "central"):
        raise ValueError("tangent must be improved, bisector or central.")
    imagesToSample = list(range(band.numberOfImages)) if sampleAll else activeImages

    # . A pool created once and reused for every iteration (not recreated
    # . per iteration -- forking worker processes has real overhead, and
    # . there can be dozens of iterations). None (numberOfProcesses<=1)
    # . means "sample every image directly in this process", exactly as
    # . before.
    if numberOfProcesses: numberOfProcesses = min(numberOfProcesses, len(imagesToSample))   # . more workers than images is useless
    pool = multiprocessing.Pool(processes=numberOfProcesses) if numberOfProcesses and numberOfProcesses > 1 else None
    try:
        for iteration in range(start, start + maxIterations):
            distances      = band.Distances()
            iterationReport = { "iteration": iteration, "images": {} }

            jobs = []
            for image in imagesToSample:
                restraintTrajectoryPaths = None
                geometryTrajectoryPaths  = None
                if trajectoryDirectory is not None:
                    # . "window<N>.ptRes"/".ptGeo" -- the exact naming Umbrella
                    # . Sampling's own data-collection windows use, so the
                    # . Umbrella Sampling Browser can open this folder directly.
                    restraintTrajectoryPaths = [ os.path.join(dataCollectionDirectory, "window{:d}.ptRes".format(image)) ]
                    if writeTrajectoriesEveryIteration:
                        restraintTrajectoryPaths.append(os.path.join(
                            dataCollectionIterationsDirectory, "window{:d}_iter_{:03d}.ptRes".format(image, iteration)))
                    if writeGeometryTrajectory:
                        geometryTrajectoryPaths = [ os.path.join(dataCollectionTrajDirectory, "window{:d}.ptGeo".format(image)) ]
                        if writeTrajectoriesEveryIteration:
                            geometryTrajectoryPaths.append(os.path.join(
                                dataCollectionTrajIterationsDirectory, "window{:d}_iter_{:03d}.ptGeo".format(image, iteration)))

                jobs.append((image, imageSystems[image], coordinates, band.images[image],
                             equilibrationSteps, productionSteps, timeStep, temperature, collisionFrequency,
                             restraintTrajectoryPaths, ptResFrequency,
                             geometryTrajectoryPaths, ptGeoFrequency, workerSetup, seed, iteration, velocities[image], removeRotationTranslation))

            # . Every image's job above only reads `band.images`/`distances`
            # . as they stood BEFORE this iteration's sampling -- so running
            # . them out of order (across processes) or all before any FIRE
            # . step below (instead of interleaved, as the old sequential
            # . loop did) changes nothing: same result, just batched.
            results = pool.map(_SampleImageJob, jobs) if pool is not None else [ _SampleImageJob(job) for job in jobs ]

            # . Mean force on the band variable z (the restraint target):
            # .   A(z) = -kT ln < exp(-beta E_restraint(xi; z)) >,
            # .   dA/dz = < dE_restraint/dz > = - < dE_restraint/dxi > = - dedvMean
            # . (E_restraint depends on xi - z only). The descent FORCE is
            # . -dA/dz = +dedvMean: the target moves toward where the
            # . restrained system itself drifts (<xi>). Flattened: each
            # . coordinate's own dedvMean is a length-`dimension` list.
            descentForces = {}
            for image, sampled, imageCoordinates3, velocity in results:
                velocities[image] = velocity
                # . Keep this image's persistent System in sync with its
                # . post-sampling geometry (a no-op in-process; the sync point
                # . for a forked worker, which only mutated its own copy).
                imageSystems[image].coordinates3 = imageCoordinates3
                if pool is not None:
                    imageSystems[image].scratch.velocities = velocity
                    for coordinate, section in zip(coordinates, FlattenCoordinateDimensions(coordinates)):
                        coordinate.SetReference(imageSystems[image], band.images[image, section])
                descentForces[image] = numpy.array([ v for c in coordinates for v in sampled[c.label]["dedvMean"] ])
                iterationReport["images"][image] = { "sampled": sampled }

            if optimizer == "paper":
                means = { i: _FlatMeans(coordinates, iterationReport["images"][i]["sampled"], band.images[i], band.periods)
                          for i in descentForces }
                atMeans = FENEBBand(band.images, fixedTerminalImages=fixedTerminalImages, springForceConstant=0.0,
                                    periods=FlattenPeriods(coordinates))
                for i in activeImages:
                    atMeans.images[i] = means[i]
                freeEnergies = None
                if sampleAll:
                    profileBand = FENEBBand([ means[i] for i in range(band.numberOfImages) ],
                                            periods=FlattenPeriods(coordinates))
                    freeEnergies = profileBand.FreeEnergyProfile([ descentForces[i] for i in range(band.numberOfImages) ])
                    iterationReport["freeEnergies"] = freeEnergies.tolist()
                    d = profileBand.Distances()
                    iterationReport["arcLength"] = numpy.concatenate([[0.0], numpy.cumsum(d[:-1])]).tolist()
                groups = AtomGroups(coordinates)
                perp   = {}
                for i in activeImages:
                    perp[i] = descentForces[i].copy()
                    if 0 < i < band.numberOfImages - 1:
                        if projection == "per_atom":
                            perp[i] = atMeans.PerAtomPerpendicular(i, perp[i], groups, tangent, freeEnergies)
                        else:
                            t = atMeans.Direction(i, tangent, freeEnergies)
                            perp[i] -= numpy.dot(perp[i], t) * t
                    band.rmsForces[i] = norm(perp[i])
                metric  = max(band.rmsForces[i] for i in activeImages) if activeImages else 0.0
                stepLen = PaperStepLength(metric, stepRule)
                maxAtom = max(PerAtomMaximum(perp[i], groups) for i in activeImages) if activeImages else 1.0
                iterationReport["bandLength"] = float(numpy.sum(atMeans.Distances()))
                iterationReport["noise"] = max(
                    float(numpy.sqrt(numpy.mean(numpy.array([ v for c in coordinates
                        for v in iterationReport["images"][i]["sampled"][c.label]["dedvSE"] ]) ** 2)))
                    for i in activeImages) if activeImages else 0.0
                iterationReport["paperStep"] = stepLen
                for i in activeImages:
                    band.images[i] = means[i] + stepLen * perp[i] / max(maxAtom, 1.0e-12)
                if tetherSlices is not None:
                    iterationReport["alignment"] = max(
                        _AlignImage(i, band.images[0], tetherSlices, band, imageSystem=imageSystems[i])
                        for i in range(1, band.numberOfImages))
                if spacingMode == "per_atom":
                    spacing = band.RelaxSpacingPerAtom(groups, tolerance=spacingTolerance,
                                                       maximumIterations=spacingIterations, tangent=tangent)
                else:
                    spacing = band.RelaxSpacing(spacingTolerance, spacingIterations)
                iterationReport["spacing"] = spacing
                imageForces = perp
                for image in iterationReport["images"]:
                    iterationReport["images"][image]["rmsForce"] = band.rmsForces[image]
                iterationReport["imageForces"]   = { i: perp[i].copy() for i in activeImages }
                iterationReport["fireTimeSteps"] = [ 0.0 for i in activeImages ]
                iterationReport["bandImages"]    = band.images.copy()

            # . Free-energy profile along the band at the positions just
            # . sampled (all images sampled when sampleAll).
            if optimizer == "paper":
                freeEnergies = numpy.array(iterationReport["freeEnergies"]) if "freeEnergies" in iterationReport else None
            else:
                freeEnergies = None
                if sampleAll:
                    freeEnergies = band.FreeEnergyProfile([ descentForces[i] for i in range(band.numberOfImages) ])
                    iterationReport["freeEnergies"] = freeEnergies.tolist()
                iterationReport["bandLength"] = float(numpy.sum(distances))
                iterationReport["arcLength"]  = numpy.concatenate([[0.0], numpy.cumsum(distances[:-1])]).tolist()
                # . One-iteration statistical noise of the mean force: max over
                # . active images of the RMS (over components) block standard error.
                iterationReport["noise"] = max(
                    float(numpy.sqrt(numpy.mean(numpy.array([ v for c in coordinates
                        for v in iterationReport["images"][i]["sampled"][c.label]["dedvSE"] ]) ** 2)))
                    for i in activeImages) if activeImages else 0.0

                # . All NEB forces first, from the band as it was sampled; only
                # . then move the images (moving image i-1 before computing image
                # . i's tangent would mix old forces with new geometry).
                imageForces = { image: band.ImageForce(image, descentForces[image], distances=distances, tangent=tangent,
                                                        values=(freeEnergies if tangent == "improved" else None))
                                for image in activeImages }
                for image in activeImages:
                    band.rmsForces[image] = norm(imageForces[image])
                    band.images[image] = fireOptimizers[image].Step(fireStates[image], imageForces[image])
                if bandScheme == "redistribute":
                    # . Re-even the spacing, then keep each FIRE state on its
                    # . image and drop the velocity component along the band
                    # . (the redistribution, not FIRE, owns that direction).
                    band.Redistribute()
                    for image in activeImages:
                        state   = fireStates[image]
                        state.x = band.images[image].copy()
                        t       = band.Direction(image, tangent, freeEnergies)
                        state.v = state.v - numpy.dot(state.v, t) * t
                if tetherSlices is not None:
                    iterationReport["alignment"] = max(
                        _AlignImage(i, band.images[0], tetherSlices, band, imageSystem=imageSystems[i],
                                    fireState=fireStates.get(i))
                        for i in range(1, band.numberOfImages))
                for image in iterationReport["images"]:
                    iterationReport["images"][image]["rmsForce"] = band.rmsForces[image]
                iterationReport["imageForces"] = { i: imageForces[i].copy() for i in activeImages }
                iterationReport["fireTimeSteps"] = [ float(fireStates[i].timeStep) for i in activeImages ]
                iterationReport["bandImages"]  = band.images.copy()

            rmsForce = band.RMSForce(activeImages)
            iterationReport["rmsForce"] = rmsForce
            history.append(iterationReport)

            # . Convergence tests over the last W iterations (see docstring).
            W = max(1, int(convergenceWindow))
            averagedForce = None
            displacement  = None
            if len(history) >= W:
                recent = history[-W:]
                averagedForce = max(
                    norm(numpy.mean([ h["imageForces"][i] for h in recent ], axis=0))
                    for i in activeImages) if activeImages else 0.0
            if len(history) > W:
                previous = history[-W - 1]["bandImages"]
                displacement = max(
                    float(numpy.sqrt(numpy.mean(band._Diff(band.images[i], previous[i]) ** 2)))
                    for i in activeImages) if activeImages else 0.0
            iterationReport["averagedForce"] = averagedForce
            iterationReport["displacement"]  = displacement

            if progress or LogFileActive(log):
                line = "FENEB iteration {:d}: max image force = {:.4f}, noise = {:.4f}, band length = {:.4f}".format(
                    iteration, rmsForce, iterationReport["noise"], iterationReport["bandLength"])
                if W > 1 and averagedForce is not None:
                    line += ", {:d}-iteration averaged force = {:.4f}".format(W, averagedForce)
                if displacement is not None:
                    line += ", displacement = {:.4f}".format(displacement)
                if "alignment" in iterationReport:
                    line += ", alignment = {:.4f}".format(iterationReport["alignment"])
                if optimizer == "paper":
                    line += ", spacing residual = {:.5g} ({} inner steps)".format(spacing["residual"], spacing["iterations"])
                    line += ", paper step = {:g} (|grad_perp A|max = {:.3f} kcal/(mol unit))".format(
                        iterationReport["paperStep"], rmsForce / _KCAL)
                elif activeImages:
                    line += ", FIRE dt min/max = {:.3g}/{:.3g}".format(min(iterationReport["fireTimeSteps"]),
                                                                       max(iterationReport["fireTimeSteps"]))
                if freeEnergies is not None:
                    line += ", max A = {:.2f}, A(end) = {:.2f}".format(float(numpy.max(freeEnergies)), float(freeEnergies[-1]))
                if LogFileActive(log):
                    log.Paragraph(line)
            if progress:
                # . Live view on the terminal (flushed at once); the log file is unchanged.
                print(line, flush=True)

            if trajectoryDirectory is not None:
                bandPaths = [ os.path.join(trajectoryDirectory, "band.ptGeo") ]
                if writeTrajectoriesEveryIteration:
                    bandPaths.append(os.path.join(trajectoryDirectory, "band_iter_{:03d}.ptGeo".format(iteration)))
                for bandPath in bandPaths:
                    _WriteBandTrajectory(bandPath, trajectoryCarrierSystem, imageSystems)

            convergedBy = None
            if averagedForce is not None and averagedForce <= forceTolerance:
                convergedBy = "force"
            elif displacementTolerance is not None and displacement is not None and displacement <= displacementTolerance:
                convergedBy = "displacement"
            if optimizer == "paper" and not spacing["converged"]:
                if LogFileActive(log):
                    log.Paragraph(f"Spacing relaxation reached its limit. Maximum gap difference = {spacing['residual']:.6g}.")
                convergedBy = None
            iterationReport["convergedBy"] = convergedBy
            if restartFile is not None:
                checkpoint = {
                    "images"     : band.images,
                    "iteration"  : iteration,
                    "seed": seed, "settings": settings, "velocities": velocities,
                    "fireStates": fireStates, "history": history[-max(W + 1, profileAveragingIterations, 1):],
                    "coordinates": [ imageSystems[i].coordinates3 for i in range(band.numberOfImages) ],
                }
                _WriteCheckpoint(restartFile, checkpoint)

            if historyPath is not None:
                FENEBAnalysis.AppendHistory(historyPath, {
                    "iteration": iteration, "rmsForce": rmsForce, "averagedForce": averagedForce,
                    "displacement": displacement, "noise": iterationReport.get("noise"),
                    "bandLength": iterationReport.get("bandLength"), "arcLength": iterationReport.get("arcLength"),
                    "freeEnergies": iterationReport.get("freeEnergies"), "images": band.images,
                    "imageForceNorms": [ float(norm(iterationReport["imageForces"][i])) if i in iterationReport.get("imageForces", {}) else None
                                         for i in range(band.numberOfImages) ],
                    "convergedBy": convergedBy })

            if convergedBy is not None:
                converged = True
                break
    finally:
        if pool is not None:
            pool.close()
            pool.join()

    # . Final profile: mean/std over the last N iterations' profiles.
    profile  = None
    profiles = [ h for h in history if "freeEnergies" in h ][-max(1, int(profileAveragingIterations)):]
    if profiles:
        A = numpy.array([ h["freeEnergies"] for h in profiles ])
        S = numpy.array([ h["arcLength"]    for h in profiles ])
        profile = { "s"         : S.mean(axis=0).tolist(),
                    "A"         : A.mean(axis=0).tolist(),
                    "AStd"      : A.std(axis=0).tolist(),
                    "iterations": len(profiles) }

    if LogFileActive(log):
        if profile is not None:
            table = log.GetTable(columns=[8, 12, 14, 14])
            table.Start()
            table.Title("Free-energy profile (mean and SD across the last {:d} iterations)".format(profile["iterations"]))
            for heading in ("Image", "s", "A", "Std(A)"):
                table.Heading(heading)
            for i in range(band.numberOfImages):
                table.Entry("{:d}".format(i))
                table.Entry("{:.4f}".format(profile["s"][i]))
                table.Entry("{:.3f}".format(profile["A"][i]))
                table.Entry("{:.3f}".format(profile["AStd"][i]))
            table.Stop()
        if converged:
            log.Paragraph("FENEB converged after {:d} iteration(s) ({} criterion).".format(iteration + 1, convergedBy))
        else:
            log.Paragraph("FENEB did not converge within {:d} iteration(s) "
                           "(max image force = {:.4f}).".format(maxIterations, rmsForce))

    return { "band": band, "history": history, "converged": converged, "imageSystems": imageSystems,
             "profile": profile, "seed": seed, "forceMetric": forceMetric, "convergedBy": convergedBy }
