"""Restrained-MD sampling of one FENEB band image: run a short equilibration
segment (discarded), then a production segment, collecting the per-step
value and analytic restraint derivative (dE_restraint/dvalue) of each
FENEBCoordinate -- from these, FENEBOptimize computes the umbrella-
integration mean-force estimate of the local free-energy gradient.

Same pattern as pDynamo3's own examples/bAlaPhiPsiPMF/PMF1DDynamics.py
(equilibration call, then a data-collection call with a trajectory attached)
-- vanilla pDynamo3 only (pSimulation), no EasyHybrid import.
"""

import os

import numpy

from pCore       import Pickle
from pBabel      import ExportTrajectory
from pSimulation import LangevinDynamics_SystemGeometry

from .FENEBCoordinate import FlattenCoordinateDimensions
from .MeanForce        import BlockStandardError, Drift, Mean, Std


class _SampleCollector:
    """Duck-typed trajectory object for ObjectiveFunction.DefineTrajectory:
    at every logged MD step, records each coordinate's instantaneous value
    (a length-`dimension` list -- see FENEBCoordinate) and
    dE_restraint/dvalue, with no disk I/O.

    For a scalar coordinate (dimension 1), the value comes from
    system.scratch.restraintTerms (filled by RestraintModel's energy
    closure during that step's energy/gradient evaluation already --
    cheaper than recomputing it). A MultipleTether coordinate's own
    restraintTerms entry is its RestraintMultipleTether.Energy()'s
    aggregate (summed) radial distance, not useful here (see its own
    docstring) -- its value is instead read directly off the system's
    current Cartesian coordinates every step."""

    def __init__(self, system, coordinates):
        self.system      = system
        self.coordinates = coordinates
        self.values      = { c.label: [] for c in coordinates }
        self.dedvs       = { c.label: [] for c in coordinates }

    def WriteHeader(self, **kwargs):
        pass

    def WriteOwnerData(self):
        terms = self.system.scratch.restraintTerms
        for c in self.coordinates:
            if c.dimension == 1:
                ( _energy, value ) = terms[c.label]
                value = [value]
            else:
                value = c.ValueFromCoordinates(self.system.coordinates3)
            self.values[c.label].append(value)
            self.dedvs [c.label].append(c.Dedv(value, system=self.system))

    def WriteFooter(self):
        pass

    def Close(self):
        pass


def _RunDynamics(system, stage, steps, **options):
    try:
        report = LangevinDynamics_SystemGeometry(system, steps=steps, **options)
    except Exception as error:
        raise RuntimeError(f"{stage} dynamics failed: {error}") from error
    if report.get("Error") or report.get("Iterations") != steps:
        raise RuntimeError(f"{stage} dynamics completed {report.get('Iterations')} of {steps} steps: "
                           f"{report.get('Error', 'incomplete trajectory')}")


def SampleImage(system, coordinates, referenceVector, equilibrationSteps=2000,
                 productionSteps=5000, timeStep=0.001, temperature=300.0,
                 collisionFrequency=25.0, normalDeviateGenerator=None, log=None,
                 restraintTrajectoryPaths=None, restraintTrajectoryFrequency=1,
                 geometryTrajectoryPaths=None, geometryTrajectoryFrequency=100,
                removeRotationTranslation=True):
    """Move each coordinate's restraint target (on `system`) to
    `referenceVector`, equilibrate, then sample.

    Returns a dict keyed by coordinate label:
        { label: { "mean": .., "std": .., "dedvMean": .., "drift": .., "n": .. } }
    each of "mean"/"std"/"dedvMean"/"drift" is itself a length-`dimension`
    list (length 1 for a scalar coordinate, 3*nAtoms for a MultipleTether
    one -- see FENEBCoordinate). `dedvMean` is the umbrella-integration
    estimate of dE_restraint/dvalue (per component) averaged over the
    production trajectory; FENEBOptimize uses dedvMean as the descent force on the restraint target.

    `restraintTrajectoryPaths`, if given, is a list of ".ptRes" paths: the
    exact same production trajectory used for the mean-force estimate is
    also written to each of them (vanilla pDynamo3's own
    SystemRestraintTrajectoryWriter, WHAM-ready), one saved frame every
    `restraintTrajectoryFrequency` steps -- several paths so a caller can
    keep both a fixed "latest" copy and a per-iteration numbered one from
    the same single MD run, with no extra sampling cost.

    `geometryTrajectoryPaths`, if given, is a list of ".ptGeo" paths: a
    companion geometry trajectory from the same production run, one saved
    frame every `geometryTrajectoryFrequency` steps -- same two-writer,
    two-frequency pattern Umbrella Sampling's own data-collection MD call
    already uses (one restraint-value writer, one geometry writer, both
    attached to the same integrator call).

    The internal mean-force estimate itself always uses every single
    production step regardless of these frequencies (statistically
    required); they only throttle how much gets written to disk.

    removeRotationTranslation is forwarded to both MD segments. False retains
    rigid-body degrees of freedom when using laboratory-frame restraints.

    Only the Langevin integrator is used (matching pDynamo3's own PMF
    example); a velocity-Verlet option would need separate handling since
    its MD driver uses a differently-named temperature keyword
    ("temperatureStart" vs "temperature")."""
    if productionSteps < 1 or equilibrationSteps < 0:
        raise ValueError("Production needs at least one step and equilibration steps must be nonnegative.")
    for coordinate, slice_ in zip(coordinates, FlattenCoordinateDimensions(coordinates)):
        coordinate.SetReference(system, referenceVector[slice_])

    commonOptions = dict(removeRotationTranslation=removeRotationTranslation,
                          collisionFrequency=collisionFrequency, logFrequency=1000,
                          temperature=temperature, timeStep=timeStep, log=log,
                          normalDeviateGenerator=normalDeviateGenerator)

    if equilibrationSteps > 0:
        _RunDynamics(system, "Equilibration", equilibrationSteps, **commonOptions)

    collector    = _SampleCollector(system, coordinates)
    trajectories = [ (collector, 1) ]
    for path in (restraintTrajectoryPaths or []):
        trajectories.append((ExportTrajectory(path, system, log=None), restraintTrajectoryFrequency))
    for path in (geometryTrajectoryPaths or []):
        trajectories.append((ExportTrajectory(path, system, log=None), geometryTrajectoryFrequency))

    _RunDynamics(system, "Production", productionSteps,
                                     trajectories=trajectories, **commonOptions)

    # . SystemRestraintTrajectoryWriter (pBabel, vanilla pDynamo3) only ever
    # writes ONE scalar per restraint label (its own Energy()'s aggregate
    # second return) -- correct and sufficient for a scalar coordinate, but
    # for a MultipleTether one it discards the per-axis breakdown this
    # module already has in `collector.values`. Write that breakdown to a
    # companion file next to each ".ptRes" path (same labels/stride this
    # production run already used), read back by EasyHybrid's own
    # pdynamo/us_data.py -- no change to the vanilla ".ptRes" writer/reader.
    multiDimensional = [ c for c in coordinates if c.dimension > 1 ]
    if multiDimensional and restraintTrajectoryPaths:
        for coordinate in multiDimensional:
            values = collector.values[coordinate.label][::restraintTrajectoryFrequency]
            payload = {
                "dimension"      : coordinate.dimension,
                "target"         : list(coordinate.GetReference(system)),
                "force_constant" : coordinate.forceConstant,
                "atomIndices"    : list(coordinate.atomIndices) if coordinate.atomIndices else None,
                "values"         : values,
            }
            for path in restraintTrajectoryPaths:
                Pickle(os.path.join(path, "tether_{}.pkl".format(coordinate.label)), payload)

    results = {}
    for coordinate in coordinates:
        values = collector.values[coordinate.label]
        if len(values) != productionSteps + 1 or not numpy.isfinite(values).all():
            raise RuntimeError(f"Production returned missing or nonfinite samples for {coordinate.label}.")
        if not numpy.isfinite(collector.dedvs[coordinate.label]).all():
            raise RuntimeError(f"Production returned nonfinite restraint derivatives for {coordinate.label}.")
        if coordinate.period:
            target = coordinate.GetReference(system)[0]
            period = coordinate.period
            values = target + (numpy.asarray(values) - target + period / 2) % period - period / 2
        dedvs  = collector.dedvs [coordinate.label]
        results[coordinate.label] = {
            "mean"     : Mean(values),
            "std"      : Std(values),
            "dedvMean" : Mean(dedvs),
            "dedvSE"   : BlockStandardError(dedvs),
            "drift"    : Drift(values),
            "n"        : len(values),
        }
    return results
