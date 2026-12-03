"""Pure-numpy transcription of pDynamo3's FIRE (Fast Inertial Relaxation Engine)
minimizer step (pScientific/ObjectiveFunctionIterators/FIREMinimizer.py),
generalized to a flat numpy vector instead of a pScientific.Arrays.Array.

No pDynamo3 import -- usable completely standalone.

FIRE is used (rather than a line-search optimizer such as LBFGS/CG) because
each "force" evaluation here comes from an expensive, *noisy* restrained-MD
mean-force estimate, not a cheap deterministic function -- FIRE needs
exactly one force evaluation per step, with no internal line search that
would otherwise require re-running MD at trial points.

Convention (matching pDynamo3's own ObjectiveFunctionIterators): `g` passed
to `Step` is the FORCE driving descent (i.e. minus the gradient of the
quantity being minimized), not the raw mathematical gradient -- exactly as
FIRE's physically-motivated velocity-Verlet integration requires.
"""

import numpy


class FIREState:

    def __init__(self, x, alpha=0.1, timeStep=0.1):
        self.x              = numpy.array(x, dtype=float)
        self.v              = numpy.zeros_like(self.x)
        self.alpha          = alpha
        self.timeStep       = timeStep
        self.numberPositive = 0
        self.numberOfSteps  = 0


class FIREOptimizer:
    """One-step-at-a-time FIRE optimizer for a small, flat vector of "free"
    (active-image) band variables."""

    def __init__(self, alpha=0.1, alphaDownFactor=0.99, maximumStep=0.01,
                 maximumTimeStep=1.0, stepLatencyFactor=5, timeStep=0.1,
                 timeStepDownFactor=0.5, timeStepUpFactor=1.1, minimumTimeStep=None):
        # . minimumTimeStep: floor for the reset-on-negative-power halving.
        # . With noisy (sampled) forces the power F.v is negative often, and
        # . without a floor dt collapses geometrically -- the step (~dt^2)
        # . then vanishes and the band "stagnates" without converging
        # . (seen on cyclohexane: dt 0.016 -> 0.002 in 20 iterations).
        # . None keeps the original FIRE behaviour (no floor).
        self.minimumTimeStep    = minimumTimeStep
        self.alpha              = alpha
        self.alphaDownFactor    = alphaDownFactor
        self.maximumStep        = maximumStep
        self.maximumTimeStep    = maximumTimeStep
        self.stepLatencyFactor  = stepLatencyFactor
        self.timeStep           = timeStep
        self.timeStepDownFactor = timeStepDownFactor
        self.timeStepUpFactor   = timeStepUpFactor

    def NewState(self, x):
        return FIREState(x, alpha=self.alpha, timeStep=self.timeStep)

    def Step(self, state, g):
        """Advance `state.x` by one FIRE step given the force vector `g`
        (same shape as `state.x`); returns the new `state.x`."""
        g = numpy.asarray(g, dtype=float)
        if state.numberOfSteps > 0:
            dt = state.timeStep
            state.v = state.v + 0.5 * dt * g
            # . `g` here is the FORCE (descent direction, module convention --
            # . see module docstring), so power P = g.v > 0 means force and
            # . velocity are aligned (good: accelerate); P <= 0 means they
            # . oppose (bad: reset). This is the mirror image of pDynamo3's
            # . own FIREMinimizer, whose "g" is the raw gradient (hence its
            # . opposite-signed ">= 0.0" reset condition and its negative
            # . AccelerationConversionFactor doing the equivalent sign flip).
            if numpy.dot(g, state.v) <= 0.0:
                # . Negative or zero power: reset.
                state.alpha          = self.alpha
                state.numberPositive = 0
                state.timeStep       = state.timeStep * self.timeStepDownFactor
                if self.minimumTimeStep is not None:
                    state.timeStep = max(state.timeStep, self.minimumTimeStep)
                state.v[:]           = 0.0
            else:
                # . Positive power: accelerate.
                gNorm = numpy.linalg.norm(g)
                vNorm = numpy.linalg.norm(state.v)
                state.v = state.v * (1.0 - state.alpha)
                if gNorm != 0.0:
                    state.v = state.v + ( state.alpha * vNorm / gNorm ) * g
                if state.numberPositive > self.stepLatencyFactor:
                    state.alpha    *= self.alphaDownFactor
                    state.timeStep  = min(state.timeStep * self.timeStepUpFactor, self.maximumTimeStep)
                state.numberPositive += 1
        dt = state.timeStep
        d  = state.v * dt + 0.5 * g * dt ** 2
        state.v = state.v + 0.5 * g * dt
        # . The largest single-component displacement, not the RMS over all
        # . components -- identical to RMS when d has one component (every
        # . scalar FENEBCoordinate, dimension 1), but for a multi-dimensional
        # . one (e.g. MultipleTether/cartesian_tether, dimension 3*nAtoms)
        # . an RMS-based cap is diluted by sqrt(dimension): capping at the
        # . same nominal `maximumStep` then lets each component move up to
        # . sqrt(dimension) times further than intended, which is what made
        # . FENEB_Optimize's band diverge on an 18-dimensional coordinate
        # . (cyclohexane ring-flip validation, 2026-11-24) even though the
        # . same default was stable for every scalar-coordinate band tested.
        step = numpy.max(numpy.abs(d)) if d.size > 0 else 0.0
        if step > self.maximumStep:
            d = d * (self.maximumStep / step)
        state.x = state.x + d
        state.numberOfSteps += 1
        return state.x
