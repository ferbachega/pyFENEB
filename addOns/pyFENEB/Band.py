"""FENEB band: a chain of reference-vector "images" in reduced reaction-
coordinate space, with Henkelman-Jonsson-style tangent/spring NEB math
ported from vanilla pDynamo3's pSimulation/ChainOfStatesPath.py and
ChainOfStatesOptimizer.py (which operate on full Cartesian coordinates) onto
this band's low-dimensional coordinate space.

Pure numpy -- no pDynamo3 import.
"""

import numpy


class FENEBBand:

    def __init__(self, images, fixedTerminalImages=True, springForceConstant=10.0, periods=None):
        """`images`: a sequence of 1D reference vectors, one per image, all
        the same length `d` (the number of FENEBCoordinates).

        `periods`: optional, length-`d` sequence giving each coordinate's
        period (e.g. 360.0 for a FENEBCoordinate.Dihedral; None/0 for a
        non-periodic one such as Distance/MultipleDistance) -- every
        image-to-image DIFFERENCE used below (Distances, Tangent) wraps a
        periodic component into its own principal range first. Without
        this, a periodic coordinate whose reference crosses its own wrap
        boundary (e.g. one image at +179 degrees, its neighbour pushed by
        the optimizer to -179) is seen as a ~358 degree gap instead of the
        true ~2 degrees -- found live validating this project's own FENEB
        wiring on a dihedral-coordinate band (phi/psi, alanine dipeptide):
        the corrupted tangent/spring force at that one image cascades to
        its neighbours every subsequent iteration, and the whole band's
        sampled values devolve into noise (std up to ~100 degrees) instead
        of converging. A non-periodic (Cartesian-coordinate) band, the
        only kind the original FENEB paper itself uses, is unaffected
        either way (periods all None)."""
        self.images              = numpy.array(images, dtype=float)
        self.fixedTerminalImages = fixedTerminalImages
        self.springForceConstant = springForceConstant
        self.rmsForces           = numpy.zeros(self.images.shape[0])
        if periods is None:
            self.periods = None
        else:
            self.periods = numpy.array([ (p if p else 0.0) for p in periods ], dtype=float)
            if not numpy.any(self.periods):
                self.periods = None   # . every component non-periodic -- skip the wrap entirely

    @property
    def numberOfImages(self):
        return self.images.shape[0]

    @property
    def dimension(self):
        return self.images.shape[1]

    def _Diff(self, a, b):
        """a - b, wrapping any periodic component (see periods, __init__) into
        (-period/2, period/2] first."""
        diff = a - b
        if self.periods is not None:
            mask = self.periods > 0.0
            p = self.periods[mask]
            diff[mask] = (diff[mask] + 0.5 * p) % p - 0.5 * p
        return diff

    def ActiveImages(self):
        """Interior images (0 and numberOfImages-1 are frozen by default,
        same default as pDynamo3's ChainOfStatesOptimizer)."""
        n = self.numberOfImages
        if self.fixedTerminalImages:
            return list(range(1, n - 1))
        return list(range(n))

    def Distances(self):
        """Nearest-neighbour distance d(i, i+1) in coordinate space, last entry 0."""
        n = self.numberOfImages
        d = numpy.zeros(n)
        for i in range(n - 1):
            d[i] = numpy.linalg.norm(self._Diff(self.images[i], self.images[i + 1]))
        return d

    def Tangent(self, image):
        """Plain/classic (bisector) tangent: the normalized sum of the two
        unit secants to the neighbours.

        This needs no per-image scalar "value" (energy/free-energy), unlike
        the Henkelman-Jonsson *improved* tangent used for energy-only NEB in
        ChainOfStatesPath.Tangent -- FENEB has no cheap per-iteration
        free-energy value to drive that asymmetric weighting, so this
        bisector weights both directions equally."""
        n = self.numberOfImages
        if image == 0:
            t = self._Diff(self.images[1], self.images[0])
        elif image == n - 1:
            t = self._Diff(self.images[image], self.images[image - 1])
        else:
            dA = self._Diff(self.images[image + 1], self.images[image])
            dB = self._Diff(self.images[image],     self.images[image - 1])
            nA = numpy.linalg.norm(dA)
            nB = numpy.linalg.norm(dB)
            uA = dA / nA if nA > 0.0 else dA
            uB = dB / nB if nB > 0.0 else dB
            t  = uA + uB
        norm = numpy.linalg.norm(t)
        if norm > 0.0:
            t = t / norm
        return t

    def Direction(self, image, tangent, values=None):
        if tangent == "improved":
            return self.ImprovedTangent(image, values)
        if tangent == "central" and 0 < image < self.numberOfImages - 1:
            left = self._Diff(self.images[image], self.images[image - 1])
            right = self._Diff(self.images[image + 1], self.images[image])
            chord = left + right
            length = numpy.linalg.norm(chord)
            return chord / length if length else chord
        return self.Tangent(image)

    def RelaxSpacing(self, tolerance, maximumIterations):
        """Relax tangential spring forces on interior images until adjacent gaps agree."""
        for iteration in range(maximumIterations + 1):
            gaps = self.Distances()[:-1]
            imbalance = numpy.diff(gaps)
            residual = float(numpy.max(numpy.abs(imbalance))) if imbalance.size else 0.0
            if residual <= tolerance or iteration == maximumIterations:
                return {"iterations": iteration, "residual": residual, "converged": residual <= tolerance}
            directions = [self.Tangent(i) for i in range(1, self.numberOfImages - 1)]
            self.images[1:-1] += 0.45 * imbalance[:, None] * numpy.asarray(directions)

    # . ----------------------------------------------------------------------
    # . Per-atom NEB, as in the authors' Fortran (MALBECC feneb, neb.f90): every
    # . atom (an index triplet of the flat vector) has its own tangent, its own
    # . perpendicular projection and its own spring. The paper's text (eqs.
    # . 5-7) writes the same quantities in the full 3S space instead.
    # . ----------------------------------------------------------------------
    def PerAtomTangent(self, image, groups, tangent="central", values=None):
        """Flat vector whose every atom slice is that atom's own unit tangent
        (MALBECC gettang: tangoption 0 = central, 1 = bisector, 2 = improved,
        the latter weighted with the per-image `values`)."""
        n = self.numberOfImages
        t = numpy.zeros(self.dimension)
        if image == 0 or image == n - 1:
            return t
        A = self._Diff(self.images[image], self.images[image - 1])
        B = self._Diff(self.images[image + 1], self.images[image])
        for g in groups:
            if tangent == "central":
                v = A[g] + B[g]
            else:
                nA, nB = numpy.linalg.norm(A[g]), numpy.linalg.norm(B[g])
                uA = A[g] / nA if nA >= 1.0e-5 else numpy.zeros(len(g))
                uB = B[g] / nB if nB >= 1.0e-5 else numpy.zeros(len(g))
                if tangent == "improved" and values is not None:
                    v0, v1, v2 = values[image - 1], values[image], values[image + 1]
                    if v2 > v1 > v0:
                        v = uB
                    elif v0 > v1 > v2:
                        v = uA
                    else:
                        dMax, dMin = max(abs(v2 - v1), abs(v1 - v0)), min(abs(v2 - v1), abs(v1 - v0))
                        v = dMax * uB + dMin * uA if v2 > v0 else dMin * uB + dMax * uA
                else:
                    v = uA + uB
            norm = numpy.linalg.norm(v)
            t[g] = v / norm if norm >= 1.0e-5 else 0.0
        return t

    def PerAtomPerpendicular(self, image, force, groups, tangent="central", values=None):
        """force_atom - (force_atom . t_atom) t_atom for every atom."""
        force = numpy.asarray(force, dtype=float).copy()
        t = self.PerAtomTangent(image, groups, tangent, values)
        for g in groups:
            force[g] -= numpy.dot(force[g], t[g]) * t[g]
        return force

    def RelaxSpacingPerAtom(self, groups, tolerance=0.001, maximumIterations=50000, step=0.001, tangent="central"):
        """MALBECC's spring-only relaxation (feneb.f90, the nscycle loop):
        each cycle recomputes the per-atom tangents, takes the per-atom spring
        force (gap_right - gap_left) t_atom on every interior image, and moves
        all of them by `step` / (largest per-atom spring force in the band),
        so the most-displaced atom moves `step`. Stops when every atom of
        every interior image has |gap_right - gap_left| < tolerance (the
        Fortran checks only the last atom -- getdistrightminusleft -- a bug
        not reproduced here) or after `maximumIterations` cycles."""
        n = self.numberOfImages
        interior = range(1, n - 1)
        def imbalance():
            worst = 0.0
            for i in interior:
                R = self._Diff(self.images[i + 1], self.images[i])
                L = self._Diff(self.images[i], self.images[i - 1])
                for g in groups:
                    worst = max(worst, abs(numpy.linalg.norm(R[g]) - numpy.linalg.norm(L[g])))
            return worst
        tangentOption = "bisector" if tangent == "improved" else tangent   # . as the Fortran does
        for iteration in range(maximumIterations + 1):
            residual = imbalance()
            if residual < tolerance or iteration == maximumIterations:
                return {"iterations": iteration, "residual": residual, "converged": residual < tolerance}
            forces = {}
            for i in interior:
                t = self.PerAtomTangent(i, groups, tangentOption)
                R = self._Diff(self.images[i + 1], self.images[i])
                L = self._Diff(self.images[i], self.images[i - 1])
                f = numpy.zeros(self.dimension)
                for g in groups:
                    f[g] = (numpy.linalg.norm(R[g]) - numpy.linalg.norm(L[g])) * t[g]
                forces[i] = f
            largest = max(numpy.linalg.norm(forces[i][g]) for i in interior for g in groups)
            if largest <= 0.0:
                return {"iterations": iteration, "residual": residual, "converged": residual < tolerance}
            for i in interior:
                self.images[i] += (step / largest) * forces[i]

    def ImprovedTangent(self, image, values):
        """Henkelman-Jonsson (J. Chem. Phys. 113, 9978 (2000)) improved
        tangent, driven by per-image (free-)energy `values` -- for FENEB,
        obtained by integrating the mean force along the band (see
        FreeEnergyProfile). Uses only the uphill neighbour's secant, which
        keeps the parallel component of the force from leaking through a
        kinked band and draining images out of the barrier region (seen on
        the cyclohexane chair -> twist-boat band with the bisector tangent).
        Falls back to Tangent() for terminal images."""
        n = self.numberOfImages
        if image == 0 or image == n - 1:
            return self.Tangent(image)
        tP = self._Diff(self.images[image + 1], self.images[image])
        tM = self._Diff(self.images[image],     self.images[image - 1])
        vP, v, vM = values[image + 1], values[image], values[image - 1]
        if vP > v > vM:
            t = tP
        elif vP < v < vM:
            t = tM
        else:
            dMax = max(abs(vP - v), abs(vM - v))
            dMin = min(abs(vP - v), abs(vM - v))
            t = tP * dMax + tM * dMin if vP > vM else tP * dMin + tM * dMax
        norm = numpy.linalg.norm(t)
        if norm > 0.0:
            t = t / norm
        else:
            return self.Tangent(image)
        return t

    def FreeEnergyProfile(self, forces):
        """Per-image free energy (first image = 0) by trapezoidal
        integration of the descent forces (-dA/dz) along the band:
        A_i - A_(i-1) = -1/2 (F_i + F_(i-1)) . (z_i - z_(i-1))."""
        forces = numpy.asarray(forces, dtype=float)
        A = numpy.zeros(self.numberOfImages)
        for i in range(1, self.numberOfImages):
            dz   = self._Diff(self.images[i], self.images[i - 1])
            A[i] = A[i - 1] - 0.5 * numpy.dot(forces[i] + forces[i - 1], dz)
        return A

    def Redistribute(self):
        """Move the interior images to equal arc length along the piecewise-
        linear path through the current images (terminal images fixed) --
        the string-method reparametrization, used by FENEB_Optimize's
        "redistribute" scheme instead of spring forces (the paper's
        "uncoupled" optimization: perpendicular step, then re-even the
        spacing). Periodic components are interpolated through their
        wrapped differences."""
        n = self.numberOfImages
        if n < 3:
            return
        segments = [ self._Diff(self.images[i + 1], self.images[i]) for i in range(n - 1) ]
        lengths  = numpy.array([ numpy.linalg.norm(s) for s in segments ])
        total    = float(numpy.sum(lengths))
        if total <= 0.0:
            return
        cumulative = numpy.concatenate([[0.0], numpy.cumsum(lengths)])
        old = self.images.copy()
        for i in range(1, n - 1):
            target = total * i / (n - 1.0)
            j = int(numpy.searchsorted(cumulative, target, side="right") - 1)
            j = min(max(j, 0), n - 2)
            fraction = (target - cumulative[j]) / lengths[j] if lengths[j] > 0.0 else 0.0
            self.images[i] = old[j] + fraction * segments[j]

    def ImageForce(self, image, force, distances=None, values=None, tangent=None):
        """Project `force` (the descent force already computed for this
        image -- see FENEBOptimize) perpendicular to the local tangent, and
        add the Henkelman-Jonsson spring force along the tangent from the
        neighbour-distance imbalance. Ported from
        ChainOfStatesOptimizer.ImageGradient.

        Terminal images get zero force when `fixedTerminalImages` (default),
        matching pDynamo3's default."""
        n     = self.numberOfImages
        force = numpy.asarray(force, dtype=float)
        if image == 0 or image == n - 1:
            g = numpy.zeros_like(force) if self.fixedTerminalImages else force.copy()
            self.rmsForces[image] = float(numpy.sqrt(numpy.mean(g ** 2))) if g.size > 0 else 0.0
            return g
        if distances is None:
            distances = self.Distances()
        t = self.Direction(image, tangent or ("improved" if values is not None else "bisector"), values)
        a = numpy.dot(force, t)
        g = force - a * t
        if self.springForceConstant > 0.0:
            # . `force`/`g` here are FORCES (descent directions), whereas
            # . ChainOfStatesOptimizer.ImageGradient works with GRADIENTS --
            # . so the spring term flips sign relative to that code: a larger
            # . forward gap (distances[image] > distances[image-1]) must push
            # . the image FORWARD (+t) to equalize the spacing.
            a = self.springForceConstant * (distances[image] - distances[image - 1])
            g = g + a * t
        self.rmsForces[image] = float(numpy.sqrt(numpy.mean(g ** 2))) if g.size > 0 else 0.0
        return g

    def RMSForce(self, activeImages=None):
        """Maximum, over the given images (default: the active ones), of the
        per-image RMS force -- the convergence metric, mirroring
        ChainOfStatesOptimizer's `rmsGradientTolerance` check."""
        if activeImages is None:
            activeImages = self.ActiveImages()
        values = [ self.rmsForces[i] for i in activeImages ]
        return max(values) if values else 0.0
