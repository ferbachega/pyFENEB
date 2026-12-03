"""One collective/reaction coordinate for a FENEB band.

Wraps a single pMolecule.Restraint plus its RestraintEnergyModel, with
convenience constructors and helpers to move the restraint's reference
("window") value on a given system and to read back values/forces.

Vanilla pDynamo3 only (pCore, pMolecule) -- no EasyHybrid import.
"""

from pCore     import Clone, Selection
from pMolecule import ( RestraintAngleDotProduct, RestraintDihedral, RestraintDistance,
                         RestraintEnergyModel, RestraintMultipleDistance, RestraintMultipleTether )


def FlattenCoordinateDimensions(coordinates):
    """One (start, stop) slice per coordinate into a flat per-image
    reference vector of total length sum(c.dimension for c in coordinates).
    Most coordinates (Distance, Dihedral, AngleDotProduct, MultipleDistance)
    contribute exactly 1 slot; a MultipleTether coordinate contributes
    3*len(atomIndices) (its own Cartesian x,y,z per selected atom)."""
    slices = []
    offset = 0
    for coordinate in coordinates:
        slices.append(slice(offset, offset + coordinate.dimension))
        offset += coordinate.dimension
    return slices


def FlattenPeriods(coordinates):
    """One period entry per FLAT dimension (see FlattenCoordinateDimensions),
    inheriting each dimension's own coordinate's .period (None for every
    non-periodic coordinate, which today means everything except
    Dihedral)."""
    periods = []
    for coordinate in coordinates:
        periods.extend([coordinate.period] * coordinate.dimension)
    return periods


class FENEBCoordinate:
    """A named restraint-based collective variable used as one component of a
    FENEB band image's reference vector.

    `restraint` is kept only as a stable template for the coordinate's force
    constant/period (used by `Dedv`) -- per-image state lives in the
    restraint object actually registered under this `label` in each image's
    own (cloned) `System.restraintModel`, which `SetReference` looks up
    explicitly rather than mutating `self.restraint` directly.

    `dimension` is 1 for every "derived scalar collective variable"
    constructor below (Distance, Dihedral, AngleDotProduct,
    MultipleDistance): the paper's (Semelak et al. 2023) own validation
    examples use these for cases 1-2 (phi, psi) and, as an approximation of
    its full Cartesian RCS, cases 3-4 here. `MultipleTether` instead gives
    `dimension = 3*len(atomIndices)`: this is the paper's own literal RCS
    formalism (section 2.1 -- the reaction coordinate space IS a subset of
    the system's raw Cartesian coordinates, not a derived collective
    variable), for when an exact reproduction of that is wanted instead of
    the cheaper scalar approximation. A FENEB band can mix both kinds of
    coordinate freely (FENEBOptimize.py/ImageSampler.py use
    FlattenCoordinateDimensions/FlattenPeriods throughout instead of
    assuming one flat slot per coordinate)."""

    def __init__(self, label, restraint, forceConstant, period=None, dimension=1, atomIndices=None):
        self.label         = label
        self.restraint      = restraint
        self.forceConstant = forceConstant
        self.period        = period
        self.dimension      = dimension
        self.atomIndices    = atomIndices   # . only set (and used) when dimension > 1

    # . Convenience constructors. ------------------------------------------------------
    @classmethod
    def Distance(cls, label, atom1, atom2, forceConstant, referenceValue=0.0):
        model     = RestraintEnergyModel.Harmonic(float(referenceValue), float(forceConstant))
        restraint = RestraintDistance.WithOptions(point1=atom1, point2=atom2, energyModel=model)
        return cls(label, restraint, float(forceConstant))

    @classmethod
    def Dihedral(cls, label, atom1, atom2, atom3, atom4, forceConstant, referenceValue=0.0):
        model     = RestraintEnergyModel.Harmonic(float(referenceValue), float(forceConstant), period=360.0)
        restraint = RestraintDihedral.WithOptions(point1=atom1, point2=atom2, point3=atom3,
                                                   point4=atom4, energyModel=model)
        return cls(label, restraint, float(forceConstant), period=360.0)

    @classmethod
    def AngleDotProduct(cls, label, atom1, atom2, atom3, forceConstant, referenceValue=0.0):
        model     = RestraintEnergyModel.Harmonic(float(referenceValue), float(forceConstant))
        restraint = RestraintAngleDotProduct.WithOptions(point1=atom1, point2=atom2, point3=atom3,
                                                          energyModel=model)
        return cls(label, restraint, float(forceConstant))

    @classmethod
    def MultipleDistance(cls, label, distances, forceConstant, referenceValue=0.0):
        """`distances` is a list of (atom1, atom2, weight) tuples, weight a float."""
        model     = RestraintEnergyModel.Harmonic(float(referenceValue), float(forceConstant))
        restraint = RestraintMultipleDistance.WithOptions(distances=distances, energyModel=model)
        return cls(label, restraint, float(forceConstant))

    @classmethod
    def MultipleTether(cls, label, atomIndices, forceConstant, referenceCoordinates3):
        """A position-space reaction coordinate: the Cartesian coordinates of
        `atomIndices` themselves (3*len(atomIndices) scalar dimensions, x,y,z
        per atom), each biased toward its own reference position in
        `referenceCoordinates3` with one shared force constant -- the
        paper's own RCS formalism (a subset of the system's raw Cartesian
        coordinate space), as opposed to every other constructor above
        (derived scalar collective variables instead).

        A quadratic restraint on an atom's RADIAL distance from its own
        reference point, Harmonic(0, k) applied to r = |pos - ref|, is
        mathematically identical to 3 independent per-axis harmonics with
        the same k (since r^2 = dx^2 + dy^2 + dz^2): RestraintMultipleTether
        already implements the sampling/MD-force side of this correctly and
        efficiently (one scalar energy-model call per atom instead of 3).
        What it does NOT give is a per-AXIS value/gradient -- its own
        Energy() returns one aggregate aggregate "value" (the SUM of every
        atom's own radial distance), useless for a per-component
        umbrella-integration estimate. Value/ValueFromCoordinates/Dedv below
        bypass that aggregate and work in the full flat per-axis space
        instead (reading straight from the Coordinates3, and from this
        coordinate's own live reference -- see Dedv's docstring for why a
        MultipleTether coordinate cannot reuse the "fixed template
        reference" shortcut the scalar coordinates above rely on)."""
        atomIndices = list(atomIndices)
        model     = RestraintEnergyModel.Harmonic(0.0, float(forceConstant))
        selection = Selection.FromIterable(atomIndices)
        restraint = RestraintMultipleTether.WithOptions(
            selection=selection, reference=Clone(referenceCoordinates3), energyModel=model)
        coordinate = cls(label, restraint, float(forceConstant), dimension=3 * len(atomIndices))
        coordinate.atomIndices = atomIndices
        return coordinate

    # . Per-image reference ("window target") management. -----------------------------
    def SetReference(self, system, value):
        """Move this coordinate's restraint target on `system` (which must
        already have a RestraintModel containing this coordinate's label).

        `value`: an array-like of length `self.dimension` -- a single
        number (as a length-1 sequence) for a scalar coordinate, or
        3*len(atomIndices) numbers (x0,y0,z0,x1,y1,z1,...) for a
        MultipleTether one."""
        restraint = system.restraintModel[self.label]
        if self.dimension == 1:
            v = float(value[0]) if hasattr(value, "__len__") else float(value)
            restraint.energyModel.lowEquilibriumValue  = v
            restraint.energyModel.highEquilibriumValue = v
        else:
            # . RestraintMultipleTether.Energy indexes `reference` by ATOM
            # . index (reference[i] for i in selection), not by position in
            # . atomIndices -- so the target row is the atom's own row.
            for j, atom in enumerate(self.atomIndices):
                for k in range(3):
                    restraint.reference[atom, k] = float(value[3 * j + k])

    def GetReference(self, system):
        """Returns a length-`self.dimension` list, the same shape SetReference
        takes (unlike SetReference, not called anywhere in this package
        today -- kept for symmetry/introspection)."""
        restraint = system.restraintModel[self.label]
        if self.dimension == 1:
            return [restraint.energyModel.highEquilibriumValue]
        return [ restraint.reference[atom, k] for atom in self.atomIndices for k in range(3) ]

    # . Readback. ------------------------------------------------------------------------
    def Value(self, system):
        """Instantaneous value of the coordinate for `system`'s current
        coordinates, as a length-`self.dimension` list."""
        return self.ValueFromCoordinates(system.coordinates3)

    def ValueFromCoordinates(self, coordinates3):
        """Same as Value(), but from a raw Coordinates3 (e.g. one frame of a
        trajectory or multi-frame object) instead of a live System -- lets a
        caller read this coordinate's value off an arbitrary structure
        without touching the session. Always a length-`self.dimension`
        list (a scalar coordinate's own Restraint.Energy() single number,
        wrapped; a MultipleTether's own flat x,y,z per atom, read directly
        -- not through RestraintMultipleTether.Energy()'s own aggregate
        return value, see MultipleTether's own docstring for why)."""
        if self.dimension == 1:
            return [self.restraint.Energy(coordinates3)[1]]
        return [ coordinates3[i, k] for i in self.atomIndices for k in range(3) ]

    def Dedv(self, value, system=None):
        """dE_restraint/dvalue at the given value(s) (a length-`self.dimension`
        list, as ValueFromCoordinates/Value return), evaluated against THIS
        IMAGE's own live restraint target -- read from `system`'s
        RestraintModel, i.e. the target SetReference put there.

        The live target is essential: the umbrella-integration mean force is
        dA/dz = -<dE_restraint/dxi>, with dE_restraint/dxi = 2k (xi - z) for
        pDynamo3's Harmonic model (E = k (xi - z)^2). Evaluating it against a
        fixed template target z_t instead of the image's own z adds a bias
        2k (z - z_t) per image, which is NOT tangent-aligned in general (z_t
        is a single fixed point, not on the band) and dominates the real
        mean force once the band moves away from z_t.

        `system` may only be omitted for a scalar coordinate, in which case
        the template restraint is used (kept for callers outside the band
        loop; never correct for FENEB's own force estimate)."""
        if self.dimension == 1:
            restraint = system.restraintModel[self.label] if system is not None else self.restraint
            return [restraint.energyModel.Energy(value[0])[1]]
        if system is None:
            raise ValueError("MultipleTether.Dedv needs `system` to read this image's own live reference.")
        # . Harmonic(0, k) on r = |x - x0| gives E = k r^2 = k sum (dx^2), so
        # . dE/dx = 2k dx per Cartesian component (pDynamo3's Harmonic has no 1/2).
        target = self.GetReference(system)
        k2 = 2.0 * self.forceConstant
        return [ k2 * (value[j] - target[j]) for j in range(len(value)) ]
