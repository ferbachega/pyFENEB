"""Explicit Cartesian FENEB operator choices, independent of MD settings."""
from .FENEBOptimize import MalbeccStepRule, PaperStepRule


def FENEBProtocol(name):
    """Return fresh FENEB_Optimize keyword arguments for a reference variant.

    These select band operators only. Set sampling, alignment, stopping and
    endpoints separately. The MALBECC variants check spacing on all atoms.
    """
    if name == "feneb_fire":
        return dict(optimizer="fire", tangent="improved", projection="full",
                    bandScheme="redistribute", forceMetric="component_rms")
    if name == "semelak_paper":
        return dict(optimizer="paper", tangent="central", projection="full",
                    stepRule=PaperStepRule, forceMetric="atom_rms",
                    spacingTolerance=0.0001, spacingIterations=1000)
    if name in ("semelak_fortran", "semelak_historical"):
        return dict(optimizer="paper", projection="per_atom",
                    tangent="bisector" if name == "semelak_fortran" else "central",
                    stepRule=MalbeccStepRule, forceMetric="atom_max",
                    spacingTolerance=0.001, spacingIterations=50000)
    raise ValueError("Unknown FENEB protocol: " + str(name))
