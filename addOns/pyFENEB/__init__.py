"""FENEB - Free-Energy Nudged Elastic Band.

A vanilla-pDynamo3 add-on implementing the method of:

    Semelak, Zeida, Foglia & Estrin (2023), "Minimum Free Energy Pathways of
    Reactive Processes with Nudged Elastic Bands", J. Chem. Theory Comput.
    19(18), 6273-6293. DOI: 10.1021/acs.jctc.3c00366

FENEB finds a minimum free-energy path between two states as a chain ("band")
of images in a reduced reaction-coordinate space, without having to pick a
single reaction coordinate up front. Each image's driving force is the mean
force sampled by a short restrained MD run (umbrella-integration style); the
band is relaxed with NEB-style perpendicular/spring projections, exactly as
for an energy-only NEB, but acting on the free-energy gradient instead of the
potential-energy gradient.

This package imports only from pCore/pMolecule/pSimulation (plus numpy) --
never from EasyHybrid -- so the whole `pyFENEB/` directory can be copied,
unmodified, into any other pDynamo3 checkout's `addOns/` folder.
"""

from .FENEBCoordinate import FENEBCoordinate
from .Band             import FENEBBand
from .FIREOptimizer     import FIREOptimizer, FIREState
from .ImageSampler      import SampleImage
from .FENEBOptimize     import AutomaticFIREOptions, FENEB_Optimize, FENEB_OptimizeEndpoint, LoadResume, MalbeccStepRule, PaperStepRule

from .Protocols import FENEBProtocol

__all__ = [ "FENEBProtocol", "FENEBCoordinate", "FENEBBand", "FIREOptimizer", "FIREState",
            "SampleImage", "FENEB_Optimize", "AutomaticFIREOptions", "FENEB_OptimizeEndpoint", "MalbeccStepRule", "PaperStepRule" ]
