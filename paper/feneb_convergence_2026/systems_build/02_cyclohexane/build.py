"""Cyclohexane chair -> twist-boat, OPLS 'protein', vacuum: the exact system and 15-image band of
FENEBCyclohexaneCommon.BuildSystem / BuildEndpointsAndBand (copied here from the paper's run folder)."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); os.chdir(here)
from FENEBCyclohexaneCommon import BuildSystem, BuildEndpointsAndBand
from pBabel import ExportSystem, ExportTrajectory
from pCore import Clone
s = BuildSystem()
chair, tb, band = BuildEndpointsAndBand(s)
s.coordinates3 = Clone(chair)
ExportSystem(os.path.join(here, "cyclohexane_opls.pkl"), s)
traj = ExportTrajectory(os.path.join(here, "cyclohexane_band15.ptGeo"), s)
for c in band:
    s.coordinates3 = Clone(c); traj.WriteOwnerData()
traj.Close()
print("cyclohexane: %d atoms, %d images" % (len(s.atoms), len(band)))
