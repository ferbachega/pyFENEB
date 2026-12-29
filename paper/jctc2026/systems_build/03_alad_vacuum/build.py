"""Semelak case 1: ALAD in vacuo (authors' AMBER prmtop and optimized extremes, MALBECC/feneb tutorial).
Writes alad_vac.pkl (reactant coords) and a 15-image linear Cartesian band alad_vac_band15.ptGeo
(the authors interpolate only the RCS atoms 5 7 9 15 17 (1-based) with bandbuilder; here all atoms, for inspection)."""
import os, math
from pBabel import ImportSystem, ImportCoordinates3, ExportSystem, ExportTrajectory
from pMolecule.NBModel import NBModelFull
from pScientific.Geometry3 import Coordinates3

here = os.path.dirname(os.path.abspath(__file__))
s = ImportSystem(os.path.join(here, "1-REACTANTS_ALAD.prmtop"), format="top")
s.symmetry = None
s.DefineNBModel(NBModelFull.WithDefaults())
r = ImportCoordinates3(os.path.join(here, "3-INITIALBAND_ALAD_r.rst7"), format="crd")
p = ImportCoordinates3(os.path.join(here, "3-INITIALBAND_ALAD_p.rst7"), format="crd")
s.coordinates3 = r
ExportSystem(os.path.join(here, "alad_vac.pkl"), s)
traj = ExportTrajectory(os.path.join(here, "alad_vac_band15.ptGeo"), s)
n = 15
for i in range(n):
    f = i / (n - 1)
    c = Coordinates3.WithExtent(len(s.atoms))
    for a in range(len(s.atoms)):
        for k in range(3): c[a, k] = (1 - f) * r[a, k] + f * p[a, k]
    s.coordinates3 = c
    traj.WriteOwnerData()
    phi = s.coordinates3.Dihedral(4, 6, 8, 14); psi = s.coordinates3.Dihedral(6, 8, 14, 16)
    print("image {:2d} phi {:7.1f} psi {:7.1f}".format(i, phi, psi))
traj.Close()
