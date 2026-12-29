"""A1. Butane anti (180) -> gauche (+60), OPLS 'protein', vacuum (MM). Exact reference: 1D PMF in the C-C-C-C dihedral.
Coordinate: dihedral C0-C1-C2-C3 (check printed atom labels)."""
import os, sys; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
import qcmm_tools as T
from pBabel import ImportSystem, ExportSystem
from pMolecule.MMModel import MMModelOPLS
from pMolecule.NBModel import NBModelFull
s = ImportSystem(os.path.join(here, "butane.mol"))
s.DefineMMModel(MMModelOPLS.WithParameterSet("protein")); s.DefineNBModel(NBModelFull.WithDefaults())
C = [a.index for a in s.atoms if a.atomicNumber == 6]
print("carbons", C)
s.label = "butane OPLS"; ExportSystem(os.path.join(here, "butane_opls.pkl"), s)
T.scan  # noqa
from pSimulation import ConjugateGradientMinimize_SystemGeometry
from pBabel import ExportTrajectory
import numpy as np
traj = ExportTrajectory(os.path.join(here, "butane_scan.ptGeo"), s); rows = []
for phi in np.arange(180.0, 59.0, -5.0):
    T._restrain(s, {"phi": ("dihedral", C, float(phi), 1.0)})
    ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
    s.DefineRestraintModel(None); e = s.Energy(log=None)
    rows.append((phi, s.coordinates3.Dihedral(*C), e)); traj.WriteOwnerData()
traj.Close(); np.savetxt(os.path.join(here, "butane_scan.ptGeo.dat"), rows, header="phi0 phi E_kJmol")
E = np.array(rows)[:, 2] / 4.184; print("dihedral", " ".join("%.0f" % r[1] for r in rows)); print("E kcal", " ".join("%.2f" % (e - E[0]) for e in E))
