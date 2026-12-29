"""A3. Ammonia umbrella inversion (symmetric, dA = 0), PM6 vacuum. Coordinate: improper dihedral H1-H2-H3-N."""
import os, sys; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
import numpy as np, qcmm_tools as T
from pBabel import ImportSystem, ExportSystem
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pSimulation import ConjugateGradientMinimize_SystemGeometry
open(os.path.join(here, "nh3.xyz"), "w").write("4\nammonia\nN 0 0 0.38\nH 0.94 0 0\nH -0.47 0.814 0\nH -0.47 -0.814 0\n")
s = ImportSystem(os.path.join(here, "nh3.xyz"))
s.electronicState = ElectronicState.WithOptions(charge=0, multiplicity=1)
s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="pm6"))
ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
s.label = "ammonia PM6"; ExportSystem(os.path.join(here, "nh3_pm6.pkl"), s)
D = (1, 2, 3, 0); w0 = s.coordinates3.Dihedral(*D); print("improper at minimum %.1f" % w0)
T.scan  # noqa
from pBabel import ExportTrajectory
traj = ExportTrajectory(os.path.join(here, "nh3_pm6_scan.ptGeo"), s); rows = []
for w in np.linspace(w0, -w0, 25):
    T._restrain(s, {"w": ("dihedral", D, float(w), 5.0)})
    ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
    s.DefineRestraintModel(None); rows.append((w, s.coordinates3.Dihedral(*D), s.Energy(log=None))); traj.WriteOwnerData()
traj.Close(); np.savetxt(os.path.join(here, "nh3_pm6_scan.ptGeo.dat"), rows, header="w0 w E_kJmol")
E = np.array(rows)[:, 2] / 4.184; print("PES (kcal):", " ".join("%.2f" % (e - E[0]) for e in E))
