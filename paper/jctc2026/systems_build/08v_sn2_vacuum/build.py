"""Cl- + CH3Cl -> ClCH3 + Cl- in vacuo (AM1, charge -1): the solute of 08_sn2_clch3cl_water (same atom order; Cl- placed collinear behind C, so the C3v backside complex is found:
0 C, 1 Cl (leaving), 2-4 H, 5 Cl- (nucleophile)); x = d(Cl1-C) - d(C-Cl5). Builds the ion-dipole complex (free
minimization), then a symmetric restrained scan from the complex x to -x (k = 4000 kJ/mol/A^2)."""
import sys; sys.path.insert(0, "..")
from pBabel import ImportSystem, ExportSystem
from pCore import Unpickle
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pSimulation import ConjugateGradientMinimize_SystemGeometry
import qcmm_tools as T
w = ImportSystem("../08_sn2_clch3cl_water/sn2_am1_eq.pkl")
sym = {1: "H", 6: "C", 17: "Cl"}
with open("sn2_vac.xyz", "w") as f:
    f.write("6\nCl- + CH3Cl (solute of 08)\n")
    import numpy as np
    X = np.array([[w.coordinates3[i, k] for k in range(3)] for i in range(6)])
    u = (X[0] - X[1]) / np.linalg.norm(X[0] - X[1]); X[5] = X[0] + 3.1 * u     # . collinear backside Cl- (C3v complex)
    for i in range(6): f.write("%s %.6f %.6f %.6f\n" % ((sym[w.atoms[i].atomicNumber],) + tuple(X[i])))
s = ImportSystem("sn2_vac.xyz")
s.electronicState = ElectronicState.WithOptions(charge=-1, multiplicity=1)
s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="am1"))
ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=3000, logFrequency=0, rmsGradientTolerance=0.001)
c = s.coordinates3; x = c.Distance(1, 0) - c.Distance(0, 5)
print("complex: d(Cl1-C) %.3f d(C-Cl5) %.3f x %.3f angle Cl-C-Cl %.1f E %.3f kJ/mol" % (c.Distance(1, 0), c.Distance(0, 5), x, c.Angle(1, 0, 5), s.Energy(log=None)))
s.label = "sn2_vac_am1"; ExportSystem("sn2_vac_am1.pkl", s)
x0 = round(x, 2)
T.scan("sn2_vac_am1.pkl", "sn2_vac_am1_scan.ptGeo", (1, 0, 5), x0, -x0, -2 * x0 / 28, k=4000.0, gradTol=0.01)
