"""A2. Formic acid dimer, concerted/stepwise double proton transfer (symmetric, dA = 0), PM6 vacuum.
Atoms: A: C0 O1(=O) O2(-OH) H3(C) H4(O2)   B: C5 O6(=O) O7(-OH) H8(C) H9(O7).
x1 = d(O2-H4) - d(H4-O6),  x2 = d(O7-H9) - d(H9-O1)."""
import os, sys; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
import numpy as np, qcmm_tools as T
from pBabel import ImportSystem, ExportSystem
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pSimulation import ConjugateGradientMinimize_SystemGeometry
A = [("C", 0.0, 1.95), ("O", 1.13, 1.37), ("O", -1.13, 1.37), ("H", 0.0, 3.04), ("H", -1.13, 0.37)]
xyz = A + [(e, -x, -y) for (e, x, y) in A]
open(os.path.join(here, "formic_dimer.xyz"), "w").write("10\nformic acid dimer\n" + "".join("%s %10.4f %10.4f 0.0\n" % a for a in xyz))
s = ImportSystem(os.path.join(here, "formic_dimer.xyz"))
s.electronicState = ElectronicState.WithOptions(charge=0, multiplicity=1)
s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="pm6"))
ConjugateGradientMinimize_SystemGeometry(s, maximumIterations=2000, logFrequency=0, rmsGradientTolerance=0.01)
s.label = "formic acid dimer PM6"; ExportSystem(os.path.join(here, "formic_dimer_pm6.pkl"), s)
c = s.coordinates3; print("O2-H4 %.3f H4..O6 %.3f O2..O6 %.3f" % (c.Distance(2, 4), c.Distance(4, 6), c.Distance(2, 6)))
x0 = c.Distance(2, 4) - c.Distance(4, 6)
T.drive(os.path.join(here, "formic_dimer_pm6.pkl"), os.path.join(here, "formic_dimer_pm6_scan.ptGeo"),
        {"x1": ("md", (2, 4, 4, 6), x0, -x0), "x2": ("md", (7, 9, 9, 1), x0, -x0)}, n=29, k=4000.0, maxIter=2000, gradTol=0.01)
d = np.loadtxt(os.path.join(here, "formic_dimer_pm6_scan.ptGeo.dat")); E = (d[:, -1] - d[0, -1]) / 4.184
print("concerted PES (kcal):", " ".join("%.1f" % e for e in E))
