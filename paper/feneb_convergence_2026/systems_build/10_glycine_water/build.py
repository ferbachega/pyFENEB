"""B1. Glycine neutral -> zwitterion, direct intramolecular proton transfer O-H...N, PM6/TIP3P.
Atoms (RDKit): N0 C1 C2 O3(=O) O4(H). x = d(O4-H) - d(H-N0). (Water-mediated variants need QC waters.)"""
import os, sys; here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
import numpy as np
from solution_build import embed, kabsch, run
u = lambda v: v / np.linalg.norm(v)
def H_on(m, i): return [a.GetIdx() for a in m.GetAtomWithIdx(i).GetNeighbors() if a.GetSymbol() == "H"]
from rdkit.Chem import rdMolTransforms as RT
from rdkit.Geometry import Point3D
m, x = embed("NCC(=O)O")
h = H_on(m, 4)[0]
conf = m.GetConformer()
for i, p in enumerate(x): conf.SetAtomPosition(i, Point3D(*p))
RT.SetDihedralDeg(conf, 0, 1, 2, 4, 0.0); RT.SetDihedralDeg(conf, 1, 2, 4, h, 0.0)
x = np.array(conf.GetPositions()); print("H(O) index", h, "d(H..N) %.2f" % np.linalg.norm(x[h] - x[0]))
xi = ("md", (4, h, h, 0))
run(here, "gly_pm6", [("GLY", m, x, 0)], 0, {"x": xi + (-0.9, 500.0)}, {"x": xi + (-0.9, 0.9)})
