"""ALAD in TIP3P water (ff14SB), Semelak case 2: C_I (alpha_R, phi/psi ~ -75/-5) -> C_II (alpha_L, ~55/25).
Initial band (25 images) by restrained minimizations along the (phi, psi) polyline C_I -> (5,-80) (Semelak sec. 2.3.3) -> C_II,
the intermediate point used by Semelak et al.; the solvent relaxes at each image (outer shell fixed)."""
import sys; sys.path.insert(0, "..")
import numpy as np
import qcmm_tools as T
from pBabel import ImportSystem, ExportTrajectory, ExportSystem
from pSimulation import ConjugateGradientMinimize_SystemGeometry
PHI, PSI = (4, 6, 8, 14), (6, 8, 14, 16)
T.build("alad.prmtop", "alad.inpcrd", qcAtoms=None, charge=0, hamiltonian=None, centerAtoms=[8], freeRadius=14.0, out="alad_ff14SB.pkl")
if not __import__("os").path.exists("alad_ff14SB_eq.pkl"): T.equilibrate("alad_ff14SB.pkl", "alad_ff14SB_eq.pkl", {"phi": ("dihedral", PHI, -75.0, 1.0), "psi": ("dihedral", PSI, -5.0, 1.0)}, ps=50.0, seed=20261224)
pts = [(-75.0, -5.0), (5.0, -80.0), (55.0, 25.0)]
seg = [np.hypot(pts[i+1][0]-pts[i][0], pts[i+1][1]-pts[i][1]) for i in range(2)]
s = np.linspace(0, sum(seg), 25)
path = [tuple(np.array(pts[0]) + (x/seg[0])*(np.array(pts[1])-np.array(pts[0]))) if x <= seg[0]
        else tuple(np.array(pts[1]) + ((x-seg[0])/seg[1])*(np.array(pts[2])-np.array(pts[1]))) for x in s]
system = ImportSystem("alad_ff14SB_eq.pkl")
traj = ExportTrajectory("alad_band25.ptGeo", system)
for i, (f, p) in enumerate(path):
    T._restrain(system, {"phi": ("dihedral", PHI, float(f), 1.0), "psi": ("dihedral", PSI, float(p), 1.0)})
    ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=1000, logFrequency=0, rmsGradientTolerance=0.5)
    system.DefineRestraintModel(None)
    traj.WriteOwnerData()
    print("image %2d target %7.1f %7.1f  got %7.1f %7.1f" % (i, f, p, system.coordinates3.Dihedral(*PHI), system.coordinates3.Dihedral(*PSI)), flush=True)
traj.Close()
