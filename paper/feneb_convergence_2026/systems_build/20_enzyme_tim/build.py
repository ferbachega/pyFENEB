"""C2. Triosephosphate isomerase (yeast, PDB 1NEY, 1.2 A, DHAP bound), first step: Glu165 abstracts the pro-R proton
of DHAP (C3 in the PDB naming, the CH2OH carbon) -> enediolate. AM1/ff14SB/GAFF2/TIP3P.
Dimer kept, 26 A TIP3P cap on active site A, residues within 16 A of DHAP(A) free.
QC: DHAP(A) (15 atoms, -2) + side chains of Glu165 (-1) and His95 (neutral, HIE) cut at CA-CB (link atoms) -> charge -3.
Numbering here is the tleap (sequential) one: His95 -> 94, Glu165 -> 164, Lys12 -> 11 (Lys12 stays MM).
x = d(C3-H) - d(H-OE) with the DHAP proton closest to the Glu carboxylate."""
import os, sys, json
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, ".."))
import numpy as np
import qcmm_tools as T
from pBabel import ImportSystem, ImportCoordinates3, ExportSystem
from pCore import Selection
from pMolecule.NBModel import NBModelCutOff
from pMolecule.QCModel import QCModelMNDO, ElectronicState
P = lambda f: os.path.join(here, f)

atoms = [l for l in open(P("tim_leap.pdb")) if l.startswith(("ATOM", "HETATM"))]
rec = [(l[12:16].strip(), l[17:20].strip(), int(l[22:26])) for l in atoms]
dhp_res = min(r for n, rn, r in rec if rn == "DHP")
dhp = [i for i, (n, rn, r) in enumerate(rec) if r == dhp_res]
side = lambda resn, num: [i for i, (n, rn, r) in enumerate(rec) if rn == resn and r == num and n not in ("N", "H", "CA", "HA", "C", "O")]
glu, his = side("GLU", 164), side("HIE", 94)
qc = sorted(dhp + glu + his)
idx = lambda resn, num, name: next(i for i, (n, rn, r) in enumerate(rec) if rn == resn and r == num and n == name)
C3 = next(i for i in dhp if rec[i][0] == "C3")
H3 = [i for i in dhp if rec[i][0] in ("H31", "H32")]
OE = [idx("GLU", 164, "OE1"), idx("GLU", 164, "OE2")]

s = ImportSystem(P("tim.prmtop"), format="top")
s.coordinates3 = ImportCoordinates3(P("tim.inpcrd"), format="crd")
s.symmetry = None
c = s.coordinates3
pairs = sorted((c.Distance(h, o), h, o) for h in H3 for o in OE)
dmin, H, O = pairs[0]
print("QC atoms", len(qc), "C3", C3, "H", H, "OE", O, "d(H..OE) %.2f  d(C3..OE) %.2f" % (dmin, c.Distance(C3, O)))

# . make the MM part of every cut residue integral (as EasyHybrid's check_charge_fragmentation)
q = s.mmState.charges
for resn, num in (("GLU", 164), ("HIE", 94)):
    mm = [i for i, (n, rn, r) in enumerate(rec) if rn == resn and r == num and i not in qc]
    tot = sum(q[i] for i in mm); frac = tot - round(tot)
    for i in mm: q[i] -= frac / len(mm)
    print(resn, num, "MM part %.4f -> %.4f" % (tot, sum(q[i] for i in mm)))

s.electronicState = ElectronicState.WithOptions(charge=-3, multiplicity=1)
s.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian="am1"), qcSelection=Selection.FromIterable(qc))
s.DefineNBModel(NBModelCutOff.WithDefaults())
xyz = np.array([[c[i, j] for j in range(3)] for i in range(len(s.atoms))])
near = set(np.where(np.min(np.linalg.norm(xyz[:, None, :] - xyz[dhp][None, :, :], axis=2), axis=1) <= 16.0)[0].tolist())
free = set()
for ent in s.sequence.children:
    for comp in ent.children:
        ii = [a.index for a in comp.children]
        if near.intersection(ii): free.update(ii)
s.freeAtoms = Selection.FromIterable(sorted(free)); s.label = "TIM 1NEY AM1/ff14SB"
print("atoms", len(s.atoms), "free", len(free))
ExportSystem(P("tim_am1.pkl"), s)
xi = ("md", (C3, H, H, O))
x0 = c.Distance(C3, H) - c.Distance(H, O)
json.dump({"qc": qc, "C3": C3, "H": H, "OE": O, "x_crystal": x0}, open(P("atoms.json"), "w"), indent=1)
T.equilibrate(P("tim_am1.pkl"), P("tim_am1_eq.pkl"), {"x": xi + (round(x0, 2), 500.0)}, ps=10.0, seed=20261224, minimizeSteps=1000)
T.drive(P("tim_am1_eq.pkl"), P("tim_am1_scan.ptGeo"), {"x": xi + (round(x0, 2), 1.0)}, n=25)
d = np.loadtxt(P("tim_am1_scan.ptGeo.dat")); E = (d[:, -1] - d[0, -1]) / 4.184
print("DRIVE PES (kcal):", " ".join("%.1f" % e for e in E))
