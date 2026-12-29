"""Common pipeline for small reactive systems in TIP3P water (PM6/TIP3P, NBModelCutOff, 14 A free sphere):
RDKit fragments -> GAFF2/AM1-BCC -> tleap box (14 A) -> pDynamo QC/MM -> 10 ps restrained equilibration of
the reactant -> concerted restrained drive to the product (ptGeo + .dat). Key atom indices go to atoms.json."""
import os, sys, json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcmm_tools as T


def embed(smiles, pick=None, n=60, seed=7):
    """3D molecule with Hs; pick(mol, conf_xyz) -> score (lower is better) selects the conformer."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    ids = AllChem.EmbedMultipleConfs(m, numConfs=n, randomSeed=seed)
    AllChem.MMFFOptimizeMoleculeConfs(m)
    best, bx = None, None
    for cid in ids:
        x = m.GetConformer(cid).GetPositions()
        sc = pick(m, x) if pick else 0.0
        if best is None or sc < best: best, bx = sc, x
    return m, np.array(bx)


def kabsch(P, Q):
    """Rotation R and translation t with R P + t ~ Q (rows are points)."""
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def run(here, label, fragments, charge, reactant, coords, n=25, eq_ps=10.0, seed=20261224, extra=None):
    """fragments: list of (resname, rdkit mol or None for WAT, xyz, formal charge). QC = all fragment atoms.
    reactant: restraints (name -> spec) used during equilibration; coords: drive spec name -> (kind, atoms, a, b)."""
    P = lambda f: os.path.join(here, f)
    residues, nqc, info = [], 0, {}
    for rn, mol, xyz, q in fragments:
        if mol is None:   # TIP3P water, atom order O H H
            residues.append(("WAT", ["O", "H1", "H2"], ["O", "H", "H"], xyz)); nqc += 3; continue
        if not os.path.exists(P(rn.lower() + ".mol2")):
            names, els = T.gaff2_fragment(here, rn, mol, xyz, q)
        else:
            names, els = T.atom_names(mol), [a.GetSymbol() for a in mol.GetAtoms()]
        residues.append((rn, names, els, xyz)); nqc += len(names)
    T.write_pdb(P("reac.pdb"), residues)
    if not os.path.exists(P("box.prmtop")):
        T.tleap_box(here, [r for r, m, x, q in fragments if m is not None], "reac.pdb", "box")
    pkl = P(label + ".pkl")
    if not os.path.exists(pkl):
        T.build(P("box.prmtop"), P("box.inpcrd"), qcAtoms=list(range(nqc)), charge=charge, hamiltonian="pm6",
                centerAtoms=list(range(nqc)), freeRadius=14.0, out=pkl)
    eq = P(label + "_eq.pkl")
    if not os.path.exists(eq):
        T.equilibrate(pkl, eq, reactant, ps=eq_ps, seed=seed, minimizeSteps=500)
    T.drive(eq, P(label + "_scan.ptGeo"), coords, n=n, extra=extra)
    d = np.loadtxt(P(label + "_scan.ptGeo.dat")); E = (d[:, -1] - d[0, -1]) / 4.184
    print("DRIVE PES (kcal, rel. reactant):", " ".join("%.1f" % e for e in E))
    json.dump({"qcAtoms": nqc, "charge": charge, "coords": {k: list(v[1]) for k, v in coords.items()}},
              open(P("atoms.json"), "w"), indent=1)
