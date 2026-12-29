"""Common setup for the new FENEB test systems (same style as the CM/LinB systems:
QC/MM, NBModelCutOff, no periodic boundaries, atoms beyond a radius fixed).

Functions:
  build(prmtop, inpcrd, qcAtoms, charge, hamiltonian, center, freeRadius, out)  -> pkl system
  equilibrate(pkl, out, restraints, ps, seed)                                   -> equilibrated pkl
  scan(pkl, outTraj, atoms (a,b,c), start, stop, step, k)                       -> PES scan along d(a-b) - d(b-c)
Coordinates of the restraint scans are written as ptGeo trajectories (frame<i>.pkl), the format
prepare_*_job.py scripts read for reactant/product.
"""
import os
import numpy as np
from pBabel import ImportSystem, ImportCoordinates3, ExportSystem, ExportTrajectory
from pCore import Selection, logFile
from pMolecule import RestraintModel, RestraintMultipleDistance, RestraintDistance, RestraintEnergyModel, RestraintDihedral, RestraintAngleDotProduct
import math
from pMolecule.NBModel import NBModelCutOff
from pMolecule.QCModel import QCModelMNDO, ElectronicState
from pScientific.Geometry3 import Coordinates3
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pSimulation import ConjugateGradientMinimize_SystemGeometry, LangevinDynamics_SystemGeometry


def build(prmtop, inpcrd, qcAtoms, charge, hamiltonian, centerAtoms, freeRadius, out, multiplicity=1):
    system = ImportSystem(prmtop, format="top")
    system.coordinates3 = ImportCoordinates3(inpcrd, format="crd")
    system.symmetry = None
    if qcAtoms is not None:
        system.electronicState = ElectronicState.WithOptions(charge=charge, multiplicity=multiplicity)
        system.DefineQCModel(QCModelMNDO.WithOptions(hamiltonian=hamiltonian), qcSelection=Selection.FromIterable(qcAtoms))
    system.DefineNBModel(NBModelCutOff.WithDefaults())
    xyz = np.array([[system.coordinates3[i, j] for j in range(3)] for i in range(len(system.atoms))])
    c = xyz[list(centerAtoms)].mean(0)
    # . whole residues are free if any atom lies within freeRadius of the center
    free = set()
    d = np.linalg.norm(xyz - c, axis=1)
    near = set(np.where(d <= freeRadius)[0].tolist())
    for entity in system.sequence.children:
        for comp in entity.children:
            idx = [a.index for a in comp.children]
            if near.intersection(idx):
                free.update(idx)
    fixed = sorted(set(range(len(system.atoms))) - free)
    system.freeAtoms = Selection.FromIterable(sorted(free))
    system.label = os.path.basename(out)
    system.Summary()
    ExportSystem(out, system)
    return system


def _restrain(system, restraints):
    if not restraints:
        system.DefineRestraintModel(None); return
    rm = RestraintModel(); system.DefineRestraintModel(rm)
    for name, (kind, atoms, ref, k) in restraints.items():
        if kind == "minangle":  # flat-bottomed: angle a-b-c kept >= ref degrees (restrained on cos, k per cos^2 unit)
            rm[name] = RestraintAngleDotProduct.WithOptions(point1=atoms[0], point2=atoms[1], point3=atoms[2],
                energyModel=RestraintEnergyModel.FlatBottomedHarmonic(-1.0, math.cos(math.radians(ref)), k))
            continue
        em = RestraintEnergyModel.Harmonic(ref, k)
        if kind == "md":     # d(a-b) - d(b-c)  or, with 4 atoms, d(a-b) - d(c-d)
            pairs = [[atoms[0], atoms[1], 1.0], [atoms[1], atoms[2], -1.0]] if len(atoms) == 3 else [[atoms[0], atoms[1], 1.0], [atoms[2], atoms[3], -1.0]]
            rm[name] = RestraintMultipleDistance.WithOptions(distances=pairs, energyModel=em)
        elif kind == "dihedral":
            rm[name] = RestraintDihedral.WithOptions(point1=atoms[0], point2=atoms[1], point3=atoms[2], point4=atoms[3],
                                                     energyModel=RestraintEnergyModel.Harmonic(ref, k, period=360.0))
        else:
            rm[name] = RestraintDistance.WithOptions(point1=atoms[0], point2=atoms[1], energyModel=em)


def equilibrate(pkl, out, restraints, ps, seed, minimizeSteps=500):
    system = ImportSystem(pkl)
    _restrain(system, restraints)
    ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=minimizeSteps, logFrequency=100, rmsGradientTolerance=1.0)
    ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed(seed))
    LangevinDynamics_SystemGeometry(system, collisionFrequency=25.0, logFrequency=1000, normalDeviateGenerator=ndg,
                                    steps=int(ps * 1000), temperature=300.0, timeStep=0.001)
    system.DefineRestraintModel(None)
    ExportSystem(out, system)
    return system


def scan(pkl, outTraj, atoms, start, stop, step, k=4000.0, maxIter=2000, gradTol=0.5):
    """Restrained minimizations along x = d(a-b) - d(b-c) (kJ/mol/A^2 in pDynamo convention E = k (x - x0)^2)."""
    system = ImportSystem(pkl)
    traj = ExportTrajectory(outTraj, system)
    xs = np.arange(start, stop + 0.5 * step * np.sign(step), step)
    p1, p2 = (atoms[0], atoms[1]), ((atoms[1], atoms[2]) if len(atoms) == 3 else (atoms[2], atoms[3]))
    rows = []
    for x0 in xs:
        _restrain(system, {"rc": ("md", atoms, float(x0), k)})
        ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=maxIter, logFrequency=0, rmsGradientTolerance=gradTol)
        system.DefineRestraintModel(None)
        e = system.Energy(log=None)
        d1 = system.coordinates3.Distance(*p1); d2 = system.coordinates3.Distance(*p2)
        rows.append((float(x0), d1 - d2, d1, d2, e))
        traj.WriteOwnerData()
        logFile.Paragraph("scan x0 %6.2f  x %7.3f  d1 %6.3f  d2 %6.3f  E %12.3f kJ/mol" % rows[-1])
    traj.Close()
    np.savetxt(outTraj + ".dat", np.array(rows), header="x0 x d(a-b) d(b-c) E_kJmol")
    return rows


# ---------------------------------------------------------------------------------------------------------------
# . Helpers added for the second batch (2026-12-24): RDKit fragments -> GAFF2 -> tleap water box, and
# . concerted multi-coordinate restrained drives.
# ---------------------------------------------------------------------------------------------------------------
import subprocess

AMBERSH = os.environ.get("AMBERSH", "amber.sh")   # . AmberTools environment script


def _sh(cmd, cwd):
    r = subprocess.run(["bash", "-c", "source %s >/dev/null 2>&1; %s" % (AMBERSH, cmd)], cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("command failed: %s\n%s\n%s" % (cmd, r.stdout[-2000:], r.stderr[-2000:]))
    return r.stdout


def atom_names(mol):
    """Unique PDB atom names (element + running number) for an RDKit molecule."""
    count, names = {}, []
    for a in mol.GetAtoms():
        e = a.GetSymbol(); count[e] = count.get(e, 0) + 1
        names.append("%s%d" % (e, count[e]))
    return names


def write_pdb(path, residues):
    """residues: list of (resname, names, elements, xyz(N,3)) in the order wanted in the topology."""
    n = 0
    with open(path, "w") as f:
        for r, (rn, names, els, xyz) in enumerate(residues):
            for nm, el, x in zip(names, els, xyz):
                n += 1
                f.write("HETATM%5d %-4s %3s %5d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n" % (n, nm, rn, r + 1, x[0], x[1], x[2], el))
            f.write("TER\n")
        f.write("END\n")


def gaff2_fragment(workdir, resname, mol, xyz, charge):
    """Write <res>.pdb with the given coordinates, run antechamber (GAFF2/AM1-BCC) and parmchk2."""
    names = atom_names(mol); els = [a.GetSymbol() for a in mol.GetAtoms()]
    write_pdb(os.path.join(workdir, resname.lower() + "_frag.pdb"), [(resname, names, els, xyz)])
    _sh("antechamber -i {r}_frag.pdb -fi pdb -o {r}.mol2 -fo mol2 -c bcc -nc {q} -at gaff2 -rn {R} -s 0 -pf y".format(
        r=resname.lower(), q=charge, R=resname), workdir)
    _sh("parmchk2 -i {r}.mol2 -f mol2 -o {r}.frcmod -s gaff2".format(r=resname.lower()), workdir)
    fix_mol2_charge(os.path.join(workdir, resname.lower() + ".mol2"), charge)
    return names, els


def fix_mol2_charge(path, charge):
    """Make the mol2 partial charges sum exactly to the formal charge (antechamber rounding leaves ~1e-3)."""
    lines = open(path).read().split("\n")
    i0 = lines.index("@<TRIPOS>ATOM") + 1
    i1 = next(i for i in range(i0, len(lines)) if lines[i].startswith("@<TRIPOS>"))
    q = [float(l.split()[8]) for l in lines[i0:i1]]
    k = int(np.argmax(np.abs(q))); q[k] += charge - sum(q)
    for j, i in enumerate(range(i0, i1)):
        w = lines[i].split(); w[8] = "%.6f" % q[j]
        lines[i] = "%7s %-8s %10s %10s %10s %-6s %3s %-8s %10s" % tuple(w[:9])
    open(path, "w").write("\n".join(lines))


def tleap_box(workdir, fragments, pdb, out, pad=14.0, water=True):
    """fragments: residue names with <res>.mol2/<res>.frcmod in workdir (WAT needs nothing)."""
    lines = ["source leaprc.gaff2", "source leaprc.water.tip3p"]
    for r in fragments:
        lines += ["%s = loadmol2 %s.mol2" % (r, r.lower()), "loadamberparams %s.frcmod" % r.lower()]
    lines += ["s = loadpdb %s" % pdb]
    if water: lines += ["solvatebox s TIP3PBOX %.1f" % pad]
    lines += ["saveamberparm s %s.prmtop %s.inpcrd" % (out, out), "savepdb s %s_leap.pdb" % out, "quit"]
    open(os.path.join(workdir, "tleap.in"), "w").write("\n".join(lines) + "\n")
    log = _sh("tleap -f tleap.in", workdir)
    open(os.path.join(workdir, "tleap.log"), "w").write(log)
    if "Errors = 0" not in log: raise RuntimeError("tleap errors, see tleap.log")
    return log


def drive(pkl, outTraj, coords, n, k=2000.0, maxIter=500, gradTol=1.0, extra=None):
    """Concerted restrained drive. coords: name -> (kind, atoms, start, stop). extra: fixed restraints (name -> spec)."""
    system = ImportSystem(pkl)
    traj = ExportTrajectory(outTraj, system)
    rows = []
    for i in range(n):
        f = i / (n - 1)
        spec = {c: (kind, atoms, (1 - f) * a + f * b, k) for c, (kind, atoms, a, b) in coords.items()}
        if extra: spec.update(extra)
        _restrain(system, spec)
        ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=maxIter, logFrequency=0, rmsGradientTolerance=gradTol)
        system.DefineRestraintModel(None)
        e = system.Energy(log=None)
        vals = [_value(system.coordinates3, kind, atoms) for (kind, atoms, a, b) in coords.values()]
        rows.append([f] + vals + [e]); traj.WriteOwnerData()
        logFile.Paragraph("drive %2d f %.3f " % (i, f) + " ".join("%8.3f" % v for v in vals) + "  E %14.3f" % e)
    traj.Close()
    np.savetxt(outTraj + ".dat", np.array(rows), header="f " + " ".join(coords) + " E_kJmol")
    return rows


def _value(c, kind, atoms):
    if kind == "md":
        if len(atoms) == 3: return c.Distance(atoms[0], atoms[1]) - c.Distance(atoms[1], atoms[2])
        return c.Distance(atoms[0], atoms[1]) - c.Distance(atoms[2], atoms[3])
    if kind == "dihedral": return c.Dihedral(*atoms)
    return c.Distance(atoms[0], atoms[1])
