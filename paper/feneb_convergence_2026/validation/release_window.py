"""Tether-release decomposition window (pDynamo3).  Usage: python3 release_window.py <config.json> <run index>
Thermodynamic path from the FENEB state (Cartesian tether of the RCS atoms at z) to the umbrella-sampling window state
(harmonic restraint on the 1D coordinate x centred at x(z)), with one anchor atom kept tethered (removes translation exactly).
  U_s = U + fT_s * k * sum_{i in RCS, i != anchor} |r_i - z_i|^2 + k |r_anchor - z_anchor|^2 + fB_s * kB * (x - x(z))^2
Config: system, start (ptGeo), atoms (RCS order), anchor, k, md [[i, j, w], ...], kB, points {name: flat z}, states [[fT, fB], ...],
equilibration_ps, production_ps, save_every, temperature, collision, seed.  Run index enumerates (point, state).
Writes r<index>.npy (all-atom coordinates every save_every steps) and r<index>.done; removeRotationTranslation is False."""
import glob, json, os, sys, time
import numpy
from pBabel import ImportSystem
from pCore import Clone, Selection, Unpickle
from pMolecule import RestraintModel, RestraintMultipleDistance, RestraintEnergyModel, RestraintMultipleTether
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pSimulation import ConjugateGradientMinimize_SystemGeometry, LangevinDynamics_SystemGeometry

cfgPath, index = sys.argv[1], int(sys.argv[2])
cfg = json.load(open(cfgPath)); here = os.path.dirname(os.path.abspath(cfgPath))
out = os.path.join(here, "runs"); os.makedirs(out, exist_ok=True)
tag = "r%04d" % index
if os.path.exists(os.path.join(out, tag + ".done")): sys.exit(0)
names = sorted(cfg["points"]); ns = len(cfg["states"])
point, sidx = names[index // ns], index % ns
fT, fB = cfg["states"][sidx]
z = numpy.array(cfg["points"][point]).reshape(-1, 3); A = cfg["atoms"]; anchor = cfg["anchor"]
xz = sum(w * numpy.linalg.norm(z[A.index(i)] - z[A.index(j)]) for i, j, w in cfg["md"])

system = ImportSystem(os.path.join(here, cfg["system"]))
frames = sorted(glob.glob(os.path.join(here, cfg["start"], "frame*.pkl")), key=lambda p: int(os.path.basename(p)[5:-4]))
def arr(c3): return numpy.array([[c3[i, x] for x in range(3)] for i in range(c3.rows)])
best, bestD = None, None
for p in frames:
    c3 = Unpickle(p); d = float(numpy.sqrt(numpy.mean((arr(c3)[A] - z) ** 2)))
    if bestD is None or d < bestD: best, bestD = c3, d
X = arr(best); P = X[A]; pc, qc = P.mean(0), z.mean(0)                     # . Kabsch superposition on z
U_, _s, Vt = numpy.linalg.svd((P - pc).T @ (z - qc)); D = numpy.diag([1, 1, numpy.sign(numpy.linalg.det(U_ @ Vt))])
Y = (X - pc) @ (U_ @ D @ Vt) + qc
for i in range(best.rows):
    for x in range(3): best[i, x] = float(Y[i, x])
system.coordinates3 = best
ref = Clone(system.coordinates3)
for n, a in enumerate(A):
    for x in range(3): ref[a, x] = float(z[n, x])
rm = RestraintModel(); system.DefineRestraintModel(rm)
k = float(cfg["k"])
rm["anchor"] = RestraintMultipleTether.WithOptions(selection=Selection.FromIterable([anchor]), reference=ref,
                                                   energyModel=RestraintEnergyModel.Harmonic(0.0, k))
others = [a for a in A if a != anchor]
if fT > 0.0:
    rm["tether"] = RestraintMultipleTether.WithOptions(selection=Selection.FromIterable(others), reference=ref,
                                                       energyModel=RestraintEnergyModel.Harmonic(0.0, fT * k))
if fB > 0.0:
    rm["umbrella"] = RestraintMultipleDistance.WithOptions(distances=[[int(i), int(j), float(w)] for i, j, w in cfg["md"]],
                                                           energyModel=RestraintEnergyModel.Harmonic(float(xz), fB * float(cfg["kB"])))
t0 = time.time()
ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=200, logFrequency=0, rmsGradientTolerance=1.0)
ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed((int(cfg["seed"]) + 7919 * index) % 2147483647))
opts = dict(collisionFrequency=float(cfg.get("collision", 25.0)), logFrequency=0, normalDeviateGenerator=ndg,
            removeRotationTranslation=False, temperature=float(cfg.get("temperature", 300.0)), timeStep=0.001)
LangevinDynamics_SystemGeometry(system, steps=int(cfg["equilibration_ps"] * 1000), **opts)
class Recorder:
    def __init__(self): self.rows = []
    def WriteHeader(self): pass
    def WriteOwnerData(self): self.rows.append(arr(system.coordinates3))
    def WriteFooter(self): pass
    def Close(self): numpy.save(os.path.join(out, tag + ".npy"), numpy.array(self.rows))
LangevinDynamics_SystemGeometry(system, steps=int(cfg["production_ps"] * 1000), trajectories=[(Recorder(), int(cfg.get("save_every", 10)))], **opts)
json.dump({"index": index, "point": point, "state": sidx, "fT": fT, "fB": fB, "xz": xz, "seconds": time.time() - t0},
          open(os.path.join(out, tag + ".done"), "w"))
