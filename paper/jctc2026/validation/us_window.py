"""One umbrella-sampling window (pDynamo3). Usage: python3 us_window.py <config.json> <window index>
Config: system (pkl), start (ptGeo folder of starting frames), coords [{kind, atoms, k, period?}], windows [[c1, c2..]],
equilibration_ps, production_ps, save_every (steps), temperature, collision, seed.
kind: dihedral (atoms a-b-c-d, degrees), md (list of [i, j, weight]: sum w d(i-j), A).
Writes w<index>.dat (coordinate values every save_every steps, for us_wham.py) and w<index>.done; restarts from scratch if interrupted."""
import glob, json, math, os, sys, time
from pBabel import ImportSystem, ExportTrajectory
from pCore import Unpickle, logFile
from pMolecule import RestraintModel, RestraintMultipleDistance, RestraintEnergyModel, RestraintDihedral, RestraintMultipleTether
from pCore import Clone, Selection
import numpy
from pScientific.RandomNumbers import NormalDeviateGenerator, RandomNumberGenerator
from pSimulation import ConjugateGradientMinimize_SystemGeometry, LangevinDynamics_SystemGeometry

cfgPath, index = sys.argv[1], int(sys.argv[2])
cfg = json.load(open(cfgPath)); here = os.path.dirname(os.path.abspath(cfgPath))
out = os.path.join(here, "windows"); os.makedirs(out, exist_ok=True)
tag = "w%04d" % index
if os.path.exists(os.path.join(out, tag + ".done")): sys.exit(0)
center = cfg["windows"][index]

TETHER = cfg.get("mode") == "tether"
if TETHER:   # . FENEB-equivalent window: Cartesian tether of the RCS atoms at the flat vector `center`
    cfg["coords"] = [{"kind": "tether", "atoms": cfg["atoms"], "k": cfg["k"]}]
def value(c3, coord):
    if coord["kind"] == "tether": return [c3[a, x] for a in coord["atoms"] for x in range(3)]
    if coord["kind"] == "dihedral": return c3.Dihedral(*coord["atoms"])
    return sum(w * c3.Distance(i, j) for i, j, w in coord["atoms"])

def distance(v, c, coord):
    d = v - c
    if coord.get("period"): d -= coord["period"] * round(d / coord["period"])
    return d / coord.get("scale", 1.0)

system = ImportSystem(os.path.join(here, cfg["system"]))
frames = sorted(glob.glob(os.path.join(here, cfg["start"], "frame*.pkl")), key=lambda p: int(os.path.basename(p)[5:-4]))
best, bestD = None, None
for p in frames:                                   # . nearest starting frame in the (scaled) coordinate space
    c3 = Unpickle(p)
    if TETHER: d = float(numpy.sqrt(numpy.mean((numpy.array(value(c3, cfg["coords"][0])) - numpy.array(center)) ** 2)))
    else: d = math.sqrt(sum(distance(value(c3, co), c, co) ** 2 for co, c in zip(cfg["coords"], center)))
    if bestD is None or d < bestD: best, bestD = c3, d
system.coordinates3 = best
if TETHER and getattr(system, "freeAtoms", None) is None:   # . free molecule: superpose the start frame on the centre (Kabsch, RCS atoms)
    X = numpy.array([[best[i, x] for x in range(3)] for i in range(best.rows)]); A = cfg["atoms"]
    P, Q = X[A], numpy.array(center).reshape(-1, 3); pc, qc = P.mean(0), Q.mean(0)
    U, _s, Vt = numpy.linalg.svd((P - pc).T @ (Q - qc)); D = numpy.diag([1, 1, numpy.sign(numpy.linalg.det(U @ Vt))])
    R = U @ D @ Vt; Y = (X - pc) @ R + qc
    for i in range(best.rows):
        for x in range(3): best[i, x] = float(Y[i, x])
rm = RestraintModel(); system.DefineRestraintModel(rm)
if TETHER:
    ref = Clone(system.coordinates3)
    for n, a in enumerate(cfg["atoms"]):
        for x in range(3): ref[a, x] = float(center[3 * n + x])
    rm["tether"] = RestraintMultipleTether.WithOptions(selection=Selection.FromIterable(cfg["atoms"]), reference=ref,
                                                       energyModel=RestraintEnergyModel.Harmonic(0.0, float(cfg["k"])))
for n, (co, c) in enumerate([] if TETHER else zip(cfg["coords"], center)):
    if co["kind"] == "dihedral":
        em = RestraintEnergyModel.Harmonic(float(c), float(co["k"]), period=360.0)
        rm["rc%d" % n] = RestraintDihedral.WithOptions(point1=co["atoms"][0], point2=co["atoms"][1], point3=co["atoms"][2],
                                                       point4=co["atoms"][3], energyModel=em)
    else:
        em = RestraintEnergyModel.Harmonic(float(c), float(co["k"]))
        rm["rc%d" % n] = RestraintMultipleDistance.WithOptions(distances=[[int(i), int(j), float(w)] for i, j, w in co["atoms"]], energyModel=em)
t0 = time.time()
ConjugateGradientMinimize_SystemGeometry(system, maximumIterations=cfg.get("minimize_steps", 300), logFrequency=0, rmsGradientTolerance=1.0)
ndg = NormalDeviateGenerator.WithRandomNumberGenerator(RandomNumberGenerator.WithSeed((int(cfg["seed"]) + 7919 * index) % 2147483647))
opts = dict(collisionFrequency=float(cfg.get("collision", 25.0)), logFrequency=0, normalDeviateGenerator=ndg,
            removeRotationTranslation=bool(cfg.get("removeRT", True)),
            temperature=float(cfg.get("temperature", 300.0)), timeStep=0.001)
LangevinDynamics_SystemGeometry(system, steps=int(cfg["equilibration_ps"] * 1000), **opts)
class Recorder:
    """Duck-typed trajectory: pDynamo calls WriteHeader/WriteOwnerData/WriteFooter/Close during the dynamics."""
    def __init__(self, path): self.path, self.rows = path, []
    def WriteHeader(self): pass
    def WriteOwnerData(self):
        self.rows.append(value(system.coordinates3, cfg["coords"][0]) if TETHER else [value(system.coordinates3, co) for co in cfg["coords"]])
    def WriteFooter(self): pass
    def Close(self):
        with open(self.path, "w") as f:
            f.write("# window %d center %s\n" % (index, " ".join("%.6f" % c for c in center)))
            for r in self.rows: f.write(" ".join("%.6f" % v for v in r) + "\n")
traj = Recorder(os.path.join(out, tag + ".dat"))
LangevinDynamics_SystemGeometry(system, steps=int(cfg["production_ps"] * 1000), trajectories=[(traj, int(cfg.get("save_every", 10)))], **opts)
json.dump({"index": index, "center": None if TETHER else center, "start_distance": bestD, "seconds": time.time() - t0,
           "final": value(system.coordinates3, cfg["coords"][0]) if TETHER else [value(system.coordinates3, co) for co in cfg["coords"]]}, open(os.path.join(out, tag + ".done"), "w"))
