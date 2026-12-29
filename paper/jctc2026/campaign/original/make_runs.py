"""FENEB protocol campaign: generate run folders from a base EasyHybrid FENEB job (runs on the cluster, plain python3).

Usage: python3 make_runs.py <phase dir> <name>=<base job dir> ... -- key=v1,v2 ...
Factors (all combinations): align=0,1  spacing=u,a  prod=2500,5000,20000  seed=1..5  iters=300  equil=2000
Each run folder: parameters.pkl (base parameters with the factor values), job.json, env.json (extra environment:
adaptive spacing -> FENEB_KEEP_SPACING=1, FENEB_ADAPTIVE_SPACING=10), cores (= images), and symlinks to the base
system.pkl and input/. Seeds: base seed + 100000*seed: the same seed index is shared across factor levels (common random numbers).
"""
import itertools, json, os, pickle, sys
phase = sys.argv[1]; args = sys.argv[2:]; k = args.index("--")
bases = dict(a.split("=", 1) for a in args[:k])
F = {"align": ["0"], "spacing": ["u"], "prod": ["5000"], "seed": ["1"], "iters": ["100"], "equil": ["2000"], "endpoints": ["0"]}
for a in args[k + 1:]:
    key, vals = a.split("="); F[key] = vals.split(",")
os.makedirs(phase, exist_ok=True); made = 0
for name, base in bases.items():
    p0 = pickle.load(open(os.path.join(base, "parameters.pkl"), "rb")); j0 = json.load(open(os.path.join(base, "job.json")))
    nimg = p0["numberOfImages"]
    for combo in itertools.product(*F.values()):
        c = dict(zip(F.keys(), combo))
        tag = "%s_al%s_sp%s_n%s_eq%s_ep%s_it%s_s%s" % (name, c["align"], c["spacing"], c["prod"], c["equil"], c["endpoints"], c["iters"], c["seed"])
        d = os.path.join(os.path.abspath(phase), tag)
        if os.path.exists(os.path.join(d, "parameters.pkl")): continue
        os.makedirs(d, exist_ok=True)
        for f in ("system.pkl", "input"):
            if not os.path.exists(os.path.join(d, f)): os.symlink(os.path.join(os.path.abspath(base), f), os.path.join(d, f))
        p = dict(p0); p.update({"alignImages": c["align"] == "1", "productionSteps": int(c["prod"]), "equilibrationSteps": int(c["equil"]),
                                "maxIterations": int(c["iters"]), "seed": int(p0["seed"]) + 100000 * int(c["seed"]),
                                "optimize_endpoints": c["endpoints"] == "1", "trajectory_name": tag, "vobject_name": tag,
                                "writeGeometryTrajectory": True, "ptGeoFrequency": 1000})
        p.pop("resume_folder", None)
        pickle.dump(p, open(os.path.join(d, "parameters.pkl"), "wb"))
        j = dict(j0); j.update({"id": tag, "name": tag, "remote_dir": d, "state": "preparing"}); json.dump(j, open(os.path.join(d, "job.json"), "w"), indent=1)
        env = {"FENEB_KEEP_SPACING": "1", "FENEB_ADAPTIVE_SPACING": "10"} if c["spacing"] == "a" else {}
        json.dump(env, open(os.path.join(d, "env.json"), "w")); open(os.path.join(d, "cores"), "w").write(str(nimg)); made += 1
print("made", made, "runs in", phase)
