"""Compact series of every campaign run (runs on the cluster, plain python3 + numpy).
Usage: python3 collect.py <phase dir> <out.json>
Per run: state, iterations, barrier (interior max - A0), dA, atom_rms (rmsForce, kcal/mol/A), band length, the profile
of every iteration (kcal/mol, 2 decimals) and the arc fractions of the last iteration."""
import glob, json, os, sys
import numpy as np
K = 4.184; out = {}
for d in sorted(glob.glob(os.path.join(sys.argv[1], "*", "parameters.pkl"))):
    d = os.path.dirname(d); tag = os.path.basename(d)
    st = json.load(open(os.path.join(d, "status.json"))).get("state") if os.path.exists(os.path.join(d, "status.json")) else ("running" if os.path.exists(os.path.join(d, "claim")) else "queued")
    hp = glob.glob(os.path.join(d, "output", "*", "feneb_history.jsonl"))
    if not hp: out[tag] = {"state": st}; continue
    H = [json.loads(l) for l in open(hp[0])]; H = [h for h in H if "iteration" in h and h.get("freeEnergies")]
    if not H: out[tag] = {"state": st}; continue
    P = np.array([h["freeEnergies"] for h in H]) / K
    out[tag] = {"state": st, "it": [h["iteration"] for h in H], "bar": P[:, 1:-1].max(1).round(3).tolist(), "dA": P[:, -1].round(3).tolist(),
                "F": [round(h["rmsForce"] / K, 3) for h in H], "L": [round(h["bandLength"], 4) for h in H],
                "P": P.round(2).tolist(), "arc": (np.asarray(H[-1]["arcLength"]) / H[-1]["arcLength"][-1]).round(4).tolist()}
json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
print(len(out), "runs;", sum(1 for v in out.values() if v.get("state") == "finished"), "finished")
