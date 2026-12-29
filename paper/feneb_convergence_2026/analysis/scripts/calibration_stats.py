"""Stopping-rule calibration (v2 Fig. 4, Section 5.1). Campaign runs D1 (data/calibration/p*.json), same selection as
campaign/rulecheck.py: finished runs, >= 60 iterations, configurations with >= 2 seeds, old adaptive-spacing v1 excluded.
For each run: stop of the rule (W = 30, R <= 1.5, |drift| <= 0.5 / 10 it, eps <= 0.5; barrier and dA) and stop of the force
criterion (first iteration with atom_rms <= 2.5 kcal/mol/A; value = mean of the profiles of the last min(10, t) iterations,
the averaging of the original paper). Error = max(|barrier - mean final of the other seeds|, |dA - ...|), final = mean of the
second half of each run. Output: data/calibration/stops.json."""
import glob, json, os, re
import numpy as np
from v2style import DATA
R = {}
for f in sorted(glob.glob(os.path.join(DATA, "calibration", "p*.json"))):
    ph = os.path.basename(f)[:-5]
    for k, v in json.load(open(f)).items(): R[ph + "/" + k] = v
def st(x):
    W = len(x); t = np.arange(W); sd = x.std(ddof=1); s_d = np.sqrt(np.mean(np.diff(x) ** 2) / 2) + 1e-12
    return sd / s_d, 10 * np.polyfit(t, x, 1)[0], sd / np.sqrt(W) * max(1, sd / s_d), x.mean()
def rule(r, W=30, Rmax=1.5, dtol=0.5, eps=0.5):
    b, a = np.array(r["bar"]), np.array(r["dA"])
    for t in range(W, len(b) + 1):
        sb, sa = st(b[t - W:t]), st(a[t - W:t])
        if max(sb[0], sa[0]) <= Rmax and max(abs(sb[1]), abs(sa[1])) <= dtol and max(sb[2], sa[2]) <= eps: return t - 1, sb[3], sa[3]
    return None, None, None
def force(r, tol=2.5):
    F = np.array(r["F"]); b, a = np.array(r["bar"]), np.array(r["dA"])
    i = np.where(F <= tol)[0]
    if not len(i): return None, None, None
    t = int(i[0]); lo = max(0, t - 9); return t, b[lo:t + 1].mean(), a[lo:t + 1].mean()
G = {}
for tag, r in R.items():
    k = tag.split("/")[1]
    m = re.match(r"(s\d\d)_(al\d_sp[ua]_n\d+_eq\d+_ep\d)_it(\d+)_s(\d)$", k)
    if not m or r.get("state") != "finished" or len(r.get("bar", [])) < 60 or not r.get("F"): continue
    if k.startswith(("s01", "s02", "s03")) and "_it300_" not in k: continue
    if "_spa_" in k and k.startswith(("s01", "s02", "s03", "s04")): continue
    G.setdefault((m.group(1), m.group(2)), []).append((tag, r))
fin = lambda r: (np.mean(r["bar"][len(r["bar"]) // 2:]), np.mean(r["dA"][len(r["dA"]) // 2:]))
rows = []
for (sysn, cfg), S in sorted(G.items()):
    if len(S) < 2: continue
    for i, (tag, r) in enumerate(S):
        ref = np.array([fin(q) for j, (_, q) in enumerate(S) if j != i]).mean(0)
        row = dict(tag=tag, system=sysn, config=cfg, aligned=cfg.startswith("al1"), n=len(r["bar"]))
        for name, fn in (("rule", rule), ("force", force)):
            t, b, a = fn(r)
            row[name] = None if t is None else dict(it=t, barrier=float(b), dA=float(a), err=float(max(abs(b - ref[0]), abs(a - ref[1]))))
        rows.append(row)
json.dump(rows, open(os.path.join(DATA, "calibration", "stops.json"), "w"), indent=0)
def summary(sel, name):
    s = [r for r in sel if r[name]]; bad = [r for r in s if r[name]["err"] > 1.0]
    return len(sel), len(s), len(bad), (np.median([r[name]["it"] for r in s]) if s else None)
for lab, sel in (("all", rows), ("aligned", [r for r in rows if r["aligned"]]), ("unaligned", [r for r in rows if not r["aligned"]])):
    for name in ("rule", "force"):
        n, s, b, med = summary(sel, name)
        print("%-9s %-5s runs %3d stopped %3d (%.0f%%) bad %2d (%.0f%% of stops) median stop it %s" % (lab, name, n, s, 100 * s / n, b, 100 * b / max(s, 1), med))
