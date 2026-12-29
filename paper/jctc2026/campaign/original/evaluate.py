"""Evaluate a FENEB protocol campaign (collect.py output): factor effects and retrospective stopping rules.

Usage: python3 evaluate.py <campaign.json> [<more.json> ...] [--ref <config filter>] [--out result.json]
Tags: <sys>_al<0|1>_sp<u|a>_n<prod>_eq<equil>_ep<0|1>_it<iters>_s<seed>.

Statistics on a window of W iterations of a series x (barrier or dA, kcal/mol):
  s_d   = sqrt(mean(diff(x)^2)/2)  -- iteration-to-iteration noise (von Neumann), insensitive to slow trends
  R     = SD(x)/s_d                -- ~1 for uncorrelated noise; > 1 with drift or slow (correlated) fluctuations
  slope = OLS slope (kcal/mol per 10 iterations); z = slope/SE_slope with SE from s_d (white-noise model)
  sem   = SD(x)/sqrt(W) * max(1, R)  -- precision of the window mean, inflated when R > 1
  Dprof = RMS difference between the mean profiles of the two halves of the window
Reference per system: mean over the runs selected by --ref (default: all finished runs with the longest sampling)
of the mean over their last 100 iterations.
A rule stops a run at the first t >= tmin where all tests pass; the estimate is the window mean. A stop is "bad"
when |estimate - reference| > tol (barrier or dA)."""
import itertools, json, re, sys
import numpy as np
argv = sys.argv[1:]; ref_filter = None; outp = None
if "--ref" in argv: i = argv.index("--ref"); ref_filter = argv[i + 1]; del argv[i:i + 2]
only = None
if "--only" in argv: i = argv.index("--only"); only = argv[i + 1]; del argv[i:i + 2]
if "--out" in argv: i = argv.index("--out"); outp = argv[i + 1]; del argv[i:i + 2]
RUNS = {}
for f in argv: RUNS.update(json.load(open(f)))
PAT = re.compile(r"(?P<sys>s\d\d\w*?)_al(?P<al>\d)_sp(?P<sp>[ua])_n(?P<n>\d+)_eq(?P<eq>\d+)_ep(?P<ep>\d)_it(?P<it>\d+)_s(?P<seed>\d+)$")
runs = []
for tag, r in RUNS.items():
    m = PAT.match(tag)
    if not m or "bar" not in r or (only and not re.search(only, tag)): continue
    d = m.groupdict(); d.update(tag=tag, done=r["state"] == "finished", bar=np.array(r["bar"]), dA=np.array(r["dA"]), F=np.array(r["F"]),
                               L=np.array(r["L"]), P=np.array(r["P"]))
    d["config"] = "al%s_sp%s_n%s" % (d["al"], d["sp"], d["n"]); runs.append(d)

def stats(x):
    W = len(x); t = np.arange(W); sd = x.std(ddof=1); s_d = np.sqrt(np.mean(np.diff(x) ** 2) / 2) + 1e-12
    b = np.polyfit(t, x, 1)[0]; se_b = s_d * np.sqrt(12.0 / (W ** 3 - W))
    R = sd / s_d
    return {"mean": x.mean(), "sd": sd, "s_d": s_d, "R": R, "slope10": 10 * b, "z": b / se_b, "sem": sd / np.sqrt(W) * max(1.0, R)}

# ---- A. final behaviour (last 100 iterations of finished runs)
fin = [r for r in runs if r["done"] and len(r["bar"]) >= 150]
for r in fin:
    r["fb"] = stats(r["bar"][-100:]); r["fa"] = stats(r["dA"][-100:]); r["fF"] = float(r["F"][-100:].mean())
systems = sorted(set(r["sys"] for r in fin))
REF = {}
for s in systems:
    S = [r for r in fin if r["sys"] == s]
    sel = [r for r in S if (re.search(ref_filter, r["tag"]) if ref_filter else r["n"] == max(x["n"] for x in S))]
    if not sel: continue
    REF[s] = {"bar": float(np.mean([r["fb"]["mean"] for r in sel])), "dA": float(np.mean([r["fa"]["mean"] for r in sel])),
              "bar_sd_seeds": float(np.std([r["fb"]["mean"] for r in sel], ddof=1)) if len(sel) > 1 else 0.0, "n": len(sel)}
print("== Reference (mean of last 100 iterations; %s)" % (ref_filter or "longest sampling"))
for s, v in REF.items(): print("  %s barrier %.2f (SD between runs %.2f, %d runs)  dA %.2f" % (s, v["bar"], v["bar_sd_seeds"], v["n"], v["dA"]))
print("\n== Final behaviour per configuration (mean over seeds; last 100 iterations)")
print("  %-4s %-16s %3s %14s %6s %6s %6s %7s %7s %7s" % ("sys", "config", "n", "barrier±SDseed", "bias", "R_bar", "R_dA", "s_d", "drift/100", "atom_rms"))
table = {}
for s in systems:
    for cfg in sorted(set(r["config"] for r in fin if r["sys"] == s)):
        S = [r for r in fin if r["sys"] == s and r["config"] == cfg]
        bm = [r["fb"]["mean"] for r in S]
        row = {"n": len(S), "bar": float(np.mean(bm)), "bar_sd_seeds": float(np.std(bm, ddof=1)) if len(S) > 1 else 0.0,
               "bias": float(np.mean(bm) - REF.get(s, {}).get("bar", np.nan)), "R_bar": float(np.mean([r["fb"]["R"] for r in S])),
               "R_dA": float(np.mean([r["fa"]["R"] for r in S])), "s_d": float(np.mean([r["fb"]["s_d"] for r in S])),
               "drift100": float(np.mean([abs(r["fb"]["slope10"]) * 10 for r in S])), "atom_rms": float(np.mean([r["fF"] for r in S]))}
        table["%s %s" % (s, cfg)] = row
        print("  %-4s %-16s %3d %7.2f ± %4.2f %+6.2f %6.2f %6.2f %7.2f %7.2f %7.2f" % (s, cfg, row["n"], row["bar"], row["bar_sd_seeds"], row["bias"],
              row["R_bar"], row["R_dA"], row["s_d"], row["drift100"], row["atom_rms"]))

# ---- B. retrospective stopping rules
def first_stop(r, W, Rmax, dtol, eps, dprof, tmin):
    b, a, P = r["bar"], r["dA"], r["P"]
    for t in range(max(W, tmin), len(b) + 1):
        xb, xa = b[t - W:t], a[t - W:t]; sb, sa = stats(xb), stats(xa)
        if max(sb["R"], sa["R"]) > Rmax: continue
        if max(abs(sb["slope10"]), abs(sa["slope10"])) > dtol: continue
        if max(sb["sem"], sa["sem"]) > eps: continue
        if dprof is not None:
            h = W // 2; D = np.sqrt(np.mean((P[t - W:t - h].mean(0) - P[t - h:t].mean(0)) ** 2))
            if D > dprof: continue
        return t, sb["mean"], sa["mean"]
    return None, None, None
def force_stop(r, tol=2.5, W=1):
    for t in range(W, len(r["F"]) + 1):
        if r["F"][t - W:t].max() <= tol: return t, float(r["bar"][max(0, t - 20):t].mean()), float(r["dA"][max(0, t - 20):t].mean())
    return None, None, None
def score(stops, rs, tol):
    n = len(rs); k = [(t, eb, ea, r) for (t, eb, ea), r in zip(stops, rs) if t is not None]
    bad = [1 for t, eb, ea, r in k if abs(eb - REF[r["sys"]]["bar"]) > tol or abs(ea - REF[r["sys"]]["dA"]) > tol]
    cost = [t * (int(r["eq"]) + int(r["n"])) / 7000.0 for t, eb, ea, r in k]   # in units of baseline iterations (2+5 ps)
    errs = [abs(eb - REF[r["sys"]]["bar"]) for t, eb, ea, r in k]
    return {"stopped": len(k) / n, "bad": (sum(bad) / len(k)) if k else 0.0, "bad_of_all": sum(bad) / n,
            "median_stop": float(np.median([t for t, *_ in k])) if k else None, "median_cost": float(np.median(cost)) if k else None,
            "rms_err": float(np.sqrt(np.mean(np.square(errs)))) if errs else None}
pool = [r for r in runs if r["done"] and r["sys"] in REF]
TOL = 1.0
print("\n== Retrospective stopping rules over %d finished runs (bad = |barrier or dA - reference| > %.1f kcal/mol)" % (len(pool), TOL))
fs = [force_stop(r) for r in pool]; sc = score(fs, pool, TOL)
print("  force atom_rms <= 2.5 (single iteration): stopped %.0f%%  bad %.0f%%  median stop %s" % (100 * sc["stopped"], 100 * sc["bad"], sc["median_stop"]))
grid = []
for W, Rmax, dtol, eps, dp in itertools.product((10, 20, 30), (1.5, 2.0, 3.0), (0.25, 0.5, 1.0), (0.25, 0.5), (None, 0.5, 1.0)):
    st = [first_stop(r, W, Rmax, dtol, eps, dp, tmin=int(__import__("os").environ.get("TMIN", 40))) for r in pool]; sc = score(st, pool, TOL)
    sc.update(W=W, Rmax=Rmax, dtol=dtol, eps=eps, dprof=dp); grid.append(sc)
grid.sort(key=lambda g: (g["bad"] > 0.05, -g["stopped"], g["median_cost"] or 1e9))
print("  %3s %5s %5s %5s %6s | %8s %6s %8s %8s %7s" % ("W", "Rmax", "drift", "eps", "Dprof", "stopped", "bad", "med.stop", "med.cost", "rmsErr"))
for g in grid[:25]:
    print("  %3d %5.1f %5.2f %5.2f %6s | %7.0f%% %5.0f%% %8s %8s %7s" % (g["W"], g["Rmax"], g["dtol"], g["eps"], g["dprof"], 100 * g["stopped"], 100 * g["bad"],
          g["median_stop"], "%.0f" % g["median_cost"] if g["median_cost"] else "-", "%.2f" % g["rms_err"] if g["rms_err"] is not None else "-"))
if outp: json.dump({"ref": REF, "configs": table, "grid": grid}, open(outp, "w"), indent=1, default=float)
