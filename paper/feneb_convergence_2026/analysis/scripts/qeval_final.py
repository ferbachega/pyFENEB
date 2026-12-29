# manuscript_v2 copy of campaign/qeval.py with the final limit Q4b = 5 (FENEBConvergence_limits.json). Run: python3 qeval_final.py ../data/calibration/qall.json (writes qeval_rows.json in cwd)
"""Calibration of the quality checks Q1-Q5/C1p (FENEBConvergence) on the campaign runs (qcollect.py output).
For each run that stops (standard rule, W = 30):
  scatter error : |stop value - final mean of the other seeds of the same configuration|  (leave-one-out)
  bias          : |stop value - consensus of the best protocol for that system| (aligned, uniform, all phases;
                  adaptive v1 of phase p1 excluded); systems without a trustworthy consensus (s08, s09: end points
                  and resolution known to fail) are counted apart as "known-problem".
A stop is bad when either error exceeds TOL (kcal/mol) for the barrier or dA.
Usage: python3 qeval.py qall.json [TOL]"""
import json, re, sys, collections
import numpy as np
Q = json.load(open(sys.argv[1])); TOL = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
CHECKS = ["Q1", "Q3a", "Q3b", "Q3c", "Q4a", "Q4b", "Q4c", "Q5a", "Q5b", "C1p"]
LIMITS = {"Q1": 0.5, "Q3a": 4.0, "Q3b": 0.5, "Q3c": 2.0, "Q4a": 6.0, "Q4b": 5.0, "Q4c": 90.0, "Q5a": 3.0, "Q5b": 0.05, "C1p": 0.2}
PROBLEM = ("s08", "s09")
def cfg(tag): ph, run = tag.split("/"); return ph.split("_")[0] + ":" + re.sub(r"_s\d+$", "", run)
def system(tag): return tag.split("/")[1][:3]
def best(tag):
    run = tag.split("/")[1]
    return "_al1_spu_" in run and "_ep1_" not in run
runs = {t: e["W30"] for t, e in Q.items() if e.get("W30") and e["W30"]["last"]}
final = {t: (w["last"]["B"], w["last"]["dA"]) for t, w in runs.items()}
groups = collections.defaultdict(list)
for t in runs: groups[cfg(t)].append(t)
consensus = {}
for s in {system(t) for t in runs}:
    v = [final[t] for t in runs if system(t) == s and best(t)]
    if v and s not in PROBLEM: consensus[s] = tuple(np.median(np.array(v), axis=0))
rows = []
for t, w in runs.items():
    st = w["stop"]
    if st is None: continue
    others = [final[o] for o in groups[cfg(t)] if o != t]
    loo = None if not others else max(abs(st["B"] - np.mean([o[0] for o in others])), abs(st["dA"] - np.mean([o[1] for o in others])))
    c = consensus.get(system(t))
    bias = None if c is None else max(abs(st["B"] - c[0]), abs(st["dA"] - c[1]))
    flags = {k: (st["q"].get(k) is not None and st["q"][k] > LIMITS[k] + 1e-12) for k in CHECKS}
    cls = "problem" if system(t) in PROBLEM else ("bad" if (loo or 0) > TOL or (bias or 0) > TOL else "good")
    rows.append({"tag": t, "cls": cls, "loo": loo, "bias": bias, "flags": flags, "q": st["q"], "it": st["it"]})
count = collections.Counter(r["cls"] for r in rows)
print("stops: {}  (good {}, bad {}, known-problem s08/s09 {}); TOL = {} kcal/mol".format(len(rows), count["good"], count["bad"], count["problem"], TOL))
print("consensus (best protocol): " + ", ".join("{} B {:.2f} dA {:.2f}".format(s, *consensus[s]) for s in sorted(consensus)))
print("\n%-5s %7s %12s %12s %14s" % ("check", "limit", "good flagged", "bad flagged", "problem flagged"))
for k in CHECKS:
    f = {c: sum(r["flags"][k] for r in rows if r["cls"] == c) for c in ("good", "bad", "problem")}
    print("%-5s %7g %7d/%-4d %7d/%-4d %9d/%-4d" % (k, LIMITS[k], f["good"], count["good"], f["bad"], count["bad"], f["problem"], count["problem"]))
anyf = {c: sum(any(v for k, v in r["flags"].items() if k != "C1p") for r in rows if r["cls"] == c) for c in ("good", "bad", "problem")}
print("%-5s %7s %7d/%-4d %7d/%-4d %9d/%-4d" % ("any*", "", anyf["good"], count["good"], anyf["bad"], count["bad"], anyf["problem"], count["problem"]))
print("\nbad stops (error > TOL) and their flags:")
for r in sorted(rows, key=lambda r: r["tag"]):
    if r["cls"] != "bad": continue
    print("  %-50s it %3d loo %s bias %s  flags: %s" % (r["tag"], r["it"], "-" if r["loo"] is None else "%.2f" % r["loo"],
          "-" if r["bias"] is None else "%.2f" % r["bias"], ",".join(k for k in CHECKS if r["flags"][k]) or "none"))
print("\ngood stops flagged (false alarms):")
fa = collections.Counter()
for r in rows:
    if r["cls"] == "good":
        for k in CHECKS:
            if r["flags"][k]: fa[(k, cfg(r["tag"]))] += 1
for (k, c), n in sorted(fa.items()): print("  %-5s %-45s %d" % (k, c, n))
json.dump(rows, open("qeval_rows.json", "w"))
