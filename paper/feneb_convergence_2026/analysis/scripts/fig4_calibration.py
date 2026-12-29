"""Fig. 4 (v2): calibration of the stopping rule. (a, b) Ammonia inversion (aligned, recommended protocol): barrier per
iteration with the rule stop and its window, and the RMS force with the 2.5 kcal/mol/A criterion.
(c) Stop iteration and error of the stop (vs the other seeds) for the rule and the force criterion, 76 aligned runs.
(d) Quality checks on the 230 stops of the 320 campaign runs (final limits). Data: data/calibration/ (D1),
stops.json from calibration_stats.py, qeval_rows.json from campaign/qeval.py (flags recomputed here)."""
import json, os
import numpy as np
from v2style import *
EX = "p1/s04_al1_spu_n2500_eq2000_ep0_it300_s1"
R = json.load(open(os.path.join(DATA, "calibration", "p1.json")))[EX.split("/")[1]]
rows = json.load(open(os.path.join(DATA, "calibration", "stops.json")))
ex = [r for r in rows if r["tag"] == EX][0]
b = np.array(R["bar"]); F = np.array(R["F"]); it = np.arange(len(b))

fig = plt.figure(figsize=(7.1, 4.3), constrained_layout=True)
gs = fig.add_gridspec(2, 3, width_ratios=[1.15, 1.1, 0.85], height_ratios=[1, 1])
a = fig.add_subplot(gs[0, 0]); f = fig.add_subplot(gs[1, 0], sharex=a)
ts, tf = ex["rule"]["it"], ex["force"]["it"]
a.axvspan(ts - 29, ts, color=AQUA, alpha=0.15, lw=0)
a.plot(it, b, color=BLUE, lw=0.9)
a.plot(ts, ex["rule"]["barrier"], "o", color=AQUA, mec="white", ms=6, zorder=4)
a.plot(tf, ex["force"]["barrier"], "s", color=ORANGE, mec="white", ms=6, zorder=4)
a.annotate("rule: it %d, %.2f" % (ts, ex["rule"]["barrier"]), (ts, ex["rule"]["barrier"]), xytext=(12, -22), textcoords="offset points", fontsize=6.8, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
a.annotate("force: it %d, %.2f" % (tf, ex["force"]["barrier"]), (tf, ex["force"]["barrier"]), xytext=(14, 4), textcoords="offset points", fontsize=6.8, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
a.set_ylabel("Barrier (" + KCAL + ")"); a.set_title("a  Ammonia inversion: barrier"); a.set_xlim(0, 120)
plt.setp(a.get_xticklabels(), visible=False)
f.plot(it, F, color=GREY, lw=0.9); f.axhline(2.5, color=ORANGE, ls="--", lw=1)
f.plot(tf, F[tf], "s", color=ORANGE, mec="white", ms=6)
f.text(118, f.get_ylim()[1] if False else 7.6, "dashed: criterion 2.5", ha="right", va="top", fontsize=6.5, color=ORANGE)
f.set_ylabel("RMS force\n(kcal mol$^{-1}$ Å$^{-1}$)"); f.set_xlabel("Iteration"); f.set_title("b  Perpendicular force")
f.set_ylim(0, max(6, F[:120].max() * 1.05))

c = fig.add_subplot(gs[:, 1])
al = [r for r in rows if r["aligned"]]
for name, col, mk, lab in (("force", ORANGE, "s", "force"), ("rule", AQUA, "o", "rule")):
    s = [r[name] for r in al if r[name]]
    x = np.array([v["it"] for v in s]); y = np.array([v["err"] for v in s])
    jit = np.exp(np.random.default_rng(1).normal(0, 0.06, len(x)))
    c.scatter(x * jit, y, s=14, marker=mk, color=col, edgecolor="white", lw=0.4, alpha=0.9,
              label="%s: %d/%d stop, %d off by > 1" % (lab, len(s), len(al), (y > 1).sum()))
c.axhline(1.0, color=GREY, ls="--", lw=0.8)
c.set_xscale("log"); c.set_yscale("symlog", linthresh=0.1); c.set_ylim(0, 30)
c.set_xlabel("Stop iteration"); c.set_ylabel("Reference deviation (" + KCAL + ")")
c.set_title("c  Stops of 76 aligned runs"); c.legend(loc="upper right", fontsize=6.3, markerscale=1.2, borderaxespad=0.2)

d = fig.add_subplot(gs[:, 2])
L = json.load(open(os.path.join(ROOT, "software/FENEBConvergence_limits.json")))["quality"]
LIM = {"Q1": L["endDepth"], "Q3a": L["step"], "Q3b": L["peakGain"], "Q3c": L["tsSpread"], "Q4a": L["overlap"], "Q4b": L["segmentRatio"],
       "Q4c": L["turn"], "Q5a": L["pathShift"], "Q5b": L["lengthChange"]}
Q = json.load(open(os.path.join(DATA, "calibration", "qeval_rows.json")))   # scripts/qeval_final.py, final limits
isflag = lambda r: any(r["q"].get(k) is not None and r["q"][k] > v + 1e-12 for k, v in LIM.items())
groups = [("Consensus\ngap", [r for r in Q if r["cls"] != "problem" and (r["bias"] or 0) > 1], ORANGE),
          ("No\nreference", [r for r in Q if r["cls"] == "problem"], ORANGE),
          ("Seed gap", [r for r in Q if r["cls"] == "bad" and (r["bias"] or 0) <= 1], ORANGE),
          ("Within limit,\naligned", [r for r in Q if r["cls"] == "good" and "_al1_" in r["tag"]], GREY),
          ("Within limit,\nunaligned", [r for r in Q if r["cls"] == "good" and "_al0_" in r["tag"]], GREY)]
y = np.arange(len(groups))[::-1]; total = [len(g[1]) for g in groups]; flagged = [sum(map(isflag, g[1])) for g in groups]
d.barh(y, total, color="#e6e6e6", height=0.55)
d.barh(y, flagged, color=[g[2] for g in groups], height=0.55)
for yi, fl, tt in zip(y, flagged, total): d.text(tt + 2, yi, "%d/%d" % (fl, tt), va="center", fontsize=6.8, color=INK)
d.set_yticks(y); d.set_yticklabels([g[0] for g in groups], fontsize=7); d.set_xlabel("Stops of the rule"); d.set_xlim(0, max(total) * 1.35)
d.set_title("d  Flagged stops")
save(fig, "Fig4_calibration")
print([(g[0].split(chr(10))[0], f_, t_) for g, f_, t_ in zip(groups, flagged, total)])
