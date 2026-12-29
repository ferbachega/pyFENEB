"""Fig. 3 (v2): equivalence with the original formulation (alanine dipeptide in vacuo, authors' AMBER inputs,
15 images, 5 tethered atoms, 100 iterations, 3 seeds per variant; runs from scripts/equivalence/run_all.sh, D13).
Variants: step rule of the reference code with per-atom projection, without / with alignment; step rule of the
paper text in the full space with alignment; FIRE + improved tangent with alignment (pyFENEB default).
(a) Barrier per iteration, seed 1, code variant without and with alignment. (b) Final-window barrier (last 30
iterations) per seed. (c) Final-window perpendicular force (atom_rms). (d) Final-window band length.
Also writes data/equivalence.json (per run: final-window means, stopping rule, quality verdicts)."""
import json, os, sys, glob, statistics as st
import numpy as np
from v2style import *

sys.argv = ["x"]
exec(open(os.path.join(HERE, "runconv.py")).read().replace("sys.exit(C.main(sys.argv[1:]))", ""))
FA = sys.modules["addOns.pyFENEB.FENEBAnalysis"]
RUNS = os.path.join(ROOT, "runs", "equivalence")
K = 4.184
VARIANTS = [("executable_al0", "code\nper atom\nunaligned"), ("executable_al1", "code\nper atom\naligned"),
            ("text_al1", "paper\nfull space\naligned"), ("fire_al1", "FIRE\nimproved\naligned")]

out = {}
for key, _ in VARIANTS:
    for s in (1, 2, 3):
        d = os.path.join(RUNS, "alad_%s_atom_rms_s%d" % (key, s))
        rows = [json.loads(l) for l in open(os.path.join(d, "feneb_history.jsonl"))]
        it = [r for r in rows if r.get("type") != "header" and "freeEnergies" in r]
        B = [(max(r["freeEnergies"]) - r["freeEnergies"][0]) / K for r in it]
        dA = [(r["freeEnergies"][-1] - r["freeEnergies"][0]) / K for r in it]
        F = [r["rmsForce"] / K for r in it]
        L = [r["bandLength"] for r in it]
        ev = C.Evaluate(FA.LoadRun(d))
        stop = ev["stop"]
        out["%s_s%d" % (key, s)] = {"variant": key, "seed": s, "iterations": len(it), "B": B, "F": F, "L": L,
            "final": {"barrier": st.mean(B[-30:]), "barrier_sd": st.stdev(B[-30:]), "dA": st.mean(dA[-30:]),
                      "force": st.mean(F[-30:]), "length": st.mean(L[-30:])},
            "rule": None if not stop or not stop.get("passed") else {"iteration": stop["iteration"],
                      "barrier": stop["barrier"]["mean"] if isinstance(stop["barrier"], dict) else stop["barrier"]},
            "status": ev["status"], "quality_final": ev["qualityVerdict"]}
json.dump(out, open(os.path.join(DATA, "equivalence.json"), "w"), indent=1, default=float)

fig = plt.figure(figsize=(7.1, 4.4), constrained_layout=True)
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05])
a = fig.add_subplot(gs[0, :])
for key, col, lab in (("executable_al0", ORANGE, "code rule, per atom, no alignment"), ("executable_al1", BLUE, "code rule, per atom, aligned")):
    B = out[key + "_s1"]["B"]
    a.plot(np.arange(len(B)), B, color=col, lw=1.0, label=lab)
a.axhline(8.0, color=GREY, ls="--", lw=1)
a.text(1, 7.95, "original work, 8.0", ha="left", va="top", fontsize=6.6, color=INK2)
a.axvspan(70, 99, color=GREY, alpha=0.12, lw=0)
a.set_xlim(0, 99); a.set_xlabel("Iteration"); a.set_ylabel("Barrier (" + KCAL + ")")
a.set_title("a  Alanine dipeptide, seed 1")
a.legend(loc="upper left", ncol=2, fontsize=6.6)

x = np.arange(len(VARIANTS))
def strip(ax, q, title, ylabel, ref=None):
    for i, (key, _) in enumerate(VARIANTS):
        v = [out["%s_s%d" % (key, s)]["final"][q] for s in (1, 2, 3)]
        col = ORANGE if key.endswith("al0") else BLUE
        ax.scatter(np.full(3, i) + np.array([-0.12, 0, 0.12]), v, s=16, color=col, edgecolor="white", lw=0.5, zorder=3)
        ax.plot([i - 0.25, i + 0.25], [np.mean(v)] * 2, color=INK, lw=1.2, zorder=4)
    if ref is not None: ref(ax)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in VARIANTS], fontsize=6.0)
    ax.set_xlim(-0.6, len(VARIANTS) - 0.4); ax.set_title(title); ax.set_ylabel(ylabel)

b = fig.add_subplot(gs[1, 0]); c = fig.add_subplot(gs[1, 1]); d = fig.add_subplot(gs[1, 2])
strip(b, "barrier", "b  Barrier", "Barrier (" + KCAL + ")", lambda ax: ax.axhline(8.0, color=GREY, ls="--", lw=1))
strip(c, "force", "c  Perpendicular force", "RMS force (kcal mol$^{-1}$ Å$^{-1}$)",
      lambda ax: (ax.axhspan(3, 7, color=GREY, alpha=0.15, lw=0), ax.text(3.35, 7.0, "original: 5 ± 2", ha="right", va="top", fontsize=6.3, color=INK2)))
strip(d, "length", "d  Band length", "Length (Å)")
b.set_ylim(7.5, 10.0); c.set_ylim(0, 8.5); d.set_ylim(0, 2.1)
save(fig, "Fig3_equivalence")

for key, _ in VARIANTS:
    r = [out["%s_s%d" % (key, s)] for s in (1, 2, 3)]
    print("%-15s B %s mean %.2f | F %.2f | L %.2f | rule %s | %s" % (key, " ".join("%.2f" % x["final"]["barrier"] for x in r),
          np.mean([x["final"]["barrier"] for x in r]), np.mean([x["final"]["force"] for x in r]), np.mean([x["final"]["length"] for x in r]),
          [(x["rule"]["iteration"], round(x["rule"]["barrier"], 2)) if x["rule"] else None for x in r], [x["quality_final"] for x in r]))
