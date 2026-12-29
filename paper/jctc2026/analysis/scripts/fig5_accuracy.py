"""Fig. 5 (v2): accuracy of the FENEB profile. (a) FENEB A(z) against stratified BAR with the same tether along the
converged band (six free molecules). (b) Barriers: FENEB, umbrella sampling and, for S_N2, FENEB + transfer.
(c) Reaction free energies, FENEB against umbrella sampling. Data: data/validation.json (collect_validation.py)."""
import json, os
import numpy as np
from v2style import *
V = json.load(open(os.path.join(DATA, "validation.json")))
small = ["s01", "s04", "s05", "s06", "s03", "s08v"]
order = ["s10", "s01", "s06", "s04", "s05", "s03", "s08v", "s20", "s18"]

fig = plt.figure(figsize=(7.1, 4.9), constrained_layout=True)
top, bot = fig.subfigures(2, 1, height_ratios=[1, 1.25])
axs = top.subplots(1, 6, sharey=False)
for a, k in zip(axs, small):
    v = V[k]; b = v["bar"]; n = len(b["A_feneb"]); s = np.linspace(0, 1, n)
    a.fill_between(s, np.array(b["A_feneb"]) - np.array(b["sd_feneb"]), np.array(b["A_feneb"]) + np.array(b["sd_feneb"]), color=BLUE, alpha=0.15, lw=0)
    a.plot(s, b["A_feneb"], color=BLUE, lw=1.4, label="FENEB")
    a.errorbar(s, b["A_bar"], yerr=b["err_bar"], fmt="o", ms=2.6, color=ORANGE, mec="white", mew=0.4, elinewidth=0.7, label="BAR")
    a.set_title(v["label"], fontsize=7.2, fontweight="normal")
    a.text(0.5, 0.02, "%.2f" % b["max_dev"], transform=a.transAxes, ha="center", va="bottom", fontsize=6.5, color=INK2)
    a.set_ylim(bottom=a.get_ylim()[0]-0.19*np.ptp(a.get_ylim()))
    a.set_xticks([0, 1]); a.set_xlabel("s", labelpad=-6)
axs[0].set_ylabel("A (" + KCAL + ")")
hl, ll = axs[0].get_legend_handles_labels()
top.legend(hl, ll, loc="upper right", ncol=2, fontsize=7, bbox_to_anchor=(1.0, 1.0))
top.suptitle("a  Matched Cartesian restraints", x=0.01, ha="left", fontsize=8.5, fontweight="bold")

b1, b2 = bot.subplots(1, 2, gridspec_kw={"width_ratios": [1.7, 1]})
y = np.arange(len(order))[::-1]
for yi, k in zip(y, order):
    v = V[k]; f, u = v["feneb"]["barrier"], v["us"]["barrier"]
    b1.plot([f, u], [yi, yi], color=GREY, lw=1.2, zorder=1)
    warn = "quality" in v["feneb"] and "pass" not in v["feneb"]["quality"]
    b1.scatter(f, yi, s=30, color=BLUE if not warn else "white", edgecolor=BLUE, lw=1.2, zorder=3)
    b1.scatter(u, yi, s=30, color=ORANGE, edgecolor="white", lw=0.5, zorder=3)
    if "release" in v: b1.scatter(v["release"]["barrier"], yi + 0.21, s=34, marker="D", color=AQUA, edgecolor="white", lw=0.5, zorder=4)
    b1.text(max(f, u, v.get("release", {}).get("barrier", 0)) + 0.5, yi, "%+.1f" % (u - f), va="center", fontsize=6.5, color=INK2)
b1.set_yticks(y); b1.set_yticklabels([V[k]["label"] for k in order]); b1.set_xlabel("Barrier (" + KCAL + ")")
b1.set_xlim(0, 22.5)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", color=BLUE, label="FENEB"), Line2D([], [], marker="o", ls="", mfc="white", mec=BLUE, label="FENEB, quality warning"),
     Line2D([], [], marker="o", ls="", color=ORANGE, label="Umbrella sampling"), Line2D([], [], marker="D", ls="", color=AQUA, label="FENEB + transfer")]
b1.legend(handles=h, loc="upper right", fontsize=6.5)
b1.set_title("b  Barrier estimates")

fd = np.array([V[k]["feneb"]["dA"] for k in order]); ud = np.array([V[k]["us"]["dA"] for k in order])
lim = [-26, 8]
b2.plot(lim, lim, color=GREY, lw=0.8, ls="--")
b2.scatter(ud, fd, s=26, color=BLUE, edgecolor="white", lw=0.5, zorder=3)
for k, a_, b_ in zip(order, ud, fd):
    if abs(a_ - b_) > 1.0: b2.annotate(V[k]["label"], (a_, b_), xytext=(4, -10), textcoords="offset points", fontsize=6.5, color=INK2)
b2.set_xlim(lim); b2.set_ylim(lim); b2.set_aspect("equal")
b2.set_xlabel("ΔW, umbrella sampling (" + KCAL + ")"); b2.set_ylabel("ΔA, FENEB (" + KCAL + ")")
b2.set_title("c  Endpoint differences")
save(fig, "Fig5_accuracy")
