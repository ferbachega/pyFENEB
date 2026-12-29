"""Fig. 8 (v2): beta-phosphoglucomutase, 60 images, no image alignment (70 % of atoms fixed); currently 100 iterations
(extension to 250 queued, job 3862067). (a) Window-mean FENEB profile (last 30 iterations, +- SD) and the minimum-energy
path of the 2D potential-energy scan, both on a normalized path coordinate. (b) Barrier and dA per iteration and atom_rms
force (separate axis panel). (c) Reaction-coordinate plane: scan path coloured by energy, initial band and window-mean band.
(d) Share of the squared band length carried by the 59 RCS atoms that do not take part in the reaction.
Data: data/pgm/ (D9: convergence_*, iterations.csv, pgm_band_rc.json from the history; D12: pes_1d_data.log)."""
import json, os, re
import numpy as np
from v2style import *
G = os.path.join(DATA, "pgm")
S = json.load(open(os.path.join(G, "convergence_summary.json"))); cur = S["current"]; W = 30
P = np.loadtxt(os.path.join(G, "convergence_profile.dat"), usecols=(0, 1, 2, 3))
ser = np.loadtxt(os.path.join(G, "convergence_series.dat"), usecols=(0, 1, 2))
itc = np.genfromtxt(os.path.join(G, "iterations.csv"), delimiter=",", names=True)
B = json.load(open(os.path.join(G, "pgm_band_rc.json")))
rows = [l.split() for l in open(os.path.join(G, "pes_1d_data.log")) if re.match(r"^\s*\d+\s+\d+\s+-?\d", l)]
r1, r2, e = (np.array([float(r[k]) for r in rows]) for k in (2, 3, 4)); e = (e - e[0]) / 4.184
ss = np.r_[0, np.cumsum(np.hypot(np.diff(r1), np.diff(r2)))]; ss /= ss[-1]

fig = plt.figure(figsize=(7.1, 5.0), constrained_layout=True)
gs = fig.add_gridspec(2, 3, width_ratios=[1.15, 1.1, 1.0])
a = fig.add_subplot(gs[0, 0])
s = P[:, 1] / P[-1, 1]
a.fill_between(s, P[:, 2] - P[:, 3], P[:, 2] + P[:, 3], color=BLUE, alpha=0.18, lw=0)
a.plot(s, P[:, 2], color=BLUE, lw=1.3, label="FENEB, iterations %d–%d" % (cur["iteration"] - W + 1, cur["iteration"]))
a.plot(ss, e, "-o", color=ORANGE, ms=2.5, lw=1.2, label="scan path (potential energy)")
a.set_xlabel("Normalized path coordinate s"); a.set_ylabel("Energy (" + KCAL + ")"); a.set_title("a  Profile and scan")
a.legend(loc="lower left", fontsize=6.3)

b = fig.add_subplot(gs[0, 1:])
b.axvspan(cur["iteration"] - W + 1, cur["iteration"], color=GREY, alpha=0.15, lw=0)
b.plot(ser[:, 0], ser[:, 1], color=BLUE, lw=0.9, label="Barrier"); b.plot(ser[:, 0], ser[:, 2], color=ORANGE, lw=0.9, label="ΔA")
b.axhline(0, color=GREY, lw=0.5)
b.text(cur["iteration"] - W + 2, b.get_ylim()[1] * 0.95 if b.get_ylim()[1] > 0 else 1, "final window:\nbarrier %.1f ± %.1f, drift %+.1f / 10 it\nΔA %.1f ± %.1f, drift %+.1f / 10 it\nrule not met" % (
    cur["barrier"]["mean"], cur["barrier"]["eps"], cur["barrier"]["drift"], cur["dA"]["mean"], cur["dA"]["eps"], cur["dA"]["drift"]), fontsize=6.3, va="top", color=INK)
b.set_xlabel("Iteration"); b.set_ylabel("Free energy (" + KCAL + ")"); b.set_title("b  Barrier and ΔA per iteration (no passing window)")
b.legend(loc="lower left", fontsize=6.5, ncol=2); b.set_xlim(0, max(ser[:, 0]) + 1)

c = fig.add_subplot(gs[1, 0])
sc = c.scatter(r2, r1, c=e, cmap="viridis", s=12, zorder=3)
c.plot(r2, r1, color=GREY, lw=0.6, zorder=2)
c.plot(B["rc2"][0], B["rc1"][0], "--", color=INK2, lw=1, label="initial band")
it = np.array(B["iteration"]); m = it >= cur["iteration"] - W + 1
c.plot(np.mean(np.array(B["rc2"])[m], 0), np.mean(np.array(B["rc1"])[m], 0), "-", color=ORANGE, lw=1.2, label="band, window mean")
cb = fig.colorbar(sc, ax=c, shrink=0.8); cb.set_label("scan energy (" + KCAL + ")", fontsize=6.5); cb.ax.tick_params(labelsize=6.5)
c.set_xlabel("RC2 (Å)"); c.set_ylabel("RC1 (Å)"); c.set_title("c  Reaction-coordinate plane"); c.legend(loc="upper left", fontsize=6.2)

d = fig.add_subplot(gs[1, 1])
d.plot(B["iteration"], 100 * np.array(B["frac_nonreact"]), color=BLUE, lw=1.1)
d.set_ylim(0, 100); d.set_xlabel("Iteration"); d.set_ylabel("Squared displacement\nshare (%)")
d.set_title("d  Other 59 atoms")

f = fig.add_subplot(gs[1, 2])
f.plot(itc["iteration"], itc["atom_rms_kcal"], color=GREY, lw=0.9); f.axhline(2.5, color=ORANGE, ls="--", lw=1)
first = int(itc["iteration"][np.argmax(itc["atom_rms_kcal"] <= 2.5)])
f.annotate("first ≤ 2.5: it %d" % first, (first, 2.5), xytext=(10, 25), textcoords="offset points", fontsize=6.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
f.set_xlabel("Iteration"); f.set_ylabel("RMS force (kcal mol$^{-1}$ Å$^{-1}$)"); f.set_title("e  Perpendicular force")
save(fig, "Fig8_pgm")
print("final", cur["iteration"], cur["barrier"], cur["dA"], "first force", first, "frac", B["frac_nonreact"][0], B["frac_nonreact"][-1])
