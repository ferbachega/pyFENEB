"""Fig. 7 (v2): LinB, 60 images, 150 iterations, no image alignment (fixed atoms). (a–c) Structures of the final band (PyMOL; scripts/linb_render.pml). (d) Window-mean FENEB profile (final
window) against xi = d(Cl1-C2) - d(C2-OD1 Asp108), with the umbrella-sampling PMF referenced to the reactant end of the
band. (e) Barrier and dA per iteration; first passing window of the rule and final window shaded. (f) atom_rms force.
Data: data/linb/ (D8: convergence_*, iterations.csv, linb_xi.json), data/us/s18_linb/pmf_all.dat (D5)."""
import json, os
import numpy as np
from v2style import *
L = os.path.join(DATA, "linb")
S = json.load(open(os.path.join(L, "convergence_summary.json")))
P = np.loadtxt(os.path.join(L, "convergence_profile.dat"), usecols=(0, 1, 2, 3))
X = json.load(open(os.path.join(L, "linb_xi.json"))); xi = np.array(X["xi"])
ser = np.loadtxt(os.path.join(L, "convergence_series.dat"), usecols=(0, 1, 2))
it_csv = np.genfromtxt(os.path.join(L, "iterations.csv"), delimiter=",", names=True)
cur, stp = S["current"], S["stop"]; W = 30
xw = xi[cur["iteration"] - W + 1:cur["iteration"] + 1].mean(0)
u = np.loadtxt(os.path.join(DATA, "us/s18_linb/pmf_all.dat")); u = u[u[:, 2] > 0]
Wus = lambda q: np.interp(q, u[:, 0], u[:, 1]); m = (u[:, 0] >= xw[0] - 0.05) & (u[:, 0] <= xw[-1] + 0.05)

fig = plt.figure(figsize=(7.1, 5.0), constrained_layout=True)
topf, botf = fig.subfigures(2, 1, height_ratios=[1.0, 1.05])
sax = topf.subplots(1, 3)
SD = os.path.join(L, "structures")
def pdbxyz(f):
    at = {}
    for l in open(f):
        if l.startswith(("ATOM", "HETATM")): at[int(l[6:11])] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return at
for a_, (nm, lab) in zip(sax, (("reactant", "a  Reactant end (image 0)"), ("top", "b  Top of the profile (image 27)"), ("product", "c  Product end (image 59)"))):
    im = plt.imread(os.path.join(SD, "linb_%s.png" % nm)); h_, w_ = im.shape[:2]
    a_.imshow(im[int(0.08 * h_):int(0.82 * h_), int(0.05 * w_):int(0.85 * w_)]); a_.axis("off"); a_.set_title(lab, fontsize=8)
    at = pdbxyz(os.path.join(SD, "linb_%s.pdb" % nm)); d1 = np.linalg.norm(at[4610] - at[4611]); d2 = np.linalg.norm(at[4611] - at[1671])
    a_.text(0.5, -0.02, "Cl–C %.2f Å   C–O %.2f Å" % (d1, d2), transform=a_.transAxes, ha="center", va="top", fontsize=7, color=INK)
ax = botf.subplots(1, 3, gridspec_kw={"width_ratios": [1.2, 1.1, 0.9]})
a = ax[0]
a.plot(u[m, 0], u[m, 1] - Wus(xw[0]), color=ORANGE, lw=1.5, label="Umbrella sampling (1D)")
a.fill_between(xw, P[:, 2] - P[:, 3], P[:, 2] + P[:, 3], color=BLUE, alpha=0.18, lw=0)
a.plot(xw, P[:, 2], "-o", color=BLUE, ms=2.2, lw=1.2, label="FENEB $A(\\mathbf{z})$, final window")
a.set_xlabel("$\\xi$ = d(Cl–C) − d(C–O$_{\\mathrm{Asp}}$) (Å)"); a.set_ylabel("Free energy (" + KCAL + ")")
a.set_ylim(-12, 24)
a.set_title("d  Mean profile and PMF"); a.legend(loc="lower left", fontsize=6.5)
a.text(0.98, 0.98, "Peaks\nFENEB %.2f\nUS %.2f" % (P[:, 2].max(), (u[m, 1] - Wus(xw[0])).max()),
       transform=a.transAxes, ha="right", va="top", fontsize=6.8, color=INK)

b = ax[1]
for w, col in ((stp, AQUA), (cur, GREY)):
    b.axvspan(w["iteration"] - W + 1, w["iteration"], color=col, alpha=0.15, lw=0)
b.plot(ser[:, 0], ser[:, 1], color=BLUE, lw=0.9, label="Barrier")
b.plot(ser[:, 0], ser[:, 2], color=ORANGE, lw=0.9, label="ΔA")
b.annotate("Energy test\nit %d" % stp["iteration"], (stp["iteration"], stp["barrier"]["mean"]), xytext=(0, 18), textcoords="offset points", ha="center", fontsize=6.5, color=INK)
b.set_xlabel("Iteration"); b.set_ylabel("Free energy (" + KCAL + ")"); b.set_title("e  Barrier and ΔA")
b.legend(loc="center right", fontsize=6.5); b.set_xlim(0, 150)

c = ax[2]
c.plot(it_csv["iteration"], it_csv["atom_rms_kcal"], color=GREY, lw=0.9)
c.axhline(2.5, color=ORANGE, ls="--", lw=1); c.set_yscale("log")
from matplotlib.ticker import FixedLocator, NullLocator
c.yaxis.set_major_locator(FixedLocator([1, 2.5, 5, 10, 20])); c.yaxis.set_minor_locator(NullLocator()); c.set_yticklabels(["1", "2.5", "5", "10", "20"])
first = int(it_csv["iteration"][np.argmax(it_csv["atom_rms_kcal"] <= 2.5)])
c.axvline(stp["iteration"], color=AQUA, lw=1)
c.text(stp["iteration"] + 2, 15, "rule", color=AQUA, fontsize=6.5)
c.annotate("first ≤ 2.5: it %d" % first, (first, 2.5), xytext=(-10, -16), textcoords="offset points", ha="right", fontsize=6.5, color=INK,
           arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
c.set_xlabel("Iteration"); c.set_ylabel("RMS force (kcal mol$^{-1}$ Å$^{-1}$)"); c.set_title("f  Perpendicular force"); c.set_xlim(0, 150)
save(fig, "Fig7_linb")
print("stop", stp["iteration"], stp["barrier"]["mean"], stp["dA"]["mean"], "final", cur["barrier"]["mean"], cur["dA"]["mean"], "first force", first)
