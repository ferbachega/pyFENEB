"""Fig. 1 (v2): concept. (a) Schematic two-dimensional free-energy surface (analytic model, not a simulation) with a band of
images, the thermal width of each tether (circles) and the perpendicular mean force that moves the band.
(b) Released angle summaries (data/release_s08v.json)."""
import json, os
import numpy as np
from v2style import *
def F(x, y):   # model surface: two basins and a curved valley (schematic)
    return (-3.2 * np.exp(-((x + 1.1) ** 2 / 0.25 + (y - 0.2) ** 2 / 0.9)) - 3.0 * np.exp(-((x - 1.1) ** 2 / 0.25 + (y - 0.1) ** 2 / 0.12))
            - 1.2 * np.exp(-(x ** 2 / 1.2 + (y - 0.75 + 0.35 * x ** 2) ** 2 / 0.05)) + 0.35 * (x ** 2 / 4 + y ** 2 / 1.5))
x = np.linspace(-2, 2, 300); y = np.linspace(-1.2, 1.6, 240); X, Y = np.meshgrid(x, y); Z = F(X, Y)
fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.75), gridspec_kw={"width_ratios": [1.25, 1]}, constrained_layout=True)
a = ax[0]
a.contourf(X, Y, Z, levels=18, cmap="Blues_r", alpha=0.85); a.contour(X, Y, Z, levels=18, colors="white", linewidths=0.3)
t = np.linspace(0, 1, 11)
bx = -1.1 + 2.2 * t; by = 0.2 + 0.15 * np.sin(np.pi * t) + 0.25 * np.sin(np.pi * t) ** 2   # initial band (not on the valley)
a.plot(bx, by, "o-", color=ORANGE, ms=4.5, mec="white", mew=0.6, lw=1.2, label="band of images $\\mathbf{z}_i$")
for xi_, yi_ in zip(bx[1:-1], by[1:-1]):
    a.add_patch(plt.Circle((xi_, yi_), 0.09, fill=False, ec=INK, lw=0.6, ls=":"))
    gx = (F(xi_ + 1e-3, yi_) - F(xi_ - 1e-3, yi_)) / 2e-3; gy = (F(xi_, yi_ + 1e-3) - F(xi_, yi_ - 1e-3)) / 2e-3
    i = list(bx).index(xi_); tx, ty = bx[i + 1] - bx[i - 1], by[i + 1] - by[i - 1]; n = np.hypot(tx, ty); tx, ty = tx / n, ty / n
    p = -np.array([gx, gy]); p = p - (p @ [tx, ty]) * np.array([tx, ty])
    a.annotate("", xy=(xi_ + 0.12 * p[0], yi_ + 0.12 * p[1]), xytext=(xi_, yi_), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, mutation_scale=7))
a.text(-1.1, -0.35, "R", ha="center", fontsize=8, fontweight="bold", color="white"); a.text(1.1, -0.35, "P", ha="center", fontsize=8, fontweight="bold", color="white")
a.set_xticks([]); a.set_yticks([]); a.set_xlabel("reaction coordinate space (schematic, 2 of D dimensions)")
a.set_title("a  Images, tethers and mean force")
a.text(0.02, 0.97, "dotted: thermal width of the tether\narrows: perpendicular mean force", transform=a.transAxes, va="top", fontsize=6.3, color=INK)
for s in a.spines.values(): s.set_visible(False)

b = ax[1]
R = json.load(open(os.path.join(DATA, "release_s08v.json")))

for y, key, label, color in [(1, "i00", "Reactant (0)", AQUA), (0,"i14","Center (14)",BLUE)]:
    point=R[key]
    mu, sd = point["angle_mean"], point["angle_sd"]
    b.errorbar(mu, y, xerr=sd, fmt="o", color=color, capsize=4, lw=2)
    b.text(104, y+0.23, f"{label}    {mu:.1f} ± {sd:.1f}°", fontsize=7.2)
b.set_xlim(102,180)
b.set_ylim(-0.5,1.7)
b.set_yticks([])
b.spines["left"].set_visible(False)
b.set_xlabel("Cl–C–Cl angle (°)")
b.set_title("b  After release of the Cl restraints")
save(fig, "Fig1_concept")
