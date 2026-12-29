"""Fig. 2 (v2): architecture of pyFENEB (pDynamo add-on). Diagram only (module names from addOns/pyFENEB)."""
from v2style import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(7.1, 3.3)); ax.set_xlim(0, 100); ax.set_ylim(0, 46); ax.axis("off")
def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=col + "1f", ec=col, lw=1))
    ax.text(x + 1.2, y + h - 1.3, title, fontsize=6.3, fontweight="bold", va="top", color=INK, family="DejaVu Sans Mono")
    ax.text(x + 1.2, y + h - 4.6, body, fontsize=5.6, va="top", color=INK2, linespacing=1.35)
def arrow(p, q, rad=0.0, txt=None, off=(0, 1.2)):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8, lw=0.9, color=INK2, connectionstyle="arc3,rad=%g" % rad))
    if txt: ax.text((p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1], txt, fontsize=6.2, color=INK2, ha="center")
# input
box(1, 27, 20, 16, "FENEBCoordinate", "RCS: Cartesian tether\non M atoms, distances,\ndihedrals; constant k\n\nsystem: QC/MM or MM\nmodel of pDynamo", GREY)
# loop
ax.add_patch(FancyBboxPatch((25, 3), 49, 41, boxstyle="round,pad=0.4,rounding_size=1.5", fc="none", ec=BLUE, lw=1, ls="--"))
ax.text(26, 43.2, "FENEB_Optimize: one iteration", fontsize=6.8, color=BLUE, fontweight="bold", va="top")
box(27, 27, 21, 12.5, "ImageSampler", "restrained Langevin MD\nin a process pool\nimage-specific seeds", BLUE)
box(51, 27, 21, 12.5, "MeanForce", "mean force 2k⟨ξ − z⟩\nand block standard\nerror per image", BLUE)
box(27, 6, 21, 15.5, "Band + FIRE", "tangent, perpendicular\nprojection, FIRE step;\nequal arc length;\nKabsch alignment\n(free molecules only)", BLUE)
box(51, 6, 21, 15.5, "Band (profile)", "A(z): line integral of\nsampled mean forces\nfor the current band\nfeneb_history.jsonl", BLUE)
arrow((48.5, 33), (50.5, 33)); arrow((61.5, 26.5), (61.5, 22)); arrow((50.5, 13.5), (48.5, 13.5)); arrow((37.5, 22), (37.5, 26.5), txt="next\niteration", off=(-4.5, -1.5))
arrow((21.5, 35), (26.5, 35))
# post
box(78, 25, 21, 18, "FENEBConvergence", "stopping rule C1–C3\n(barrier and ΔA);\nquality checks Q1–Q5;\nreport and files;\nalso on a running job", AQUA)
box(78, 3, 21, 18, "FENEBAnalysis", "window-mean profile,\nbootstrap and block\nerrors, autocorrelation,\nwindow overlap", AQUA)
arrow((72.5, 13.5), (77.5, 30), rad=-0.15, txt="", off=(1.5, 2))
arrow((88.5, 21.5), (88.5, 24.5))
ax.text(1, 21, "EasyHybrid (GUI):\nsetup, remote jobs,\nanalysis window", fontsize=5.8, color=INK2, va="top", linespacing=1.35)
save(fig, "Fig2_architecture")
