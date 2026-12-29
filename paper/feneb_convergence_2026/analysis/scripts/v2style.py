"""Common style for manuscript_v2 figures (static, light background; validated categorical slots 1-3)."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "figures")
PAPER = os.path.dirname(ROOT)
BLUE, ORANGE, AQUA = "#1565A7", "#C34D11", "#008374"
GREY, INK, INK2 = "#737780", "#191919", "#666666"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.linewidth": 0.7, "lines.linewidth": 1.5,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "legend.frameon": False,
                     "savefig.dpi": 300, "font.family": "DejaVu Sans"})
KCAL = "kcal mol$^{-1}$"
def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, name + "." + ext), bbox_inches="tight")
    print("written", os.path.join(FIG, name + ".png"))
