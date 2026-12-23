"""Graphical abstract (schematic; no data inputs)."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch
mpl.rcParams.update(mpl.rcParamsDefault); mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42, "savefig.bbox": "standard"})
cA, cC, G = "#B2182B", "#2166AC", "#555555"
fig = plt.figure(figsize=(4, 4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.axis("off")
FS = 12
# --- hiPSC pair ---
for x, col, lab in [(19, cC, "corrected"), (81, cA, "SNCA A53T")]:
    ax.add_patch(Circle((x, 91), 5.2, fc="white", ec=col, lw=2.2)); ax.add_patch(Circle((x, 91), 2.3, fc=col, ec="none", alpha=0.35))
    ax.text(x, 82.5, lab, ha="center", va="center", fontsize=FS, color=col)
ax.text(50, 93, "isogenic hiPSCs", ha="center", va="center", fontsize=FS, color="black")
ax.text(50, 88, "similar methylomes", ha="center", va="center", fontsize=FS - 1.5, color=G)
ax.add_patch(FancyArrowPatch((50, 80), (50, 71.5), arrowstyle="-|>", mutation_scale=16, lw=1.6, color=G))
ax.text(53, 76, "dopaminergic neurons", ha="left", va="center", fontsize=FS - 1.5, color=G)
# --- neuron methylation profile with a PMD ---
def valley(x, depth):
    return 0.9 - depth / (1 + np.exp(-(x - 0.28) * 45)) + depth / (1 + np.exp(-(x - 0.72) * 45))
xa = fig.add_axes([0.17, 0.40, 0.76, 0.29]); t = np.linspace(0, 1, 400)
rng = np.random.default_rng(4); wob = np.convolve(rng.normal(0, 0.035, 400), np.ones(14) / 14, mode="same")
xa.axvspan(0.28, 0.72, color="#EDEDED", lw=0)
xa.plot(t, valley(t, 0.58) + wob, color=cC, lw=2.2); xa.plot(t, valley(t, 0.36) + wob[::-1], color=cA, lw=2.2)
xa.set_xlim(0, 1); xa.set_ylim(0, 1.05); xa.set_xticks([]); xa.set_yticks([])
for s_ in ("top", "right"): xa.spines[s_].set_visible(False)
xa.set_ylabel("DNA methylation", fontsize=FS - 1.5); xa.text(0.5, -0.04, "partially methylated domain (PMD)", ha="center", va="top", fontsize=FS - 1.5, color=G)
xa.text(0.5, 0.67, "A53T", ha="center", va="bottom", fontsize=FS, color=cA); xa.text(0.5, 0.1, "corrected", ha="center", va="bottom", fontsize=FS, color=cC)
xa.annotate("", xy=(0.86, 0.56), xytext=(0.86, 0.34), arrowprops=dict(arrowstyle="-|>", color=cA, lw=1.6))
xa.text(0.885, 0.45, "more", ha="left", va="center", fontsize=FS - 1.5, color=cA, rotation=90)
# --- bottom: patient-derived neurons ---
x0 = 28
ax.add_patch(FancyBboxPatch((x0, 3), 44, 27.5, boxstyle="round,pad=0,rounding_size=2.5", fc="white", ec="#BBBBBB", lw=1.2))
ax.text(x0 + 22, 25.3, "PD patient-derived\nneurons", ha="center", va="center", fontsize=FS - 1.5, linespacing=1.05)
ia = fig.add_axes([(x0 + 4) / 100, 0.095, 0.2, 0.095]); ia.axis("off"); ia.set_xlim(0, 1); ia.set_ylim(0, 1.05)
ia.axvspan(0.28, 0.72, color="#EDEDED", lw=0); ia.plot(t, valley(t, 0.5), color=G, lw=1.8, ls="--"); ia.plot(t, valley(t, 0.3), color=cA, lw=1.8)
ax.text(x0 + 35, 14.2, "same\nshift", ha="center", va="center", fontsize=FS - 1.5, color=cA, linespacing=1.0)
fig.savefig(OUT / "Graphical_Abstract.pdf"); fig.savefig(OUT / "Graphical_Abstract.png", dpi=300)
