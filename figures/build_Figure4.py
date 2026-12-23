"""Figure 4. Panels A-D come from panels_Figure4_A-D.py (run first, top row kept as vector graphics); panels E (PMD-interior
methylation of the isogenic pair and of external hPSC-derived neural samples) and F (methylation at neuron- and progenitor-specific
loci) are drawn here. Run: python figures/build_Figure4.py"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
from figstyle import apply_figure_style
subprocess.run([sys.executable, os.path.join(HERE, "panels_Figure4_A-D.py")], check=True)
import os, numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt, pymupdf
from matplotlib.lines import Line2D
apply_figure_style(sizes=(8, 7, 6)); mpl.rcParams['font.family'] = 'sans-serif'; mpl.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; mpl.rcParams['pdf.fonttype'] = 42; mpl.rcParams['savefig.bbox'] = 'standard'
cA, cC, cE = "#B2182B", "#2166AC", "#8C8C8C"
OUT = os.path.join(HERE, "output"); TMP = os.path.join(OUT, "intermediate"); OLD = f"{TMP}/Figure4_A-D.pdf"
ext = pd.read_csv(f"{ROOT}/data/external_wgbs_timecourse_pmd_summary.csv"); dec = pd.read_csv(f"{ROOT}/data/methylation_deconvolution_original_pair.csv")
rng = np.random.default_rng(3)
W_IN, H_IN = 7.2, 2.72
fig = plt.figure(figsize=(W_IN, H_IN))
def letter(ax, L, dx): ax.text(dx, 1.2, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
def header(ax, s): ax.text(0.0, 1.12, s, transform=ax.transAxes, fontsize=8, ha="left", va="bottom")
AX_B, AX_H = 0.47 / H_IN, 1.42 / H_IN

# E: PMD-interior methylation
ax = fig.add_axes([0.61 / W_IN, AX_B, 3.35 / W_IN, AX_H])
grp = [("hiPSCs", [0.783], [0.770]), ("Neurons,\n21 days", [0.5199, 0.5218], [0.3816, 0.3819])]   # (label, A53T, corrected): PMD-interior methylation of the isogenic pair (Supplementary Data S10, sheet Fig4E_PMD_interior)
for x, (lab, a_v, c_v) in enumerate(grp):
    ax.scatter(x - 0.14 + rng.uniform(-0.04, 0.04, len(c_v)), c_v, s=18, color=cC, edgecolor="white", lw=0.4, zorder=3)
    ax.scatter(x + 0.14 + rng.uniform(-0.04, 0.04, len(a_v)), a_v, s=18, color=cA, edgecolor="white", lw=0.4, zorder=3)
en = ext[ext.stage != "iPSC"].in_PMD.to_numpy(); ei = ext[ext.stage == "iPSC"].in_PMD.to_numpy()
ax.scatter(2 + rng.uniform(-0.22, 0.22, len(en)), en, s=12, color=cE, edgecolor="white", lw=0.3, zorder=3); ax.scatter([2], ei, s=14, color=cE, marker="D", edgecolor="white", lw=0.3, zorder=3)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels([g[0] for g in grp] + ["Other labs,\nother protocols"]); ax.set_xlim(-0.55, 2.6); ax.set_ylim(0.2, 0.97)
ax.set_ylabel("Methylation inside PMDs"); header(ax, "PMD depth varies among\nhPSC-derived neural cultures"); letter(ax, "E", -0.16); secE = ax
ax.legend([Line2D([], [], marker="o", ls="", color=cC, ms=4), Line2D([], [], marker="o", ls="", color=cA, ms=4), Line2D([], [], marker="o", ls="", color=cE, ms=3.5), Line2D([], [], marker="D", ls="", color=cE, ms=3.5)],
          ["Corrected", "A53T", "hPSC-derived neural", "iPSC"], frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(0.0, -0.02), handletextpad=0.1, labelspacing=0.25)

# F: composition at harvest
ax = fig.add_axes([4.95 / W_IN, AX_B, 2.05 / W_IN, AX_H])
for x, cls in enumerate(dec.bin_class.unique()):
    d = dec[dec.bin_class == cls]
    for lib, v in zip(d.library, d.mean_meth):
        ax.scatter(x + (-0.17 if lib.startswith("Corr") else 0.17) + (0.045 if lib.endswith("2") else -0.045), v, s=18, color=cC if lib.startswith("Corr") else cA, edgecolor="white", lw=0.4, zorder=3)
    for val, lab, col in [(d.npc.iloc[0], "progenitor", "#8C8C8C"), (d.din.iloc[0], "neuron", "#222222")]:
        ax.hlines(val, x - 0.36, x + 0.36, color=col, lw=1.0, ls="--"); ax.text(x, val + (0.025 if val > 0.5 else -0.025), lab, fontsize=6, ha="center", va="bottom" if val > 0.5 else "top", color=col)
ax.set_xticks([0, 1]); ax.set_xticklabels(["Neuron-\nspecific", "Progenitor-\nspecific"]); ax.set_xlim(-0.6, 1.6); ax.set_ylim(0, 1)
ax.set_ylabel("Methylation at marker loci"); header(ax, "Matched composition\nat harvest"); letter(ax, "F", -0.3)
fig.text(0.012, (0.47 + 1.42 + 0.60) / H_IN, "PMD depth and composition of the isogenic cultures", fontsize=8, fontweight="bold", va="bottom", ha="left")
fig.savefig(f"{TMP}/Figure4_E-F.pdf")

# compose: top row from the existing vector figure, bottom row from above
CLIP_Y = 197.0                                     # pt; between the lowest row-1 text (193.7) and the old row-2 section label (200.2)
old = pymupdf.open(OLD); row2 = pymupdf.open(f"{TMP}/Figure4_E-F.pdf")
Wp = old[0].rect.width; Hp = CLIP_Y + row2[0].rect.height
new = pymupdf.open(); page = new.new_page(width=Wp, height=Hp)
page.show_pdf_page(pymupdf.Rect(0, 0, Wp, CLIP_Y), old, 0, clip=pymupdf.Rect(0, 0, Wp, CLIP_Y))
page.show_pdf_page(pymupdf.Rect(0, CLIP_Y, Wp, Hp), row2, 0)
new.save(f"{OUT}/Figure4.pdf", garbage=4, deflate=True)
pymupdf.open(f"{OUT}/Figure4.pdf")[0].get_pixmap(dpi=300).save(f"{OUT}/Figure4.png")
