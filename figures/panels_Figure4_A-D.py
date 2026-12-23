"""Figure 4, panels A-D (patient-derived lines and PD cortex). Called by build_Figure4.py, which adds panels E and F."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
from figstyle import apply_figure_style
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
apply_figure_style(sizes=(8, 7, 6)); mpl.rcParams['font.family'] = 'sans-serif'; mpl.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; mpl.rcParams['pdf.fonttype'] = 42; mpl.rcParams['savefig.bbox'] = 'standard'
cA, cC, cE, cL = "#B2182B", "#2166AC", "#8C8C8C", "#E08214"
wg = pd.read_csv(DATA / "methylation_concordance_stratified.csv").set_index("cls")      # FS-2019 WGBS, stratified agreement
ar = pd.read_csv(DATA / "methylation_450k_stratified.csv").set_index("cls")      # FS-2015 450K, stratified agreement
pl = pd.read_csv(DATA / "fs2015_concordance_by_group_and_line.csv")                        # per-line correlations
cp = pd.read_csv(DATA / "concordance_choza_projection.csv")                        # PD cortex oxBS projection
nullv = pd.read_csv(DATA / "fs2015_line_label_permutation.csv")["rho_inPMD"].to_numpy()                                                              # 1,001 line-label assignments; [0] = observed
rng = np.random.default_rng(3)

def wilson(p, n, z=1.96):
    c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h

fig = plt.figure(figsize=(7.2, 7.9))
g0 = fig.add_gridspec(3, 1, hspace=0.85, left=0.085, right=0.985, bottom=0.06, top=0.895)
r1 = g0[0].subgridspec(1, 4, width_ratios=[1.45, 1.35, 1.0, 0.85], wspace=0.75)
r2 = g0[1].subgridspec(1, 3, width_ratios=[0.75, 1.7, 2.1], wspace=0.55)
r3 = g0[2].subgridspec(1, 3, width_ratios=[1.7, 1.7, 1.0], wspace=0.36)
def letter(ax, L, dx): ax.text(dx, 1.2, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
def header(ax, s): ax.text(0.0, 1.12, s, transform=ax.transAxes, fontsize=8, ha="left", va="bottom")

# A: directional agreement with the model, by domain class, two patient cohorts
ax = fig.add_subplot(r1[0]); classes = ["nonPMD", "stable", "remodeled"]
for j, (tab, col, lab) in enumerate([(wg, "#555555", "WGBS cohort"), (ar, "#BBBBBB", "Array cohort")]):
    for i, c in enumerate(classes):
        p, n = tab.loc[c, "dir_agree"] / 100, int(tab.loc[c, "n"]); lo, hi = wilson(p, n); x = i + (j - 0.5) * 0.38
        ax.bar(x, 100 * p, width=0.34, color=col, label=lab if i == 0 else None)
        ax.plot([x, x], [100 * lo, 100 * hi], color="black", lw=0.6); ax.text(x, 100 * hi + 2, f"{n}", ha="center", fontsize=5.5)
ax.axhline(50, color="black", lw=0.6, ls=":"); ax.set_ylim(0, 112); ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xticks(range(3)); ax.set_xticklabels(["Outside\nPMDs", "Stable\nPMDs", "Remodeled\nPMDs"]); ax.set_ylabel("Sites changing in the\nmodel's direction (%)")
ax.legend(frameon=False, fontsize=6, loc="lower center", bbox_to_anchor=(0.5, 0.95), ncol=2, handlelength=1.0, columnspacing=0.8, handletextpad=0.4)
header(ax, "Agreement is confined\nto PMDs")
sec1 = ax; letter(ax, "A", -0.38)

# B: per-line correlation with the model, array cohort
ax = fig.add_subplot(r1[1]); lines = pl[pl.group.notna()].copy(); lines["grp"] = lines.group.map({"IPD": 0, "LRRK2-PD": 1})
lines = lines.sort_values(["grp", "rho_inPMD"], ascending=[True, False]).reset_index(drop=True)
xs = np.arange(len(lines)) + np.where(lines.grp == 1, 0.8, 0)
ax.scatter(xs, lines.rho_outPMD, s=13, color="#BDBDBD", edgecolor="white", lw=0.3, zorder=2)
ax.scatter(xs, lines.rho_inPMD, s=18, color=np.where(lines.grp == 0, cA, cL), edgecolor="white", lw=0.4, zorder=3)
ax.axhline(0, color="black", lw=0.6); ax.set_ylim(-0.1, 0.42); ax.set_xlim(-0.8, xs.max() + 0.8)
ax.set_xticks([xs[lines.grp == 0].mean(), xs[lines.grp == 1].mean()]); ax.set_xticklabels(["Sporadic\n(6 lines)", "LRRK2\n(4 lines)"]); ax.set_ylabel("Correlation with model (ρ)")
ax.legend([Line2D([], [], marker="o", ls="", color="#444444", ms=4), Line2D([], [], marker="o", ls="", color="#BDBDBD", ms=3.5)], ["inside PMDs", "outside PMDs"], frameon=False, fontsize=6,
          loc="lower center", bbox_to_anchor=(0.55, 0.97), ncol=2, handletextpad=0.1, columnspacing=0.6)
header(ax, "All ten PD lines shift\nin the model's direction"); letter(ax, "B", -0.36)

# C: exact permutation of line labels
ax = fig.add_subplot(r1[2]); obs = nullv[0]; pval = (nullv >= obs).mean()
ax.hist(nullv, bins=28, color="#BBBBBB"); ax.axvline(obs, color=cA, lw=1.0)
ax.text(0.03, 0.96, f"observed\nρ = {obs:.2f}\np = {pval:.3f}", transform=ax.transAxes, fontsize=6, ha="left", va="top", color=cA)
ax.set_xlabel("ρ inside PMDs,\nrelabeled lines"); ax.set_ylabel("Assignments (of 1,001)"); ax.set_ylim(0, 74); header(ax, "Line-level\npermutation test"); letter(ax, "C", -0.5)

# D: PD cortex, fraction of model-hypermethylated sites changing in the model's direction
ax = fig.add_subplot(r1[3]); hy = cp[cp.our_delta > 0]; vals = [100 * (hy[c] > 0).mean() for c in ("dTotal", "d5hmC", "d5mC")]
ax.bar(range(3), vals, color=["#555555", "#1B9E77", "#BBBBBB"], width=0.7); ax.axhline(50, color="black", lw=0.6, ls=":")
for x, v in enumerate(vals): ax.text(x, v + 2, f"{v:.0f}", ha="center", fontsize=6)
ax.set_xticks(range(3)); ax.set_xticklabels(["total", "5hmC", "5mC"]); ax.set_ylim(0, 100); ax.set_ylabel("Sites gaining in PD (%)")
header(ax, f"PD cortex\n({len(hy):,} sites)"); letter(ax, "D", -0.62)

# section labels
for a_, txt in [(sec1, "Patient-derived neurons and PD cortex")]:
    bb = a_.get_position(); fig.text(0.012, bb.y1 + 0.066, txt, fontsize=8, fontweight="bold", va="bottom", ha="left")
(OUT / "intermediate").mkdir(exist_ok=True); fig.savefig(OUT / "intermediate" / "Figure4_A-D.pdf")   # rows 2 and 3 of this canvas are left empty; build_Figure4.py adds panels E and F
