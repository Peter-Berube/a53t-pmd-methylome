"""Figure S13: PMD depth, culture composition, and line-level structure in the patient array cohort."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output" / "supplement"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
from figstyle import apply_figure_style
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
apply_figure_style(sizes=(8, 7, 6)); mpl.rcParams['font.family'] = 'sans-serif'; mpl.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; mpl.rcParams['pdf.fonttype'] = 42; mpl.rcParams['savefig.bbox'] = 'standard'
Fd = pd.read_csv(DATA / "fs2015_450k_pmd_depth_with_calibration.csv"); Mk = pd.read_csv(DATA / "fs2015_depth_vs_marker_expression.csv"); Cc = pd.read_csv(DATA / "fs2015_concordance_composition_adjusted.csv"); Pw = pd.read_csv(DATA / "fs2015_pairwise_line_concordance.csv")
cols = {"control": "#2166AC", "IPD": "#B2182B", "LRRK2-PD": "#E08E2B", "Corrected": "#2166AC", "A53T": "#B2182B"}; rng = np.random.default_rng(2)
fig = plt.figure(figsize=(7.2, 5.4)); gs = fig.add_gridspec(2, 2, left=0.1, right=0.98, bottom=0.1, top=0.9, hspace=0.62, wspace=0.36)
ax = fig.add_subplot(gs[0, 0]); groups = [("fibroblast", "Fibroblast"), ("iPSC", "iPSC"), ("neuron (30 d)", "DA neuron\n(day 30)"), ("original 21 d", "This study\n(WGBS)")]
for x, (st, lab) in enumerate(groups):
    for gname, gd in Fd[Fd.stage == st].groupby("group", sort=False):
        off = {"control": -0.2, "Corrected": -0.2, "IPD": 0.03, "LRRK2-PD": 0.22, "A53T": 0.2}[gname]
        ax.scatter(x + off + rng.uniform(-0.04, 0.04, len(gd)), gd.depth_opensea, s=16, color=cols[gname], edgecolor="white", lw=0.4, zorder=3)
ax.set_yscale("log"); ax.set_ylim(0.007, 0.5); ax.set_yticks([0.01, 0.03, 0.1, 0.3]); ax.set_yticklabels(["0.01", "0.03", "0.1", "0.3"]); ax.minorticks_off()
ax.set_xticks(range(4)); ax.set_xticklabels([g[1] for g in groups]); ax.set_ylabel("PMD depth at 450K open-sea CpGs\n(outside − inside PMDs)")
ax.axvline(2.5, color="#BBBBBB", lw=0.6, ls=":"); ax.text(1.0, 0.42, "Patient cohort (450K array)", ha="center", fontsize=6.5)
ax.legend([Line2D([], [], marker="o", ls="", color=cols[k], ms=4) for k in ["control", "IPD", "LRRK2-PD"]], ["Control", "sPD / A53T", "LRRK2"], frameon=False, fontsize=6, loc="lower left", handletextpad=0.1, borderaxespad=0.1)
ax.set_title("PMDs re-form on differentiation and are\nshallower in PD and A53T neurons", loc="left", pad=8)
ax = fig.add_subplot(gs[0, 1])
for gname, gd in Mk.groupby("group"): ax.scatter(gd.progenitor, gd.depth_opensea, s=18, color=cols[gname], edgecolor="white", lw=0.4, zorder=3)
rho = spearmanr(Mk.progenitor, Mk.depth_opensea)[0]; ax.text(0.97, 0.95, f"Spearman ρ = {rho:.2f}\n(n = 14 lines)", transform=ax.transAxes, ha="right", va="top", fontsize=6.5)
ax.set_xlabel("Progenitor-marker expression score\n(NES, VIM, PAX6)"); ax.set_ylabel("PMD depth, day-30 neurons"); ax.set_title("PMD depth tracks progenitor-marker\nexpression across patient lines", loc="left", pad=8)
ax = fig.add_subplot(gs[1, 0]); sub = Cc[(Cc.table == "marginal_null") & (Cc.set == "all") & Cc.model.isin(["unadjusted", "progenitor score"])]
xpos = {("unadjusted", "DMR in PMD"): 0, ("progenitor score", "DMR in PMD"): 1, ("unadjusted", "DMR outside PMD"): 2.6, ("progenitor score", "DMR outside PMD"): 3.6}
for _, r in sub.iterrows():
    x = xpos[(r.model, r.stratum)]; ax.scatter([x], [r.agree * 100], s=30, color="#B2182B" if "in PMD" in r.stratum else "#8C8C8C", zorder=3); ax.hlines(r.marginal_null * 100, x - 0.3, x + 0.3, color="black", lw=1.2)
    ax.plot([x, x], [r.marginal_null * 100, r.agree * 100], color="#BBBBBB", lw=0.8, zorder=1)
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["raw", "adjusted", "raw", "adjusted"]); ax.set_ylim(44, 83); ax.set_xlim(-0.6, 4.2); ax.set_ylabel("Probes changing in the\nmodel's direction (%)")
ax.text(0.5, 80.8, "inside PMDs", ha="center", fontsize=6.5, color="#B2182B"); ax.text(3.1, 80.8, "outside PMDs", ha="center", fontsize=6.5, color="#555555")
ax.legend([Line2D([], [], marker="o", ls="", color="#B2182B", ms=4.5), Line2D([], [], color="black", lw=1.2)], ["observed", "expected from shared bias"], frameon=False, fontsize=6, loc="lower left", handletextpad=0.4)
ax.set_title("Agreement stays above the shared-bias null\nafter adjusting for progenitor markers", loc="left", pad=8)
ax = fig.add_subplot(gs[1, 1]); cats = [("PD line vs single control line", "PD vs\ncontrol\n(40 pairs)", "#B2182B"), ("control line vs control line", "control vs\ncontrol\n(6 pairs)", "#2166AC")]
for x, (cmp, lab, col) in enumerate(cats):
    d = Pw[Pw.comparison == cmp]; ax.scatter(x - 0.18 + rng.uniform(-0.1, 0.1, len(d)), d.rho_inPMD, s=13, color=col, edgecolor="white", lw=0.3, zorder=3); ax.scatter(x + 0.22 + rng.uniform(-0.08, 0.08, len(d)), d.rho_outPMD, s=13, color="#BBBBBB", edgecolor="white", lw=0.3, zorder=3)
ax.axhline(0, color="black", lw=0.6); ax.set_xticks([0, 1]); ax.set_xticklabels([c[1] for c in cats]); ax.set_xlim(-0.6, 1.6); ax.set_ylim(-0.4, 0.42); ax.set_ylabel("ρ, line-pair Δβ vs A53T model Δβ")
ax.legend([Line2D([], [], marker="o", ls="", color="#555555", ms=4), Line2D([], [], marker="o", ls="", color="#BBBBBB", ms=4)], ["inside PMDs (colored)", "outside PMDs"], frameon=False, fontsize=6, loc="lower left", handletextpad=0.2)
ax.set_title("Individual lines vary along the same\nPMD-confined axis, including controls", loc="left", pad=8)
for a, L in zip(fig.axes, "abcd"): a.text(-0.2, 1.2, L, transform=a.transAxes, fontweight="bold", fontsize=10)
fig.savefig(OUT / "FigureS13.png", dpi=300); fig.savefig(OUT / "FigureS13.pdf")
