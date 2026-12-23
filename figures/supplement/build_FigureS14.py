"""Figure S14: effect sizes, solo-WCGW CpGs, and top-ranked patient sites."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output" / "supplement"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
from figstyle import apply_figure_style
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy import stats
apply_figure_style(sizes=(8, 7, 6)); mpl.rcParams['font.family'] = 'sans-serif'; mpl.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; mpl.rcParams['pdf.fonttype'] = 42; mpl.rcParams['savefig.bbox'] = 'standard'
eff = pd.read_csv(DATA / "concordance_450k_effectsize.csv"); solo = pd.read_csv(DATA / "soloWCGW_pmd_with_isogenic_pair.csv"); t5 = pd.read_csv(DATA / "fs2019_top5000_dmc_concordance.csv")
cA, cC, cL = "#B2182B", "#2166AC", "#E08214"
fig = plt.figure(figsize=(7.2, 2.75)); gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.35, 1.0], wspace=0.5, left=0.08, right=0.985, bottom=0.2, top=0.78)
def letter(ax, L, dx=-0.3): ax.text(dx, 1.2, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
# a: effect-size agreement at shared probes
ax = fig.add_subplot(gs[0]); rho = stats.spearmanr(eff.our_delta, eff.pd_delta)[0]
ax.scatter(eff.our_delta, eff.pd_delta, s=1.5, color="#555555", alpha=0.25, lw=0, rasterized=True); ax.axhline(0, color="black", lw=0.5); ax.axvline(0, color="black", lw=0.5)
ax.text(0.04, 0.96, f"ρ = {rho:.2f}\nn = {len(eff):,} probes", transform=ax.transAxes, fontsize=6, va="top")
ax.set_xlabel("Model Δβ (A53T − corrected)"); ax.set_ylabel("Patient Δβ (PD − control)"); ax.set_title("Model and patient changes\nscale together", loc="left", pad=8); letter(ax, "a")
# b: solo-WCGW methylation inside PMDs
g2 = gs[1].subgridspec(1, 2, width_ratios=[1.7, 1.0], wspace=0.55); rng = np.random.default_rng(1)
ax = fig.add_subplot(g2[0]); arr = solo[solo.platform == "450K"]
for x, (cond, col) in enumerate([("CON", cC), ("PD", cA), ("LRRK2", cL)]):
    v = arr[arr.cond == cond].pmd_sw.to_numpy(); ax.scatter(x + rng.uniform(-0.12, 0.12, len(v)), v, s=14, color=col, edgecolor="white", lw=0.4)
ax.set_xticks(range(3)); ax.set_xticklabels(["Ctrl", "Sporadic", "LRRK2"]); ax.set_xlim(-0.5, 2.5); ax.set_ylabel("Solo-WCGW methylation\ninside PMDs"); ax.set_title("Solo-WCGW sites:\npatient lines (array)", loc="left", pad=8); letter(ax, "b", -0.52)
ax = fig.add_subplot(g2[1]); wg = solo[solo.platform == "WGBS"]
order = sorted(wg.cond.unique(), key=lambda c: str(c).startswith("A53T"))
for x, (cond, col) in enumerate([(c, cC if not str(c).startswith("A53T") else cA) for c in order]):
    v = wg[wg.cond == cond].pmd_sw.to_numpy(); ax.scatter(x + np.linspace(-0.08, 0.08, len(v)), v, s=14, color=col, edgecolor="white", lw=0.4)
ax.set_xticks(range(wg.cond.nunique())); ax.set_xticklabels(["A53T" if str(c).startswith("A53T") else "Corr." for c in order]); ax.set_xlim(-0.6, wg.cond.nunique() - 0.4); ax.set_title("\nisogenic pair (WGBS)", loc="left", pad=8)
# c: top-ranked patient DMCs (WGBS cohort) overlapping model DMRs
ax = fig.add_subplot(gs[2]); r = stats.pearsonr(t5.our_delta, t5.betaDiff)[0]
ax.scatter(t5.our_delta, t5.betaDiff, s=6, color=np.where(t5.in_pmd, cA, "#999999"), lw=0, alpha=0.8); ax.axhline(0, color="black", lw=0.5); ax.axvline(0, color="black", lw=0.5)
ax.text(0.04, 0.56, f"r = {r:.2f}\nn = {len(t5)}", transform=ax.transAxes, fontsize=6, va="center")
from matplotlib.lines import Line2D
ax.legend([Line2D([], [], marker="o", ls="", color=cA, ms=3), Line2D([], [], marker="o", ls="", color="#999999", ms=3)], ["inside PMDs", "outside"], frameon=False, fontsize=6, loc="center right", bbox_to_anchor=(1.02, 0.56), handletextpad=0.1)
ax.set_xlabel("Model Δβ"); ax.set_ylabel("Patient Δβ, top-ranked sites"); ax.set_title("Top patient sites track\nthe model", loc="left", pad=8); letter(ax, "c")
fig.savefig(OUT / "FigureS14.png", dpi=300); fig.savefig(OUT / "FigureS14.pdf")
