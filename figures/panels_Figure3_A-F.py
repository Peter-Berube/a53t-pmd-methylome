"""Figure 3: PMD tracks, enrichment, baseline-matched gain, PMD fate, Hi-C, and browser views.
Input tracks are produced by analysis/make_figure3_tracks.py from the per-CpG files (GEO GSE319831)."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from bisect import bisect_right
from collections import defaultdict

META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")
    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="upper", fontsize=None):
    import matplotlib.pyplot as plt
    if fontsize is None:
        fontsize = plt.rcParams.get("font.size", 8) + 1
    s = letter.lower() if case == "lower" else letter.upper()
    ax.text(dx, dy, s, transform=ax.transAxes,
            fontweight="bold", fontsize=fontsize, va="bottom", ha="left")


def smooth(y, w=3):
    out = y.copy()
    for i in range(len(y)):
        lo, hi = max(0, i - w), min(len(y), i + w + 1)
        seg = y[lo:hi]
        seg = seg[~np.isnan(seg)]
        out[i] = seg.mean() if len(seg) else np.nan
    return out


def pmd_in(region, pmd):
    c, s, e = region
    return pmd[(pmd['chr'] == c) & (pmd['end'] > s) & (pmd['start'] < e)]


# Load data
import os

pmd = pd.read_csv(DATA / "pmd_domain_fate_properties.csv")
base = pd.read_csv(DATA / "baseline_controlled_pmd_test.csv")
fate_gain = pd.read_csv(DATA / "fig3_panelC_fate_gain.csv")
cov = pd.read_csv(DATA / "pmd_ipsc_vs_neuron_coverage.csv")
covg = cov.groupby(['stage', 'genotype'])['pct_coverage'].mean().reset_index()
hic = pd.read_csv(DATA / "lee_hic_stratified.csv")

_en = pd.read_csv(DATA / "fig3B_feature_enrichment.csv").set_index("feature").enrichment.round(2)   # analysis/fig3B_feature_enrichment.py
enr_vals = {k: float(_en[k]) for k in ['In PMD', 'CpG island', 'Gene body', 'TSS ±5kb']}

# Tracks for panel A: genotype-mean methylation in 10-kb bins (see analysis/make_figure3_tracks.py)
_tr = pd.read_csv(DATA / "fig3A_tracks_10kb.csv")
tracks = {}
for _rn, _g in _tr.groupby("region"):
    tracks[_rn] = (_g["x_mb"].to_numpy(), {"A53T": _g["A53T"].to_numpy(), "Corr": _g["Corr"].to_numpy()},
                   (_g["chr"].iloc[0], int(_g["region_start"].iloc[0]), int(_g["region_end"].iloc[0])))

# Build Figure 3
apply_figure_style()

MM = 1 / 25.4
import matplotlib as _m; _m.rcParams['font.family'] = 'sans-serif'; _m.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; _m.rcParams['pdf.fonttype'] = 42
fig3 = plt.figure(figsize=(180 * MM, 190 * MM))
outer = GridSpec(3, 1, height_ratios=[1.05, 1.0, 1.25], hspace=0.46, left=0.075, right=0.99, top=0.955, bottom=0.055)
gsA = outer[0].subgridspec(2, 1, hspace=0.55)
C_A53 = '#b2182b'
C_COR = '#2166ac'

for i, (rn, tt) in enumerate([('eroded', 'Eroded PMD (chr1)'), ('retained2', 'Stable PMD (chr21)')]):
    axt = fig3.add_subplot(gsA[i])
    x, o, coord = tracks[rn]
    c, s, e = coord
    for _, pr in pmd_in(coord, pmd).iterrows():
        col = '#f4c9c0' if pr['fate'] == 'eroded' else '#dcdcdc'
        axt.axvspan(max(pr['start'], s) / 1e6, min(pr['end'], e) / 1e6, color=col, alpha=0.5, lw=0, zorder=0)
    axt.plot(x, smooth(o['Corr']), color=C_COR, lw=1.1, zorder=3)
    axt.plot(x, smooth(o['A53T']), color=C_A53, lw=1.1, zorder=3)
    axt.set_ylim(0, 1.02)
    axt.set_xlim(s / 1e6, e / 1e6)
    axt.set_ylabel('WGBS\nmeth.', fontsize=6.5)
    dmu = np.nanmean(o['A53T']) - np.nanmean(o['Corr'])
    axt.text(0.985, 0.10, f'{tt}   Δ={dmu:+.2f}', transform=axt.transAxes, ha='right', va='bottom', fontsize=6.5,
             bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='0.75', alpha=0.95))
    axt.set_xlabel(f'{c} (Mb)', fontsize=6.5)
    axt.tick_params(labelsize=6)
    if i == 0:
        axt.legend(handles=[Line2D([], [], color=C_COR, label='Corrected (WT)'),
                             Line2D([], [], color=C_A53, label='A53T')],
                   loc='lower right', bbox_to_anchor=(1.0, 0.98), frameon=False, fontsize=6, ncol=2)
        panel_letter(axt, 'A', dx=-0.075, dy=1.12)

gsB = outer[1].subgridspec(1, 5, wspace=1.0)

# Panel B: enrichment
axB = fig3.add_subplot(gsB[0])
labs = list(enr_vals)
vals = [enr_vals[k] for k in labs]
cols = ['#b2182b' if v > 1 else ('#999999' if abs(np.log2(v)) < 0.3 else '#2166ac') for v in vals]
axB.bar(range(len(labs)), np.log2(vals), color=cols, edgecolor='#333', lw=0.4)
axB.axhline(0, color='#333', lw=0.5)
for i, v in enumerate(vals):
    axB.text(i, np.log2(v) + (0.05 if v > 1 else -0.12), f'{v:.2f}×', ha='center', fontsize=5)
axB.set_xticks(range(len(labs)))
axB.set_xticklabels(['PMD', 'CGI', 'Gene\nbody', 'TSS'], fontsize=5.3)
axB.set_ylabel('log$_2$ enrichment\nvs matched null', fontsize=6.5)
axB.set_ylim(-0.9, 1.9)
axB.set_title('DMRs concentrate\nin PMDs', fontsize=6.8, loc='left')
panel_letter(axB, 'B', dx=-0.62, dy=1.10)

# Panel C: baseline-controlled
axC = fig3.add_subplot(gsB[1])
axC.plot(range(len(base)), base['inside'], '-o', color=C_A53, ms=2, lw=1, label='in PMD')
axC.plot(range(len(base)), base['outside'], '-o', color='#888', ms=2, lw=1, label='outside')
axC.set_xticks([])
axC.set_xlabel('WT baseline →', fontsize=6.5)
axC.set_ylabel('A53T gain (Δβ)', fontsize=6.5)
axC.legend(frameon=False, fontsize=5.5, loc='lower left', handlelength=1.2)
axC.set_title('Gain exceeds\nbaseline in PMDs', fontsize=6.8, loc='left')
panel_letter(axC, 'C', dx=-0.62, dy=1.10)

# Panel D: fate gain
axD = fig3.add_subplot(gsB[2])
fg = fate_gain.set_index('fate').reindex(['outside', 'retained', 'eroded'])
axD.bar(range(3), fg['mean_gain'], color=['#888', '#7fbf7b', '#d6604d'], edgecolor='#333', lw=0.4)
for i, v in enumerate(fg['mean_gain']):
    axD.text(i, v + 0.01, f'+{v:.2f}', ha='center', fontsize=5.3)
axD.set_xticks(range(3))
axD.set_xticklabels(['outside', 'retained', 'eroded'], fontsize=5.5, rotation=30, ha='right', rotation_mode='anchor')
axD.set_ylabel('gain at matched\nbaseline (Δβ)', fontsize=6.5)
axD.set_ylim(0, 0.46)
axD.set_title('Eroded PMDs\ngain most', fontsize=6.8, loc='left')
panel_letter(axD, 'D', dx=-0.62, dy=1.10)

# Panel E: coverage
axE = fig3.add_subplot(gsB[3])
dn = covg[covg['stage'] == 'DA neuron'].set_index('genotype')['pct_coverage']
axE.bar([0, 1], [dn['Corrected'], dn['A53T']], color=[C_COR, C_A53], edgecolor='#333', lw=0.4)
for i, v in enumerate([dn['Corrected'], dn['A53T']]):
    axE.text(i, v + 0.4, f'{v:.0f}%', ha='center', fontsize=5.5)
axE.set_xticks([0, 1])
axE.set_xticklabels(['WT', 'A53T'], fontsize=6)
axE.set_ylim(0, 34)
axE.set_ylabel('PMD genome\ncoverage (%)', fontsize=6.5)
axE.set_title('PMD territory\ncontracts (−29%)', fontsize=6.8, loc='left')
panel_letter(axE, 'E', dx=-0.62, dy=1.10)

# Panel F: Hi-C
axF = fig3.add_subplot(gsB[4])
ho = hic.set_index('gene_class').reindex(['non-PMD', 'stable PMD', 'remodeled PMD'])
xh = np.arange(3)
barc = ['#999', '#7fbf7b', '#35978f']
axF.bar(xh, ho['NS_obs_exp'], color=barc, edgecolor='#333', lw=0.4, alpha=0.5, zorder=1)
axF.scatter(xh, ho['NS_obs_exp'], marker='o', s=16, color='#333', zorder=3, label='control')
axF.scatter(xh, ho['PS_obs_exp'], marker='D', s=11, facecolor='white', edgecolor='#333', lw=0.8, zorder=4, label='PD')
for i in range(3):
    axF.text(i, max(ho['NS_obs_exp'].iloc[i], ho['PS_obs_exp'].iloc[i]) + 0.18,
             f"{ho['NS_obs_exp'].iloc[i]:.1f}×", ha='center', fontsize=5.5, fontweight='bold')
axF.set_xticks(xh)
axF.set_xticklabels(['non-PMD', 'stable', 'remodeled'], fontsize=5.5, rotation=30, ha='right', rotation_mode='anchor')
axF.set_ylabel('intra-domain contact\n(obs/exp)', fontsize=6.5)
axF.set_ylim(0, 10.5)
axF.legend(frameon=False, fontsize=5.3, loc='upper left', bbox_to_anchor=(-0.08, 1.03), handletextpad=0.2, ncol=2, columnspacing=0.5)
axF.set_title('Remodeled PMDs\nself-interacting', fontsize=6.8, loc='left')
panel_letter(axF, 'F', dx=-0.62, dy=1.10)


# ---- Panels G, H: browser views (per-library methylation in 5-kb bins) ----
from matplotlib.patches import Rectangle, Patch
_bt = pd.read_csv(DATA / "fig3GH_tracks_5kb.csv")
TR = {(lib, gene): (g_["meth_reads"].to_numpy(), g_["total_reads"].to_numpy()) for (lib, gene), g_ in _bt.groupby(["library", "gene"])}
rg = pd.read_csv(DATA / "refseq_curated_browser_regions.tsv", sep="\t")
dmrs = pd.read_csv(DATA / "dmrs_browser_regions.bed", sep="\t", header=None, names=["chr", "s", "e", "dir", "d"])
bregions = [("chr16", 9350000, 10600000, "GRIN2A"), ("chr9", 126250000, 127050000, "LMX1B")]
libs = [("Corrected_Vehicle_rep1", "Corrected rep 1", "#2166ac"), ("Corrected_Vehicle_rep2", "Corrected rep 2", "#67a9cf"), ("A53T_Vehicle_rep1", "A53T rep 1", "#b2182b"), ("A53T_Vehicle_rep2", "A53T rep 2", "#ef8a62")]
fate_col = {"retained": "#BDBDBD", "eroded": "#F4C7C3"}
gsG = outer[2].subgridspec(4, 2, height_ratios=[0.55, 0.28, 0.28, 1.7], hspace=0.22, wspace=0.08)
for j, (c, lo, hi, gene) in enumerate(bregions):
    a_gene, a_pmd, a_dmr, a_m = [fig3.add_subplot(gsG[i, j]) for i in range(4)]
    tx = rg[(rg.chr == c) & (rg.e > lo) & (rg.s < hi)].sort_values("e").drop_duplicates("gene")
    for r in tx.itertuples():
        y = 0.5 if r.gene == gene else 0.15
        a_gene.plot([max(r.s, lo), min(r.e, hi)], [y, y], color="black", lw=0.7)
        for es, ee in zip(map(int, r.exs.strip(",").split(",")), map(int, r.exe.strip(",").split(","))):
            a_gene.add_patch(Rectangle((es, y - 0.12), max(ee - es, (hi - lo) / 700), 0.24, color="black", lw=0))
        if r.gene == gene:
            a_gene.text((max(r.s, lo) + min(r.e, hi)) / 2, 0.8, gene, ha="center", va="bottom", fontsize=7, style="italic")
    for r in pmd[(pmd.chr == c) & (pmd.end > lo) & (pmd.start < hi)].itertuples():
        a_pmd.add_patch(Rectangle((max(r.start, lo), 0.15), min(r.end, hi) - max(r.start, lo), 0.7, color=fate_col.get(r.fate, "#BDBDBD"), lw=0))
    for r in dmrs[(dmrs.chr == c) & (dmrs.e > lo) & (dmrs.s < hi)].itertuples():
        a_dmr.add_patch(Rectangle((r.s, 0.15), max(r.e - r.s, (hi - lo) / 900), 0.7, color="#B2182B" if r.dir == "hyper" else "#2166AC", lw=0))
    xb = lo + (np.arange((hi - lo) // 5000) + 0.5) * 5000
    for k, lab, col_ in libs:
        m, t = TR[(k, gene)]
        a_m.plot(xb, np.where(t >= 30, m / np.maximum(t, 1), np.nan), color=col_, lw=0.8)
    a_m.set_ylim(0, 1); a_m.set_yticks([0, 0.5, 1]); tk = np.linspace(lo, hi, 6); a_m.set_xticks(tk)
    a_m.set_xticklabels([f"{t_ / 1e6:.2f}" for t_ in tk], fontsize=6); a_m.get_xticklabels()[0].set_ha("left"); a_m.get_xticklabels()[-1].set_ha("right"); a_m.set_xlabel(f"{c} (Mb)", fontsize=6.5); a_m.tick_params(labelsize=6)
    for a_ in (a_gene, a_pmd, a_dmr):
        a_.set_xlim(lo, hi); a_.set_xticks([]); a_.set_yticks([]); a_.set_ylim(0, 1.15 if a_ is a_gene else 1)
        for sp_ in a_.spines.values(): sp_.set_visible(False)
    a_m.set_xlim(lo, hi)
    if j == 0:
        for a_, lab in zip((a_gene, a_pmd, a_dmr), ("Genes", "PMDs", "DMRs")):
            a_.text(-0.012, 0.5, lab, transform=a_.transAxes, ha="right", va="center", fontsize=6.5)
        a_m.set_ylabel("WGBS\nmeth.", fontsize=6.5)
    else:
        a_m.set_yticklabels([])
    panel_letter(a_gene, "GH"[j], dx=-0.15 if j == 0 else -0.04, dy=0.75)
hh = [Line2D([], [], color=c_, lw=1.3) for _, _, c_ in libs] + [Patch(color="#BDBDBD"), Patch(color="#F4C7C3"), Patch(color="#B2182B"), Patch(color="#2166AC")]
ll = [x_[1] for x_ in libs] + ["PMD retained in A53T", "PMD eroded in A53T", "Hyper DMR", "Hypo DMR"]
bb = outer[2].get_position(fig3)
fig3.legend(hh, ll, frameon=False, fontsize=5.6, ncol=8, loc="lower center", bbox_to_anchor=(0.53, bb.y1 + 0.028), columnspacing=1.0, handlelength=1.3)

(OUT / "intermediate").mkdir(exist_ok=True)
fig3.savefig(OUT / "intermediate" / "Figure3_A-F.pdf", bbox_inches='tight')   # panels G and H drawn here are replaced by build_Figure3.py
print("built Figure 3 (panels A-H)")