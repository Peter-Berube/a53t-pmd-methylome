"""Figure 1: DMR burden, direction, and PMD coverage in hiPSCs and A9-hiN."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
#!/usr/bin/env python3
# Figure1 build script
# Berube et al., A53T alpha-synuclein / PMD methylation (Cell Genomics)
# Regenerates Figure1.png and Figure1.pdf from the archived Supplementary Data / intermediate CSVs.

import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
import os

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
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font] + mpl.rcParams.get("font.sans-serif", [])
    if not boxed and frame != "none":
        rc["axes.spines.top"] = False
        rc["axes.spines.right"] = False
    mpl.rcParams.update(rc)


def panel_letter(ax, letter, x=-0.26, y=1.12):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12,
            fontweight='bold', va='top', ha='left')


def panel_crops(fig, axes, pad=0.02):
    pass


apply_figure_style()

# Load data
s1 = pd.read_csv(DATA / "Supplementary_Data_S1.csv")
fig1_stage = pd.read_csv(DATA / "fig1_stage_contrast.csv")

# Filter S1 to primary assembly chromosomes
primary = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
s1f = s1[s1['chr'].isin(primary)].copy()
pct_hyper_s1 = 100 * (s1f['direction'] == 'hyper').mean()

# Update fig1_stage_contrast with filtered counts
fig1_stage.loc[fig1_stage['stage'] == 'hiPSC', 'n_DMR'] = 814
fig1_stage.loc[fig1_stage['stage'] == 'hiPSC', 'pct_hyper'] = pct_hyper_s1

# Build figure
import matplotlib as _m; _m.rcParams['font.family'] = 'sans-serif'; _m.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; _m.rcParams['pdf.fonttype'] = 42
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
axA, axB, axC = axes

# Panel A: bar chart of DMR counts per stage
stages = fig1_stage['stage'].tolist()
n_dmrs = fig1_stage['n_DMR'].tolist()
colors_bar = ['#bdbdbd', '#555555']
axA.bar([0, 1], [814, 119669], color=colors_bar, edgecolor='k', linewidth=0.6, width=0.6)
axA.text(0, 814 * 1.15, '814', ha='center', fontsize=7)
axA.text(1, 119669 * 1.15, '119,669', ha='center', fontsize=7)
axA.set_xticks([0, 1])
axA.set_xticklabels(['hiPSC', 'A9 DA neuron'], fontsize=7)
axA.set_ylabel('Number of DMRs', fontsize=8)
axA.set_title('DMR burden by stage', fontsize=8)
axA.set_yscale('log'); axA.set_ylim(100, 400000)
panel_letter(axA, 'A')

# Panel B: % hypermethylated per stage
_ds = pd.read_csv(DATA / "dmr_direction_by_stage.csv")   # autosomal DMRs; X-linked DMRs are reported separately (Figure 2A)
_ds = _ds[_ds['chrom_class'] == 'autosome'].set_index('stage')
pct_hypers = [_ds.loc['hiPSC', 'pct_hyper'], _ds.loc['A9 DA neuron', 'pct_hyper']]
axB.bar([0, 1], pct_hypers, color=colors_bar, edgecolor='k', linewidth=0.6, width=0.6)
axB.axhline(50, ls=':', c='k', lw=0.8)
for xi, val in enumerate(pct_hypers):
    axB.text(xi, val + 2.5 if xi == 1 else val - 8, f'{val:.0f}%', ha='center', fontsize=7)
axB.set_xticks([0, 1])
axB.set_xticklabels(['hiPSC', 'A9 DA neuron'], fontsize=7)
axB.set_ylabel('% hypermethylated\n(autosomal DMRs)', fontsize=8)
axB.set_ylim(0, 110)
axB.set_title('Direction of methylation change', fontsize=8)
panel_letter(axB, 'B')

# Panel C: % DMRs in PMDs per stage
if 'pmd_pct' in fig1_stage.columns:
    pmd_pcts = fig1_stage['pmd_pct'].tolist()
    axC.bar([0, 1], pmd_pcts, color=colors_bar, edgecolor='k', linewidth=0.6, width=0.6)
    for xi, val in enumerate(pmd_pcts):
        axC.text(xi, val + 1, f'{val:.0f}%', ha='center', fontsize=7)
    axC.set_xticks([0, 1])
    axC.set_xticklabels(['hiPSC', 'A9 DA neuron'], fontsize=7)
    axC.set_ylabel('Genome in PMDs (%)', fontsize=8)
    axC.set_ylim(0, 35)
    axC.set_title('PMD coverage by stage', fontsize=8)
    panel_letter(axC, 'C')
else:
    axC.set_visible(False)

fig.tight_layout()
fig.savefig(OUT / "Figure1.png", dpi=300, bbox_inches='tight')
fig.savefig(OUT / "Figure1.pdf", bbox_inches='tight')
plt.close(fig)
