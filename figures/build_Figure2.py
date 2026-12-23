"""Figure 2: neuronal DMRs, PMD context, and transcription-factor motifs."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "figures" / "output"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "figures"))
#!/usr/bin/env python3
# Figure2 build script
# Berube et al., A53T alpha-synuclein / PMD methylation (Cell Genomics)
# Regenerates Figure2.png and Figure2.pdf from the archived Supplementary Data / intermediate CSVs.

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
    }
    if font:
        rc["font.sans-serif"] = [font] + mpl.rcParams.get("font.sans-serif", [])
    mpl.rcParams.update(rc)


def set_frame(ax, frame=None):
    if frame is None:
        top = mpl.rcParams.get("axes.spines.top", False)
        right = mpl.rcParams.get("axes.spines.right", False)
    else:
        top = right = (frame == "boxed")
    ax.spines["top"].set_visible(top)
    ax.spines["right"].set_visible(right)


def panel_letter(ax, letter, dx=-0.2, dy=1.2, fontsize=9):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=fontsize,
            fontweight="bold", va="top", ha="left")


import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

apply_figure_style(sizes=(8, 7, 6))

MM = 1 / 25.4
FW = 180 * MM
FH = 118 * MM
import matplotlib as _m; _m.rcParams['font.family'] = 'sans-serif'; _m.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; _m.rcParams['pdf.fonttype'] = 42
fig2 = plt.figure(figsize=(FW, FH))
gs = fig2.add_gridspec(2, 6, hspace=0.7, wspace=1.3, left=0.075, right=0.975, top=0.92, bottom=0.15)
C_HYPER = '#b2182b'
C_HYPO = '#2166ac'
C_A53T = '#b2182b'
C_CORR = '#2166ac'

cov = pd.read_csv(DATA / "pmd_ipsc_vs_neuron_coverage.csv")
neur = cov[cov['stage'] == 'DA neuron']
mC = neur[neur['genotype'] == 'Corrected']['pct_coverage'].mean()
mA = neur[neur['genotype'] == 'A53T']['pct_coverage'].mean()
rel = 100 * (mC - mA) / mC

axA = fig2.add_subplot(gs[0, 0:2])
_ds = pd.read_csv(DATA / "dmr_direction_by_stage.csv")
_ds = _ds[_ds['stage'] == 'A9 DA neuron'].set_index('chrom_class')
_w = 0.38
for _i, _c in enumerate(['autosome', 'chrX']):
    axA.bar(_i - _w / 2, _ds.loc[_c, 'hyper'], width=_w, color=C_HYPER, zorder=3, label='hyper' if _i == 0 else None)
    axA.bar(_i + _w / 2, _ds.loc[_c, 'hypo'], width=_w, color=C_HYPO, zorder=3, label='hypo' if _i == 0 else None)
    axA.text(_i - _w / 2, _ds.loc[_c, 'hyper'] + 2000, f"{_ds.loc[_c, 'pct_hyper']:.0f}%", ha='center', fontsize=6.5, color=C_HYPER, weight='bold')
    axA.text(_i + _w / 2, _ds.loc[_c, 'hypo'] + 2000, f"{100 - _ds.loc[_c, 'pct_hyper']:.0f}%", ha='center', fontsize=6.5, color=C_HYPO, weight='bold')
axA.set_xticks([0, 1])
axA.set_xticklabels(['Autosomes', 'chrX'])
axA.set_ylabel('DMRs (n)')
axA.set_ylim(0, 98000)
axA.legend(frameon=False, fontsize=6, loc='upper right', handlelength=1.0)
axA.set_title('Autosomal DMRs gain\nmethylation in A53T', fontsize=8, loc='left')
axA.ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
set_frame(axA)
panel_letter(axA, 'A')

axB = fig2.add_subplot(gs[0, 2:4])
_dm = pd.read_csv(DATA / "original_pair_DMRs_hg38.bed.gz", sep="\t", header=None, names=["chr", "start", "end", "direction", "delta"])
es = _dm.loc[_dm["chr"].isin([f"chr{i}" for i in range(1, 23)]), "delta"].to_numpy()   # autosomal DMRs
axB.hist(es, bins=60, color='#999', zorder=3)
axB.axvline(0, ls='--', lw=0.9, color='#333')
axB.axvline(es.mean(), lw=1.0, color=C_HYPER)
axB.text(-0.9, axB.get_ylim()[1] * 0.85, f'mean\n+{es.mean():.2f}', fontsize=6, color=C_HYPER, ha='left')
axB.set_xlabel('Δβ (A53T − WT),\nautosomal DMRs')
axB.set_ylabel('DMRs (n)')
axB.set_title('Shift toward\nhypermethylation', fontsize=8, loc='left')
set_frame(axB)
panel_letter(axB, 'B')

axC = fig2.add_subplot(gs[0, 4:6])
axC.bar([0, 1], [mC, mA], color=[C_CORR, C_A53T], zorder=3)
for i, gt in enumerate(['Corrected', 'A53T']):
    pts = neur[neur['genotype'] == gt]['pct_coverage']
    axC.scatter([i] * len(pts), pts, s=10, color='#333', zorder=4, alpha=0.7)
axC.set_xticks([0, 1])
axC.set_xticklabels(['WT', 'A53T'])
axC.set_ylabel('Genome in PMDs (%)')
axC.set_ylim(0, 35)
axC.text(0.5, 31, f'−{rel:.0f}%', ha='center', fontsize=6.5, color=C_A53T, weight='bold')
axC.set_title('PMD contraction in\nA53T neurons', fontsize=8, loc='left')
set_frame(axC)
panel_letter(axC, 'C')

axD = fig2.add_subplot(gs[1, 0:2])
pmdltr = pd.read_csv(DATA / "fig2D_hyper_inside_outside_pmd.csv")   # autosomal DMRs vs the PMDs of the corrected neurons
inp = pmdltr[pmdltr['stratum'] == 'in PMD'].iloc[0]
outp = pmdltr[pmdltr['stratum'] == 'outside PMD'].iloc[0]
axD.bar([0, 1], [outp['pct_hyper'], inp['pct_hyper']], color=['#bbb', C_HYPER], zorder=3)
axD.set_xticks([0, 1])
axD.set_xticklabels(['outside\nPMDs', 'inside\nPMDs'])
axD.set_ylabel('Hypermethylated,\nautosomal DMRs (%)')
axD.set_ylim(0, 108)
axD.text(1, inp['pct_hyper'] + 2, f"{inp['pct_hyper']:.1f}%", ha='center', fontsize=6.2, color=C_HYPER, weight='bold')
axD.text(0, outp['pct_hyper'] - 4, f"{outp['pct_hyper']:.1f}%", ha='center', va='top', fontsize=6.2, color='#666')
axD.set_title('Hypermethylation is\nconcentrated in PMDs', fontsize=8, loc='left')
set_frame(axD)
panel_letter(axD, 'D')

axE = fig2.add_subplot(gs[1, 2:6])
_m = pd.read_csv(DATA / "fig2E_motif_by_chromosome_class.csv")
_labs = ['MEF2c', 'MEF2a', 'THRα', 'LXRE']
_sets = [('hypo_chrX_Xbg', 'X-linked hypomethylated DMRs', C_HYPO), ('hypo_autosomal', 'Autosomal hypomethylated DMRs', '#92c5de')]
_h = 0.38
for _j, (_set, _lab, _col) in enumerate(_sets):
    _d = _m[_m['DMR_set'] == _set].set_index('label').loc[_labs]
    _y = np.arange(len(_labs)) + (0.5 - _j) * _h
    axE.barh(_y, _d['fold'] - 1.0, left=1.0, height=_h, color=_col, zorder=3, label=f"{_lab} (n = {int(_d['n_DMRs'].iloc[0]):,})")
    for _yy, _f, _q in zip(_y, _d['fold'], _d['q']):
        axE.text(max(_f, 1.0) + 0.012, _yy, ("q = {} × 10$^{{−{}}}$".format(*f"{_q:.0e}".split('e-')).replace('{−0', '{−') if _q < 0.05 else 'n.s.'), va='center', fontsize=5.5, color='#444')
axE.axvline(1.0, ls='--', lw=0.8, color='#666')
axE.set_yticks(np.arange(len(_labs)))
axE.set_yticklabels(_labs)
axE.set_xlabel('Motif enrichment over GC-matched background (fold)')
axE.set_xlim(0.5, 1.62)
axE.set_title('MEF2 and nuclear-receptor motifs are enriched\nin X-linked, not autosomal, hypomethylated DMRs', fontsize=8, loc='left')
axE.legend(frameon=False, fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=2, handlelength=1.0, columnspacing=1.5)
set_frame(axE)
panel_letter(axE, 'E', dx=-0.09)

fig2.savefig(OUT / "Figure2.png", dpi=300, bbox_inches='tight')
fig2.savefig(OUT / "Figure2.pdf", bbox_inches='tight')