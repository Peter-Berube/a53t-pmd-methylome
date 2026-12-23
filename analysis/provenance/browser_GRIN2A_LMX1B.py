#!/usr/bin/env python
"""Produces browser_GRIN2A_LMX1B.png.

Inputs are looked up by file name in $A53T_RAW (default: <repo>/raw), then in
<repo>/analysis/output, then in <repo>/data and its subfolders. Outputs go to $A53T_OUT
(default: <repo>/analysis/output). See data/README.md for where each input comes from.
"""
import os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = Path(os.environ.get("A53T_RAW", ROOT / "raw"))
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output"))
OUT.mkdir(parents=True, exist_ok=True)


def raw_input(name):
    for d in (RAW, OUT, ROOT / "data", ROOT / "data" / "intermediate", ROOT / "data" / "supplement"):
        if (d / name).exists():
            return str(d / name)
    sys.exit("missing input: %s (see data/README.md; looked in %s, %s and %s)" % (name, RAW, OUT, ROOT / "data"))


os.chdir(OUT)

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D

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


apply_figure_style(sizes=(9, 8, 7))

# Load data
PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))
dmr_raw = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))

CH = [f"chr{i}" for i in range(1, 23)]

# Prepare DMR table with chr/start/end columns
dmr = dmr_raw.copy()
dmr["s"] = dmr["start"].astype(int) - 1
dmr["e"] = dmr["end"].astype(int)
dmr = dmr[dmr.chr.isin(CH)].reset_index(drop=True)

# Load RefSeq
rg = pd.read_csv(raw_input("ncbiRefSeqCurated.txt.gz"), sep="\t", header=None,
                 usecols=[1, 2, 3, 4, 5, 8, 9, 10, 12],
                 names=["tx", "chr", "strand", "s", "e", "nex", "exs", "exe", "gene"])
rg = rg[rg.chr.isin(CH)]

# Helper: assign intervals
def in_iv(chrs, pos, df, c0, s0, e0, pad=0):
    out = np.zeros(len(pos), bool)
    for c in np.unique(chrs):
        g = df[df[c0] == c].sort_values(s0)
        if g.empty:
            continue
        s = g[s0].to_numpy() - pad
        e = g[e0].to_numpy() + pad
        e = np.maximum.accumulate(e)
        ii = np.where(chrs == c)[0]
        k = np.searchsorted(s, pos[ii], side="right") - 1
        out[ii] = (k >= 0) & (pos[ii] < e[np.clip(k, 0, None)])
    return out

BINW = 1000

def bin_sums(chrs, pos0, m, t):
    out = {}
    for c in CH:
        sel = chrs == c
        if not sel.any():
            continue
        b = pos0[sel] // BINW
        n = int(b.max()) + 1
        out[c] = (np.bincount(b, weights=m[sel], minlength=n),
                  np.bincount(b, weights=t[sel], minlength=n))
    return out

# Load WGBS per-library data
lib_files = {
    "Corrected_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz"),
    "Corrected_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz"),
    "A53T_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz"),
    "A53T_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz"),
}

BS = {}
for nm, path in lib_files.items():
    D = pd.read_csv(path, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int32, "X": np.int32})
    BS[nm] = bin_sums(D.chr.to_numpy(), D.pos.to_numpy() - 1,
                      D.X.to_numpy().astype(float), D.N.to_numpy().astype(float))
    del D

# Build BB (bin-level DataFrame)
rows = []
for c in CH:
    L = min(len(BS[k][c][0]) for k in BS)
    df = pd.DataFrame({"chr": c, "bin": np.arange(L)})
    for k in BS:
        df[k + "_m"] = BS[k][c][0][:L]
        df[k + "_t"] = BS[k][c][1][:L]
    rows.append(df)
BB = pd.concat(rows, ignore_index=True)

libs = [
    ("Corrected_Vehicle_rep1", "Corrected rep1", "#4C72B0"),
    ("Corrected_Vehicle_rep2", "Corrected rep2", "#7FA3D1"),
    ("A53T_Vehicle_rep1", "A53T rep1", "#C44E52"),
    ("A53T_Vehicle_rep2", "A53T rep2", "#E08A8C"),
]

fate_col = {"retained": "#9E9E9E", "eroded": "#555555"}


def track_vals(c, lo, hi, k, w=5):
    sub = BB[(BB.chr == c) & (BB.bin >= lo // BINW) & (BB.bin < hi // BINW)]
    g_ = sub.groupby(sub.bin // w)[[k + "_m", k + "_t"]].sum()
    x = (g_.index.to_numpy() * w + w / 2) * BINW
    v = np.where(g_[k + "_t"] >= 30, g_[k + "_m"] / np.maximum(g_[k + "_t"], 1), np.nan)
    return x, v


def browser(axs_col, c, lo, hi, gene):
    a_gene, a_pmd, a_dmr, a_m, a_d = axs_col
    tx = rg[(rg.chr == c) & (rg.e > lo) & (rg.s < hi)]
    shown = tx.sort_values("e").drop_duplicates("gene")
    for j, r in enumerate(shown.itertuples()):
        y = 0.5 if r.gene == gene else 0.15
        a_gene.plot([max(r.s, lo), min(r.e, hi)], [y, y], color="black", lw=0.7)
        for es, ee in zip(map(int, r.exs.strip(",").split(",")),
                          map(int, r.exe.strip(",").split(","))):
            a_gene.add_patch(Rectangle((es, y - 0.12), max(ee - es, (hi - lo) / 600), 0.24, color="black"))
        if r.gene == gene:
            a_gene.text((max(r.s, lo) + min(r.e, hi)) / 2, 0.82,
                        f"{gene} ({r.strand})", ha="center", fontsize=7, style="italic")
    a_gene.set_ylim(0, 1.05)
    for r in PMDd[(PMDd.chr == c) & (PMDd.end > lo) & (PMDd.start < hi)].itertuples():
        a_pmd.add_patch(Rectangle((r.start, 0.2), r.end - r.start, 0.6,
                                   color=fate_col.get(r.fate, "#777777")))
    a_pmd.set_ylim(0, 1)
    for r in dmr[(dmr.chr == c) & (dmr.e > lo) & (dmr.s < hi)].itertuples():
        a_dmr.add_patch(Rectangle((r.s, 0.2), max(r.e - r.s, (hi - lo) / 900), 0.6,
                                   color="#C44E52" if r.direction == "hyper" else "#4C72B0"))
    a_dmr.set_ylim(0, 1)
    vals = {}
    for k, lab, col_ in libs:
        x, v = track_vals(c, lo, hi, k)
        vals[k] = v
        a_m.plot(x, v, color=col_, lw=0.8, label=lab)
    a_m.set_ylim(0, 1)
    a_m.set_yticks([0, 0.5, 1])
    dlt = ((vals["A53T_Vehicle_rep1"] + vals["A53T_Vehicle_rep2"]) / 2 -
           (vals["Corrected_Vehicle_rep1"] + vals["Corrected_Vehicle_rep2"]) / 2)
    a_d.fill_between(x, 0, dlt, where=dlt > 0, color="#C44E52", lw=0)
    a_d.fill_between(x, 0, dlt, where=dlt < 0, color="#4C72B0", lw=0)
    a_d.axhline(0, color="black", lw=0.4)
    a_d.set_ylim(-0.3, 0.7)
    a_d.set_yticks([0, 0.5])
    for a in axs_col:
        a.set_xlim(lo, hi)
        for sp in ["top", "right"]:
            a.spines[sp].set_visible(False)
    for a in [a_gene, a_pmd, a_dmr]:
        a.set_yticks([])
        a.spines["left"].set_visible(False)
        a.spines["bottom"].set_visible(False)
        a.set_xticks([])
    for a in [a_m]:
        a.set_xticks([])
        a.spines["bottom"].set_visible(False)
    tk = np.linspace(lo, hi, 5)
    a_d.set_xticks(tk)
    a_d.set_xticklabels([f"{t/1e6:.2f}" for t in tk])
    a_d.set_xlabel(f"{c} position (Mb, hg38)")


regions = [("chr16", 9_350_000, 10_600_000, "GRIN2A"),
           ("chr9", 126_250_000, 127_050_000, "LMX1B")]

fig = plt.figure(figsize=(7.2, 4.4))
gs_layout = fig.add_gridspec(5, 2, height_ratios=[0.6, 0.3, 0.3, 1.6, 0.9],
                              hspace=0.25, wspace=0.12,
                              left=0.17, right=0.98, top=0.86, bottom=0.1)
for j, (c, lo, hi, gene) in enumerate(regions):
    col_axes = [fig.add_subplot(gs_layout[i, j]) for i in range(5)]
    browser(col_axes, c, lo, hi, gene)
    if j == 0:
        for a, lab in zip(col_axes, ["Genes", "Control PMDs", "DMRs",
                                      "CpG methylation\n(5-kb bins)", "A53T − corrected"]):
            a.text(-0.12, 0.5, lab, transform=a.transAxes, ha="right", va="center", fontsize=6.5)
    else:
        col_axes[3].set_yticklabels([])
        col_axes[4].set_yticklabels([])
    col_axes[0].text(-0.02 if j else -0.45, 1.15, "ab"[j],
                     transform=col_axes[0].transAxes, fontweight="bold", fontsize=9)

h = ([Line2D([], [], color=c_, lw=1.2) for _, _, c_ in libs] +
     [Patch(color="#9E9E9E"), Patch(color="#555555"), Patch(color="#C44E52"), Patch(color="#4C72B0")])
l = ([lab for _, lab, _ in libs] +
     ["PMD retained in A53T", "PMD eroded in A53T", "Hyper DMR", "Hypo DMR"])
fig.legend(h, l, frameon=False, fontsize=6, ncol=4, loc="upper center",
           bbox_to_anchor=(0.57, 1.0), columnspacing=1.0, handlelength=1.4)

for a in fig.axes:
    for t in a.texts:
        if t.get_text() == "a":
            t.set_position((-0.33, 1.15))

fig.savefig("browser_GRIN2A_LMX1B.png", dpi=300)