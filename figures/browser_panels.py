"""Shared drawing code for the genome-browser panels (Figure 3G, 3H and Figure S6).
Inputs in fig3_build/ per locus: per-CpG counts for the four vehicle libraries (chr, pos, N, X; GRCh38; GSE319831),
RefSeq Select transcripts (UCSC ncbiRefSeqSelect, hg38), PMDs called in corrected neurons (with fate in A53T), and DMRs."""
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import os
IN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "browser"); BIN, MINREADS = 1000, 20
C_CORR, C_A53T, C_PMD = "#2166AC", "#B2182B", {"retained": "#BDBDBD", "eroded": "#F4C7C3"}
C_LOWCOV = "#E3E3E3"
LIBS = [("Corrected_Vehicle_rep1", "Corrected\nrep 1", C_CORR), ("Corrected_Vehicle_rep2", "Corrected\nrep 2", C_CORR), ("A53T_Vehicle_rep1", "A53T\nrep 1", C_A53T), ("A53T_Vehicle_rep2", "A53T\nrep 2", C_A53T)]
LOCI = {"GRIN2A": ("chr16", 9_350_000, 10_600_000, ["GRIN2A"]), "LMX1B": ("chr9", 126_250_000, 127_050_000, ["LMX1B"]),
        "ITGA8": ("chr10", 15_150_000, 16_250_000, ["FAM171A1", "ITGA8", "MINDY3"]), "LRRK2": ("chr12", 40_050_000, 41_150_000, ["SLC2A13", "LRRK2", "MUC19", "CNTN1"]),
        "DRD2": ("chr11", 113_000_000, 114_000_000, ["NCAM1", "TTC12", "DRD2", "USP28", "HTR3A"])}
def style():
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 6.5, "axes.linewidth": 0.5,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5})
def browser(fig, cells, name, left_labels=True, tick_step=None):
    """Draw one locus into seven stacked gridspec cells (genes, PMDs, DMRs, four libraries). Returns (gene axis, library axes, summary rows)."""
    c, LO, HI, label = LOCI[name]
    genes = pd.read_csv(f"{IN}/refseq_select_{name}.tsv", sep="\t"); pmd = pd.read_csv(f"{IN}/pmd_{name}.tsv", sep="\t"); dmr = pd.read_csv(f"{IN}/dmr_{name}.tsv", sep="\t")
    a_gene, a_pmd, a_dmr = [fig.add_subplot(cells[i]) for i in range(3)]
    for g in genes.itertuples():
        s, e, y = max(g.txStart, LO), min(g.txEnd, HI), 0.32
        a_gene.plot([s, e], [y, y], color="black", lw=0.5, solid_capstyle="butt")
        for es, ee in zip(map(int, g.exonStarts.split(",")), map(int, g.exonEnds.split(","))):
            if ee >= LO and es <= HI: a_gene.add_patch(Rectangle((es, y - 0.17), max(ee - es, (HI - LO) / 900), 0.34, color="black", lw=0))
        xs = np.linspace(s, e, max(1, int((e - s) / ((HI - LO) / 28))) + 2)[1:-1]
        a_gene.plot(xs, [y] * len(xs), ls="none", marker=">" if g.strand == "+" else "<", ms=1.8, color="black", mew=0)
        if g.gene in label: a_gene.text((s + e) / 2, 0.62, g.gene, ha="center", va="bottom", fontsize=7, style="italic")
    a_gene.set_ylim(0, 1.2)
    for r in pmd.itertuples(): a_pmd.add_patch(Rectangle((max(r.start, LO), 0.15), min(r.end, HI) - max(r.start, LO), 0.7, color=C_PMD[r.fate], lw=0))
    for r in dmr.itertuples(): a_dmr.add_patch(Rectangle((r.s, 0.15), max(r.e - r.s, (HI - LO) / 1100), 0.7, color=C_A53T if r.dir == "hyper" else C_CORR, lw=0))
    for a, lab in zip((a_gene, a_pmd, a_dmr), ("Genes", "PMDs", "DMRs")):
        a.set_xlim(LO, HI); a.set_xticks([]); a.set_yticks([]); [sp.set_visible(False) for sp in a.spines.values()]
        if left_labels: a.text(-0.012, 0.27 if a is a_gene else 0.5, lab, transform=a.transAxes, ha="right", va="center")
    a_pmd.set_ylim(0, 1); a_dmr.set_ylim(0, 1)
    edges = np.arange(LO, HI + 1, BIN); xc = (edges[:-1] + edges[1:]) / 2; axes = []; rows = []
    gene = genes[genes.gene == name].iloc[0]
    for i, (k, lab, col) in enumerate(LIBS):
        d = pd.read_csv(f"{IN}/percpg_{name}_{k}.tsv.gz", sep="\t"); ax = fig.add_subplot(cells[3 + i]); axes.append(ax)
        b = ((d.pos.values - LO) // BIN).astype(int); N = np.bincount(b, weights=d.N.values, minlength=len(xc)); X = np.bincount(b, weights=d.X.values, minlength=len(xc))
        ax.bar(xc[N < MINREADS], 1, width=BIN, color=C_LOWCOV, lw=0, rasterized=True)       # bins without enough reads: gray, not zero
        ax.bar(xc, np.where(N >= MINREADS, X / np.maximum(N, 1), 0), width=BIN, color=col, lw=0, rasterized=True)
        ax.set_xlim(LO, HI); ax.set_ylim(0, 1); ax.set_yticks([0, 1]); ax.tick_params(axis="y", labelsize=6, pad=1.5); [ax.spines[s].set_visible(False) for s in ("top", "right")]
        tl = ax.get_yticklabels(); tl[0].set_va("bottom"); tl[1].set_va("top")
        if left_labels: ax.text(-0.034 if tick_step is None else -0.07, 0.5, lab, transform=ax.transAxes, ha="right", va="center", color=col, linespacing=1.0)
        else: ax.set_yticklabels([])
        if i < 3: ax.set_xticks([]); ax.spines["bottom"].set_linewidth(0.3)
        else:
            step = tick_step or 2e5; tk = np.arange(np.ceil(LO / step) * step, HI + 1, step); ax.set_xticks(tk); ax.set_xticklabels([f"{t/1e6:.2f}" if step < 2e5 else f"{t/1e6:.1f}" for t in tk], fontsize=6); ax.set_xlabel(f"{c} (Mb)", labelpad=2)
        gb = d[(d.pos >= gene.txStart) & (d.pos < gene.txEnd)]
        inp = pd.concat([d[(d.pos >= r.start) & (d.pos < r.end)] for r in pmd.itertuples() if r.start < gene.txEnd and r.end > gene.txStart])
        rows.append(dict(locus=name, window=f"{c}:{LO}-{HI}", library=k, bins_shown=int((N >= MINREADS).sum()), bins_total=len(xc), bins_low_coverage=int((N < MINREADS).sum()), bins_covered_below_0p05=int(((N >= MINREADS) & (X / np.maximum(N, 1) < 0.05)).sum()), meth_gene_body=gb.X.sum() / gb.N.sum(), meth_in_PMDs_overlapping_gene=inp.X.sum() / inp.N.sum()))
    return a_gene, axes, rows
def legend(fig, anchor, ncol=5):
    fig.legend([Patch(color=C_PMD["retained"], lw=0), Patch(color=C_PMD["eroded"], lw=0), Patch(color=C_A53T, lw=0), Patch(color=C_CORR, lw=0), Patch(color=C_LOWCOV, lw=0)],
               ["PMD retained in A53T", "PMD eroded in A53T", "Hyper DMR", "Hypo DMR", "< 20 reads"], frameon=False, fontsize=6, ncol=ncol, loc="upper right", bbox_to_anchor=anchor,
               columnspacing=1.2, handlelength=1.2, handletextpad=0.4, borderpad=0)
