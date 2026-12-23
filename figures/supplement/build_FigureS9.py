#!/usr/bin/env python3
"""Figure S9: methylation change at DMRs against expression change of the same gene (arrays, GSE46798).
Inputs : data/supplement/Supplementary_Data_S2.csv   (DMRs, A53T vs corrected neurons)
         data/supplement/Supplementary_Data_S7.csv   (gene classes; genes and PMD membership)
         data/supplement/Supplementary_Data_S5.csv   (array differential expression, A53T vs corrected)
         raw/refGene.txt.gz                          (UCSC refGene, GRCh38; transcription start sites)
Panels : A, DMRs overlapping the gene body; B and C, DMRs within 1 kb of a transcription start site of the gene,
         for genes inside and outside PMDs. Only genes of the gene-class table (S7) are used.
Output : figures/output/supplement/FigureS9.{png,pdf}, data/supplement/FigureS9_values.csv
"""
import os, sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "figures")); from figstyle import apply_figure_style, panel_letter, set_frame
S2 = os.environ.get("S9_DMRS", f"{ROOT}/data/supplement/Supplementary_Data_S2.csv")
S7 = os.environ.get("S9_GENES", f"{ROOT}/data/supplement/Supplementary_Data_S7.csv")
S5 = os.environ.get("S9_EXPR", f"{ROOT}/data/supplement/Supplementary_Data_S5.csv")
RG = os.environ.get("S9_REFGENE", f"{ROOT}/raw/refGene.txt.gz")
OUT = os.environ.get("S9_OUT", f"{ROOT}/figures/output/supplement"); os.makedirs(OUT, exist_ok=True)

def gene_dm(d, win):
    """Mean methylation difference of the DMRs overlapping the windows of each gene (win: gene, chr, start, end)."""
    out = {}
    for c, g in win.groupby("chr"):
        dd = d[d.chr == c].sort_values("start"); s_, e_, v = dd.start.values, dd.end.values, dd.methylation_difference.values
        if not len(dd): continue
        i0 = np.searchsorted(e_, g.start.values, side="left"); i1 = np.searchsorted(s_, g.end.values, side="right")
        cs = np.concatenate([[0], np.cumsum(v)])
        for gn, a, b in zip(g.gene.values, i0, i1):
            if b > a: out.setdefault(gn, []).append((cs[b] - cs[a], b - a))
    return pd.Series({k: sum(x[0] for x in v) / sum(x[1] for x in v) for k, v in out.items()})

d = pd.read_csv(S2, usecols=["chr", "start", "end", "methylation_difference"])
g = pd.read_csv(S7); expr = pd.read_csv(S5).drop_duplicates("gene_symbol").set_index("gene_symbol")
body = g.rename(columns={"gene_name": "gene"})[["gene", "chr", "start", "end"]]
rg = pd.read_csv(RG, sep="\t", header=None, usecols=[2, 3, 4, 5, 12], names=["chr", "strand", "txs", "txe", "gene"])
rg["tss"] = np.where(rg.strand == "+", rg.txs, rg.txe)
prom = pd.DataFrame({"gene": rg.gene, "chr": rg.chr, "start": rg.tss - 1000, "end": rg.tss + 1000}).drop_duplicates()
prom = prom[prom.gene.isin(set(g.gene_name))]
gmb, gmp = gene_dm(d, body), gene_dm(d, prom)
in_pmd = set(g.gene_name[g.in_PMD.astype(bool)])
jb = pd.DataFrame({"dm": gmb}).join(expr[["log2FC"]], how="inner").dropna()
jp = pd.DataFrame({"dm": gmp}).join(expr[["log2FC"]], how="inner").dropna()
panels = [("Gene-body DMRs", jb, "#555555"), ("Promoter DMRs,\ngenes inside PMDs", jp[jp.index.isin(in_pmd)], "#B2182B"),
          ("Promoter DMRs,\ngenes outside PMDs", jp[~jp.index.isin(in_pmd)], "#2166AC")]
apply_figure_style(sizes=(8, 7, 6))
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True); rows = []
for ax, (ttl, t, col), L in zip(axs, panels, "ABC"):
    r = spearmanr(t.dm, t.log2FC)
    ax.scatter(t.dm, t.log2FC, s=3, color=col, alpha=0.35, lw=0, rasterized=True); ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
    ax.set_title(ttl, loc="left"); ax.text(0.03, 0.97, f"ρ = {r.statistic:.2f}\nn = {len(t):,} genes".replace("-", "−"), transform=ax.transAxes, va="top", fontsize=6.5)
    ax.set_xlabel("Methylation difference of DMRs\n(A53T − corrected)"); ax.set_ylim(-6, 6); panel_letter(ax, L); set_frame(ax)
    rows.append(dict(panel=L, gene_set=ttl.replace("\n", " "), n_genes=len(t), spearman_rho=round(r.statistic, 4), p=r.pvalue))
axs[0].set_ylabel("Expression change, log$_2$\n(A53T / corrected; arrays)")
fig.suptitle("Figure S9. Methylation change at DMRs is at most weakly related to expression change", fontsize=8, fontweight="bold", x=0.02, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(f"{OUT}/FigureS9.png", dpi=300); fig.savefig(f"{OUT}/FigureS9.pdf")
pd.DataFrame(rows).to_csv(os.environ.get("S9_VALUES", f"{ROOT}/data/supplement/FigureS9_values.csv"), index=False)
print(pd.DataFrame(rows).to_string(index=False))
