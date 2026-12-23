#!/usr/bin/env python3
"""Gene classes of Supplementary Data S7 for the current DMR list.
The gene table (genes, PMD membership, LAD annotation and the DMR flag) was built for the earlier DMR list by code that is not in this
repository (see analysis/README.md). For the current list the DMR flag is carried over and changed only for genes whose gene-body
overlap with DMRs differs between the two lists (gene body = gene_name/chr/start/end of the table; any overlap). Counts, mean
methylation differences and array expression values are recomputed from the current list.
Inputs : data/intermediate/gene_table_earlier_list.csv, data/intermediate/DMRs_earlier_list.csv.gz (chr, start, end, direction,
         methylation_difference), data/supplement/Supplementary_Data_S2.csv, data/supplement/Supplementary_Data_S5.csv, raw/refGene.txt.gz
Output : data/supplement/Supplementary_Data_S7.csv
"""
import os, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RAW = os.environ.get("A53T_RAW", f"{ROOT}/raw")
def count_ov(genes, d):
    out = np.zeros(len(genes), int)
    for c, gg in genes.groupby("chr"):
        dd = d[d.chr == c]; s, e = np.sort(dd.start.values), np.sort(dd.end.values)
        out[gg.index.values] = np.searchsorted(s, gg.end.values, side="right") - np.searchsorted(e, gg.start.values, side="left")
    return out
def gene_dm(d, win):
    out = {}
    for c, g in win.groupby("chr"):
        dd = d[d.chr == c].sort_values("start"); s_, e_, v = dd.start.values, dd.end.values, dd.methylation_difference.values
        if not len(dd): continue
        i0 = np.searchsorted(e_, g.start.values, side="left"); i1 = np.searchsorted(s_, g.end.values, side="right"); cs = np.concatenate([[0], np.cumsum(v)])
        for gn, a, b in zip(g.gene.values, i0, i1):
            if b > a: out.setdefault(gn, []).append((cs[b] - cs[a], b - a))
    return pd.Series({k: sum(x[0] for x in v) / sum(x[1] for x in v) for k, v in out.items()})
g = pd.read_csv(f"{ROOT}/data/intermediate/gene_table_earlier_list.csv")
old = pd.read_csv(f"{ROOT}/data/intermediate/DMRs_earlier_list.csv.gz"); new = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S2.csv")
gg = g[["chr", "start", "end"]]
had_old, has_new = count_ov(gg, old) > 0, count_ov(gg, new) > 0; flip = had_old != has_new
g["has_DMR"] = np.where(flip, has_new, g.has_DMR.astype(bool))
ip, hd = g.in_PMD.astype(bool), g.has_DMR.astype(bool)
out = g[["gene_name", "chr", "start", "end", "in_PMD", "PMD_id", "PMD_A9_stat", "PMD_iPSC_stat", "in_LAD", "LAD_type", "has_DMR"]].copy()
out["gene_class"] = np.where(~ip, "outside_PMD", np.where(hd, "remodeled_PMD", "stable_PMD"))
hyp, hyo = new[new.direction == "hyper"], new[new.direction == "hypo"]
out["n_gene_body_DMRs"] = count_ov(gg, new); out["n_gene_body_hyper_DMRs"] = count_ov(gg, hyp); out["n_gene_body_hypo_DMRs"] = count_ov(gg, hyo)
body = g.rename(columns={"gene_name": "gene"})[["gene", "chr", "start", "end"]]
rg = pd.read_csv(f"{RAW}/refGene.txt.gz", sep="\t", header=None, usecols=[2, 3, 4, 5, 12], names=["chr", "strand", "txs", "txe", "gene"])
tss = np.where(rg.strand == "+", rg.txs, rg.txe); prom = pd.DataFrame({"gene": rg.gene, "chr": rg.chr, "start": tss - 1000, "end": tss + 1000}).drop_duplicates()
prom = prom[prom.gene.isin(set(g.gene_name))]
out["gene_body_DMR_mean_methylation_diff"] = out.gene_name.map(gene_dm(new, body)); out["promoter_DMR_mean_methylation_diff"] = out.gene_name.map(gene_dm(new, prom))
e5 = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S5.csv").drop_duplicates("gene_symbol").set_index("gene_symbol")
out["array_log2FC"] = out.gene_name.map(e5.log2FC); out["array_padj"] = out.gene_name.map(e5.padj)
out.to_csv(f"{ROOT}/data/supplement/Supplementary_Data_S7.csv", index=False)
n_changed = int((g.has_DMR.astype(bool).values != pd.read_csv(f"{ROOT}/data/intermediate/gene_table_earlier_list.csv").has_DMR.astype(bool).values).sum())
print(f"gene-body DMR overlap differs between the lists for {int(flip.sum()):,} genes; DMR flag changed for {n_changed:,} | classes: {out.gene_class.value_counts().to_dict()}")
