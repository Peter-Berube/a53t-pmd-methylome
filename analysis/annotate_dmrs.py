#!/usr/bin/env python3
"""Annotate the DSS DMR call (A53T vs corrected neurons, all six libraries, CpG positions only) and write Supplementary Data S2.
Input : data/dss/pooled_DMRs_CpGonly_chr1-22XY.csv  (DSS callDMR output: chr,start,end,length,nCG,meanMethy1,meanMethy2,diff.Methy,areaStat;
        group 1 = A53T, group 2 = corrected; primary chromosomes)
        raw/refGene.txt.gz (UCSC refGene, GRCh38)
Output: data/supplement/Supplementary_Data_S2.csv, data/original_pair_DMRs_hg38.bed.gz, data/fig2_effectsizes.npy
Rules : direction = sign of the methylation difference (A53T minus corrected);
        nearest_gene = RefSeq transcription start site closest to the DMR midpoint (distance_to_gene in bp);
        overlaps_promoter / promoter_genes = DMR overlaps a window of +/-2 kb around a RefSeq transcription start site.
"""
import os, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
d = pd.read_csv(os.environ.get("DMR_CSV", f"{ROOT}/data/dss/pooled_DMRs_CpGonly_chr1-22XY.csv"))
d = d[d.chr.isin(MAIN)].reset_index(drop=True)
out = pd.DataFrame({"chr": d.chr, "start": d.start.astype(int), "end": d.end.astype(int), "length": d.length, "num_CpGs": d.nCG,
                    "direction": np.where(d["diff.Methy"] > 0, "hyper", "hypo"), "mean_methylation_A53T": d.meanMethy1,
                    "mean_methylation_WT": d.meanMethy2, "methylation_difference": d["diff.Methy"], "area_statistic": d.areaStat})
rg = pd.read_csv(os.environ.get("REFGENE", f"{ROOT}/raw/refGene.txt.gz"), sep="\t", header=None, usecols=[2, 3, 4, 5, 12], names=["chr", "strand", "txs", "txe", "gene"])
rg = rg[rg.chr.isin(MAIN)].copy(); rg["tss"] = np.where(rg.strand == "+", rg.txs, rg.txe)
# nearest transcription start site to the DMR midpoint
near = np.empty(len(out), dtype=object); dist = np.full(len(out), np.nan)
for c, g in out.groupby("chr"):
    t = rg[rg.chr == c].sort_values(["tss", "gene"]); pos, nm = t.tss.values, t.gene.values
    q = (g.start.values + g.end.values) / 2; i = np.searchsorted(pos, q); lo = np.clip(i - 1, 0, len(pos) - 1); hi = np.clip(i, 0, len(pos) - 1)
    use_hi = np.abs(pos[hi] - q) < np.abs(pos[lo] - q); j = np.where(use_hi, hi, lo)
    near[g.index.values] = nm[j]; dist[g.index.values] = np.abs(pos[j] - q)
out["nearest_gene"] = near; out["distance_to_gene"] = dist
# promoter overlap (+/-2 kb of a transcription start site)
w = pd.DataFrame({"gene": rg.gene, "chr": rg.chr, "start": rg.tss - 2000, "end": rg.tss + 2000}).drop_duplicates()
genes = [set() for _ in range(len(out))]
for c, g in out.groupby("chr"):
    ww = w[w.chr == c]; o = np.argsort(g.start.values); idx = g.index.values[o]; s_, e_ = g.start.values[o], g.end.values[o]
    i0 = np.searchsorted(e_, ww.start.values, side="left"); i1 = np.searchsorted(s_, ww.end.values, side="right")
    for gn, a, b in zip(ww.gene.values, i0, i1):
        for k in range(a, b): genes[idx[k]].add(gn)
out["overlaps_promoter"] = [int(bool(x)) for x in genes]; out["promoter_genes"] = [",".join(sorted(x)) for x in genes]
out.to_csv(f"{ROOT}/data/supplement/Supplementary_Data_S2.csv", index=False)
b = pd.DataFrame({"chr": out.chr, "start": out.start - 1, "end": out.end, "direction": out.direction, "delta": out.methylation_difference.round(4)})
order = {c: i for i, c in enumerate(MAIN)}; b = b.assign(o=b.chr.map(order)).sort_values(["o", "start"]).drop(columns="o")
b.to_csv(f"{ROOT}/data/original_pair_DMRs_hg38.bed.gz", sep="\t", header=False, index=False, compression="gzip")
np.save(f"{ROOT}/data/fig2_effectsizes.npy", out.methylation_difference.values)
auto = out[~out.chr.isin(["chrX", "chrY"])]; x = out[out.chr == "chrX"]
print(f"DMRs {len(out):,} | autosomal {len(auto):,} ({100*(auto.direction=='hyper').mean():.1f}% hyper) | chrX {len(x):,} ({100*(x.direction=='hypo').mean():.1f}% hypo) | "
      f"promoter DMRs {int(out.overlaps_promoter.sum()):,} | promoter genes {len(set().union(*genes)):,}")
