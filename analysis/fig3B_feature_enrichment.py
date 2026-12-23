#!/usr/bin/env python3
"""Enrichment of DMRs in genomic features against length- and chromosome-matched random regions (Figure 3B).
For each feature, the fraction of DMRs overlapping it (any overlap) is divided by the mean fraction over five sets of random
regions; each random set places every DMR, with its length, at a uniform random position on its own chromosome (seed 1).
Inputs : data/supplement/Supplementary_Data_S2.csv (DMRs), data/original_PMDs_hg38_3227.bed (PMDs of the corrected neurons),
         raw/cpgIslandExt.txt.gz and raw/refGene.txt.gz (UCSC, GRCh38)
Output : data/fig3B_feature_enrichment.csv (observed %, null %, ratio); the ratios are the values plotted in Figure 3B.
"""
import os, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RAW = os.environ.get("A53T_RAW", f"{ROOT}/raw")
MAIN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
HG38 = {'chr1': 248956422, 'chr2': 242193529, 'chr3': 198295559, 'chr4': 190214555, 'chr5': 181538259, 'chr6': 170805979, 'chr7': 159345973,
        'chr8': 145138636, 'chr9': 138394717, 'chr10': 133797422, 'chr11': 135086622, 'chr12': 133275309, 'chr13': 114364328, 'chr14': 107043718,
        'chr15': 101991189, 'chr16': 90338345, 'chr17': 83257441, 'chr18': 80373285, 'chr19': 58617616, 'chr20': 64444167, 'chr21': 46709983,
        'chr22': 50818468, 'chrX': 156040895, 'chrY': 57227415}          # GRCh38 primary assembly
def covered(a, b):
    """bp of each interval of a covered by the union of intervals in b"""
    out = np.zeros(len(a), dtype=np.int64); a = a.reset_index(drop=True)
    for c, g in a.groupby("chr"):
        bb = b[b.chr == c].sort_values("start")
        if not len(bb): continue
        ms, me = [], []
        for x, y in zip(bb.start.values, bb.end.values):
            if ms and x <= me[-1]: me[-1] = max(me[-1], y)
            else: ms.append(x); me.append(y)
        ms, me = np.array(ms), np.array(me); cum = np.concatenate([[0], np.cumsum(me - ms)])
        def cov(p):
            i = np.searchsorted(ms, p, side="right") - 1; j = np.clip(i, 0, None)
            return np.where(i >= 0, cum[j] + np.minimum(p, me[j]) - ms[j], 0)
        out[g.index.values] = cov(g.end.values) - cov(g.start.values)
    return out
d = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S2.csv", usecols=["chr", "start", "end"])
d = d[d.chr.isin(MAIN)].reset_index(drop=True)
pmd = pd.read_csv(f"{ROOT}/data/original_PMDs_hg38_3227.bed", sep="\t", header=None).iloc[:, :3]; pmd.columns = ["chr", "start", "end"]
cgi = pd.read_csv(f"{RAW}/cpgIslandExt.txt.gz", sep="\t", header=None, usecols=[1, 2, 3], names=["chr", "start", "end"]); cgi = cgi[cgi.chr.isin(MAIN)]
rg = pd.read_csv(f"{RAW}/refGene.txt.gz", sep="\t", header=None, usecols=[2, 3, 4, 5], names=["chr", "strand", "txs", "txe"]); rg = rg[rg.chr.isin(MAIN)]
tss = np.where(rg.strand == "+", rg.txs, rg.txe)
feats = {"In PMD": pmd, "CpG island": cgi, "Gene body": rg.rename(columns={"txs": "start", "txe": "end"})[["chr", "start", "end"]],
         "TSS ±5kb": pd.DataFrame({"chr": rg.chr.values, "start": tss - 5000, "end": tss + 5000})}
L = (d.end - d.start).values; cl = d.chr.map(HG38).values; rng = np.random.default_rng(1)
obs = {k: (covered(d, f) > 0).mean() for k, f in feats.items()}; nul = {k: [] for k in feats}
for _ in range(5):
    st = (rng.random(len(d)) * (cl - L)).astype(np.int64); rd = pd.DataFrame({"chr": d.chr.values, "start": st, "end": st + L})
    for k, f in feats.items(): nul[k].append((covered(rd, f) > 0).mean())
out = pd.DataFrame([(k, round(obs[k] * 100, 2), round(np.mean(nul[k]) * 100, 2), round(obs[k] / np.mean(nul[k]), 3)) for k in feats],
                   columns=["feature", "DMRs_overlapping_pct", "random_regions_overlapping_pct", "enrichment"])
out.to_csv(os.environ.get("F3B_OUT", f"{ROOT}/data/fig3B_feature_enrichment.csv"), index=False); print(out.to_string(index=False))
