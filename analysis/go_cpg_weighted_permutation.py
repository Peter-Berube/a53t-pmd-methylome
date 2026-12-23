#!/usr/bin/env python3
"""Gene Ontology enrichment corrected for per-gene CpG content (Figure S3B; Supplementary Data S8).
Method: for a gene set of size k, the null distribution of each term's overlap is obtained from 20,000 random gene sets of size k
        drawn without replacement from the gene universe with probability proportional to the number of CpGs in the gene
        (Geeleher et al., 2013); p = (number of draws with overlap >= observed + 1) / (draws + 1); Benjamini-Hochberg over terms.
Input : data/supplement/Supplementary_Data_S7.csv (gene universe, PMD membership, DMR flag), data/intermediate/gene_cpg_counts.csv
        (CpGs per gene, same row order as S7; analysis/gene_cpg_counts.py), raw/GO_BP_2023.txt (Enrichr library)
Output: data/supplement/Supplementary_Data_S8.csv and the three tables read by figures/supplement/build_S3.py
"""
import os, numpy as np, pandas as pd, scipy.sparse as sp
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); NPERM, SEED, CHUNK, MIN_TERM = 20000, 11, 500, 5
def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n); c = 1.0
    for r, i in enumerate(o[::-1]):
        c = min(c, p[i] * n / (n - r)); q[i] = c
    return q
GO = {}
for line in open(os.environ.get("GO_LIB", f"{ROOT}/raw/GO_BP_2023.txt")):
    f = line.rstrip("\n").split("\t"); GO[f[0]] = set(x for x in f[2:] if x)
s7 = pd.read_csv(os.environ.get("GENE_TABLE", f"{ROOT}/data/supplement/Supplementary_Data_S7.csv"))
gcp = pd.read_csv(f"{ROOT}/data/intermediate/gene_cpg_counts.csv"); assert (gcp.gene_name.values == s7.gene_name.values).all()
genes = gcp.gene_name.values; gi = {g: i for i, g in enumerate(genes)}; U = set(genes)
terms = [t for t in GO if len(GO[t] & U) >= MIN_TERM]
r_, c_ = [], []
for j, t in enumerate(terms):
    for g in GO[t] & U: r_.append(gi[g]); c_.append(j)
M = sp.csr_matrix((np.ones(len(r_), dtype=np.float32), (r_, c_)), shape=(len(genes), len(terms))); tsize = np.asarray(M.sum(0)).ravel().astype(int)
logw = np.log(np.maximum(gcp.n_CpG.values.astype(float), 1.0))
def go_test(gset):
    idx = np.array(sorted({gi[g] for g in gset if g in gi})); k = len(idx)
    obs = np.asarray(M[idx].sum(0)).ravel(); ge = np.zeros(len(terms), dtype=np.int64); rng = np.random.default_rng(SEED)
    for _ in range(0, NPERM, CHUNK):
        key = logw[None, :] + rng.gumbel(size=(CHUNK, len(genes)))          # weighted sampling without replacement (Gumbel top-k)
        sel = np.argpartition(-key, k, axis=1)[:, :k]
        S = sp.csr_matrix((np.ones(CHUNK * k, dtype=np.float32), (np.repeat(np.arange(CHUNK), k), sel.ravel())), shape=(CHUNK, len(genes)))
        ge += ((S @ M).toarray() >= obs[None, :]).sum(0)
    p = (ge + 1) / (NPERM + 1)
    return pd.DataFrame({"GO": terms, "obs": obs.astype(int), "term_size": tsize, "p": p, "FDR": bh(p)}), k
ip, hd = s7.in_PMD.astype(bool), s7.has_DMR.astype(bool)
sets = {"all_DMR": set(s7.gene_name[hd]), "nonPMD_DMR": set(s7.gene_name[hd & ~ip]), "remodeled": set(s7.gene_name[hd & ip])}
files = {"all_DMR": "GO_cpg_corrected_all_DMR.csv", "nonPMD_DMR": "GO_cpg_corrected_nonPMD_DMR.csv", "remodeled": "remodeled_GO_cpg_corrected_FINAL.csv"}
labels = {"all_DMR": "All genes with a DMR", "nonPMD_DMR": "DMR genes outside PMDs", "remodeled": "Genes in remodeled PMDs"}
out = []
for name, gset in sets.items():
    t, k = go_test(gset); (t.assign(category=name) if name != "remodeled" else t).to_csv(f"{ROOT}/data/supplement/{files[name]}", index=False)
    sig = t[t.FDR < 0.05]; print(f"{name:11s} genes {k:5d} | terms tested {len(t)} | FDR < 0.05: {len(sig)}")
    for term in ["Chemical Synaptic Transmission (GO:0007268)", "Glutamate Receptor Signaling Pathway (GO:0007215)"]:
        r = t[t.GO == term]
        if len(r): print(f"    {term}: {int(r.obs.iloc[0])} of {int(r.term_size.iloc[0])}, FDR {r.FDR.iloc[0]:.2f}")
    out.append(pd.DataFrame({"Gene_set_category": labels[name], "Input_gene_count": k, "Gene_Set_Library": "GO_Biological_Process_2023", "GO_Term": t.GO,
                             "Genes_in_set": t.obs, "Term_size": t.term_size, "Permutation_P_value": t.p, "Adjusted_P_value": t.FDR}).sort_values("Permutation_P_value"))
pd.concat(out).to_csv(f"{ROOT}/data/supplement/Supplementary_Data_S8.csv", index=False)
