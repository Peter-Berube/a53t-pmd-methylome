#!/usr/bin/env python3
"""Over-representation of Gene Ontology Biological Process terms among genes with a promoter DMR (Figure S3A; Supplementary Data S3).
Test  : hypergeometric test as implemented in Enrichr (background of 20,000 genes), Benjamini-Hochberg correction over the tested terms.
Input : data/supplement/Supplementary_Data_S2.csv (promoter_genes), raw/GO_BP_2023.txt (Enrichr library)
Output: data/supplement/Supplementary_Data_S3.csv and data/supplement/promoterDMR_GO_enrichr_raw.csv (input of figures/supplement/build_S3.py)
"""
import os, numpy as np, pandas as pd
from scipy.stats import hypergeom
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); N_BACKGROUND = 20000
def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n); c = 1.0
    for r, i in enumerate(o[::-1]):
        c = min(c, p[i] * n / (n - r)); q[i] = c
    return q
GO = {}
for line in open(os.environ.get("GO_LIB", f"{ROOT}/raw/GO_BP_2023.txt")):
    f = line.rstrip("\n").split("\t"); GO[f[0]] = set(x for x in f[2:] if x)
s2 = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S2.csv", usecols=["promoter_genes"]).promoter_genes.dropna()
genes = set(g for x in s2 for g in str(x).split(",") if g)
rows = []
for term, gs in GO.items():
    hit = gs & genes
    if hit: rows.append((term, len(hit), len(gs), hypergeom.sf(len(hit) - 1, N_BACKGROUND, len(gs), len(genes)), ";".join(sorted(hit))))
t = pd.DataFrame(rows, columns=["term", "n", "term_size", "p_raw", "genes"]); t["FDR"] = bh(t.p_raw.values); t = t.sort_values("p_raw")
t.assign(combined=np.nan)[["term", "p_raw", "combined", "n", "FDR"]].to_csv(f"{ROOT}/data/supplement/promoterDMR_GO_enrichr_raw.csv", index=False)
pd.DataFrame({"DMR_set": "promoter_DMR_genes", "Input_gene_count": len(genes), "Gene_Set_Library": "GO_Biological_Process_2023", "GO_Term": t.term,
              "Overlap": t.n.astype(str) + "/" + t.term_size.astype(str), "P_value": t.p_raw, "Adjusted_P_value": t.FDR, "Genes": t.genes}).to_csv(
    f"{ROOT}/data/supplement/Supplementary_Data_S3.csv", index=False)
neu = t[t.term.str.contains("synap|adhesion|glutam|junction|neuron|axon|dendrit|channel|presynap", case=False)]
print(f"promoter-DMR genes {len(genes):,} | terms tested {len(t):,} | minimum FDR {t.FDR.min():.3f} | neuronal terms with nominal p < 0.05: {(neu.p_raw < 0.05).sum()} (minimum FDR {neu.FDR.min():.2f})")
print(neu.head(8)[["term", "n", "p_raw", "FDR"]].to_string(index=False))
