#!/usr/bin/env python3
"""Putative target genes of cis-regulatory elements dysregulated in PD dopaminergic neurons, by gene class (Figure S12).
Inputs : data/supplement/Supplementary_Data_S7.csv (gene classes), raw/abo2467_Table_S5.xlsx (Lee et al., 2023, Table S5, sheet 'DopaN')
Output : data/supplement/lee_celltype_cre_stratified.csv (columns DA_target_*; the dysreg_cRE_* columns are carried over unchanged),
         Fisher odds ratio of remodeled-PMD genes against genes outside PMDs.
"""
import os, pandas as pd
from scipy.stats import fisher_exact
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RAW = os.environ.get("A53T_RAW", f"{ROOT}/raw")
t5 = pd.read_excel(f"{RAW}/abo2467_Table_S5.xlsx", sheet_name="DopaN", header=None)
hi = next(i for i in range(len(t5)) if "Gene ID" in t5.iloc[i].astype(str).tolist()); t5.columns = t5.iloc[hi].astype(str); t5 = t5.iloc[hi + 1:]
targets = set(t5["Gene ID"].dropna().astype(str)) - {""}
s7 = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S7.csv"); ip, hd = s7.in_PMD.astype(bool), s7.has_DMR.astype(bool); t = s7.gene_name.isin(targets)
cls = {"non-PMD": ~ip, "stable PMD": ip & ~hd, "remodeled PMD": ip & hd}
tab = pd.read_csv(f"{ROOT}/data/supplement/lee_celltype_cre_stratified.csv")
tab["DA_target_gene_frac_pct"] = [round(100 * t[cls[c]].mean(), 2) for c in tab.gene_class]
tab["DA_target_genes_n"] = [int(t[cls[c]].sum()) for c in tab.gene_class]; tab["genes_n"] = [int(cls[c].sum()) for c in tab.gene_class]
tab.to_csv(f"{ROOT}/data/supplement/lee_celltype_cre_stratified.csv", index=False)
a, b = int(t[cls["remodeled PMD"]].sum()), int(cls["remodeled PMD"].sum()); c, d = int(t[cls["non-PMD"]].sum()), int(cls["non-PMD"].sum())
orr, p = fisher_exact([[a, b - a], [c, d - c]]); print(tab.to_string(index=False)); print(f"odds ratio remodeled vs outside PMDs {orr:.2f} (p = {p:.1g})")
