#!/usr/bin/env python
"""Produces Supplementary_Data_S5_corrected.csv.

Inputs are looked up by file name in $A53T_RAW (default: <repo>/raw), then in
<repo>/analysis/output, then in <repo>/data and its subfolders. Outputs go to $A53T_OUT
(default: <repo>/analysis/output). See data/README.md for where each input comes from.
"""
import os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = Path(os.environ.get("A53T_RAW", ROOT / "raw"))
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output"))
OUT.mkdir(parents=True, exist_ok=True)


def raw_input(name):
    for d in (RAW, OUT, ROOT / "data", ROOT / "data" / "intermediate", ROOT / "data" / "supplement"):
        if (d / name).exists():
            return str(d / name)
    sys.exit("missing input: %s (see data/README.md; looked in %s, %s and %s)" % (name, RAW, OUT, ROOT / "data"))


os.chdir(OUT)

import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

# Download GSE46798 series matrix
import urllib.request
import os

if not os.path.exists(str(OUT / "GSE46798_series_matrix.txt.gz")):
    urllib.request.urlretrieve(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE46nnn/GSE46798/matrix/GSE46798_series_matrix.txt.gz",
        str(OUT / "GSE46798_series_matrix.txt.gz")
    )

raw = pd.read_csv(str(OUT / "GSE46798_series_matrix.txt.gz"), sep="\t", comment="!")
raw.columns = [c.strip('"') for c in raw.columns]
raw = raw.rename(columns={raw.columns[0]: "probe"})

corr = ["GSM1138502", "GSM1138503", "GSM1138504"]
a53 = ["GSM1138505", "GSM1138506", "GSM1138507"]

for g in corr + a53:
    raw[g] = pd.to_numeric(raw[g], errors="coerce")

raw[corr + a53] = raw[corr + a53].clip(lower=1)

pg = pd.read_csv(raw_input("gse46798_DE_vehicle.csv"))[["gene", "probe"]].drop_duplicates()

m = raw.merge(pg, on="probe", how="inner").dropna(subset=corr + a53)
m["cm"] = m[corr].mean(axis=1)
m = m.sort_values("cm", ascending=False).drop_duplicates("gene")

C = np.log2(m[corr].values)
A = np.log2(m[a53].values)
lfc = A.mean(1) - C.mean(1)
t, p = ttest_ind(A, C, axis=1)

de = pd.DataFrame({
    'gene_symbol': m.gene.values,
    'log2FC': lfc,
    'pvalue': p,
    'A53T_mean_intensity': m[a53].mean(1).values,
    'WT_mean_intensity': m[corr].mean(1).values
})

de['padj'] = np.nan
ok = de.pvalue.notna()
de.loc[ok, 'padj'] = multipletests(de.loc[ok, 'pvalue'].values, method='fdr_bh')[1]
de['direction'] = np.where(de.log2FC > 0, 'up', 'down')
de['significant'] = (de.padj < 0.05).astype(int)

de = de[['gene_symbol', 'log2FC', 'pvalue', 'padj', 'direction', 'significant',
         'A53T_mean_intensity', 'WT_mean_intensity']].sort_values('pvalue').reset_index(drop=True)

de.to_csv("Supplementary_Data_S5_corrected.csv", index=False)