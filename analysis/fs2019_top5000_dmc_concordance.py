#!/usr/bin/env python
"""Produces fs2019_top5000_dmc_concordance.csv.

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
from pyliftover import LiftOver
import os

# Load our A53T DMRs (hg38)
dmr38 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))

# Build hg38 DMR interval lookup with methylation_difference
dmr38_iv = {}
for c, gg in dmr38.groupby('chr'):
    a = gg[['start', 'end', 'methylation_difference']].sort_values('start').values
    dmr38_iv[c] = a

def our_d(chrom, pos):
    if chrom not in dmr38_iv:
        return np.nan
    a = dmr38_iv[chrom]
    i = np.searchsorted(a[:, 0], pos) - 1
    if i >= 0 and pos < a[i, 1]:
        return a[i, 2]
    return np.nan

# Load WT PMD domain properties for hg38 PMD intervals
# Rebuild PMD intervals from the corrected PMD BED files
beds = {
    'Corr_1': 'a8efbdf6-761a-4040-b08d-bd6911c7dff5',
    'Corr_2': 'e36426db-1392-49dc-ad71-2e45920a93b3',
    'A53T_1': '35d6cb37-e03f-4c95-b068-ade775c76d11',
    'A53T_2': '3c8fe477-014c-4d1a-abe6-21477dbb9913',
}

def load_bed(path):
    df = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2], names=['chr', 'start', 'end'])
    return df[df['chr'].isin([f'chr{i}' for i in range(1, 23)])]

def merge_iv(df):
    out = {}
    for c, gg in df.groupby('chr'):
        iv = gg[['start', 'end']].sort_values('start').values
        m = []
        for s, e in iv:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = np.array(m)
    return out

WT_pmd = merge_iv(pd.concat([
    load_bed(raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.output.bed")),
    load_bed(raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.output.bed")),
]))

pmd38_iv = {}
for c, iv in WT_pmd.items():
    pmd38_iv[c] = iv

def in_pmd38(chrom, pos):
    if chrom not in pmd38_iv:
        return False
    a = pmd38_iv[chrom]
    i = np.searchsorted(a[:, 0], pos) - 1
    return i >= 0 and pos < a[i, 1]

# Load FS-2019 top DMCs
s3 = pd.read_excel(raw_input("fs2019_S3.xlsx"), skiprows=1)
s3 = s3.rename(columns={
    s3.columns[0]: 'chr',
    s3.columns[1]: 'start',
    s3.columns[2]: 'end',
    s3.columns[3]: 'meth_control',
    s3.columns[4]: 'meth_L2PD',
    s3.columns[5]: 'betaDiff'
})
s3 = s3[['chr', 'start', 'end', 'meth_control', 'meth_L2PD', 'betaDiff']].dropna(subset=['chr', 'start', 'betaDiff'])
s3['start'] = pd.to_numeric(s3['start'], errors='coerce')
s3['betaDiff'] = pd.to_numeric(s3['betaDiff'], errors='coerce')
s3 = s3.dropna(subset=['start', 'betaDiff'])

# Map FS-2019 DMCs to our hg38 DMRs and PMDs
s3['our_delta'] = [our_d(c, int(p)) for c, p in zip(s3['chr'], s3['start'])]
s3['in_pmd'] = [in_pmd38(c, int(p)) for c, p in zip(s3['chr'], s3['start'])]

# Save concordance for probes inside our DMRs
ins = s3.dropna(subset=['our_delta'])
ins_out = ins[['chr', 'start', 'betaDiff', 'our_delta', 'in_pmd']].copy()
ins_out.to_csv('fs2019_top5000_dmc_concordance.csv', index=False)