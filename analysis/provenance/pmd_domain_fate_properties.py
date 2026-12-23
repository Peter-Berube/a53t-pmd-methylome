#!/usr/bin/env python
"""Produces pmd_domain_fate_properties.csv.

Inputs are looked up by file name in $A53T_RAW (default: <repo>/raw), then in
<repo>/analysis/output, then in <repo>/data and its subfolders. Outputs go to $A53T_OUT
(default: <repo>/analysis/output). See data/README.md for where each input comes from.
"""
import os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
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

beds = {
    'Corr_1': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.output.bed"),
    'Corr_2': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.output.bed"),
    'A53T_1': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.output.bed"),
    'A53T_2': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.output.bed")
}

def load_bed(v):
    df = pd.read_csv(v, sep='\t', header=None, usecols=[0, 1, 2], names=['chr', 'start', 'end'])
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

WT_pmd = merge_iv(pd.concat([load_bed(beds['Corr_1']), load_bed(beds['Corr_2'])]))
A53T_pmd = merge_iv(pd.concat([load_bed(beds['A53T_1']), load_bed(beds['A53T_2'])]))

def frac_overlap(chrom, s, e, pmd):
    if chrom not in pmd:
        return 0.0
    iv = pmd[chrom]
    ov = 0
    lo = np.searchsorted(iv[:, 1], s)
    for i in range(lo, len(iv)):
        if iv[i, 0] >= e:
            break
        ov += max(0, min(e, iv[i, 1]) - max(s, iv[i, 0]))
    return ov / (e - s)

rows = []
for c, iv in WT_pmd.items():
    for s, e in iv:
        rows.append({
            'chr': c,
            'start': int(s),
            'end': int(e),
            'size_kb': (e - s) / 1e3,
            'frac_retained': frac_overlap(c, s, e, A53T_pmd)
        })

pmd_df = pd.DataFrame(rows)
pmd_df['fate'] = np.where(pmd_df['frac_retained'] >= 0.5, 'retained', 'eroded')

pmd_df.to_csv('pmd_domain_fate_properties.csv', index=False)