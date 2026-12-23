#!/usr/bin/env python
"""Produces baseline_controlled_pmd_test.csv.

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
import statsmodels.formula.api as smf

# Load PMD bed files
beds = {
    'Corr_1': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.output.bed"),
    'Corr_2': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.output.bed"),
    'A53T_1': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.output.bed"),
    'A53T_2': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.output.bed")
}

def load_bed(path):
    df = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2], names=['chr', 'start', 'end'])
    return df[df['chr'].isin([f'chr{i}' for i in range(1, 23)])]

def merge_iv(df):
    out = {}
    for c, g in df.groupby('chr'):
        iv = g[['start', 'end']].sort_values('start').values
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

# Load per-CpG group betas from /tmp (produced by bash awk script in trace)
gb = pd.read_csv(raw_input("group_betas.tsv"), sep='\t')
gb = gb[gb['chr'].isin([f'chr{i}' for i in range(1, 23)])].copy()
gb['gain'] = gb['a53t_beta'] - gb['wt_beta']

def tag(df, pmd):
    out = np.zeros(len(df), dtype=bool)
    for c in df['chr'].unique():
        if c not in pmd:
            continue
        iv = pmd[c]
        mask = df['chr'].values == c
        pos = df['pos'].values[mask]
        idx = np.searchsorted(iv[:, 0], pos) - 1
        inside = (idx >= 0) & (pos < iv[np.clip(idx, 0, len(iv) - 1), 1])
        out[np.where(mask)[0]] = inside
    return out

gb['in_wt_pmd'] = tag(gb, WT_pmd)
gb['in_a53t_pmd'] = tag(gb, A53T_pmd)

gb['pmd_fate'] = np.select(
    [gb['in_wt_pmd'] & gb['in_a53t_pmd'],
     gb['in_wt_pmd'] & ~gb['in_a53t_pmd'],
     ~gb['in_wt_pmd']],
    ['retained', 'eroded', 'outside'],
    default='gained'
)

gb['wtbin'] = pd.cut(gb['wt_beta'], bins=np.arange(0, 1.05, 0.05))
tab = gb.groupby(['wtbin', 'in_wt_pmd'], observed=True)['gain'].agg(['mean', 'count']).reset_index()
piv_mean = tab.pivot(index='wtbin', columns='in_wt_pmd', values='mean')
piv_n = tab.pivot(index='wtbin', columns='in_wt_pmd', values='count')
piv_mean.columns = ['outside', 'inside']
piv_n.columns = ['n_out', 'n_in']
res = piv_mean.join(piv_n)
res['diff'] = res['inside'] - res['outside']
res = res[(res['n_out'] >= 200) & (res['n_in'] >= 200)]

res.to_csv("baseline_controlled_pmd_test.csv")