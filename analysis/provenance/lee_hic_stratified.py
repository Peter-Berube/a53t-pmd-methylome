#!/usr/bin/env python
"""Produces lee_hic_stratified.csv.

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
from scipy import stats

# Load S2 DMRs (hg38)
s2 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))

# Load S7 gene-level data
s7 = pd.read_csv(raw_input("Supplementary_Data_S7.csv"))

# Define gene class
def gclass(r):
    if not r['in_PMD']:
        return 'non-PMD'
    return 'remodeled PMD' if r['has_DMR'] else 'stable PMD'

s7['gclass'] = s7.apply(gclass, axis=1)

CLS_ORDER = ['non-PMD', 'stable PMD', 'remodeled PMD']

# Build merged intervals per stratum per chr (priority: remodeled > stable > non)
def merged_by_stratum(df):
    out = {}
    for cls in ['remodeled PMD', 'stable PMD', 'non-PMD']:
        sub = df[df['gclass'] == cls]
        d = {}
        for ch, g in sub.groupby('chr'):
            iv = sorted(zip(g['start'], g['end']))
            merged = []
            for s, e in iv:
                if merged and s <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], e))
                else:
                    merged.append((s, e))
            d[ch] = np.array(merged) if merged else np.empty((0, 2))
        out[cls] = d
    return out

strata_iv = merged_by_stratum(s7)

def classify(chs, poss):
    res = np.full(len(chs), None, dtype=object)
    for cls in ['non-PMD', 'stable PMD', 'remodeled PMD']:  # reverse priority: overwrite so remodeled wins
        d = strata_iv[cls]
        for ch in np.unique(chs):
            if ch not in d or len(d[ch]) == 0:
                continue
            m = (chs == ch)
            pos = poss[m]
            starts = d[ch][:, 0]
            ends = d[ch][:, 1]
            idx = np.searchsorted(starts, pos, side='right') - 1
            ok = (idx >= 0) & (idx < len(starts))
            hit = np.zeros(len(pos), bool)
            hit[ok] = pos[ok] <= ends[idx[ok]]
            sub_res = res[m]
            sub_res[hit] = cls
            res[m] = sub_res
    return res

import gzip

def load_hic(path):
    df = pd.read_csv(path, sep='\t')
    for a in ['frag1', 'frag2']:
        parts = df[a].str.split('.', expand=True)
        df[a + '_chr'] = parts[0]
        df[a + '_mid'] = ((parts[1].astype(int) + parts[2].astype(int)) // 2)
    return df

ns = load_hic(raw_input("hic_NS.txt.gz"))
ps = load_hic(raw_input("hic_PS.txt.gz"))

for df, name in [(ns, 'NS'), (ps, 'PS')]:
    df['s1'] = classify(df['frag1_chr'].values, df['frag1_mid'].values)
    df['s2'] = classify(df['frag2_chr'].values, df['frag2_mid'].values)

tot_ns = len(ns)
tot_ps = len(ps)

rns = {}
rps = {}
for cls in CLS_ORDER:
    intra_ns = ((ns['s1'] == cls) & (ns['s2'] == cls)).sum()
    anyone_ns = ((ns['s1'] == cls) | (ns['s2'] == cls)).sum()
    rns[cls] = dict(intra=intra_ns, any=anyone_ns, intra_frac=intra_ns/tot_ns, any_frac=anyone_ns/tot_ns)

    intra_ps = ((ps['s1'] == cls) & (ps['s2'] == cls)).sum()
    anyone_ps = ((ps['s1'] == cls) | (ps['s2'] == cls)).sum()
    rps[cls] = dict(intra=intra_ps, any=anyone_ps, intra_frac=intra_ps/tot_ps, any_frac=anyone_ps/tot_ps)

# obs/exp per stratum per condition
oe = {}
for name, df in [('NS', ns), ('PS', ps)]:
    for cls in CLS_ORDER:
        p1 = (df['s1'] == cls).mean()
        p2 = (df['s2'] == cls).mean()
        obs = ((df['s1'] == cls) & (df['s2'] == cls)).mean()
        oe[(name, cls)] = obs / (p1 * p2)

rows = []
for cls in CLS_ORDER:
    a = rns[cls]['intra']
    b = rps[cls]['intra']
    OR, p = stats.fisher_exact([[a, tot_ns - a], [b, tot_ps - b]])
    rows.append(dict(gene_class=cls,
        NS_obs_exp=round(oe[('NS', cls)], 3), PS_obs_exp=round(oe[('PS', cls)], 3),
        NS_intra_frac_pct=round(100 * rns[cls]['intra_frac'], 3),
        PS_intra_frac_pct=round(100 * rps[cls]['intra_frac'], 3),
        PD_vs_ctrl_OR=round(OR, 4), fisher_p=p))

hic = pd.DataFrame(rows)
hic.to_csv("lee_hic_stratified.csv", index=False)
print(hic.to_string(index=False))