#!/usr/bin/env python
"""Produces methylation_450k_stratified.csv.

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
import gzip
from scipy.stats import ttest_ind, binomtest
from pyliftover import LiftOver
from bisect import bisect_right

# Load 450K beta values
path = raw_input("gse51921_signal.txt.gz")
with gzip.open(path, 'rt', errors='ignore') as f:
    hdr = f.readline().rstrip('\n').split('\t')
beta_cols = [c for c in hdr if c.endswith('.AVG_Beta')]
df = pd.read_csv(path, sep='\t', usecols=['REF_ID'] + beta_cols, low_memory=False).set_index('REF_ID')
df.columns = [c.replace('.AVG_Beta', '') for c in df.columns]
for c in df.columns:
    df[c] = pd.to_numeric(df[c], errors='coerce')
da_cols = [c for c in df.columns if not c.startswith('IPSC.') and not c.startswith('FIB-')]
beta = df[da_cols].dropna()
ctrl = [c for c in da_cols if c.endswith('-CON')]
ipd = [c for c in da_cols if c.endswith('-IPD')]
l2pd = [c for c in da_cols if c.endswith('-L2PD')]

def dm(cases):
    delta = beta[cases].mean(axis=1) - beta[ctrl].mean(axis=1)
    t, pv = ttest_ind(beta[cases], beta[ctrl], axis=1)
    return pd.DataFrame({'delta': delta, 'pval': pv}, index=beta.index)

de_allpd = dm(ipd + l2pd)
sig = de_allpd[(de_allpd['pval'] < 0.01) & (de_allpd['delta'].abs() > 0.1)].copy()

# Load probe coords (hg19)
man = pd.read_csv(raw_input("gpl13534_probe_coords.csv"))
man = man[man['Genome_Build'] == 37.0].set_index('ID')
sig = sig.join(man[['CHR', 'MAPINFO']]).dropna(subset=['CHR', 'MAPINFO'])
sig['MAPINFO'] = sig['MAPINFO'].astype(int)

# Liftover hg19 -> hg38
lo = LiftOver(raw_input("hg19ToHg38.over.chain.gz"))

def lift(ch, pos):
    r = lo.convert_coordinate(f"chr{ch}", pos)
    return r[0][1] if r else None

sig['hg38'] = [lift(c, p) for c, p in zip(sig['CHR'], sig['MAPINFO'])]
sig['chr'] = 'chr' + sig['CHR'].astype(str)
sig = sig.dropna(subset=['hg38'])
sig['hg38'] = sig['hg38'].astype(int)

# Load S2 DMRs and S7 gene classification
s2 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))
s2['chr'] = s2['chr'].astype(str)
s7 = pd.read_csv(raw_input("Supplementary_Data_S7.csv"))
for c in ['in_PMD', 'has_DMR']:
    s7[c] = s7[c].astype(str).str.lower().isin(['true', '1', '1.0'])
gene_pmd = s7.set_index('gene_name')

def pmd_class(g):
    if g not in gene_pmd.index:
        return 'other'
    row = gene_pmd.loc[g]
    row = row.iloc[0] if isinstance(row, pd.DataFrame) else row
    if not row['in_PMD']:
        return 'nonPMD'
    return 'remodeled' if row['has_DMR'] else 'stable'

s2['pmd_class'] = s2['nearest_gene'].map(pmd_class)

# Build interval index
dmr_by_chr = {}
for ch, g in s2.groupby('chr'):
    gg = g.sort_values('start')
    dmr_by_chr[ch] = (gg['start'].values, gg['end'].values, gg['direction'].values, gg['pmd_class'].values)

def in_dmr(ch, pos):
    if ch not in dmr_by_chr:
        return (False, None, None)
    st, en, di, cl = dmr_by_chr[ch]
    j = bisect_right(st, pos) - 1
    k = j
    while k >= 0 and k >= j - 50:
        if st[k] <= pos <= en[k]:
            return (True, di[k], cl[k])
        if en[k] < pos - 3_000_000:
            break
        k -= 1
    return (False, None, None)

GENOME = 3_088_269_832
frac_cov = (s2['end'] - s2['start']).sum() / GENOME

hits = [in_dmr(c, p) for c, p in zip(sig['chr'], sig['hg38'])]
sig['in_dmr'] = [h[0] for h in hits]
sig['a53t_dir'] = [h[1] for h in hits]
sig['a53t_class'] = [h[2] for h in hits]

ins = sig[sig['in_dmr']].copy()
ins['agree'] = (ins['delta'] > 0) == (ins['a53t_dir'] == 'hyper')

rows = []
for cls in ['stable', 'remodeled', 'nonPMD', 'ALL']:
    sub = ins if cls == 'ALL' else ins[ins['a53t_class'] == cls]
    if len(sub) >= 10:
        rows.append(dict(platform='450K', cls=cls, n=len(sub), dir_agree=100 * sub['agree'].mean(),
                         p=binomtest(int(sub['agree'].sum()), len(sub), 0.5).pvalue))
k450 = pd.DataFrame(rows)
k450.to_csv("methylation_450k_stratified.csv", index=False)