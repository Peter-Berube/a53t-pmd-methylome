#!/usr/bin/env python
"""Produces methylation_concordance_stratified.csv.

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
from scipy.stats import binomtest
from bisect import bisect_right

# Load Fernandes 2019 sporadic PD DMC data
xl = pd.ExcelFile(raw_input("fs2019_S3.xlsx"), engine="calamine")

def load_sheet(sn):
    d = pd.read_excel(raw_input("fs2019_S3.xlsx"), sheet_name=sn, engine="calamine", header=1)
    d = d.rename(columns={d.columns[0]:'chr', d.columns[1]:'start', d.columns[2]:'end',
                           d.columns[3]:'meth_ctrl', d.columns[4]:'meth_pd', d.columns[5]:'betaDiff'})
    d = d[['chr','start','end','meth_ctrl','meth_pd','betaDiff']].copy()
    d = d[d['chr'].astype(str).str.startswith('chr')]
    for c in ['start','end','meth_ctrl','meth_pd','betaDiff']:
        d[c] = pd.to_numeric(d[c], errors='coerce')
    d = d.dropna(subset=['start','betaDiff'])
    return d

fs = {}
for sn in ['L2PD','sPD','Unique PD']:
    fs[sn] = load_sheet(sn)

# Load A53T DMRs (S2)
s2 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))
s2['chr'] = s2['chr'].astype(str)

# Build per-chrom sorted interval index of A53T DMRs
dmr_by_chr = {}
for ch, g in s2.groupby('chr'):
    gg = g.sort_values('start')
    dmr_by_chr[ch] = (gg['start'].values, gg['end'].values, gg['direction'].values, gg.index.values)

def in_dmr(ch, pos):
    if ch not in dmr_by_chr:
        return (False, -1, None)
    starts, ends, dirs, idx = dmr_by_chr[ch]
    j = bisect_right(starts, pos) - 1
    k = j
    while k >= 0 and k >= j - 50:
        if starts[k] <= pos <= ends[k]:
            return (True, idx[k], dirs[k])
        if ends[k] < pos - 3_000_000:
            break
        k -= 1
    return (False, -1, None)

# Genome coverage of A53T DMRs (for chance baseline)
GENOME = 3_088_269_832  # GRCh38 total
dmr_cov = (s2['end'] - s2['start']).sum()
frac_cov = dmr_cov / GENOME

# Tag each PD DMC with whether it's in an A53T DMR
for sn, d in fs.items():
    hits = d.apply(lambda r: in_dmr(r['chr'], int(r['start'])), axis=1)
    d['in_a53t_dmr'] = [h[0] for h in hits]
    d['a53t_dir'] = [h[2] for h in hits]

# Load S7 gene classification for PMD/DMR class
s7 = pd.read_csv(raw_input("Supplementary_Data_S7.csv"))
for c in ['in_PMD', 'has_DMR']:
    s7[c] = s7[c].astype(str).str.lower().isin(['true', '1', '1.0'])
gene_pmd = s7.set_index('gene_name')

def dmr_pmd_class(gene):
    if gene not in gene_pmd.index:
        return 'other'
    row = gene_pmd.loc[gene]
    if isinstance(row, pd.DataFrame):
        row = row.iloc[0]
    if not row['in_PMD']:
        return 'nonPMD'
    return 'remodeled' if row['has_DMR'] else 'stable'

s2['pmd_class'] = s2['nearest_gene'].map(dmr_pmd_class)
dmr_class_by_idx = s2['pmd_class'].to_dict()

for sn, d in fs.items():
    d['a53t_class'] = d.apply(
        lambda r: dmr_class_by_idx.get(in_dmr(r['chr'], int(r['start']))[1], 'none')
        if r['in_a53t_dmr'] else 'none', axis=1)

# Coverage per class (chance baseline per stratum)
cov_by_class = {c: (g['end'] - g['start']).sum() for c, g in s2.groupby('pmd_class')}

# Pool all PD DMC sets
allpd = pd.concat([fs[s].assign(dataset=s) for s in fs], ignore_index=True)
inside = allpd[allpd['in_a53t_dmr']].copy()
inside['pd_hyper'] = inside['betaDiff'] > 0
inside['a53t_hyper'] = inside['a53t_dir'] == 'hyper'
inside['agree'] = inside['pd_hyper'] == inside['a53t_hyper']

summary = []
for cls in ['stable', 'remodeled', 'nonPMD']:
    sub = inside[inside['a53t_class'] == cls]
    if len(sub) >= 10:
        ag = sub['agree'].mean()
        bt = binomtest(int(sub['agree'].sum()), len(sub), 0.5)
        obs = len(sub)
        exp = len(allpd) * (cov_by_class.get(cls, 0) / GENOME)
        summary.append(dict(cls=cls, n=len(sub), enrichment=obs/exp, dir_agree=100*ag, p=bt.pvalue))

sumdf = pd.DataFrame(summary)
sumdf.to_csv("methylation_concordance_stratified.csv", index=False)