#!/usr/bin/env python
"""Produces concordance_450k_effectsize.csv.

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

# Load GSE51921 signal matrix
import gzip

with gzip.open(raw_input("gse51921_signal.txt.gz"), "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")

beta_cols = [c for c in hdr if c.endswith("AVG_Beta")]
samples = [c.replace(".AVG_Beta", "") for c in beta_cols]

usecols = ['REF_ID'] + beta_cols
beta = pd.read_csv(raw_input("gse51921_signal.txt.gz"), sep='\t', usecols=usecols)
beta = beta.rename(columns={c: c.replace('.AVG_Beta', '') for c in beta_cols}).set_index('REF_ID')

# Load probe coords (hg19)
coords = pd.read_csv(raw_input("gpl13534_probe_coords.csv"))
coords = coords[coords['Genome_Build'] == 37.0].copy()
coords['chr'] = 'chr' + coords['CHR'].astype(str)
coords = coords[coords['chr'].isin([f'chr{i}' for i in range(1, 23)])]
coords = coords.set_index('ID')

common = beta.index.intersection(coords.index)

# DA-neuron samples only
da_samples = [s for s in samples if not (s.startswith('IPSC.') or s.startswith('FIB-'))]

def cond(s):
    su = s.upper()
    if 'L2' in su or 'LRRK' in su: return 'LRRK2'
    if 'IPD' in su: return 'PD'
    if 'CON' in su: return 'CON'
    return 'other'

da_cond = {s: cond(s) for s in da_samples}
con_s = [s for s in da_samples if cond(s) == 'CON']
pd_s = [s for s in da_samples if cond(s) == 'PD']
lr_s = [s for s in da_samples if cond(s) == 'LRRK2']

B = beta.loc[common]
cc = coords.loc[common].copy()
cc['pos'] = cc['MAPINFO'].astype(int)

Bda = B[da_samples].apply(pd.to_numeric, errors='coerce')

probe_eff = pd.DataFrame({
    'probe': B.index,
    'chr': cc['chr'].reindex(B.index).values,
    'pos': cc['pos'].reindex(B.index).values,
    'con': Bda[con_s].mean(axis=1).values,
    'pd': Bda[pd_s].mean(axis=1).values,
    'lrrk2': Bda[lr_s].mean(axis=1).values,
})
probe_eff['pd_delta'] = probe_eff['pd'] - probe_eff['con']
probe_eff['lrrk2_delta'] = probe_eff['lrrk2'] - probe_eff['con']
probe_eff = probe_eff.dropna(subset=['pos', 'pd_delta'])
probe_eff['pos'] = probe_eff['pos'].astype(int)

# Load hg38->hg19 liftover chain
lo38to19 = LiftOver(raw_input("hg38ToHg19.over.chain.gz"))

# Load our A53T DMRs (hg38)
dmr = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))

def lift(c, p):
    r = lo38to19.convert_coordinate(c, int(p))
    return r[0][1] if r else None

dmr['h19_start'] = [lift(c, s) for c, s in zip(dmr['chr'], dmr['start'])]
dmr['h19_end'] = [lift(c, e) for c, e in zip(dmr['chr'], dmr['end'])]
dmr = dmr.dropna(subset=['h19_start', 'h19_end'])
dmr['h19_start'] = dmr['h19_start'].astype(int)
dmr['h19_end'] = dmr['h19_end'].astype(int)
dmr = dmr[dmr['h19_end'] > dmr['h19_start']]

# Build per-chr interval arrays with our delta
dmr_iv = {}
for c, gg in dmr.groupby('chr'):
    a = gg[['h19_start', 'h19_end', 'methylation_difference']].sort_values('h19_start').values
    dmr_iv[c] = a

def our_delta(chrom, pos):
    if chrom not in dmr_iv: return np.nan
    a = dmr_iv[chrom]
    i = np.searchsorted(a[:, 0], pos) - 1
    if i >= 0 and pos < a[i, 1]: return a[i, 2]
    return np.nan

probe_eff['our_delta'] = [our_delta(c, p) for c, p in zip(probe_eff['chr'], probe_eff['pos'])]

# Tag in_pmd: load PMD beds to build WT PMD intervals in hg19
# Using the pmd_hg19 derived earlier -- but we need to rebuild from beds
# Load WT PMD beds (Corr reps, hg38), merge, lift to hg19
beds = {
    'Corr_1': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.output.bed"),
    'Corr_2': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.output.bed"),
}

def load_bed(bed_path):
    df = pd.read_csv(bed_path, sep='\t', header=None, usecols=[0, 1, 2], names=['chr', 'start', 'end'])
    return df[df['chr'].isin([f'chr{i}' for i in range(1, 23)])]


pmd_dfs = []
for k, v in beds.items():
    pmd_dfs.append(load_bed(v))
pmd_all = pd.concat(pmd_dfs)

def merge_iv(df):
    out = {}
    for c, g in df.groupby('chr'):
        iv = g[['start', 'end']].sort_values('start').values
        m = []
        for s, e in iv:
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        out[c] = np.array(m)
    return out

WT_pmd_hg38 = merge_iv(pmd_all)

# Lift WT PMD intervals to hg19
pmd_rows = []
for c, iv in WT_pmd_hg38.items():
    for s, e in iv:
        hs = lift(c, int(s))
        he = lift(c, int(e))
        if hs is not None and he is not None and he > hs:
            pmd_rows.append({'chr': c, 'h19_start': int(hs), 'h19_end': int(he)})

pmd19 = pd.DataFrame(pmd_rows)

pmd_iv19 = {}
for c, gg in pmd19.groupby('chr'):
    iv = gg[['h19_start', 'h19_end']].sort_values('h19_start').values.astype(int)
    m = []
    for s, e in iv:
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    pmd_iv19[c] = np.array(m)

def in_pmd_hg19(chrom, pos):
    if chrom not in pmd_iv19: return False
    iv = pmd_iv19[chrom]
    i = np.searchsorted(iv[:, 0], pos) - 1
    return i >= 0 and pos < iv[i, 1]

probe_eff['in_pmd'] = [in_pmd_hg19(c, p) for c, p in zip(probe_eff['chr'], probe_eff['pos'])]

matched = probe_eff.dropna(subset=['our_delta'])
matched_out = matched[['probe', 'chr', 'pos', 'in_pmd', 'our_delta', 'pd_delta', 'lrrk2_delta']].copy()
matched_out.to_csv("concordance_450k_effectsize.csv", index=False)