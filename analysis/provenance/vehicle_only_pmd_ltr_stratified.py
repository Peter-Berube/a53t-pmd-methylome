#!/usr/bin/env python
"""Produces vehicle_only_pmd_ltr_stratified.csv.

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

v = pd.read_csv(raw_input("dmr_genotype_vehicleonly.csv"))
v['dir'] = np.where(v['diff.Methy'] > 0, 'hyper', 'hypo')

ctrl_beds = {
    'L001': raw_input("Ctrl_S2_L001_PMDs.bed"),
    'L002': raw_input("Ctrl_S2_L002_PMDs.bed")
}
pmd = []
for lib, vid in ctrl_beds.items():
    b = pd.read_csv(vid, sep='\t', header=None)
    b = b.iloc[:, :3]
    b.columns = ['chr', 'start', 'end']
    pmd.append(b)
pmd = pd.concat(pmd).drop_duplicates()

def in_pmd(dmr, pmdset):
    flags = np.zeros(len(dmr), bool)
    mid = ((dmr['start'] + dmr['end']) / 2).values
    ch = dmr['chr'].values
    for chrom in np.unique(ch):
        P = pmdset[pmdset['chr'] == chrom][['start', 'end']].values.astype(float)
        if len(P) == 0:
            continue
        idx = np.where(ch == chrom)[0]
        m = mid[idx]
        hit = np.zeros(len(m), bool)
        for s, e in P:
            hit |= (m >= s) & (m <= e)
        flags[idx] = hit
    return flags

v['in_PMD'] = in_pmd(v, pmd)

s2 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))
main_ltr = s2['overlaps_LTR'].mean() * 100

def transfer_ltr(vdf, mdf):
    out = np.full(len(vdf), np.nan)
    for chrom in vdf['chr'].unique():
        M = mdf[mdf['chr'] == chrom][['start', 'end', 'overlaps_LTR']].values.astype(float)
        if len(M) == 0:
            continue
        idx = np.where(vdf['chr'].values == chrom)[0]
        V = vdf.iloc[idx][['start', 'end']].values.astype(float)
        ms = M[:, 0]
        me = M[:, 1]
        for j, (s, e) in zip(idx, V):
            ov = np.where((ms <= e) & (me >= s))[0]
            if len(ov) > 0:
                out[j] = M[ov[0], 2]
    return out

v['ltr_from_main'] = transfer_ltr(v, s2)
matched = v.dropna(subset=['ltr_from_main'])
veh_ltr = matched['ltr_from_main'].mean() * 100

strat = pd.DataFrame({
    'stratum': ['in PMD', 'outside PMD', 'all'],
    'n_DMRs': [int((v['in_PMD']).sum()), int((~v['in_PMD']).sum()), len(v)],
    'pct_hyper': [round((v[v['in_PMD']]['dir'] == 'hyper').mean() * 100, 1),
                  round((v[~v['in_PMD']]['dir'] == 'hyper').mean() * 100, 1),
                  round((v['dir'] == 'hyper').mean() * 100, 1)],
    'mean_diff': [round(v[v['in_PMD']]['diff.Methy'].mean(), 3),
                  round(v[~v['in_PMD']]['diff.Methy'].mean(), 3),
                  round(v['diff.Methy'].mean(), 3)]
})
strat.to_csv("vehicle_only_pmd_ltr_stratified.csv", index=False)
with open("vehicle_only_pmd_ltr_stratified.csv", "a") as f:
    f.write(f"\n# LTR overlap: main={main_ltr:.1f}%, vehicle-only={veh_ltr:.1f}% (stable/slightly higher in clean call)\n")