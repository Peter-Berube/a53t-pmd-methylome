#!/usr/bin/env python
"""Produces fig3_panelC_fate_gain.csv.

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
import bisect
from collections import defaultdict

# Load PMD domain fate properties
pmdf = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))

# Build interval index per chr
iv = defaultdict(list)
for _, r in pmdf.iterrows():
    iv[r['chr']].append((int(r['start']), int(r['end']), r['fate']))
for c in iv:
    iv[c].sort()
starts = {c: [x[0] for x in v] for c, v in iv.items()}

def fate_at(c, p):
    if c not in starts:
        return 'outside'
    i = bisect.bisect_right(starts[c], p) - 1
    if i >= 0:
        s, e, f = iv[c][i]
        if s <= p < e:
            return f
    return 'outside'

# DSS file paths
paths = {
    'A1': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz"),
    'A2': raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz"),
    'C1': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz"),
    'C2': raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz"),
}

def rdr(p):
    import gzip; f = gzip.open(p,'rt')
    next(f)
    for line in f:
        a = line.split()
        yield a[0], int(a[1]), int(a[2]), int(a[3])  # chr,pos,N,X

gens = {k: rdr(v) for k, v in paths.items()}
cur = {k: next(g) for k, g in gens.items()}

chr_order = {}

acc = defaultdict(lambda: [0.0, 0])
accbin = defaultdict(lambda: defaultdict(lambda: [0.0, 0]))

def keyf(v, order):
    c = v[0]
    if c not in order:
        order[c] = len(order)
    return (order[c], v[1])

MINCOV = 4
done = 0

while all(c is not None for c in cur.values()):
    keys = {k: keyf(cur[k], chr_order) for k in cur}
    mn = min(keys.values())
    at = [k for k in cur if keys[k] == mn]
    if len(at) == 4:
        wtN = cur['C1'][2] + cur['C2'][2]
        wtX = cur['C1'][3] + cur['C2'][3]
        aN = cur['A1'][2] + cur['A2'][2]
        aX = cur['A1'][3] + cur['A2'][3]
        if wtN >= MINCOV and aN >= MINCOV:
            wt = wtX / wtN
            a = aX / aN
            if 0.1 <= wt < 0.3:
                c, p = cur['C1'][0], cur['C1'][1]
                f = fate_at(c, p)
                g = a - wt
                acc[f][0] += g
                acc[f][1] += 1
                b = int((wt - 0.1) / 0.05)
                accbin[f][b][0] += g
                accbin[f][b][1] += 1
        for k in at:
            cur[k] = next(gens[k], None)
    else:
        for k in at:
            cur[k] = next(gens[k], None)
    done += 1
    if done % 20000000 == 0:
        print(f"  {done // 1000000}M lines processed")

fate_gain = pd.DataFrame([
    {'fate': f, 'mean_gain': acc[f][0] / acc[f][1], 'n': acc[f][1]}
    for f in ['outside', 'retained', 'eroded']
])
fate_gain.to_csv("fig3_panelC_fate_gain.csv", index=False)
print(fate_gain.to_string(index=False))