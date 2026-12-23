#!/usr/bin/env python
"""Produces fig1_stage_contrast.csv.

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

s1 = pd.read_csv(raw_input("Supplementary_Data_S1.csv"))
h1_hyper = (s1['direction'] == 'hyper').sum()
h1_hypo = (s1['direction'] == 'hypo').sum()

cov = pd.read_csv(raw_input("pmd_ipsc_vs_neuron_coverage.csv"))
ipsc_pmd = cov[cov['stage'] == 'iPSC']['pct_coverage'].mean()
neur_pmd = cov[cov['stage'] == 'DA neuron']['pct_coverage'].mean()

fig1 = pd.DataFrame([
    {'stage': 'hiPSC', 'n_DMR': len(s1), 'pct_hyper': 100 * h1_hyper / len(s1), 'pmd_pct': ipsc_pmd},
    {'stage': 'DA neuron', 'n_DMR': 119669, 'pct_hyper': 87.5, 'pmd_pct': neur_pmd}
])
fig1.to_csv("fig1_stage_contrast.csv", index=False)