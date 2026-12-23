#!/usr/bin/env python
"""Produces pmd_ipsc_vs_neuron_coverage.csv.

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

GENOME = 3_088_269_832

beds = {
    "A53T_Veh1": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.output.bed"),
    "A53T_Veh2": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.output.bed"),
    "Corr_Veh1": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.output.bed"),
    "Corr_Veh2": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.output.bed"),
    "iPSC_corr_P10_1": raw_input("190729_Lipton_human__A53T_corrected_3161_P10_1.output.bed"),
    "iPSC_corr_P12_1": raw_input("190729_Lipton_human__A53T_corrected_3161_P12_1.output.bed"),
    "iPSC_A53T_P11_1": raw_input("190729_Lipton_human__A53T_Mutant_A5_GFP_2470_P11_1.output.bed"),
    "iPSC_A53T_P12_1": raw_input("190729_Lipton_human__A53T_Mutant_A5_GFP_2470_P12_1.output.bed"),
}

veh_keys = ["A53T_Veh1", "A53T_Veh2", "Corr_Veh1", "Corr_Veh2"]
ipsc_keys = ["iPSC_corr_P10_1", "iPSC_corr_P12_1", "iPSC_A53T_P11_1", "iPSC_A53T_P12_1"]


def load_pmd(path):
    d = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2], names=['chr', 'start', 'end'])
    d['chr'] = d['chr'].astype(str)
    d = d[d['chr'].str.match(r'chr[0-9XY]+$')]
    return d


pmd_sets = {k: load_pmd(beds[k]) for k in veh_keys}
ipsc_sets = {k: load_pmd(beds[k]) for k in ipsc_keys}

cov = {}
for k in veh_keys:
    d = pmd_sets[k]
    cov[k] = 100 * (d['end'] - d['start']).sum() / GENOME
for k in ipsc_keys:
    d = ipsc_sets[k]
    cov[k] = 100 * (d['end'] - d['start']).sum() / GENOME

covdf = pd.DataFrame([dict(sample=k, stage=('iPSC' if k in ipsc_keys else 'DA neuron'),
                           genotype=('A53T' if 'A53T' in k else 'Corrected'),
                           n_pmd=len(pmd_sets.get(k, ipsc_sets.get(k))), pct_coverage=cov[k])
                      for k in veh_keys + ipsc_keys])
covdf.to_csv("pmd_ipsc_vs_neuron_coverage.csv", index=False)