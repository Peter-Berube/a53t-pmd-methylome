#!/usr/bin/env python
"""Produces soloWCGW_pmd_with_isogenic_pair.csv.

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

fs = pd.read_csv(raw_input("pd_450k_soloWCGW_projection.csv"))[['sample','cond','pmd_sw']]
fs['platform'] = '450K'
fs['scope'] = 'all_solo_WCGW_in_PMD'

ours = pd.DataFrame([
    dict(sample='A53T_Veh1', cond='A53T', pmd_sw=0.3638, platform='WGBS', scope='all_solo_WCGW_in_PMD'),
    dict(sample='A53T_Veh2', cond='A53T', pmd_sw=0.3633, platform='WGBS', scope='all_solo_WCGW_in_PMD'),
    dict(sample='Corr_Veh1', cond='Isogenic ctrl', pmd_sw=0.1847, platform='WGBS', scope='all_solo_WCGW_in_PMD'),
    dict(sample='Corr_Veh2', cond='Isogenic ctrl', pmd_sw=0.1842, platform='WGBS', scope='all_solo_WCGW_in_PMD'),
])

combined = pd.concat([fs, ours], ignore_index=True)
combined.to_csv("soloWCGW_pmd_with_isogenic_pair.csv", index=False)

combined['scope'] = combined['platform'].map({
    '450K': 'array-probe solo-WCGW in PMD',
    'WGBS': 'genome-wide solo-WCGW in PMD'
})
combined.to_csv("soloWCGW_pmd_with_isogenic_pair.csv", index=False)