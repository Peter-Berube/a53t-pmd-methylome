#!/usr/bin/env python
"""Produces external_wgbs_timecourse_pmd_summary.csv.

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

R = pd.read_csv(raw_input("ext_timecourse_results.csv"))
day = {"iPSC": "0", "NPC": "~12 (rosette NPC)", "early neuron": "~26 (NPC + 14 d)", "ventral NPC": "15", "interneuron": "35", "cortical neuron": "40", "NGN2 neuron": "14 (NGN2 induction)"}
R["culture_day"] = R.stage.map(day)
g = R.groupby(["series", "stage"], sort=False).agg(n=("in_PMD", "size"), in_PMD=("in_PMD", "mean"), out_PMD=("out_PMD", "mean"), depth=("depth", "mean"), depth_sd=("depth", "std"), pm_bins_inPMD=("frac_bins_lt06_inPMD", "mean")).round(3)
R.to_csv("external_wgbs_timecourse_pmd_summary.csv", index=False)