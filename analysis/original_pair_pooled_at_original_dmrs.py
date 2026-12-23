#!/usr/bin/env python
"""Produces original_pair_pooled_at_original_dmrs.csv.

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

import numpy as np
import pandas as pd

CH = [f"chr{i}" for i in range(1, 23)]
dmr = pd.read_csv(raw_input("original_pair_DMRs_hg38.bed.gz"), sep="\t", header=None, names=["chr", "s", "e", "dir", "delta"])

ivs = {c: (g.s.to_numpy(), g.e.to_numpy(), (g.dir == "hyper").to_numpy()) for c, g in dmr.sort_values(["chr", "s"]).groupby("chr")}

files = {
    "Corrected_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz"),
    "Corrected_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz"),
    "A53T_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz"),
    "A53T_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz"),
}

rowsA = []
for nm, path in files.items():
    D = pd.read_csv(path, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int32, "X": np.int32})
    acc = {"hyper": [0, 0], "hypo": [0, 0]}
    for c, g in D.groupby("chr", sort=False):
        if c not in ivs:
            continue
        s, e, hyp = ivs[c]
        p = g.pos.to_numpy() - 1
        k = np.searchsorted(s, p, side="right") - 1
        ok = (k >= 0) & (p < e[np.clip(k, 0, None)])
        kk = k[ok]
        x = g.X.to_numpy()[ok]
        n = g.N.to_numpy()[ok]
        for lab, m in [("hyper", hyp[kk]), ("hypo", ~hyp[kk])]:
            acc[lab][0] += int(x[m].sum())
            acc[lab][1] += int(n[m].sum())
    rowsA.append(dict(library=nm, hyper=acc["hyper"][0] / acc["hyper"][1], hypo=acc["hypo"][0] / acc["hypo"][1]))
    del D

OA = pd.DataFrame(rowsA)
print(OA.round(4).to_string(index=False))
print(dmr.dir.value_counts().to_dict())
OA.to_csv("original_pair_pooled_at_original_dmrs.csv", index=False)