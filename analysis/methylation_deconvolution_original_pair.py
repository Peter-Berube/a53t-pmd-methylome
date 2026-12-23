#!/usr/bin/env python
"""Produces methylation_deconvolution_original_pair.csv.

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

PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))

CH = [f"chr{i}" for i in range(1, 23)]

def in_iv(chrs, pos, df, c0, s0, e0, pad=0):
    out = np.zeros(len(pos), bool)
    for c in np.unique(chrs):
        g = df[df[c0] == c].sort_values(s0)
        if g.empty: continue
        s = g[s0].to_numpy() - pad; e = g[e0].to_numpy() + pad; e = np.maximum.accumulate(e)
        ii = np.where(chrs == c)[0]; k = np.searchsorted(s, pos[ii], side="right") - 1
        out[ii] = (k >= 0) & (pos[ii] < e[np.clip(k, 0, None)])
    return out

BINW = 1000

def bin_sums(chrs, pos0, m, t):
    out = {}
    for c in CH:
        sel = chrs == c
        if not sel.any(): continue
        b = pos0[sel] // BINW; n = int(b.max()) + 1
        out[c] = (np.bincount(b, weights=m[sel], minlength=n), np.bincount(b, weights=t[sel], minlength=n))
    return out

BS = {}
file_map = {
    "Corrected_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz"),
    "Corrected_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz"),
    "A53T_Vehicle_rep1": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz"),
    "A53T_Vehicle_rep2": raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz"),
}
for nm, path in file_map.items():
    D = pd.read_csv(path, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int32, "X": np.int32})
    BS[nm] = bin_sums(D.chr.to_numpy(), D.pos.to_numpy() - 1, D.X.to_numpy().astype(float), D.N.to_numpy().astype(float))
    del D

for nm, path in [("VNPC1", raw_input("VNPC1.bg.tab.gz")),
                  ("DIN1", raw_input("DIN1.bg.tab.gz"))]:
    D = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 4, 5], names=["chr", "pos", "m", "u"], dtype={"chr": str})
    BS[nm] = bin_sums(D.chr.to_numpy(), D.pos.to_numpy(), D.m.to_numpy().astype(float), (D.m + D.u).to_numpy().astype(float))
    del D

rows = []
for c in CH:
    L = min(len(BS[k][c][0]) for k in BS)
    df = pd.DataFrame({"chr": c, "bin": np.arange(L)})
    for k in BS:
        df[k + "_m"] = BS[k][c][0][:L]
        df[k + "_t"] = BS[k][c][1][:L]
    rows.append(df)
BB = pd.concat(rows, ignore_index=True)

mid = BB.bin.to_numpy() * BINW + BINW // 2
BB["inPMD"] = in_iv(BB.chr.to_numpy(), mid, PMDd, "chr", "start", "end")

lv = {}
for k in ["Corrected_Vehicle_rep1", "Corrected_Vehicle_rep2", "A53T_Vehicle_rep1", "A53T_Vehicle_rep2", "VNPC1", "DIN1"]:
    t = BB[k + "_t"].to_numpy()
    lv[k] = np.where(t >= 15, BB[k + "_m"].to_numpy() / np.maximum(t, 1), np.nan)

L_ = pd.DataFrame(lv)
L_["inPMD"] = BB.inPMD.values
good = L_.notna().all(1) & ~L_.inPMD
diff = L_.DIN1 - L_.VNPC1

res_d = []
for cls, sel in [("neuron-hypomethylated (D-IN low, NPC high)", good & (diff <= -0.5)),
                 ("progenitor-hypomethylated (NPC low, D-IN high)", good & (diff >= 0.5))]:
    sub = L_[sel]
    for k in ["Corrected_Vehicle_rep1", "Corrected_Vehicle_rep2", "A53T_Vehicle_rep1", "A53T_Vehicle_rep2"]:
        score = ((sub[k] - sub.VNPC1) / (sub.DIN1 - sub.VNPC1)).clip(-0.5, 1.5)
        res_d.append(dict(bin_class=cls, library=k, n_bins=len(sub), mean_meth=sub[k].mean(),
                          npc=sub.VNPC1.mean(), din=sub.DIN1.mean(), neuron_likeness=score.mean()))

Rd = pd.DataFrame(res_d)
Rd.to_csv("methylation_deconvolution_original_pair.csv", index=False)