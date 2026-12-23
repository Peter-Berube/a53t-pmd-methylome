#!/usr/bin/env python
"""Produces fs2015_450k_pmd_depth_with_calibration.csv.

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

import gzip, numpy as np, pandas as pd

# --- GSE51921 matrix
meta, rows = {}, []
with gzip.open(raw_input("GSE51921_series_matrix.txt.gz"), "rt") as fh:
    for l in fh:
        if l.startswith("!Sample_title"): meta["title"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_source_name_ch1"): meta["source"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_geo_accession"): meta["gsm"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!series_matrix_table_begin"): break
    B = pd.read_csv(fh, sep="\t", index_col=0, comment="!", low_memory=False)
B = B.apply(pd.to_numeric, errors="coerce")
S = pd.DataFrame(meta)
S["stage"] = np.where(S.source.str.contains("neuron"), "neuron", np.where(S.source.str.contains("IPSC"), "iPSC", "fibroblast"))
S["group"] = np.where(S.source.str.contains("LRRK2"), "LRRK2-PD", np.where(S.source.str.contains("idiopathic"), "IPD", "control"))
S["stage"] = np.where(S.title.str.contains("fibroblast"), "fibroblast", np.where(S.title.str.contains("DAn"), "neuron (30 d)", "iPSC"))

# --- manifest hg38 + CGI + PMD
M = pd.read_csv(raw_input("HM450.hg38.manifest.tsv.gz"), sep="\t", usecols=["CpG_chrm", "CpG_beg", "Probe_ID", "mapQ_A"], low_memory=False)
M = M[M.Probe_ID.str.startswith("cg") & M.CpG_chrm.isin([f"chr{i}" for i in range(1, 23)]) & (M.mapQ_A >= 30)].set_index("Probe_ID")
cgi = pd.read_csv(raw_input("cpgIslandExt.txt.gz"), sep="\t", header=None, usecols=[1, 2, 3], names=["chr", "s", "e"])
PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))

def in_iv(chrs, pos, df, c0, s0, e0, pad=0):
    out = np.zeros(len(pos), bool)
    for c in np.unique(chrs):
        g = df[df[c0] == c].sort_values(s0)
        if g.empty: continue
        s = g[s0].to_numpy() - pad; e = g[e0].to_numpy() + pad; e = np.maximum.accumulate(e)
        ii = np.where(chrs == c)[0]; k = np.searchsorted(s, pos[ii], side="right") - 1
        out[ii] = (k >= 0) & (pos[ii] < e[np.clip(k, 0, None)])
    return out

chrs = M.CpG_chrm.to_numpy(); pos = M.CpG_beg.to_numpy()
M["opensea"] = ~in_iv(chrs, pos, cgi, "chr", "s", "e", pad=4000)
M["inPMD"] = in_iv(chrs, pos, PMDd, "chr", "start", "end")

Mi = M.loc[M.index.intersection(B.index)]
Bo = B.loc[Mi.index]

def depth_cols(vals, inp, sea):
    o = {}
    for lab, sel in [("opensea", sea), ("all", np.ones(len(sea), bool))]:
        a_in = np.nanmean(vals[sel & inp]); a_out = np.nanmean(vals[sel & ~inp])
        o[f"in_{lab}"] = a_in; o[f"out_{lab}"] = a_out; o[f"depth_{lab}"] = a_out - a_in
    o["frac_inPMD_opensea_lt06"] = np.nanmean(vals[sea & inp] < 0.6) if np.isfinite(vals[sea & inp]).any() else np.nan
    return o

inp = Mi.inPMD.to_numpy(); sea = Mi.opensea.to_numpy()
res = []
for j, col in enumerate(B.columns):
    r = depth_cols(Bo[col].to_numpy(), inp, sea); r.update(gsm=col, title=S.title[j], stage=S.stage[j], group=S.group[j], cohort="FS-2015 (450K)"); res.append(r)

# --- WGBS calibration at the same probe CpGs
key = pd.DataFrame({"chr": Mi.CpG_chrm.values, "p1": Mi.CpG_beg.values + 1, "probe": Mi.index})
wgbs_files = [
    ("Corrected_Vehicle_rep1", raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz")),
    ("A53T_Vehicle_rep1", raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz")),
    ("Corrected_Vehicle_rep2", raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz")),
    ("A53T_Vehicle_rep2", raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz")),
]
for nm, path in wgbs_files:
    D = pd.read_csv(path, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int32, "X": np.int32})
    D = D[D.chr.isin(key.chr.unique())]
    a = key.merge(D, left_on=["chr", "p1"], right_on=["chr", "pos"], how="left")[["probe", "N", "X"]]
    b = key.assign(p2=key.p1 + 1).merge(D, left_on=["chr", "p2"], right_on=["chr", "pos"], how="left")[["probe", "N", "X"]]
    N = a.N.fillna(0).to_numpy() + b.N.fillna(0).to_numpy(); X = a.X.fillna(0).to_numpy() + b.X.fillna(0).to_numpy()
    v = np.where(N >= 5, X / np.maximum(N, 1), np.nan)
    r = depth_cols(v, inp, sea); r.update(gsm="", title=f"Original 21 d {nm} (WGBS at 450K CpGs)", stage="original 21 d", group=nm.split("_")[0], cohort="this study (WGBS)", probe_cov=np.isfinite(v).mean()); res.append(r)
    del D

F = pd.DataFrame(res)
F.to_csv("fs2015_450k_pmd_depth_with_calibration.csv", index=False)