#!/usr/bin/env python
"""Produces fs2015_concordance_by_group_and_line.csv.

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
from scipy import stats
from scipy.stats import spearmanr
import statsmodels.formula.api as smf

# Load data
PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))
S2 = pd.read_csv(raw_input("Supplementary_Data_S2.csv"))
F = pd.read_csv(raw_input("fs2015_450k_pmd_depth_with_calibration.csv"))

# Load HM450 manifest
M = pd.read_csv(raw_input("HM450.hg38.manifest.tsv.gz"), sep="\t", usecols=["CpG_chrm", "CpG_beg", "Probe_ID", "mapQ_A"], low_memory=False)
M = M[M.Probe_ID.str.startswith("cg") & M.CpG_chrm.isin([f"chr{i}" for i in range(1, 23)]) & (M.mapQ_A >= 30)].set_index("Probe_ID")

# Load CpG islands
cgi = pd.read_csv(raw_input("cpgIslandExt.txt.gz"), sep="\t", header=None, usecols=[1, 2, 3], names=["chr", "s", "e"])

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

# Load GSE51921 series matrix
meta = {}
with gzip.open(raw_input("GSE51921_series_matrix.txt.gz"), "rt") as fh:
    for l in fh:
        if l.startswith("!Sample_title"): meta["title"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_source_name_ch1"): meta["source"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_geo_accession"): meta["gsm"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!series_matrix_table_begin"): break
    B = pd.read_csv(fh, sep="\t", index_col=0, comment="!", low_memory=False)
B = B.apply(pd.to_numeric, errors="coerce")
S = pd.DataFrame(meta)
S["stage"] = np.where(S.title.str.contains("fibroblast"), "fibroblast", np.where(S.title.str.contains("DAn"), "neuron (30 d)", "iPSC"))
S["group"] = np.where(S.source.str.contains("LRRK2"), "LRRK2-PD", np.where(S.source.str.contains("idiopathic"), "IPD", "control"))

# Load GSE51922 series matrix
def chars(fn):
    out = {}
    with gzip.open(fn, "rt") as fh:
        for l in fh:
            if l.startswith("!Sample_characteristics_ch1") or l.startswith("!Sample_geo_accession") or l.startswith("!Sample_title"):
                v = [x.strip('"\n') for x in l.split("\t")[1:]]
                k = v[0].split(":")[0] if l.startswith("!Sample_char") else l.split("\t")[0]
                out[k] = [x.split(": ", 1)[-1] for x in v] if l.startswith("!Sample_char") else v
            if l.startswith("!series_matrix_table_begin"): break
    return pd.DataFrame(out)

CE = chars(raw_input("GSE51922_series_matrix.txt.gz"))

# Load GPL5175 platform table
P = pd.read_csv(raw_input("GPL5175_table.txt"), sep="\t", skiprows=14, usecols=["ID", "gene_assignment"], low_memory=False, on_bad_lines="skip", dtype=str).dropna()
P = P[P.gene_assignment != "---"]
P["gene"] = P.gene_assignment.str.split(" // ").str[1].str.strip()

with gzip.open(raw_input("GSE51922_series_matrix.txt.gz"), "rt") as fh:
    for l in fh:
        if l.startswith("!series_matrix_table_begin"): break
    E = pd.read_csv(fh, sep="\t", index_col=0, comment="!")
E.index = E.index.astype(str)
E = E.join(P.set_index("ID").gene, how="inner")
G = E.groupby("gene").mean(numeric_only=True)

sets = {"DA": ["TH","DDC","SLC6A3","NR4A2","LMX1B","FOXA2","KCNJ6","SLC18A2","EN1"], "neuron": ["MAP2","TUBB3","SYP","STMN2","RBFOX3","SNAP25"],
        "prolif": ["MKI67","TOP2A","CDK1","CCNB1"], "progenitor": ["NES","SOX2","VIM","PAX6"], "glia": ["GFAP","S100B","AQP4"]}

Z = G.sub(G.mean(1), axis=0).div(G.std(1), axis=0)
sc = pd.DataFrame({k: Z.loc[[g for g in v if g in Z.index]].mean() for k, v in sets.items()})
sc["TH"] = G.loc["TH"]
sc["pid2"] = CE.set_index("!Sample_geo_accession").loc[sc.index, "patient id2"].values

S2 = chars(raw_input("GSE51921_series_matrix.txt.gz"))
mm = S2[S2["!Sample_title"].str.contains("DAn")][["!Sample_geo_accession", "patient id2"]].rename(columns={"!Sample_geo_accession": "gsm"})
J = F.merge(mm, on="gsm").merge(sc, left_on="patient id2", right_on="pid2")
J["PD"] = (J.group != "control").astype(int)

# Build probe data
Mi = M.loc[M.index.intersection(B.index)]
Bo = B.loc[Mi.index]
inp = Mi.inPMD.to_numpy(); sea = Mi.opensea.to_numpy()

# Load original DMRs
dmr = pd.read_csv(raw_input("original_pair_DMRs_hg38.bed.gz"), sep="\t", header=None, names=["chr","s","e","dir","delta"])

pc, pp = Mi.CpG_chrm.to_numpy(), Mi.CpG_beg.to_numpy()
hit = np.full(len(pp), -1)
for c in np.unique(pc):
    g = dmr[dmr.chr == c].sort_values("s"); ii = np.where(pc == c)[0]
    k = np.searchsorted(g.s.to_numpy(), pp[ii], side="right") - 1; okk = (k >= 0) & (pp[ii] < g.e.to_numpy()[np.clip(k, 0, None)])
    hit[ii[okk]] = g.index.to_numpy()[k[okk]]
inD = hit >= 0; mdelta = np.where(inD, dmr.delta.reindex(hit.clip(0)).to_numpy(), np.nan)
inP = Mi.inPMD.to_numpy()

neu = J.set_index("gsm")
probes_ok = Mi.index.intersection(B.columns)
Bn = B[neu.index].loc[Mi.index]
Y = Bn.to_numpy().T
ok = np.isfinite(Y).all(0); Y = Y[:, ok]; probes = Bn.index[ok]; Mp = Mi.loc[probes]
inp2 = Mp.inPMD.to_numpy()
hit2 = np.full(len(probes), -1)
pc2, pp2 = Mp.CpG_chrm.to_numpy(), Mp.CpG_beg.to_numpy()
for c in np.unique(pc2):
    g = dmr[dmr.chr == c].sort_values("s"); ii = np.where(pc2 == c)[0]
    k = np.searchsorted(g.s.to_numpy(), pp2[ii], side="right") - 1; okk = (k >= 0) & (pp2[ii] < g.e.to_numpy()[np.clip(k, 0, None)])
    hit2[ii[okk]] = g.index.to_numpy()[k[okk]]
inD2 = hit2 >= 0; mdelta2 = np.where(inD2, dmr.delta.reindex(hit2.clip(0)).to_numpy(), np.nan)
inP2 = inp2

def ols(cov):
    X = np.column_stack([np.ones(len(neu)), neu.PD.to_numpy()] + [neu[c].to_numpy() for c in cov])
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ Y; r = Y - X @ b; df = X.shape[0] - X.shape[1]
    se = np.sqrt((r**2).sum(0) / df * XtXi[1, 1]); t = b[1] / se
    return b[1], 2 * stats.t.sf(np.abs(t), df)

Ys = Y[:, inD2 & inP2]; md = mdelta2[inD2 & inP2]
out_sel = inD2 & ~inP2; Yout = Y[:, out_sel]; md_out = mdelta2[out_sel]

grp_arr = neu.group.to_numpy()
ctrl_mean = Ys[grp_arr == "control"].mean(0)
ctrl_out = Yout[grp_arr == "control"].mean(0)

def agree_stats(d, m):
    pu = (d > 0).mean(); mu = (m > 0).mean(); null = pu*mu + (1-pu)*(1-mu); obs = (np.sign(d) == np.sign(m)).mean()
    return obs, null, spearmanr(d, m)[0]

rows = []
for g_ in ["IPD", "LRRK2-PD"]:
    d = Ys[grp_arr == g_].mean(0) - ctrl_mean; o, n_, r_ = agree_stats(d, md)
    do = Yout[grp_arr == g_].mean(0) - ctrl_out; oo, no, ro = agree_stats(do, md_out)
    rows.append(dict(unit=f"{g_} group vs controls", n_lines=int((grp_arr == g_).sum()), agree_inPMD=o, null_inPMD=n_, rho_inPMD=r_, agree_outPMD=oo, null_outPMD=no, rho_outPMD=ro))
for i in np.where(grp_arr != "control")[0]:
    d = Ys[i] - ctrl_mean; o, n_, r_ = agree_stats(d, md); do = Yout[i] - ctrl_out; oo, no, ro = agree_stats(do, md_out)
    rows.append(dict(unit=neu.index[i] + " " + neu["patient id2"].iloc[i], group=grp_arr[i], agree_inPMD=o, null_inPMD=n_, rho_inPMD=r_, agree_outPMD=oo, null_outPMD=no, rho_outPMD=ro))

PL = pd.DataFrame(rows)
print(PL.round(3).to_string(index=False))
lines = PL[PL.unit.str.startswith("GSM")]
print("PD lines with rho_inPMD>0:", int((lines.rho_inPMD > 0).sum()), "/", len(lines), "| agree>null:", int((lines.agree_inPMD > lines.null_inPMD).sum()), "| rho_out>0:", int((lines.rho_outPMD > 0).sum()))
print("sign test p (10/10 or k/10):", stats.binomtest(int((lines.rho_inPMD > 0).sum()), len(lines)).pvalue)
PL.to_csv("fs2015_concordance_by_group_and_line.csv", index=False)