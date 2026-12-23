#!/usr/bin/env python
"""Produces fs2015_concordance_composition_adjusted.csv.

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
from itertools import combinations

# Load PMD domains
PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))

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
S["stage"] = np.where(S.title.str.contains("fibroblast"), "fibroblast", np.where(S.title.str.contains("DAn"), "neuron (30 d)", "iPSC"))
S["group"] = np.where(S.source.str.contains("LRRK2"), "LRRK2-PD", np.where(S.source.str.contains("idiopathic"), "IPD", "control"))

# Build key for WGBS probe lookup
Mi = M.loc[M.index.intersection(B.index)]
key = pd.DataFrame({"chr": Mi.CpG_chrm.values, "p1": Mi.CpG_beg.values + 1, "probe": Mi.index})

def depth_cols(vals, inp, sea):
    o = {}
    for lab, sel in [("opensea", sea), ("all", np.ones(len(sea), bool))]:
        a_in = np.nanmean(vals[sel & inp]); a_out = np.nanmean(vals[sel & ~inp])
        o[f"in_{lab}"] = a_in; o[f"out_{lab}"] = a_out; o[f"depth_{lab}"] = a_out - a_in
    o["frac_inPMD_opensea_lt06"] = np.nanmean(vals[sea & inp] < 0.6) if np.isfinite(vals[sea & inp]).any() else np.nan
    return o

inp = Mi.inPMD.to_numpy(); sea = Mi.opensea.to_numpy()
res = []
Bo = B.loc[Mi.index]
for j, col in enumerate(B.columns):
    r = depth_cols(Bo[col].to_numpy(), inp, sea)
    r.update(gsm=col, title=S.title[j], stage=S.stage[j], group=S.group[j], cohort="FS-2015 (450K)")
    res.append(r)

# Add WGBS calibration (rep1 and rep2)
wgbs_files = [
    ("Corrected_Vehicle_rep1", raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv.gz")),
    ("A53T_Vehicle_rep1", raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv.gz")),
    ("Corrected_Vehicle_rep2", raw_input("190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv.gz")),
    ("A53T_Vehicle_rep2", raw_input("190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv.gz")),
]
for nm, path in wgbs_files:
    D = pd.read_csv(path, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int32, "X": np.int32})
    D = D[D.chr.isin(key.chr.unique())]
    a = key.merge(D, left_on=["chr", "p1"], right_on=["chr", "pos"], how="left")[["N", "X"]]
    b = key.assign(p2=key.p1 + 1).merge(D, left_on=["chr", "p2"], right_on=["chr", "pos"], how="left")[["N", "X"]]
    N = a.N.fillna(0).to_numpy() + b.N.fillna(0).to_numpy()
    X = a.X.fillna(0).to_numpy() + b.X.fillna(0).to_numpy()
    v = np.where(N >= 5, X / np.maximum(N, 1), np.nan)
    r = depth_cols(v, inp, sea)
    r.update(gsm="", title=f"Original 21 d {nm} (WGBS at 450K CpGs)", stage="original 21 d",
             group=nm.split("_")[0], cohort="this study (WGBS)", probe_cov=np.isfinite(v).mean())
    res.append(r)
    del D

F = pd.DataFrame(res)

# Load GPL5175 platform annotation
P = pd.read_csv(raw_input("GPL5175_table.txt"), sep="\t", skiprows=14,
                usecols=["ID", "gene_assignment"], low_memory=False, on_bad_lines="skip", dtype=str).dropna()
P = P[P.gene_assignment != "---"]
P["gene"] = P.gene_assignment.str.split(" // ").str[1].str.strip()

# Load GSE51922 expression matrix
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

CM = chars(raw_input("GSE51921_series_matrix.txt.gz"))
CE = chars(raw_input("GSE51922_series_matrix.txt.gz"))

with gzip.open(raw_input("GSE51922_series_matrix.txt.gz"), "rt") as fh:
    for l in fh:
        if l.startswith("!series_matrix_table_begin"): break
    E = pd.read_csv(fh, sep="\t", index_col=0, comment="!")
E.index = E.index.astype(str)
E = E.join(P.set_index("ID").gene, how="inner")
G = E.groupby("gene").mean(numeric_only=True)

sets = {"DA": ["TH","DDC","SLC6A3","NR4A2","LMX1B","FOXA2","KCNJ6","SLC18A2","EN1"],
        "neuron": ["MAP2","TUBB3","SYP","STMN2","RBFOX3","SNAP25"],
        "prolif": ["MKI67","TOP2A","CDK1","CCNB1"],
        "progenitor": ["NES","SOX2","VIM","PAX6"],
        "glia": ["GFAP","S100B","AQP4"]}

Z = G.sub(G.mean(1), axis=0).div(G.std(1), axis=0)
sc = pd.DataFrame({k: Z.loc[[g for g in v if g in Z.index]].mean() for k, v in sets.items()})
sc["TH"] = G.loc["TH"]
sc["pid2"] = CE.set_index("!Sample_geo_accession").loc[sc.index, "patient id2"].values

mm = CM[CM["!Sample_title"].str.contains("DAn")][["!Sample_geo_accession", "patient id2"]].rename(columns={"!Sample_geo_accession": "gsm"})
J = F.merge(mm, on="gsm").merge(sc, left_on="patient id2", right_on="pid2")
J["PD"] = (J.group != "control").astype(int)

# Probe-level concordance analysis
probes_in_B = B.columns
neu = J.set_index("gsm")
Bn = B[neu.index].loc[Mi.index]
Y = Bn.to_numpy().T
ok = np.isfinite(Y).all(0); Y = Y[:, ok]; probes = Bn.index[ok]; Mp = Mi.loc[probes]

def ols(cov):
    X = np.column_stack([np.ones(len(neu)), neu.PD.to_numpy()] + [neu[c].to_numpy() for c in cov])
    XtXi = np.linalg.inv(X.T @ X); b = XtXi @ X.T @ Y; r = Y - X @ b; df = X.shape[0] - X.shape[1]
    se = np.sqrt((r**2).sum(0) / df * XtXi[1, 1]); t = b[1] / se
    return b[1], 2 * stats.t.sf(np.abs(t), df)

# Map DMRs to probes
dmr = pd.read_csv(raw_input("original_pair_DMRs_hg38.bed.gz"), sep="\t", header=None, names=["chr","s","e","dir","delta"])
pc, pp = Mp.CpG_chrm.to_numpy(), Mp.CpG_beg.to_numpy()
hit = np.full(len(pp), -1)
for c in np.unique(pc):
    g = dmr[dmr.chr == c].sort_values("s"); ii = np.where(pc == c)[0]
    k = np.searchsorted(g.s.to_numpy(), pp[ii], side="right") - 1
    okk = (k >= 0) & (pp[ii] < g.e.to_numpy()[np.clip(k, 0, None)])
    hit[ii[okk]] = g.index.to_numpy()[k[okk]]
inD = hit >= 0; mdelta = np.where(inD, dmr.delta.reindex(hit.clip(0)).to_numpy(), np.nan)
inP = Mp.inPMD.to_numpy()

models = {"unadjusted": [], "progenitor score": ["progenitor"], "NES-proxy (progenitor+neuron)": ["progenitor", "neuron"]}
rows = []
for nm, cov in models.items():
    d, p = ols(cov)
    for strat, sel in [("DMR in PMD", inD & inP), ("DMR outside PMD", inD & ~inP)]:
        dmp = sel & (p < 0.01) & (np.abs(d) > 0.1)
        agree_dmp = (np.sign(d[dmp]) == np.sign(mdelta[dmp])).mean() if dmp.sum() else np.nan
        agree_all = (np.sign(d[sel]) == np.sign(mdelta[sel])).mean()
        rho = spearmanr(d[sel], mdelta[sel])[0]
        rows.append(dict(model=nm, stratum=strat, n_probes=int(sel.sum()), n_DMP=int(dmp.sum()),
                         agree_DMP=agree_dmp, agree_all=agree_all, rho=rho,
                         binom_p_DMP=stats.binomtest(int((np.sign(d[dmp]) == np.sign(mdelta[dmp])).sum()), int(dmp.sum())).pvalue if dmp.sum() else np.nan))
    rho_all = spearmanr(d[inD], mdelta[inD])[0]
    rows.append(dict(model=nm, stratum="all DMR probes", n_probes=int(inD.sum()),
                     rho=rho_all, agree_all=(np.sign(d[inD]) == np.sign(mdelta[inD])).mean()))
Rc = pd.DataFrame(rows)

out = []
for nm, cov in models.items():
    d, p = ols(cov)
    for strat, sel in [("DMR in PMD", inD & inP), ("DMR outside PMD", inD & ~inP)]:
        for lab, s2 in [("all", sel), ("DMP", sel & (p < 0.01) & (np.abs(d) > 0.1))]:
            pu = (d[s2] > 0).mean(); mu = (mdelta[s2] > 0).mean()
            null = pu*mu + (1-pu)*(1-mu)
            obs = (np.sign(d[s2]) == np.sign(mdelta[s2])).mean()
            out.append(dict(model=nm, stratum=strat, set=lab, n=int(s2.sum()),
                            patient_up=pu, model_hyper=mu, agree=obs, marginal_null=null, excess=obs-null))
Nl = pd.DataFrame(out)

# Label permutation test
sel = inD & inP; Ys = Y[:, sel]; md = mdelta[sel]
prog = neu.progenitor.to_numpy(); neur = neu.neuron.to_numpy()
mr = stats.rankdata(md)

def stat(pdv, cov):
    X = np.column_stack([np.ones(14), pdv] + cov)
    b = np.linalg.lstsq(X, Ys, rcond=None)[0][1]
    return np.corrcoef(stats.rankdata(b), mr)[0, 1]

obs_lab = neu.PD.to_numpy()
res_perm = {}
for nm, cov in [("unadjusted", []), ("progenitor", [prog])]:
    o = stat(obs_lab, cov); null = []
    for ctrl in combinations(range(14), 4):
        v = np.ones(14); v[list(ctrl)] = 0; null.append(stat(v, cov))
    null = np.array(null)
    res_perm[nm] = (o, (null >= o).mean(), np.percentile(null, 95))
    if nm == "unadjusted":  # distribution plotted in Figure 4C (observed grouping listed first)
        is_obs = np.isclose(null, o, rtol=0, atol=1e-12); order = np.r_[np.flatnonzero(is_obs), np.flatnonzero(~is_obs)]
        pd.DataFrame({"assignment": np.arange(len(null)), "rho_inPMD": null[order], "is_observed_grouping": is_obs[order]}).to_csv("fs2015_line_label_permutation.csv", index=False)

perm_tbl = pd.DataFrame([dict(test="in-PMD DMR probes, PD vs control rho with model delta",
                               adjustment=k, rho=v[0], exact_perm_p=v[1], null_95th=v[2], n_relabelings=1001)
                          for k, v in res_perm.items()])

pd.concat([Rc.assign(table="concordance"), Nl.assign(table="marginal_null"),
           perm_tbl.assign(table="label_permutation")]).to_csv("fs2015_concordance_composition_adjusted.csv", index=False)