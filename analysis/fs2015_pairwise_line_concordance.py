#!/usr/bin/env python
"""Produces fs2015_pairwise_line_concordance.csv.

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

import gzip
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Global state
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")
    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


CH = [f"chr{i}" for i in range(1, 23)]
PMDd = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))
dmr = pd.read_csv(raw_input("original_pair_DMRs_hg38.bed.gz"), sep="\t", header=None, names=["chr", "s", "e", "dir", "delta"])


def in_iv(chrs, pos, df, c0, s0, e0):
    out = np.zeros(len(pos), bool)
    for c in np.unique(chrs):
        g = df[df[c0] == c].sort_values(s0)
        if g.empty:
            continue
        s = g[s0].to_numpy(); e = np.maximum.accumulate(g[e0].to_numpy()); ii = np.where(chrs == c)[0]
        k = np.searchsorted(s, pos[ii], side="right") - 1; out[ii] = (k >= 0) & (pos[ii] < e[np.clip(k, 0, None)])
    return out


meta = {}
with gzip.open(raw_input("GSE51921_series_matrix.txt.gz"), "rt") as fh:
    for l in fh:
        if l.startswith("!Sample_title"):
            meta["title"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!Sample_source_name_ch1"):
            meta["source"] = [x.strip('"\n') for x in l.split("\t")[1:]]
        if l.startswith("!series_matrix_table_begin"):
            break
    B = pd.read_csv(fh, sep="\t", index_col=0, comment="!", low_memory=False).apply(pd.to_numeric, errors="coerce")
S = pd.DataFrame(meta, index=B.columns)
S = S[S.title.str.contains("DAn")]
S["group"] = np.where(S.source.str.contains("LRRK2"), "LRRK2-PD", np.where(S.source.str.contains("idiopathic"), "IPD", "control"))

M = pd.read_csv(raw_input("HM450.hg38.manifest.tsv.gz"), sep="\t", usecols=["CpG_chrm", "CpG_beg", "Probe_ID", "mapQ_A"], low_memory=False)
M = M[M.Probe_ID.str.startswith("cg") & M.CpG_chrm.isin(CH) & (M.mapQ_A >= 30)].set_index("Probe_ID")
Mi = M.loc[M.index.intersection(B.index)]
Yn = B.loc[Mi.index, S.index]
ok = Yn.notna().all(1)
Yn = Yn[ok]
Mp = Mi[ok]

pc, pp = Mp.CpG_chrm.to_numpy(), Mp.CpG_beg.to_numpy()
hit = np.full(len(pp), -1)
for c in np.unique(pc):
    g = dmr[dmr.chr == c].sort_values("s")
    ii = np.where(pc == c)[0]
    k = np.searchsorted(g.s.to_numpy(), pp[ii], side="right") - 1
    okk = (k >= 0) & (pp[ii] < g.e.to_numpy()[np.clip(k, 0, None)])
    hit[ii[okk]] = g.index.to_numpy()[k[okk]]
inD = hit >= 0
md = dmr.delta.reindex(hit.clip(0)).to_numpy()
inP = in_iv(pc, pp, PMDd, "chr", "start", "end")
sel = inD & inP
out = inD & ~inP
Y = Yn.to_numpy().T
grp = S.group.to_numpy()
ci = np.where(grp == "control")[0]
pi = np.where(grp != "control")[0]

rho = lambda d, s_: spearmanr(d[s_], md[s_])[0]

pairs = np.array([[rho(Y[p] - Y[c], sel) for c in ci] for p in pi])
pairs_out = np.array([[rho(Y[p] - Y[c], out) for c in ci] for p in pi])

tt = S.title.str.replace("genomic DNA from IPSC-derived DAn ", "")
rowsP = [dict(comparison="PD line vs single control line", line_a=tt.iloc[p], line_b=tt.iloc[c], rho_inPMD=pairs[i, j], rho_outPMD=pairs_out[i, j]) for i, p in enumerate(pi) for j, c in enumerate(ci)]
rowsP += [dict(comparison="control line vs control line", line_a=tt.iloc[a], line_b=tt.iloc[b], rho_inPMD=rho(Y[a] - Y[b], sel), rho_outPMD=rho(Y[a] - Y[b], out)) for i, a in enumerate(ci) for b in ci[i+1:]]
rowsP += [dict(comparison="control line vs mean of other controls", line_a=tt.iloc[c], line_b="other 3 controls", rho_inPMD=rho(Y[c] - Y[[x for x in ci if x != c]].mean(0), sel), rho_outPMD=rho(Y[c] - Y[[x for x in ci if x != c]].mean(0), out)) for c in ci]
PP = pd.DataFrame(rowsP)
PP.to_csv("fs2015_pairwise_line_concordance.csv", index=False)
print(PP.groupby("comparison").rho_inPMD.agg(["count", "min", "max", lambda x: (x > 0).sum()]).round(3).to_string())