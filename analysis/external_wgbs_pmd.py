#!/usr/bin/env python
"""Methylation inside and outside the PMDs of the original corrected neurons in published WGBS data.

Usage:
    python external_wgbs_pmd.py <pmd_domain_fate_properties.csv> <results.csv> <samples.json> [<hg38ToHg19.over.chain.gz>]

Each sample in the JSON list ([name, series, stage, layout, build, URL]; see external_wgbs_samples.json)
is downloaded from GEO, summarized and deleted again. For every sample the script reports the
read-weighted CpG methylation inside and outside the PMDs (autosomes), the mean methylation of CpGs
with at least 5 reads, and the fraction of 10-kb bins below 0.6. For hg19 samples the PMDs are lifted
from GRCh38 with pyliftover; the chain file (UCSC hg38ToHg19.over.chain.gz) is the optional fourth
argument (default ref/hg38ToHg19.over.chain.gz). Results are appended, so an interrupted run resumes.
external_wgbs_timecourse_pmd_summary.py adds the culture-day labels to the results table
(the results of the run used in the paper are in data/intermediate/ext_timecourse_results.csv).
"""
import os, sys, gzip, json, time, requests, numpy as np, pandas as pd

if len(sys.argv) < 4:
    sys.exit(__doc__)
PMD = pd.read_csv(sys.argv[1])            # pmd_domain_fate_properties.csv (hg38, 0-based starts)
OUT = sys.argv[2]
SAMPLES = json.load(open(sys.argv[3]))    # list of [name, series, stage, fmt, build, url]
CHROMS = [f"chr{i}" for i in range(1, 23)]
BIN = 10_000; NB = 25_000                 # 10-kb bins, up to 250 Mb per chromosome

def lift_to_hg19(df):
    from pyliftover import LiftOver
    lo = LiftOver(sys.argv[4] if len(sys.argv) > 4 else "ref/hg38ToHg19.over.chain.gz")
    rows = []
    for c, s, e in df[["chr", "start", "end"]].itertuples(index=False):
        a = lo.convert_coordinate(c, int(s)); b = lo.convert_coordinate(c, int(e) - 1)
        if a and b and a[0][0] == c and b[0][0] == c:
            s2, e2 = sorted((a[0][1], b[0][1] + 1))
            if 0.8 < (e2 - s2) / (e - s) < 1.25: rows.append((c, s2, e2))
    return pd.DataFrame(rows, columns=["chr", "start", "end"])

DOM = {"hg38": PMD[["chr", "start", "end"]].copy()}
def domains(build):
    if build not in DOM: DOM[build] = lift_to_hg19(DOM["hg38"])
    return {c: g.sort_values("start")[["start", "end"]].to_numpy() for c, g in DOM[build].groupby("chr")}

done = set(pd.read_csv(OUT).sample_name) if os.path.exists(OUT) else set()
for name, series, stage, fmt, build, url in SAMPLES:
    if name in done: continue
    t0 = time.time(); fn = f"tmp_{name}.gz"
    if not os.path.exists(fn + ".ok"):
        with requests.get(url, stream=True, timeout=600) as r:
            r.raise_for_status()
            with open(fn, "wb") as fh:
                for ch in r.iter_content(1 << 22): fh.write(ch)
        open(fn + ".ok", "w").close()
    D = domains(build)
    acc = dict(in_m=0, in_t=0, out_m=0, out_t=0, n_in=0, n_out=0, cov5_sum=0.0, cov5_n=0)
    bm = {c: np.zeros(NB) for c in CHROMS}; bt = {c: np.zeros(NB) for c in CHROMS}; bin_in = {c: np.zeros(NB, bool) for c in CHROMS}
    for c, iv in D.items():
        if c in bin_in:
            for s, e in iv: bin_in[c][s // BIN: (e - 1) // BIN + 1] = True
    skip = 0
    reader = pd.read_csv(fn, sep="\t", header=None, skiprows=skip, usecols=[0, 1, 4, 5], names=["chr", "pos", "m", "u"],
                         dtype={"chr": str}, chunksize=5_000_000, on_bad_lines="skip")
    for ck in reader:
        for col in ["pos", "m", "u"]: ck[col] = pd.to_numeric(ck[col], errors="coerce")
        ck = ck.dropna().astype({"pos": np.int64, "m": np.int64, "u": np.int64})
        ck = ck[(ck.m >= 0) & (ck.u >= 0) & (ck.m + ck.u <= 2000) & (ck.pos >= 0)]
        if not ck.chr.iloc[0].startswith("chr"): ck["chr"] = "chr" + ck.chr
        ck = ck[ck.chr.isin(CHROMS)]
        if fmt == "bismark": ck["pos"] = ck.pos - 1
        t = (ck.m + ck.u).to_numpy(); m = ck.m.to_numpy(); ok = t > 0
        lev = np.where(ok, m / np.maximum(t, 1), 0)
        sel5 = t >= 5; acc["cov5_sum"] += lev[sel5].sum(); acc["cov5_n"] += int(sel5.sum())
        for c, g in ck.groupby("chr").groups.items():
            ii = ck.index.get_indexer(g)
            p = ck.pos.to_numpy()[ii]; tt = t[ii]; mm = m[ii]
            iv = D.get(c)
            if iv is not None and len(iv):
                k = np.searchsorted(iv[:, 0], p, side="right") - 1
                inn = (k >= 0) & (p < iv[np.clip(k, 0, None), 1])
            else: inn = np.zeros(len(p), bool)
            acc["in_m"] += int(mm[inn].sum()); acc["in_t"] += int(tt[inn].sum()); acc["n_in"] += int(inn.sum())
            acc["out_m"] += int(mm[~inn].sum()); acc["out_t"] += int(tt[~inn].sum()); acc["n_out"] += int((~inn).sum())
            b = np.clip(p // BIN, 0, NB - 1)
            np.add.at(bm[c], b, mm); np.add.at(bt[c], b, tt)
    os.remove(fn); os.remove(fn + ".ok")
    allm = np.concatenate([bm[c] for c in CHROMS]); allt = np.concatenate([bt[c] for c in CHROMS]); allin = np.concatenate([bin_in[c] for c in CHROMS])
    good = allt >= 200; lv = allm[good] / allt[good]; gin = allin[good]
    row = dict(sample_name=name, series=series, stage=stage, build=build,
               in_PMD=acc["in_m"] / acc["in_t"], out_PMD=acc["out_m"] / acc["out_t"],
               mean_cov5=acc["cov5_sum"] / acc["cov5_n"], cpgs_in=acc["n_in"], cpgs_out=acc["n_out"],
               bins_used=int(good.sum()), frac_bins_lt06=float((lv < 0.6).mean()), frac_bins_lt06_inPMD=float((lv[gin] < 0.6).mean()),
               frac_bins_lt06_outPMD=float((lv[~gin] < 0.6).mean()), minutes=round((time.time() - t0) / 60, 1))
    row["depth"] = row["out_PMD"] - row["in_PMD"]
    pd.DataFrame([row]).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False)
    print("done", name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
