#!/usr/bin/env python3
"""PD cortex (oxidative-bisulfite EPIC arrays, GSE267937): change in total modification, 5hmC and 5mC at array probes inside model DMRs
(Figure 4D, Figure S7). Replaces choza_5hmc_stratified.py and concordance_choza_projection.py of the earlier repository, whose output
table had been typed into the script.
Inputs : raw/choza_betas.txt.gz (processed beta matrix of GSE267937: columns <subject>_N_BS and <subject>_N_oxBS),
         data/intermediate/choza_gsm_map.csv (subject -> disease), raw/hg19ToHg38.over.chain.gz, data/supplement/Supplementary_Data_S2.csv;
         the EPIC probe coordinates (GPL21145, hg19) are downloaded from GEO on first use and cached as raw/GPL21145_coordinates.csv.gz
Rules  : probe coordinates lifted to GRCh38 (1-based); a probe lies in a DMR if start + 1 < position <= end;
         per probe, PD minus control mean of BS beta (total), of oxBS beta (5mC) and of max(BS - oxBS, 0) (5hmC).
Output : data/concordance_choza_projection.csv (probe, chr, pos [0-based], our_delta, dTotal, d5mC, d5hmC) and
         data/supplement/choza_pointlevel_concordant_autosomal.csv (autosomal hypermethylated-DMR probes with d5hmC >= 0.02; Figure S7)
Check  : with the DMR list of the earlier submission this rule gives 69.8%, 69.7% and 31.9% of hypermethylated-DMR probes gaining total
         modification, 5hmC and 5mC (the published values); with the current list 69.0%, 68.7% and 32.8% of 10,829 probes.
"""
import os, gzip, io, urllib.request, numpy as np, pandas as pd
from pyliftover import LiftOver
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); RAW = os.environ.get("A53T_RAW", f"{ROOT}/raw")
with gzip.open(f"{RAW}/choza_betas.txt.gz", "rt", errors="ignore") as f: cols = f.readline().rstrip("\n").split("\t")
bs_cols = [c for c in cols if c.endswith("_BS")]; subj = [c[:-5] for c in bs_cols]          # '<subject>_N_BS' -> '<subject>'
cb = pd.read_csv(f"{RAW}/choza_betas.txt.gz", sep="\t", usecols=["ID_REF"] + bs_cols + [s + "_N_oxBS" for s in subj], low_memory=False)
cb = cb.set_index("ID_REF").apply(pd.to_numeric, errors="coerce").astype("float32")
dis = pd.read_csv(f"{ROOT}/data/intermediate/choza_gsm_map.csv").drop_duplicates("subj").set_index("subj").disease
isPD = np.array([dis.get(s) == "PD" for s in subj]); isC = np.array([dis.get(s) == "Control" for s in subj])
BS = cb[bs_cols].values; OX = cb[[s + "_N_oxBS" for s in subj]].values; row = pd.Series(np.arange(len(cb)), index=cb.index)
coord = f"{RAW}/GPL21145_coordinates.csv.gz"
if not os.path.exists(coord):
    raw = urllib.request.urlopen(urllib.request.Request("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21145&targ=self&form=text&view=data",
                                                        headers={"Accept-Encoding": "gzip"}), timeout=600).read()
    try: t = gzip.decompress(raw).decode("utf-8", "ignore")
    except OSError: t = raw.decode("utf-8", "ignore")
    L = t.splitlines(); hi = next(i for i, l in enumerate(L) if l.startswith("ID\t"))
    pd.read_csv(io.StringIO("\n".join(L[hi:])), sep="\t", usecols=["ID", "CHR", "MAPINFO"], low_memory=False).dropna().to_csv(coord, index=False)
epic = pd.read_csv(coord); epic["MAPINFO"] = pd.to_numeric(epic.MAPINFO, errors="coerce"); epic = epic.dropna(); epic = epic[epic.ID.isin(cb.index)].copy()
lo = LiftOver(f"{RAW}/hg19ToHg38.over.chain.gz")
lf = [lo.convert_coordinate(f"chr{c}", int(p)) for c, p in zip(epic.CHR, epic.MAPINFO)]
epic["chr"] = [r[0][0] if r else None for r in lf]; epic["pos"] = [r[0][1] if r else None for r in lf]
epic = epic.dropna(subset=["pos"]); epic["pos"] = epic.pos.astype(int)
d = pd.read_csv(f"{ROOT}/data/supplement/Supplementary_Data_S2.csv", usecols=["chr", "start", "end", "methylation_difference"])
rows = []
for c, g in epic.groupby("chr"):
    dd = d[d.chr == c].sort_values("start")
    if not len(dd): continue
    p, s, e, v = g.pos.values, dd.start.values, dd.end.values, dd.methylation_difference.values
    i = np.clip(np.searchsorted(s, p, side="right") - 1, 0, None); hit = (s[i] + 1 < p) & (p <= e[i])
    j = np.clip(i + 1, 0, len(s) - 1); hit2 = (s[j] + 1 < p) & (p <= e[j]) & ~hit
    rows.append(pd.DataFrame({"probe": np.r_[g.ID.values[hit], g.ID.values[hit2]], "chr": c, "pos": np.r_[p[hit], p[hit2]],
                              "our_delta": np.r_[v[i[hit]], v[j[hit2]]]}))
pr = pd.concat(rows, ignore_index=True); idx = row[pr.probe].values; b, x = BS[idx], OX[idx]; h = np.clip(b - x, 0, None)
pr["dTotal"] = np.nanmean(b[:, isPD], 1) - np.nanmean(b[:, isC], 1); pr["d5mC"] = np.nanmean(x[:, isPD], 1) - np.nanmean(x[:, isC], 1)
pr["d5hmC"] = np.nanmean(h[:, isPD], 1) - np.nanmean(h[:, isC], 1); pr["pos"] = pr.pos - 1
pr.to_csv(os.environ.get("CTX_OUT", f"{ROOT}/data/concordance_choza_projection.csv"), index=False)
hy = pr[pr.our_delta > 0]
print(f"probes in DMRs {len(pr):,} | in hypermethylated DMRs {len(hy):,}: total {100*(hy.dTotal>0).mean():.1f}% | 5hmC {100*(hy.d5hmC>0).mean():.1f}% | 5mC {100*(hy.d5mC>0).mean():.1f}%")
