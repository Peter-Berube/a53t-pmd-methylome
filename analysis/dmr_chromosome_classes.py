#!/usr/bin/env python
"""DMRs of the original pair by chromosome class (autosomes, X, Y), direction and PMD membership,
and X-to-autosome CpG coverage of the four vehicle libraries.

Writes dmr_chromosome_class_summary.csv, dmr_direction_by_stage.csv, fig2D_hyper_inside_outside_pmd.csv and
original_pair_text_values.csv (always; its CpG-island row needs cpgIslandExt.txt.gz in $A53T_RAW) and sex_chromosome_coverage.csv (only when the
per-CpG count tables of GEO GSE319831 are present in $A53T_RAW, default <repo>/raw) to $A53T_OUT
(default <repo>/analysis/output).
"""
import os
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = Path(os.environ.get("A53T_RAW", ROOT / "raw"))
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output")); OUT.mkdir(parents=True, exist_ok=True)
AUTO = {f"chr{i}" for i in range(1, 23)}


def chrom_class(c):
    return np.where(c.isin(AUTO), "autosome", np.where(c == "chrX", "chrX", np.where(c == "chrY", "chrY", "other")))


dm = pd.read_csv(ROOT / "data" / "original_pair_DMRs_hg38.bed.gz", sep="\t", header=None, names=["chr", "start", "end", "direction", "delta"])
dm["chrom_class"] = chrom_class(dm["chr"])
pmd = pd.read_csv(ROOT / "data" / "original_PMDs_hg38_3227.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"])
iv = {c: g.sort_values("start")[["start", "end"]].to_numpy() for c, g in pmd.groupby("chr")}
inp = np.zeros(len(dm), bool)
for c, g in dm.groupby("chr"):
    a = iv.get(c)
    if a is None:
        continue
    k = np.searchsorted(a[:, 0], g["end"].to_numpy(), side="left") - 1          # last PMD starting before the DMR end
    inp[g.index] = (k >= 0) & (a[np.clip(k, 0, None), 1] > g["start"].to_numpy())  # ... that ends after the DMR start
dm["in_PMD"] = inp
t = dm.groupby(["chrom_class", "direction"]).agg(n_DMRs=("delta", "size"), n_in_PMD=("in_PMD", "sum"), bp=("end", lambda e: int((e - dm.loc[e.index, "start"]).sum())),
                                                  mean_delta=("delta", "mean")).reset_index()
t["frac_of_class"] = t["n_DMRs"] / t.groupby("chrom_class")["n_DMRs"].transform("sum")
t["frac_of_direction"] = t["n_DMRs"] / t.groupby("direction")["n_DMRs"].transform("sum")
t.to_csv(OUT / "dmr_chromosome_class_summary.csv", index=False)
print(t.round(4).to_string(index=False))
au = dm[dm.chrom_class == "autosome"]
print("autosomal DMRs: %d, hypermethylated %.4f, overlapping a PMD %.4f; all DMRs overlapping a PMD %.4f" % (len(au), (au.direction == "hyper").mean(), au.in_PMD.mean(), dm.in_PMD.mean()))
# Figure 2D: share of hypermethylated DMRs inside and outside PMDs (autosomes; the PMD set is autosomal)
f2d = au.groupby("in_PMD").agg(n_DMRs=("delta", "size"), pct_hyper=("direction", lambda d: 100 * (d == "hyper").mean())).reset_index()
f2d["stratum"] = f2d["in_PMD"].map({True: "in PMD", False: "outside PMD"})
f2d[["stratum", "n_DMRs", "pct_hyper"]].to_csv(OUT / "fig2D_hyper_inside_outside_pmd.csv", index=False)
print(f2d[["stratum", "n_DMRs", "pct_hyper"]].round(2).to_string(index=False))

# DMR direction by stage and chromosome class (Figures 1B and 2A)
s1 = pd.read_csv(ROOT / "data" / "Supplementary_Data_S1.csv")
s1["chrom_class"] = chrom_class(s1["chr"])
st = pd.concat([s1.assign(stage="hiPSC")[["stage", "chrom_class", "direction"]], dm.assign(stage="A9 DA neuron")[["stage", "chrom_class", "direction"]]])
st = st.groupby(["stage", "chrom_class", "direction"], sort=False).size().unstack(fill_value=0).reset_index()
st["pct_hyper"] = 100 * st["hyper"] / (st["hyper"] + st["hypo"])
st.to_csv(OUT / "dmr_direction_by_stage.csv", index=False)
print(st.round(2).to_string(index=False))

rows = []
for stem in ["Corrected_Vehicle_rep1", "Corrected_Vehicle_rep2", "A53T_Vehicle_rep1", "A53T_Vehicle_rep2"]:
    f = RAW / f"190214_Lipton_hs_21d_DA_neuron_{stem}.DSS.tsv.gz"
    if not f.exists():
        continue
    acc = {}
    for ck in pd.read_csv(f, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int64, "X": np.int64}, chunksize=6_000_000):
        ck["cls"] = chrom_class(ck["chr"])
        for k, r in ck.groupby("cls").agg(n=("N", "size"), N=("N", "sum"), X=("X", "sum")).iterrows():
            acc[k] = acc.get(k, np.zeros(3)) + r.to_numpy()
    d = {k: (v[1] / v[0], v[2] / v[1], int(v[0])) for k, v in acc.items()}
    rows.append(dict(library=stem, autosome_depth=d["autosome"][0], chrX_depth=d["chrX"][0], chrX_over_autosome_depth=d["chrX"][0] / d["autosome"][0],
                     chrY_CpGs_covered=d.get("chrY", (0, 0, 0))[2], autosome_methylation=d["autosome"][1], chrX_methylation=d["chrX"][1]))
if rows:
    pd.DataFrame(rows).to_csv(OUT / "sex_chromosome_coverage.csv", index=False)
    print(pd.DataFrame(rows).round(4).to_string(index=False))

# Values quoted in the text: direction of autosomal DMRs called from the vehicle libraries alone, and CpG-island overlap of hiPSC DMRs
vo = pd.read_csv(ROOT / "data" / "intermediate" / "dmr_genotype_vehicleonly.csv")      # diff.Methy = A53T minus corrected
vo = vo[vo["chr"].isin(AUTO)]
tv = [dict(value="autosomal DMRs, vehicle libraries only", n=len(vo), pct=100 * (vo["diff.Methy"] > 0).mean(), meaning="percent hypermethylated in A53T")]
cgi = RAW / "cpgIslandExt.txt.gz"
if cgi.exists():
    cg = pd.read_csv(cgi, sep="\t", header=None, usecols=[1, 2, 3], names=["chr", "start", "end"])
    civ = {c: g[["start", "end"]].to_numpy() for c, g in cg.groupby("chr")}
    hit = [bool(((civ[c][:, 0] < e) & (civ[c][:, 1] > s)).any()) if c in civ else False for c, s, e in zip(s1["chr"], s1["start"], s1["end"])]
    tv.append(dict(value="hiPSC DMRs overlapping a CpG island (UCSC cpgIslandExt, hg38)", n=len(s1), pct=100 * np.mean(hit), meaning="percent of hiPSC DMRs"))
pd.DataFrame(tv).to_csv(OUT / "original_pair_text_values.csv", index=False)
print(pd.DataFrame(tv).round(2).to_string(index=False))
