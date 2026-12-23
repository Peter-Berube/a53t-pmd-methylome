#!/usr/bin/env python
"""Methylation tracks for Figure 3A (10-kb bins, genotype-pooled) and Figure 3G-H (5-kb bins, per library).

Reads the four vehicle per-CpG count tables of the original pair (GEO GSE319831;
space-delimited columns chr, pos, N, X) and writes fig3A_tracks_10kb.csv and
fig3GH_tracks_5kb.csv, plus the gene models (UCSC ncbiRefSeqCurated.txt.gz) and DMRs
inside the two browser regions. Inputs are looked up in $A53T_RAW (default <repo>/raw);
outputs go to $A53T_OUT (default <repo>/analysis/output).
"""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = Path(os.environ.get("A53T_RAW", ROOT / "raw"))
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output")); OUT.mkdir(parents=True, exist_ok=True)

LIBS = {"Corr_r1": ("Corr", "Corrected_Vehicle_rep1"), "Corr_r2": ("Corr", "Corrected_Vehicle_rep2"),
        "A53T_r1": ("A53T", "A53T_Vehicle_rep1"), "A53T_r2": ("A53T", "A53T_Vehicle_rep2")}
REG10 = {"eroded": ("chr1", 104431597 - 400000, 107044047 + 400000),       # PMD lost in A53T neurons
         "retained2": ("chr21", 22292000 - 400000, 25507177 + 400000)}     # PMD retained in A53T neurons
REG5 = {"GRIN2A": ("chr16", 9350000, 10600000), "LMX1B": ("chr9", 126250000, 127050000)}
BIN10, BIN5, MIN_READS = 10000, 5000, 10

chroms = {r[0] for r in list(REG10.values()) + list(REG5.values())}
acc10 = {g: {rn: None for rn in REG10} for g in ("A53T", "Corr")}
rows5 = []
for lib, (geno, stem) in LIBS.items():
    f = RAW / f"190214_Lipton_hs_21d_DA_neuron_{stem}.DSS.tsv.gz"
    if not f.exists():
        sys.exit(f"missing input: {f}")
    parts = [c[c["chr"].isin(chroms)] for c in pd.read_csv(f, sep=" ", dtype={"chr": str, "pos": np.int64, "N": np.int64, "X": np.int64}, chunksize=5_000_000)]
    d = pd.concat(parts)
    for rn, (c, s, e) in REG10.items():
        nb = (e - s) // BIN10 + 1
        r = d[(d["chr"] == c) & (d["pos"] >= s) & (d["pos"] < e)]
        b = ((r["pos"] - s) // BIN10).to_numpy()
        xn = np.vstack([np.bincount(b, weights=r["X"], minlength=nb), np.bincount(b, weights=r["N"], minlength=nb)])
        acc10[geno][rn] = xn if acc10[geno][rn] is None else acc10[geno][rn] + xn
    for gene, (c, lo, hi) in REG5.items():
        nb = (hi - lo) // BIN5
        r = d[(d["chr"] == c) & (d["pos"] >= lo) & (d["pos"] < hi)]
        b = ((r["pos"] - lo) // BIN5).to_numpy()
        rows5.append(pd.DataFrame({"gene": gene, "library": stem, "chr": c, "bin_start": lo + np.arange(nb) * BIN5,
                                   "meth_reads": np.bincount(b, weights=r["X"], minlength=nb), "total_reads": np.bincount(b, weights=r["N"], minlength=nb)}))

rows10 = []
for rn, (c, s, e) in REG10.items():
    nb = (e - s) // BIN10 + 1
    cols = {}
    for g in ("A53T", "Corr"):
        X, N = acc10[g][rn]
        with np.errstate(invalid="ignore", divide="ignore"):
            cols[g] = np.where(N >= MIN_READS, X / N, np.nan)
    rows10.append(pd.DataFrame({"region": rn, "chr": c, "region_start": s, "region_end": e,
                                "x_mb": (s + np.arange(nb) * BIN10 + BIN10 / 2) / 1e6, **cols}))
pd.concat(rows10).to_csv(OUT / "fig3A_tracks_10kb.csv", index=False)
pd.concat(rows5).to_csv(OUT / "fig3GH_tracks_5kb.csv", index=False)

# Gene models (UCSC ncbiRefSeqCurated, GRCh38) and DMRs of the original pair inside the two browser regions
rg = pd.read_csv(RAW / "ncbiRefSeqCurated.txt.gz", sep="\t", header=None, usecols=[2, 4, 5, 9, 10, 12], names=["chr", "s", "e", "exs", "exe", "gene"])
pd.concat([rg[(rg.chr == c) & (rg.e > lo) & (rg.s < hi)] for c, lo, hi in REG5.values()]).to_csv(OUT / "refseq_curated_browser_regions.tsv", sep="\t", index=False)
dm = pd.read_csv(ROOT / "data" / "original_pair_DMRs_hg38.bed.gz", sep="\t", header=None, names=["chr", "s", "e", "dir", "d"])
pd.concat([dm[(dm.chr == c) & (dm.e > lo) & (dm.s < hi)] for c, lo, hi in REG5.values()]).to_csv(OUT / "dmrs_browser_regions.bed", sep="\t", index=False, header=False)
print("wrote fig3A_tracks_10kb.csv, fig3GH_tracks_5kb.csv, refseq_curated_browser_regions.tsv and dmrs_browser_regions.bed to", OUT)
