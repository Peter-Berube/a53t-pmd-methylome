#!/usr/bin/env python
"""Known-motif enrichment (HOMER) in the DMRs of the original pair, by direction and chromosome class.

Usage:
    python motif_enrichment_by_chromosome_class.py <hg38.2bit> [<work dir>]

Needs HOMER (findMotifs.pl, known vertebrate motifs) and py2bit. For each DMR set the script
extracts the DMR sequences from the genome, draws three random regions of the same length per
DMR from the stated background chromosomes (fixed seed; regions with more than 10% N are
redrawn), and runs findMotifs.pl in FASTA mode with the known vertebrate motifs only
(-nomotif -mset vertebrates). HOMER weights the
background to the GC content of the targets. Output: motif_enrichment_by_chromosome_class.csv
and fig2E_motif_by_chromosome_class.csv
in $A53T_OUT (default <repo>/analysis/output), one row per known vertebrate motif and DMR set
(Benjamini-Hochberg q over those motifs).

DMR sets (targets | background):
    hypo_all        all hypomethylated DMRs            | chr1-22 and chrX
    hypo_autosomal  autosomal hypomethylated DMRs      | chr1-22
    hypo_chrX       X-linked hypomethylated DMRs       | chr1-22
    hypo_chrX_Xbg   X-linked hypomethylated DMRs       | chrX
    hyper_autosomal autosomal hypermethylated DMRs     | chr1-22
    hiPSC_all       hiPSC-stage DMRs (both directions) | chr1-22 and chrX
"""
import os, sys, subprocess, shutil
from pathlib import Path
import numpy as np, pandas as pd, py2bit

if len(sys.argv) < 2:
    sys.exit(__doc__)
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output")); OUT.mkdir(parents=True, exist_ok=True)
WORK = Path(sys.argv[2]) if len(sys.argv) > 2 else OUT / "motif_work"; WORK.mkdir(parents=True, exist_ok=True)
tb = py2bit.open(sys.argv[1]); chromlen = tb.chroms()
AUTO = [f"chr{i}" for i in range(1, 23)]
N_BG, MAX_N, SEED, THREADS = 3, 0.10, 7, int(os.environ.get("THREADS", "6"))

dm = pd.read_csv(ROOT / "data" / "original_pair_DMRs_hg38.bed.gz", sep="\t", header=None, names=["chr", "start", "end", "direction", "delta"])
auto = dm["chr"].isin(AUTO); x = dm["chr"] == "chrX"
SETS = {"hypo_all": (dm[(dm.direction == "hypo") & (auto | x)], AUTO + ["chrX"]),
        "hypo_autosomal": (dm[(dm.direction == "hypo") & auto], AUTO),
        "hypo_chrX": (dm[(dm.direction == "hypo") & x], AUTO),
        "hypo_chrX_Xbg": (dm[(dm.direction == "hypo") & x], ["chrX"]),
        "hyper_autosomal": (dm[(dm.direction == "hyper") & auto], AUTO)}
s1 = pd.read_csv(ROOT / "data" / "Supplementary_Data_S1.csv")
SETS["hiPSC_all"] = (s1[s1["chr"].isin(AUTO + ["chrX"])][["chr", "start", "end"]], AUTO + ["chrX"])


_h = Path(shutil.which("homer2"))
HOMER = next(b for b in (_h.parent.parent / "share" / "homer", _h.resolve().parents[1]) if (b / "data" / "knownTFs").exists())
VERT = {l[1:].split("\t")[1] for l in open(HOMER / "data" / "knownTFs" / "vertebrates" / "known.motifs") if l.startswith(">")}


def bh(p):
    n = len(p); o = np.argsort(p)[::-1]; q = np.empty(n); c = 1.0
    for r, i in enumerate(o):
        c = min(c, p[i] * n / (n - r)); q[i] = c
    return q


def write_fasta(path, regions):
    with open(path, "w") as fh:
        for i, (c, s, e) in enumerate(regions):
            fh.write(f">r{i}_{c}_{s}_{e}\n{tb.sequence(c, int(s), int(e)).upper()}\n")


def background(targets, chroms, rng):
    w = np.array([chromlen[c] for c in chroms], float); w /= w.sum()
    out = []
    for L in (targets["end"] - targets["start"]).to_numpy():
        k = 0
        while k < N_BG:
            c = chroms[rng.choice(len(chroms), p=w)]
            s = int(rng.integers(0, chromlen[c] - L))
            seq = tb.sequence(c, s, s + int(L))
            if seq.upper().count("N") <= MAX_N * L:
                out.append((c, s, s + int(L))); k += 1
    return out


rows = []
for name, (tg, bg_chroms) in SETS.items():
    d = WORK / name; d.mkdir(exist_ok=True)
    res = d / "out" / "knownResults.txt"
    if not res.exists():
        rng = np.random.default_rng(SEED)
        write_fasta(d / "target.fa", tg[["chr", "start", "end"]].itertuples(index=False))
        write_fasta(d / "background.fa", background(tg, bg_chroms, rng))
        subprocess.run(["findMotifs.pl", str(d / "target.fa"), "fasta", str(d / "out"), "-fasta", str(d / "background.fa"), "-nomotif", "-mset", "vertebrates", "-p", str(THREADS)],
                       check=True, stdout=open(d / "homer.log", "w"), stderr=subprocess.STDOUT)
        for _f in ("target.fa", "background.fa"): (d / _f).unlink()   # free disk space; results are in out/
    k = pd.read_csv(res, sep="\t")
    k.columns = ["motif", "consensus", "p", "log_p", "q", "n_target", "pct_target", "n_background", "pct_background"]
    for c in ("pct_target", "pct_background"):
        k[c] = k[c].astype(str).str.rstrip("%").astype(float)
    k["fold"] = k["pct_target"] / k["pct_background"].replace(0, np.nan)
    k = k[k["motif"].isin(VERT)].drop_duplicates("motif").copy()   # known vertebrate motifs; q recomputed over this set
    k["p"] = np.exp(k["log_p"]); k["q"] = bh(k["p"].to_numpy())
    k.insert(0, "n_DMRs", len(tg)); k.insert(0, "DMR_set", name)
    rows.append(k)
    print(name, len(tg), "DMRs;", int(((k.q < 0.05) & (k.fold > 1)).sum()), "motifs enriched at q < 0.05", flush=True)
allr = pd.concat(rows)
allr["n_CpG"] = allr["consensus"].str.count("CG")       # CpG dinucleotides in the motif consensus
allr.to_csv(OUT / "motif_enrichment_by_chromosome_class.csv", index=False)

# Figure 2E: MEF2-family and nuclear-receptor motifs in hypomethylated DMRs, by chromosome class
SEL = {"LXRE": "LXRE(NR)", "THRα": "THRa(NR)", "MEF2a": "Mef2a(MADS)", "MEF2c": "Mef2c(MADS)"}
f2e = pd.concat([allr[allr["motif"].str.startswith(pre)].assign(label=lab) for lab, pre in SEL.items()])
f2e[["label", "motif", "DMR_set", "n_DMRs", "pct_target", "pct_background", "fold", "q"]].to_csv(OUT / "fig2E_motif_by_chromosome_class.csv", index=False)
