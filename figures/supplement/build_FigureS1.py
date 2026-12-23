"""Figure S1: PMD coverage, PMD length distribution and per-chromosome PMD extent in the hiPSC libraries, and hiPSC DMR counts per chromosome."""
import os
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D = f"{BASE}/data/supplement"; OUT = f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from figstyle import apply_figure_style; apply_figure_style()

GENOME = 3_088_269_832
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]

C_A53T = "#c0392b"
C_CORR = "#2166ac"

fullvid = {
    "Corr_P10": f"{D}/190729_Lipton_human__A53T_corrected_3161_P10_1.output.bed",
    "Corr_P12": f"{D}/190729_Lipton_human__A53T_corrected_3161_P12_1.output.bed",
    "A53T_P11": f"{D}/190729_Lipton_human__A53T_Mutant_A5_GFP_2470_P11_1.output.bed",
    "A53T_P12": f"{D}/190729_Lipton_human__A53T_Mutant_A5_GFP_2470_P12_1.output.bed",
}

geno_of = {k: ("A53T" if "A53T" in k else "Corrected") for k in fullvid}


def load(path):
    d = pd.read_csv(path, sep="\t", header=None).iloc[:, :3]
    d.columns = ["chr", "start", "end"]
    d["chr"] = d["chr"].astype(str)
    d = d[d["chr"].isin(CHROMS)].copy()
    d["len"] = d["end"] - d["start"]
    return d


sets = {k: load(v) for k, v in fullvid.items()}

covA = [100 * sets[k]["len"].sum() / GENOME for k in sets if geno_of[k] == "A53T"]
covC = [100 * sets[k]["len"].sum() / GENOME for k in sets if geno_of[k] == "Corrected"]

lenA = np.concatenate([sets[k]["len"].values for k in sets if geno_of[k] == "A53T"]) / 1000
lenC = np.concatenate([sets[k]["len"].values for k in sets if geno_of[k] == "Corrected"]) / 1000

percc = {}
for g in ["Corrected", "A53T"]:
    ks = [k for k in sets if geno_of[k] == g]
    arr = []
    for c in CHROMS:
        vals = [sets[k].loc[sets[k]["chr"] == c, "len"].sum() for k in ks]
        arr.append(np.mean(vals) / 1e6)
    percc[g] = arr

s1 = pd.read_csv(f"{D}/Supplementary_Data_S1.csv")
s1["chr"] = s1["chr"].astype(str)
dcount = {"hyper": [], "hypo": []}
for c in CHROMS:
    sub = s1[s1["chr"] == c]
    dcount["hyper"].append((sub["direction"] == "hyper").sum())
    dcount["hypo"].append((sub["direction"] == "hypo").sum())

fig, axs = plt.subplots(2, 2, figsize=(10, 7.4))
(axA, axB), (axC, axD) = axs

# A
means = [np.mean(covC), np.mean(covA)]
axA.bar([0, 1], means, color=[C_CORR, C_A53T], width=0.6, zorder=1, alpha=0.9)
axA.scatter([0] * len(covC), covC, color="black", zorder=3, s=26)
axA.scatter([1] * len(covA), covA, color="black", zorder=3, s=26)
axA.set_xticks([0, 1])
axA.set_xticklabels(["WT", "A53T"])
axA.set_ylabel("Genome in PMDs (%)")
axA.set_ylim(0, 2.4)
topC = max(covC)
topA = max(covA)
axA.text(0, topC + 0.12, f"{means[0]:.1f}%", ha="center", fontweight="bold")
axA.text(1, topA + 0.12, f"{means[1]:.1f}%", ha="center", fontweight="bold")
axA.set_title("PMD coverage is unchanged\nat the pluripotent stage")

# B
bins = np.linspace(0, 60, 31)
axB.hist(lenC, bins=bins, color=C_CORR, alpha=0.55, label="WT", density=True)
axB.hist(lenA, bins=bins, color=C_A53T, alpha=0.55, label="A53T", density=True)
axB.set_xlabel("PMD length (kb)")
axB.set_ylabel("Density")
axB.set_title(f"PMD length distributions overlap\n(median {np.median(lenC):.0f} vs {np.median(lenA):.0f} kb)")
axB.legend(frameon=False)

# C
x = np.arange(len(CHROMS))
w = 0.4
axC.bar(x - w / 2, percc["Corrected"], w, color=C_CORR, label="WT")
axC.bar(x + w / 2, percc["A53T"], w, color=C_A53T, label="A53T")
axC.set_xticks(x)
axC.set_xticklabels([c.replace("chr", "") for c in CHROMS], fontsize=7)
axC.set_xlabel("Chromosome")
axC.set_ylabel("PMD (Mb)")
axC.set_title("Per-chromosome PMD distribution\nis preserved between genotypes")
axC.legend(frameon=False)

# D
axD.bar(x, dcount["hyper"], color=C_A53T, label="hypermethylated")
axD.bar(x, dcount["hypo"], bottom=dcount["hyper"], color="#7f8c8d", label="hypomethylated")
axD.set_xticks(x)
axD.set_xticklabels([c.replace("chr", "") for c in CHROMS], fontsize=7)
axD.set_xlabel("Chromosome")
axD.set_ylabel("hiPSC DMR count")
axD.set_title("The few hiPSC DMRs (814) are\ndirectionally balanced (44% hyper)")
axD.legend(frameon=False)

for ax, l in zip([axA, axB, axC, axD], "abcd"):
    ax.text(-0.13, 1.04, l, transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom")

fig.suptitle("Figure S1. Global methylation organization is preserved in A53T hiPSCs",
             fontsize=13, fontweight="bold", x=0.5, y=1.0)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(f"{OUT}/FigureS1.png", dpi=200, bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS1.pdf", bbox_inches="tight")
plt.close(fig)