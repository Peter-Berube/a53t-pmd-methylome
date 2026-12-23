"""Figure S12: putative target genes of cis-regulatory elements dysregulated in PD dopaminergic neurons, by gene class.
Reads data/supplement/lee_celltype_cre_stratified.csv (analysis/regulatory_target_genes_by_class.py)."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import fisher_exact
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(BASE, "figures"))
from figstyle import apply_figure_style, set_frame
apply_figure_style(sizes=(8, 7, 6)); matplotlib.rcParams['font.family'] = 'sans-serif'; matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']; matplotlib.rcParams['pdf.fonttype'] = 42
D = f"{BASE}/data/supplement"; OUT = f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)
cre = pd.read_csv(f"{D}/lee_celltype_cre_stratified.csv").set_index("gene_class").reindex(["non-PMD", "stable PMD", "remodeled PMD"]).reset_index()
a_, b_n = int(cre.DA_target_genes_n[2]), int(cre.genes_n[2]); c_, d_ = int(cre.DA_target_genes_n[0]), int(cre.genes_n[0])
orr, pv = fisher_exact([[a_, b_n - a_], [c_, d_ - c_]])
fig, ax = plt.subplots(figsize=(3.6, 3.3)); cols = ["#9e9e9e", "#7fbf7b", "#c0392b"]; x = np.arange(3)
ax.bar(x, cre.DA_target_gene_frac_pct, color=cols, edgecolor="#333", lw=0.4)
for i in range(3):
    ax.text(i, cre.DA_target_gene_frac_pct[i] + 0.02, f"{cre.DA_target_gene_frac_pct[i]:.2f}%\n({int(cre.DA_target_genes_n[i])} of {int(cre.genes_n[i]):,})", ha="center", fontsize=6)
ax.set_xticks(x); ax.set_xticklabels(["Outside\nPMDs", "Stable\nPMDs", "Remodeled\nPMDs"]); ax.set_ylabel("Dopaminergic-neuron\nregulatory-target genes (%)"); ax.set_ylim(0, 1.3)
ax.set_title(f"Regulatory targets are depleted among\nremodeled-PMD genes (OR {orr:.2f})", loc="left"); set_frame(ax)
fig.suptitle("Figure S12. PD dopaminergic-neuron regulatory targets lie largely outside remodeled domains", fontsize=7.5, fontweight="bold", x=0.02, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.93]); fig.savefig(f"{OUT}/FigureS12.png", dpi=300); fig.savefig(f"{OUT}/FigureS12.pdf")
print(f"S12: OR {orr:.2f} (p = {pv:.1g})")
