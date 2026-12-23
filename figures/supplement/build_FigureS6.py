"""Figure S6: genome-browser views of PMDs at ITGA8 (A), LRRK2 (B) and DRD2 (C); one track per vehicle library, 1-kb bins.
Run: python figures/supplement/build_FigureS6.py"""
import pandas as pd, pymupdf, matplotlib.pyplot as plt
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
OUT = os.path.join(os.path.dirname(HERE), "output", "supplement"); os.makedirs(OUT, exist_ok=True)
from browser_panels import *
W_IN, H_IN = 7.25, 8.2
style(); fig = plt.figure(figsize=(W_IN, H_IN)); rows = []
outer = fig.add_gridspec(3, 1, hspace=0.30, left=0.135, right=0.985, top=0.955, bottom=0.045)
for j, name in enumerate(["ITGA8", "LRRK2", "DRD2"]):
    gs = outer[j].subgridspec(7, 1, height_ratios=[0.62, 0.22, 0.22, 1, 1, 1, 1], hspace=0.16)
    a_gene, axes, r = browser(fig, [gs[i] for i in range(7)], name); rows += r
    fig.text(10.9 / (W_IN * 72), a_gene.get_position().y1 + 0.004, "ABC"[j], fontweight="bold", fontsize=9, ha="left", va="bottom")
    fig.text(0.022, (axes[-1].get_position().y0 + axes[0].get_position().y1) / 2, "Methylation", rotation=90, ha="center", va="center")
legend(fig, (0.99, 0.998))
fig.savefig(f"{OUT}/FigureS6.pdf", dpi=600); plt.close(fig)
pymupdf.open(f"{OUT}/FigureS6.pdf")[0].get_pixmap(dpi=300).save(f"{OUT}/FigureS6.png")
pd.DataFrame(rows).to_csv(f"{OUT}/FigureS6_track_summary.csv", index=False); print(pd.DataFrame(rows).round(3).to_string())
