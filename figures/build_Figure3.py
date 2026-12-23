"""Figure 3. Panels A-F come from panels_Figure3_A-F.py (run first, output kept as vector graphics); panels G (GRIN2A) and H (LMX1B)
are genome-browser views (one track per vehicle library, 1-kb bins) drawn by browser_panels.py from data/browser/.
Run: python figures/build_Figure3.py"""
import pandas as pd, pymupdf, matplotlib.pyplot as plt, subprocess
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from browser_panels import *
OUT = os.path.join(HERE, "output"); TMP = os.path.join(OUT, "intermediate"); os.makedirs(TMP, exist_ok=True)
subprocess.run([sys.executable, os.path.join(HERE, "panels_Figure3_A-F.py")], check=True)
OLD = f"{TMP}/Figure3_A-F.pdf"; CLIP_Y = 335.0    # pt; below the lowest text of panels A-F (332.5) and above the old G/H legend row (339.0)
W_PT = pymupdf.open(OLD)[0].rect.width; W_IN = W_PT / 72; H_IN = 3.2
style(); fig = plt.figure(figsize=(W_IN, H_IN))
gs = fig.add_gridspec(7, 2, height_ratios=[0.62, 0.22, 0.22, 1, 1, 1, 1], hspace=0.16, wspace=0.07, left=0.135, right=0.985, top=0.885, bottom=0.105)
rows = []
for j, name in enumerate(["GRIN2A", "LMX1B"]):
    a_gene, axes, r = browser(fig, [gs[i, j] for i in range(7)], name, left_labels=(j == 0), tick_step=None if j == 0 else 2e5); rows += r
    fig.text(10.9 / W_PT if j == 0 else a_gene.get_position().x0 - 0.018, a_gene.get_position().y1 + 0.012, "GH"[j], fontweight="bold", fontsize=9, ha="left", va="center")
    if j == 0: y0 = axes[-1].get_position().y0; y1 = axes[0].get_position().y1
fig.text(0.022, (y0 + y1) / 2, "Methylation", rotation=90, ha="center", va="center")
legend(fig, (0.99, 0.995))
fig.savefig(f"{TMP}/Figure3_G-H.pdf", dpi=600); plt.close(fig)
pd.DataFrame(rows).to_csv(f"{TMP}/Figure3GH_track_summary.csv", index=False)
old = pymupdf.open(OLD); g = pymupdf.open(f"{TMP}/Figure3_G-H.pdf"); Hp = CLIP_Y + g[0].rect.height
new = pymupdf.open(); page = new.new_page(width=W_PT, height=Hp)
page.show_pdf_page(pymupdf.Rect(0, 0, W_PT, CLIP_Y), old, 0, clip=pymupdf.Rect(0, 0, W_PT, CLIP_Y))
page.show_pdf_page(pymupdf.Rect(0, CLIP_Y, W_PT, Hp), g, 0)
new.save(f"{OUT}/Figure3.pdf", garbage=4, deflate=True)
pymupdf.open(f"{OUT}/Figure3.pdf")[0].get_pixmap(dpi=300).save(f"{OUT}/Figure3.png")
print("Figure3.pdf", round(W_PT / 72, 2), "x", round(Hp / 72, 2), "in"); print(pd.DataFrame(rows).round(3).to_string())
