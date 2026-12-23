import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


from scipy.stats import mannwhitneyu
fate=pd.read_csv(f"{D}/pmd_domain_fate_properties.csv")
rt=pd.read_csv(f"{D}/pmd_repliseq_by_fate.csv")
fig,axs=plt.subplots(1,2,figsize=(7.0,3.8))
cols={"retained":"#7fbf7b","eroded":"#c0392b"}
# A: WT methylation depth by fate
ax=axs[0]
data=[fate[fate.fate==f]["wt_depth"].dropna().values for f in ["retained","eroded"]]
bp=ax.boxplot(data,positions=[0,1],widths=0.55,patch_artist=True,showfliers=False,medianprops=dict(color="#222",lw=1.1))
for b,f in zip(bp["boxes"],["retained","eroded"]): b.set(facecolor=cols[f],alpha=0.8,edgecolor="#333",lw=0.5)
_,p=mannwhitneyu(*data)
ax.set_xticks([0,1]); ax.set_xticklabels(["Retained","Eroded"])
ax.set_ylabel("WT PMD methylation depth (mean \u03b2)")
ax.set_title(f"Eroded PMDs are shallower\n(Mann\u2013Whitney p={p:.0e})",loc="left")
# B: replication timing by fate
ax=axs[1]
data=[rt[rt.fate==f]["rt_mean"].dropna().values for f in ["retained","eroded"]]
bp=ax.boxplot(data,positions=[0,1],widths=0.55,patch_artist=True,showfliers=False,medianprops=dict(color="#222",lw=1.1))
for b,f in zip(bp["boxes"],["retained","eroded"]): b.set(facecolor=cols[f],alpha=0.8,edgecolor="#333",lw=0.5)
_,p=mannwhitneyu(*data)
ax.set_xticks([0,1]); ax.set_xticklabels(["Retained","Eroded"])
ax.set_ylabel("Replication timing (Repli-seq WaveSignal)")
ax.set_title(f"Eroded PMDs replicate later\n(p={p:.0e}; 4 cell types)",loc="left")
panel_letter(axs[0],"A"); panel_letter(axs[1],"B")
for ax in axs: set_frame(ax)
fig.suptitle("Figure S5. PMD erosion preferentially affects shallow, late-replicating domains",
             fontsize=8.5,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(f"{OUT}/FigureS5.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS5.pdf",bbox_inches="tight"); print("S7 done")
