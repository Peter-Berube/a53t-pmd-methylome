import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


import json
from scipy.stats import mannwhitneyu
lam=pd.read_csv(f"{D}/nuclear_arch_kamath_pseudobulk.csv")
st=json.load(open(f"{D}/nuclear_arch_stats.json"))
genes=["LMNA","LMNB1","LMNB2","EMD","TPR"]
fig,ax=plt.subplots(figsize=(6.6,4.2))
colors={"Control":"#2c7fb8","PD":"#c0392b"}
w=0.36
for gi,g in enumerate(genes):
    for j,grp in enumerate(["Control","PD"]):
        v=lam[(lam.gene==g)&(lam.group==grp)]["log1p_cpm"].values
        x=gi+(j-0.5)*w
        bp=ax.boxplot(v,positions=[x],widths=w*0.9,patch_artist=True,showfliers=False,
                      medianprops=dict(color="#222",lw=1.1))
        bp["boxes"][0].set(facecolor=colors[grp],alpha=0.75,edgecolor="#333",lw=0.5)
        jitter=np.random.RandomState(gi*2+j).normal(0,w*0.09,len(v))
        ax.scatter(x+jitter,v,s=3,color="#333",alpha=0.35,zorder=3)
    # significance star
    pv=st[g][2]
    star="***" if pv<1e-3 else "**" if pv<1e-2 else "*" if pv<0.05 else "n.s."
    ytop=lam[lam.gene==g]["log1p_cpm"].max()
    ax.text(gi,ytop+0.15,star,ha="center",fontsize=8)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes,fontstyle="italic")
ax.set_ylabel("Expression (log\u2081p CPM)"); ax.set_xlabel("Nuclear-architecture gene")
# add headroom so the legend sits in a clear band above all boxes/stars
_ymax=lam["log1p_cpm"].max()
ax.set_ylim(top=_ymax+1.15)
ax.set_title("Nuclear-lamina and pore genes are downregulated\nin substantia-nigra DA neurons of PD patients",loc="left")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc=colors["Control"],label="Control (n=75 pseudobulk)"),
                   Patch(fc=colors["PD"],label="PD (n=45 pseudobulk)")],frameon=False,fontsize=6.5,loc="upper left",bbox_to_anchor=(0.0,1.0),ncol=2)
set_frame(ax)
fig.suptitle("Figure S10. Nuclear-architecture genes show reduced expression in PD dopaminergic neurons",
             fontsize=8.5,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.94]); fig.savefig(f"{OUT}/FigureS10.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS10.pdf",bbox_inches="tight"); print("S4 done | Kamath SCP1768 DA pseudobulk")
