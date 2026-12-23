import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


ident=pd.read_csv(f"{D}/multiatlas_celltype_identity_rank.csv")
valid=ident[ident.atlas.isin(["Agarwal","Martirosyan"])].copy()
sysmap={"Our_A53T_model":"A53T model (this study)","Human_iDAN_2D":"Human iDAN (direct conv.)",
        "GSE131597_A53T_line":"A53T line (GSE131597)","Kim_2D_iDA":"Kim 2D-iDA"}
sysorder=["Our_A53T_model","Human_iDAN_2D","GSE131597_A53T_line","Kim_2D_iDA"]
fig,axs=plt.subplots(1,2,figsize=(7.4,3.9))
for ax,atlas in zip(axs,["Agarwal","Martirosyan"]):
    d=valid[valid.atlas==atlas].set_index("system").reindex(sysorder).reset_index()
    y=np.arange(len(d))[::-1]
    cols=["#c0392b" if s=="Our_A53T_model" else "#4575b4" for s in d["system"]]
    ax.barh(y,d["DA_rho"],color=cols,edgecolor="#333",lw=0.4,height=0.6)
    ax.axvline(0,color="#555",lw=0.7)
    for yi,(_,row) in zip(y,d.iterrows()):
        r=row["DA_rho"]
        if r>=0:
            ax.text(r+0.01,yi,f"rank {int(row['DA_rank'])}/7",va="center",ha="left",fontsize=6)
        else:
            ax.text(0.01,yi,f"rank {int(row['DA_rank'])}/7",va="center",ha="left",fontsize=6,color="#555")
    ax.set_yticks(y); ax.set_yticklabels([sysmap[s] for s in d["system"]],fontsize=6.5)
    ax.set_xlabel("DA-neuron identity (\u03c1, informative genes)")
    ax.set_xlim(-0.25,0.4)
    ax.set_title(f"{atlas} SN atlas",loc="left")
    set_frame(ax)
panel_letter(axs[0],"A"); panel_letter(axs[1],"B")
fig.suptitle("Figure S8. The A53T model classifies as a substantia-nigra DA neuron across two SN atlases",
             fontsize=8.2,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(f"{OUT}/FigureS8.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS8.pdf",bbox_inches="tight"); print("S8 done")
