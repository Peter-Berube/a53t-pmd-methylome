import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


s1=pd.read_csv(f"{D}/Supplementary_Data_S1.csv")   # hiPSC DMRs (814)
s2=pd.read_csv(f"{D}/Supplementary_Data_S2.csv")   # A9-hiN DMRs (119,669)
# canonical DML counts (manuscript ¶22/¶26): hiPSC 81,330 (63% hypo/37% hyper); A9-hiN 2,148,838 (82.7% hyper)
dml={"hiPSC":dict(total=81330,hypo=63.0,hyper=37.0),
     "A9-hiN":dict(total=2148838,hypo=100-82.7,hyper=82.7)}  # callDML on the CpG-only pooled test, p < 0.001, delta 0.2, chr1-22,X,Y: 2,148,838 DMLs, 1,777,960 hyper
COL={"hyper":"#c0392b","hypo":"#2c7fb8"}
STAGE_C={"hiPSC":"#9970ab","A9-hiN":"#5aae61"}
fig,axs=plt.subplots(2,4,figsize=(12.4,6.0)); 
def stagestats(df): 
    vc=df.direction.value_counts(); h=vc.get("hyper",0); hp=vc.get("hypo",0)
    return h,hp,h+hp
h1,hp1,t1=stagestats(s1); h2,hp2,t2=stagestats(s2)

# --- Row 1: DML/DMR scale + direction ---
# A: DML count (log) by stage
ax=axs[0,0]
x=[0,1]; tots=[dml["hiPSC"]["total"],dml["A9-hiN"]["total"]]
ax.bar(x,tots,color=[STAGE_C["hiPSC"],STAGE_C["A9-hiN"]],edgecolor="#333",lw=0.4)
ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(["hiPSC","A9-hiN"])
for i,t in enumerate(tots): ax.text(i,t*1.3,("81,330" if i==0 else "~2.1M"),ha="center",fontsize=7)
ax.set_ylabel("DMLs (single-CpG, log scale)")
ax.set_title("Single-CpG changes expand ~26-fold\nwith neuronal differentiation",loc="left")
ax.set_ylim(1e4,1e7)
# B: DMR count by stage
ax=axs[0,1]
ax.bar(x,[t1,t2],color=[STAGE_C["hiPSC"],STAGE_C["A9-hiN"]],edgecolor="#333",lw=0.4)
ax.set_yscale("log"); ax.set_xticks(x); ax.set_xticklabels(["hiPSC","A9-hiN"])
for i,t in enumerate([t1,t2]): ax.text(i,t*1.3,f"{t:,}",ha="center",fontsize=7)
ax.set_ylabel("DMRs (log scale)")
ax.set_title("DMRs expand 147-fold\n(814 \u2192 119,669)",loc="left")
ax.set_ylim(1e2,3e5)
# C: DMR direction composition (stacked %) by stage
ax=axs[0,2]
for i,(st,h,hp,t) in enumerate([("hiPSC",h1,hp1,t1),("A9-hiN",h2,hp2,t2)]):
    ax.bar(i,100*hp/t,color=COL["hypo"],edgecolor="#333",lw=0.4)
    ax.bar(i,100*h/t,bottom=100*hp/t,color=COL["hyper"],edgecolor="#333",lw=0.4)
    ax.text(i,100*hp/t/2,f"{100*hp/t:.0f}%",ha="center",va="center",fontsize=7,color="white")
    ax.text(i,100*hp/t+100*h/t/2,f"{100*h/t:.0f}%",ha="center",va="center",fontsize=7,color="white")
ax.set_xticks([0,1]); ax.set_xticklabels(["hiPSC","A9-hiN"]); ax.set_ylabel("DMR direction (%)")
ax.set_title("Direction shifts from balanced\nto strongly hypermethylated",loc="left")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc=COL["hyper"],label="Hypermethylated"),Patch(fc=COL["hypo"],label="Hypomethylated")],
          frameon=False,fontsize=6,loc="upper left",bbox_to_anchor=(1.02,1.0))

# --- Row 2: DMR property distributions, both stages overlaid ---
# D: DMR length
ax=axs[1,0]
for st,df,c in [("hiPSC",s1,STAGE_C["hiPSC"]),("A9-hiN",s2,STAGE_C["A9-hiN"])]:
    ax.hist(df.length/1000,bins=np.linspace(0,5,40),density=True,color=c,alpha=0.55,label=f"{st} (median {df.length.median():.0f} bp)")
ax.set_xlabel("DMR length (kb)"); ax.set_ylabel("Density"); ax.legend(frameon=False,fontsize=6)
ax.set_title("DMR length distribution",loc="left")
# E: CpGs per DMR
ax=axs[1,1]
for st,df,c in [("hiPSC",s1,STAGE_C["hiPSC"]),("A9-hiN",s2,STAGE_C["A9-hiN"])]:
    ax.hist(df.num_CpGs,bins=np.linspace(0,200,40),density=True,color=c,alpha=0.55,label=f"{st} (median {df.num_CpGs.median():.0f})")
ax.set_xlabel("CpGs per DMR"); ax.set_ylabel("Density"); ax.legend(frameon=False,fontsize=6)
ax.set_title("CpG density per DMR",loc="left")
# F: effect size |Δβ| by stage and direction
ax=axs[1,2]
w=0.35
for i,(st,df) in enumerate([("hiPSC",s1),("A9-hiN",s2)]):
    for j,dirn in enumerate(["hyper","hypo"]):
        v=df.loc[df.direction==dirn,"methylation_difference"].abs()
        pos=i+(j-0.5)*w
        bp=ax.boxplot(v,positions=[pos],widths=w*0.85,patch_artist=True,showfliers=False,medianprops=dict(color="#222",lw=1))
        bp["boxes"][0].set(facecolor=COL[dirn],alpha=0.8,edgecolor="#333",lw=0.4)
ax.set_xticks([0,1]); ax.set_xticklabels(["hiPSC","A9-hiN"]); ax.set_ylabel("|\u0394\u03b2| (A53T \u2212 WT)")
ax.set_title("Effect size by stage and direction",loc="left")
ax.legend(handles=[Patch(fc=COL["hyper"],label="Hyper"),Patch(fc=COL["hypo"],label="Hypo")],frameon=False,fontsize=6,loc="upper left")
# --- G: threshold sweep (R2-1 sensitivity) ---
sw=pd.read_csv(f"{D}/r2_1_callDMR_sweep_vehicleonly.csv")
axg=axs[1,3]
mk={0.1:"o",0.2:"s",0.3:"^"}
for dl,g in sw.groupby("delta"):
    g=g.sort_values("p.threshold")
    axg.plot(g["n_DMRs"],g["pct_hyper"],marker=mk[dl],ms=5,lw=1,label=f"\u03b4={dl}",color={0.1:"#5aae61",0.2:"#7b3294",0.3:"#d6604d"}[dl])
axg.set_xscale("log"); axg.set_xlabel("DMRs called (log scale)"); axg.set_ylabel("Hypermethylated (%)")
axg.set_ylim(78,95); axg.axhspan(83,91,color="#ccc",alpha=0.3,zorder=0)
axg.set_title("Hypermethylation bias is threshold-invariant\n(3\u00d73 DSS grid: 17,839\u2013237,445 DMRs, 83\u201391% hyper)",loc="left",fontsize=6.5)
axg.legend(frameon=False,fontsize=6,title="callDMR \u03b4",title_fontsize=6,loc="lower right")
# panel letters for the 7 used axes; hide the 8th (axs[0,3] is unused -> move G there? keep bottom-right)
used=[axs[0,0],axs[0,1],axs[0,2],axs[1,0],axs[1,1],axs[1,2],axs[1,3]]
axs[0,3].axis("off")
for i,ax in enumerate(used): panel_letter(ax,"ABCDEFG"[i]); set_frame(ax)
fig.suptitle("Figure S2. Methylation remodeling scales from hiPSC to A9 dopaminergic neurons",
             fontsize=8.8,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.95]); fig.savefig(f"{OUT}/FigureS2.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS2.pdf",bbox_inches="tight"); print("stage-contrast done")
