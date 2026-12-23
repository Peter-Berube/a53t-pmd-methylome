import gzip
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
from matplotlib.gridspec import GridSpec
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)
DL=os.environ.get("A53T_RAW", f"{BASE}/raw")+"/"  # per-CpG count tables of the four vehicle libraries (GEO GSE319831), plain or .gz

choza_pl=pd.read_csv(f"{D}/choza_pointlevel_concordant_autosomal.csv")
loci2={}
for g in ["ATP10B","SATB1","GALC"]:
    sub=choza_pl[choza_pl["gene"]==g]; c=sub["chr"].iloc[0]; ctr=int(sub["pos"].mean())
    loci2[g]=(c,ctr-40000,ctr+40000)
LBIN=1000
files={"A53T_r1":"190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep1.DSS.tsv",
       "A53T_r2":"190214_Lipton_hs_21d_DA_neuron_A53T_Vehicle_rep2.DSS.tsv",
       "Corr_r1":"190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep1.DSS.tsv",
       "Corr_r2":"190214_Lipton_hs_21d_DA_neuron_Corrected_Vehicle_rep2.DSS.tsv"}
chrs_needed={c for c,s,e in loci2.values()}
lacc2={}
for samp,fn in files.items():
    bs={ln:{} for ln in loci2}
    with (gzip.open(DL+fn+".gz","rt") if os.path.exists(DL+fn+".gz") else open(DL+fn)) as f:
        next(f)
        for line in f:
            sp=line.find(" "); c=line[:sp]
            if c not in chrs_needed: continue
            rest=line[sp+1:].split(" "); pos=int(rest[0])
            for ln,(rc,rs,re_) in loci2.items():
                if c==rc and rs<=pos<re_:
                    b=(pos-rs)//LBIN; d=bs[ln].get(b)
                    if d: d[0]+=int(rest[2]); d[1]+=int(rest[1])
                    else: bs[ln][b]=[int(rest[2]),int(rest[1])]
    lacc2[samp]=bs
def locus_track2(ln):
    c,s,e=loci2[ln]; nb=(e-s)//LBIN+1; out={}
    for geno,samps in [("A53T",["A53T_r1","A53T_r2"]),("Corr",["Corr_r1","Corr_r2"])]:
        X=np.zeros(nb); N=np.zeros(nb)
        for sm in samps:
            for b,(x,n) in lacc2[sm][ln].items(): X[b]+=x; N[b]+=n
        with np.errstate(invalid="ignore",divide="ignore"): out[geno]=np.where(N>=5,X/N,np.nan)
    return (s+np.arange(nb)*LBIN+LBIN/2),out,(c,s,e)
ltracks2={ln:locus_track2(ln) for ln in loci2}
def smooth(y,w=3):
    out=y.copy()
    for i in range(len(y)):
        lo,hi=max(0,i-w),min(len(y),i+w+1); seg=y[lo:hi]; seg=seg[~np.isnan(seg)]
        out[i]=seg.mean() if len(seg) else np.nan
    return out
genes3=["ATP10B","SATB1","GALC"]
A53T_C="#c0392b"; CORR_C="#2c7fb8"; PRIM_C="#4a9d4a"
fig=plt.figure(figsize=(9.5,4.0))
gs=GridSpec(2,3,height_ratios=[3,1],hspace=0.08,wspace=0.16)
for j,ln in enumerate(genes3):
    x,o,coord=ltracks2[ln]; c,s,e=coord; xr=(x-s)/1e3
    axT=fig.add_subplot(gs[0,j]); axP=fig.add_subplot(gs[1,j],sharex=axT)
    axT.plot(xr,smooth(o["Corr"]),color=CORR_C,lw=1.3,label="Corrected (WT)",zorder=3)
    axT.plot(xr,smooth(o["A53T"]),color=A53T_C,lw=1.3,label="A53T",zorder=3)
    axT.set_ylim(0,1); axT.set_xlim(0,(e-s)/1e3)
    dmu=np.nanmean(o["A53T"])-np.nanmean(o["Corr"])
    axT.set_title(f"$\\it{{{ln}}}$",loc="left")
    axT.text(0.97,0.08,f"model Δ={dmu:+.2f}",transform=axT.transAxes,ha="right",fontsize=7,
             bbox=dict(boxstyle="round,pad=0.2",fc="white",ec="0.7",alpha=0.9))
    plt.setp(axT.get_xticklabels(),visible=False)
    sub=choza_pl[choza_pl["gene"]==ln].sort_values("pos")
    ppos=(sub["pos"].values-s)/1e3
    axP.bar(ppos,sub["d5hmC"].values,width=2.2,color=PRIM_C,zorder=3)
    axP.axhline(0,color="0.5",lw=0.5); axP.set_ylim(0,0.09); axP.set_yticks([0,0.04,0.08])
    axP.set_xlabel(f"{c}  (kb from {s/1e6:.2f} Mb)",fontsize=7)
    for pp in ppos: axT.axvline(pp,color=PRIM_C,lw=0.5,ls=":",alpha=0.5,zorder=1)
    if j==0:
        axT.set_ylabel("WGBS\nmethylation",fontsize=8)
        axP.set_ylabel("primary PD\nΔ5hmC",color=PRIM_C,fontsize=7.5)
    axP.tick_params(labelsize=6)
    for lab in axP.get_yticklabels(): lab.set_color(PRIM_C)
    panel_letter(axT,chr(97+j))
fig.axes[0].legend(loc="upper left",frameon=False,fontsize=6.5)
fig.suptitle("Figure S7. A53T-model hypermethylation coincides with primary-PD 5hmC gain at Parkinson's disease gene loci",
             fontsize=8.2,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.94])
fig.savefig(f"{OUT}/FigureS7.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS7.pdf",bbox_inches="tight"); print("S6 locus done")
