import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


from scipy.stats import norm
def wilson(k,n,z=1.96):
    if n==0: return (0,0)
    p=k/n; d=1+z*z/n
    c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return (100*(c-h),100*(c+h))
eff=pd.read_csv(f"{D}/concordance_450k_effectsize.csv")
conc=(np.sign(eff.our_delta)==np.sign(eff.pd_delta)).astype(int).values
inpmd=eff.in_pmd.astype(bool).values
obs_in=conc[inpmd].mean(); obs_out=conc[~inpmd].mean(); n_in=int(inpmd.sum())
rng=np.random.default_rng(0); N=10000
null=np.array([rng.permutation(conc)[:n_in].mean() for _ in range(N)])   # histogram only
# exact null of the shuffle (sampling n_in of the sites without replacement): mean, SD and tail probability
from scipy.stats import hypergeom
Ntot=len(conc); K=int(conc.sum()); p0=K/Ntot
sd0=np.sqrt(p0*(1-p0)/n_in*(Ntot-n_in)/(Ntot-1))
zscore=(obs_in-p0)/sd0; p_exact=hypergeom.sf(int(conc[inpmd].sum())-1,Ntot,K,n_in)

wg=pd.read_csv(f"{D}/methylation_concordance_stratified.csv")   # WGBS: cls,n,enrichment,dir_agree,p
ar=pd.read_csv(f"{D}/methylation_450k_stratified.csv")          # 450K: platform,cls,n,dir_agree,p

fig,axs=plt.subplots(1,2,figsize=(9.0,3.9))
# --- A: permutation null ---
ax=axs[0]
ax.hist(100*null,bins=40,color="#b0b0b0",edgecolor="none",alpha=0.85,density=False)
ax.axvline(100*obs_in,color="#c0392b",lw=2,label=f"Observed in-PMD ({100*obs_in:.1f}%)")
ax.axvline(100*obs_out,color="#2c7fb8",lw=2,ls="--",label=f"Outside-PMD ({100*obs_out:.1f}%)")
ax.set_xlabel("Within-PMD directional concordance (%)"); ax.set_ylabel("Permutations")
_m,_e=f"{p_exact:.0e}".split("e-")
ax.set_title(f"Marginal-preserving permutation null\n(z = {zscore:.1f}, hypergeometric p = {_m} \u00d7 10$^{{\u2212{int(_e)}}}$)",loc="left")
ax.legend(frameon=False,fontsize=6,loc="upper left")
ax.text(100*null.mean(),ax.get_ylim()[1]*0.5,f"null\n{100*null.mean():.1f}%",ha="center",fontsize=6,color="#555")
# --- B: stratified concordance both cohorts + Wilson CIs ---
ax=axs[1]
order=["stable","remodeled","nonPMD"]; lab={"stable":"Stable\nPMD","remodeled":"Remodeled\nPMD","nonPMD":"non-PMD"}
COLc={"stable":"#5aae61","remodeled":"#c0392b","nonPMD":"#999999"}
xpos=np.arange(3); w=0.38
for j,(name,tab,off) in enumerate([("WGBS",wg,-w/2),("450K",ar[ar.platform=="450K"] if "platform" in ar else ar,w/2)]):
    t=tab.set_index("cls")
    for i,cl in enumerate(order):
        if cl not in t.index: continue
        r=t.loc[cl]; n=int(r["n"]); da=float(r["dir_agree"]); pct=da*100 if da<=1 else da
        lo,hi=wilson(round(n*pct/100),n)
        ax.bar(xpos[i]+off,pct,w,color=COLc[cl],edgecolor="#333",lw=0.4,alpha=0.7 if j==0 else 1.0,
               hatch="" if j==1 else "///")
        ax.errorbar(xpos[i]+off,pct,yerr=[[pct-lo],[hi-pct]],fmt="none",ecolor="#222",lw=0.8,capsize=2)
ax.axhline(50,color="#888",ls=":",lw=0.8); ax.set_xticks(xpos); ax.set_xticklabels([lab[c] for c in order])
ax.set_ylabel("Directional concordance with PD (%)"); ax.set_ylim(0,100)
ax.set_title("Stratified concordance, both cohorts\n(Wilson 95% CI)",loc="left")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(fc="#777",hatch="///",label="WGBS (FS-2019)"),Patch(fc="#777",label="450K (FS-2015)")],
          frameon=False,fontsize=6,loc="lower right")
for i,ax in enumerate(axs): panel_letter(ax,"AB"[i]); set_frame(ax)
fig.suptitle("Figure S11. Within-PMD agreement exceeds the expectation from shared hypermethylation bias",
             fontsize=8.6,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93])
fig.savefig(f"{OUT}/FigureS11.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS11.pdf",bbox_inches="tight")
print(f"S10: in-PMD {100*obs_in:.1f}% out {100*obs_out:.1f}% null {100*p0:.1f}% exact z={zscore:.2f} p={p_exact:.1e}")
