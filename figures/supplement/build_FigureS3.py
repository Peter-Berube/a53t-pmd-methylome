import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)


fig,axs=plt.subplots(1,2,figsize=(9.6,4.4),gridspec_kw=dict(width_ratios=[1.3,1.0],wspace=0.6))

# ---- Panel A: nominal synaptic terms (promoter-DMR genes) ----
ax=axs[0]
go=pd.read_csv(f"{D}/promoterDMR_GO_enrichr_raw.csv")
neu_pat="synap|adhesion|glutam|junction|neuron|axon|dendrit|channel|presynap"
neu=go[go.term.str.contains(neu_pat,case=False)].sort_values("p_raw").head(10).copy()
neu["nlp"]=-np.log10(neu["p_raw"]); neu=neu.sort_values("nlp")
y=np.arange(len(neu))
ax.barh(y,neu["nlp"],color="#2c7fb8",edgecolor="#333",lw=0.4)
ax.axvline(-np.log10(0.05),color="#555",ls="--",lw=0.9)
ax.text(-np.log10(0.05)+0.05,3.5,"nominal p = 0.05",color="#555",fontsize=6,va="center",ha="left")
ax.set_yticks(y); ax.set_yticklabels([t.split(" (GO")[0] for t in neu["term"]],fontsize=6.5)
ax.set_xlabel("\u2212log\u2081\u2080 nominal p")
ax.set_title("Neuronal/synaptic processes among promoter-DMR genes\n(nominal enrichment only)",loc="left")
ax.text(0.97,0.04,"None survives multiple-testing\ncorrection (FDR \u2265 0.99)",
        transform=ax.transAxes,ha="right",va="bottom",fontsize=6.5,color="#c0392b",
        bbox=dict(boxstyle="round,pad=0.3",fc="#fdecea",ec="#c0392b",lw=0.6))
panel_letter(ax,"A"); set_frame(ax)

# ---- Panel B: CpG-corrected FDR-significant term counts by DMR stratum ----
# Only the three strata run through the identical CpG-density-permutation method
# are comparable here (eroded-PMD was tested by Enrichr genome-BH, not the same
# correction, so it is not shown on this axis). Message: zero outside PMDs, and
# even the terms that do survive inside PMDs are CpG-dense gene-family background
# (metabolic/immune/olfactory), not synaptic or PD-specific pathways.
ax=axs[1]
def _nsig(fn):
    df=pd.read_csv(f"{D}/{fn}")
    return int((df["FDR"]<0.05).sum())
strata=[
 ("Outside PMD","GO_cpg_corrected_nonPMD_DMR.csv","#999999"),
 ("All DMR genes","GO_cpg_corrected_all_DMR.csv","#7f7f7f"),
 ("Remodeled PMD","remodeled_GO_cpg_corrected_FINAL.csv","#b2182b"),
]
labels=[s[0] for s in strata]; vals=[_nsig(s[1]) for s in strata]; cols=[s[2] for s in strata]
x=np.arange(len(labels))
ax.bar(x,vals,color=cols,edgecolor="#333",lw=0.5,width=0.6)
for xi,v in zip(x,vals):
    ax.text(xi,v+0.6,str(v),ha="center",va="bottom",fontsize=8,fontweight="bold")
ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=7)
ax.set_ylabel("GO terms passing FDR < 0.05\n(CpG-density corrected)")
ax.set_ylim(0,max(vals)+6)
ax.set_title("Terms passing after CpG-content correction,\nby nuclear architecture",loc="left")
ax.text(0.03,0.97,"Remodeled PMDs: mainly immune, metabolic and\nsensory families; chemical synaptic transmission\nalso passes (FDR = 0.04)",
        transform=ax.transAxes,ha="left",va="top",fontsize=5.8,color="#555",style="italic")
panel_letter(ax,"B"); set_frame(ax)

fig.suptitle("Figure S3. Gene-ontology enrichment for A9-hiN DMR genes, by nuclear-architecture stratum",
             fontsize=8.5,fontweight="bold",x=0.02,ha="left")
fig.tight_layout(rect=[0,0,1,0.93]); fig.savefig(f"{OUT}/FigureS3.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS3.pdf",bbox_inches="tight")
print("S3 done | CpG-corrected FDR-sig by stratum:",dict(zip(labels,vals)))
