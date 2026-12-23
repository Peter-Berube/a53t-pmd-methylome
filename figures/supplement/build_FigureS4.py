import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np, pandas as pd, os
from scipy.stats import spearmanr
import sys; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figstyle import apply_figure_style, panel_letter, set_frame
apply_figure_style(sizes=(8,7,6))
BASE=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
D=f"{BASE}/data/supplement"; OUT=f"{BASE}/figures/output/supplement"; os.makedirs(OUT, exist_ok=True)

m = pd.read_csv(f"{D}/motif_enrichment_by_chromosome_class.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.42))

# (a) MEF2-family and nuclear-receptor motifs in hypomethylated DMRs, by chromosome class and background
ax = axs[0]
SEL = [("MEF2c", "Mef2c(MADS)"), ("MEF2a", "Mef2a(MADS)"), ("THRα", "THRa(NR)"), ("LXRE", "LXRE(NR)")]
SETS = [("hypo_chrX_Xbg", "X-linked (X-chromosome background)", "#1f5fa8"),
        ("hypo_chrX", "X-linked (autosomal background)", "#6aaed6"),
        ("hypo_all", "all hypomethylated", "#9e9e9e"),
        ("hypo_autosomal", "autosomal (autosomal background)", "#d9d9d9")]
h = 0.2
for j, (key, lab, col) in enumerate(SETS):
    d = m[m["DMR_set"] == key]
    for i, (short, pre) in enumerate(SEL):
        r = d[d["motif"].str.startswith(pre)].iloc[0]
        y = i + (1.5 - j) * h
        ax.barh(y, r["fold"] - 1, left=1, height=h, color=col, edgecolor="#333", lw=0.3, label=f"{lab}, n = {int(r['n_DMRs']):,}" if i == 0 else None)
        if r["q"] < 0.05 and r["fold"] > 1:
            ax.text(r["fold"] + 0.012, y, "*", va="center", ha="left", fontsize=7)
ax.axvline(1, color="#555", ls="--", lw=0.8)
ax.set_yticks(range(len(SEL))); ax.set_yticklabels([s for s, _ in SEL])
ax.set_xlabel("Fold enrichment over GC-matched background"); ax.set_xlim(0.5, 1.5)
ax.set_title("Hypomethylated DMRs", loc="left"); set_frame(ax)
ax.legend(frameon=False, fontsize=5.8, loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=2, handlelength=1.0, columnspacing=1.0)

# (b) autosomal hypermethylated DMRs: enrichment against the CpG content of the motif
ax = axs[1]
d = m[m["DMR_set"] == "hyper_autosomal"].copy()
d["grp"] = d["n_CpG"].clip(upper=2)
rng = np.random.default_rng(1); counts = []
sig = (d["q"] < 0.05) & (d["fold"] > 1)
for g in (0, 1, 2):
    s = d[d["grp"] == g]
    x = g + rng.uniform(-0.25, 0.25, len(s))
    ss = sig[s.index].to_numpy()
    ax.scatter(x[~ss], np.log2(s["fold"])[~ss], s=5, color="#bdbdbd", lw=0, zorder=2)
    ax.scatter(x[ss], np.log2(s["fold"])[ss], s=6, color="#c0392b", lw=0, zorder=3)
    ax.hlines(np.log2(s["fold"]).median(), g - 0.32, g + 0.32, color="k", lw=1.2, zorder=4)
    counts.append((g, len(s), int(ss.sum())))
rho, p = spearmanr(d["n_CpG"], d["fold"])
ax.axhline(0, color="#555", ls="--", lw=0.8)
lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.2 * (hi - lo))
for g, n, k in counts:
    ax.text(g, 0.99, f"{n} motifs\n{k} enriched", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["0", "1", "≥2"]); ax.set_xlim(-0.6, 2.6)
ax.set_xlabel("CpG dinucleotides in motif consensus"); ax.set_ylabel("log$_2$ fold enrichment")
ax.set_title(f"Autosomal hypermethylated DMRs (n = {int(d['n_DMRs'].iloc[0]):,})", loc="left"); set_frame(ax)
ax.text(0.03, 0.04, f"Spearman ρ = {rho:.2f}".replace("-", "−"), transform=ax.transAxes, fontsize=6.5, va="bottom")
ax.scatter([], [], s=8, color="#c0392b", label="enriched (q < 0.05)"); ax.scatter([], [], s=8, color="#bdbdbd", label="other motifs")
ax.legend(frameon=False, fontsize=5.8, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, handletextpad=0.2, columnspacing=1.0)
panel_letter(axs[0], "A"); panel_letter(axs[1], "B")
fig.suptitle("Figure S4. Known-motif enrichment in DMRs of the isogenic pair by chromosome class",
             fontsize=8.5, fontweight="bold", x=0.02, ha="left")
fig.subplots_adjust(left=0.09, right=0.98, top=0.80, bottom=0.26)
fig.savefig(f"{OUT}/FigureS4.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{OUT}/FigureS4.pdf", bbox_inches="tight")
print("S4 done", f"rho={rho:.3f} p={p:.2g}", int(sig.sum()), "enriched of", len(d))
