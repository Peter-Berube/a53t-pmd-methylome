"""Figure 3C check: gain (A53T - corrected) by corrected-baseline bin, inside vs outside corrected-neuron PMDs,
from the four vehicle per-CpG tables (reads pooled per genotype, coverage >= 4 in each genotype, autosomes)."""
import gzip, sys, bisect, numpy as np, pandas as pd
R = sys.argv[1]; D = R + "/raw/190214_Lipton_hs_21d_DA_neuron_%s.DSS.tsv.gz"
def load_bed(k):
    return pd.read_csv(R + "/data/intermediate/190214_Lipton_hs_21d_DA_neuron_%s.output.bed" % k, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"])
b = pd.concat([load_bed("Corrected_Vehicle_rep1"), load_bed("Corrected_Vehicle_rep2")]); iv = {}
for c, g in b.groupby("chr"):
    g = g.sort_values("s"); m = []
    for s, e in zip(g.s, g.e):
        if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
        else: m.append([s, e])
    iv[c] = (np.array([x[0] for x in m]), np.array([x[1] for x in m]))
AUTO = {"chr%d" % i for i in range(1, 23)}
def rdr(k):
    f = gzip.open(D % k, "rt"); next(f)
    for line in f:
        a = line.split(); yield a[0], int(a[1]), int(a[2]), int(a[3])
gens = {k: rdr(v) for k, v in {"A1": "A53T_Vehicle_rep1", "A2": "A53T_Vehicle_rep2", "C1": "Corrected_Vehicle_rep1", "C2": "Corrected_Vehicle_rep2"}.items()}
cur = {k: next(g) for k, g in gens.items()}; order = {}
def keyf(v):
    if v[0] not in order: order[v[0]] = len(order)
    return (order[v[0]], v[1])
S = np.zeros((2, 20)); N = np.zeros((2, 20), dtype=np.int64)
while all(c is not None for c in cur.values()):
    keys = {k: keyf(cur[k]) for k in cur}; mn = min(keys.values()); at = [k for k in cur if keys[k] == mn]
    if len(at) == 4:
        c, p = cur["C1"][0], cur["C1"][1]
        if c in AUTO:
            wN = cur["C1"][2] + cur["C2"][2]; aN = cur["A1"][2] + cur["A2"][2]
            if wN >= 4 and aN >= 4:
                wt = (cur["C1"][3] + cur["C2"][3]) / wN; a = (cur["A1"][3] + cur["A2"][3]) / aN
                if wt > 0:
                    bi = min(int(np.ceil(wt / 0.05)) - 1, 19); inp = 0
                    if c in iv:
                        i = bisect.bisect_right(iv[c][0], p) - 1
                        if i >= 0 and p < iv[c][1][i]: inp = 1
                    S[inp, bi] += a - wt; N[inp, bi] += 1
    for k in at: cur[k] = next(gens[k], None)
out = pd.DataFrame({"wtbin": ["(%.2f, %.2f]" % (i * 0.05, (i + 1) * 0.05) for i in range(20)], "outside": S[0] / N[0], "inside": S[1] / N[1], "n_out": N[0], "n_in": N[1]}); out["diff"] = out.inside - out.outside
out.to_csv("fig3C_vehicle_recompute.csv", index=False); print(out.round(3).to_string(index=False))
