#!/usr/bin/env python
"""Read-weighted CpG methylation inside and outside a set of PMDs, per library.

Usage:
    python pmd_interior_methylation.py <PMDs.bed> <output.tsv> <per-CpG file> [<per-CpG file> ...]

For each per-CpG file, sums methylated and total reads over all autosomal CpGs that fall inside
(or outside) the BED intervals and reports methylated / total. Accepts two layouts, plain or gzip:
    DSS count table      chr pos N X                       (N total reads, X methylated reads)
    dnmtools counts      chr pos strand context level coverage
Header lines and non-autosomal contigs are skipped. Results are appended to <output.tsv> with
columns: file, in_PMD, out_PMD, out_minus_in, CpGs_in, CpGs_out.

Example (isogenic pair on the PMDs of the corrected neurons; Figure 4E values 0.38 and 0.52):
    python pmd_interior_methylation.py data/original_PMDs_hg38_3227.bed pmd_interior.tsv \\
        raw/190214_Lipton_hs_21d_DA_neuron_*_Vehicle_rep*.DSS.tsv.gz
"""
import sys, gzip, bisect, os
if len(sys.argv) < 4:
    sys.exit(__doc__)
bed, out = sys.argv[1], sys.argv[2]; files = sys.argv[3:]
AUTO = {"chr%d" % i for i in range(1, 23)}
iv = {}
for l in open(bed):
    f = l.split()
    if len(f) >= 3 and f[0] in AUTO: iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
starts, ends = {}, {}
for c in iv:
    iv[c].sort(); starts[c] = [a for a, b in iv[c]]; ends[c] = [b for a, b in iv[c]]
def inside(c, p):
    s = starts.get(c)
    if not s: return False
    i = bisect.bisect_right(s, p) - 1
    return i >= 0 and p < ends[c][i]
with open(out, "a") as o:
    for fn in files:
        if not os.path.exists(fn): o.write("%s\tMISSING\n" % fn); continue
        op = gzip.open if fn.endswith(".gz") else open
        mi = ti = mo = to = ni = no = 0
        with op(fn, "rt") as f:
            for l in f:
                x = l.split()
                if len(x) < 4 or x[0] not in AUTO: continue
                try:
                    p = int(x[1])
                    if len(x) >= 6:            # dnmtools counts: chr pos strand context level coverage
                        t = int(x[5]); m = float(x[4]) * t
                    else:                      # DSS format: chr pos N X
                        t = int(x[2]); m = float(x[3])
                except ValueError:
                    continue
                if t <= 0: continue
                if inside(x[0], p): mi += m; ti += t; ni += 1
                else: mo += m; to += t; no += 1
        o.write("%s\t%.4f\t%.4f\t%.4f\t%d\t%d\n" % (os.path.basename(fn), mi / max(ti, 1), mo / max(to, 1), mo / max(to, 1) - mi / max(ti, 1), ni, no))
        o.flush()
