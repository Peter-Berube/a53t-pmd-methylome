#!/usr/bin/env python
"""Share of a DMR set that lies inside a PMD set, relative to the share of the autosomal genome in PMDs.

Usage:
    python dmrs_in_pmds.py <PMDs.bed> <DMRs.bed>

Both files are BED (chr, start, end, optional label in column 4), GRCh38; autosomes only.
Prints the PMD fraction of the autosomes, the fraction of DMRs whose midpoint lies in a PMD and the
fraction with any overlap, each with its fold enrichment, and the midpoint fraction per label.
"""
import sys, bisect
if len(sys.argv) != 3:
    sys.exit(__doc__)
bed, dmr = sys.argv[1], sys.argv[2]
AUTO = {"chr%d" % i for i in range(1, 23)}; iv = {}
for l in open(bed):
    f = l.split()
    if len(f) >= 3 and f[0] in AUTO: iv.setdefault(f[0], []).append((int(f[1]), int(f[2])))
tot = sum(b - a for c in iv for a, b in iv[c]); G = 2875001522.0   # hg38 autosomes
for c in iv: iv[c].sort()
n = mid = anyo = 0; by = {}
for l in open(dmr):
    f = l.split()
    if len(f) < 3 or f[0] not in AUTO: continue
    try: s, e = int(f[1]), int(f[2])
    except ValueError: continue
    n += 1; m = (s + e) // 2; L = iv.get(f[0], []); st = [a for a, b in L]
    i = bisect.bisect_right(st, m) - 1; im = i >= 0 and m < L[i][1]
    j = bisect.bisect_right(st, e) - 1; ao = j >= 0 and L[j][1] > s
    mid += im; anyo += ao
    k = f[3] if len(f) > 3 else "all"; d = by.setdefault(k, [0, 0]); d[0] += 1; d[1] += im
print("PMD bp %d = %.4f of autosomes" % (tot, tot / G))
print("DMRs %d; midpoint in PMD %.4f (enrichment %.2fx); any overlap %.4f (enrichment %.2fx)" % (n, mid / max(n, 1), mid / max(n, 1) / (tot / G), anyo / max(n, 1), anyo / max(n, 1) / (tot / G)))
for k, (a, b) in by.items(): print("  %s: %d DMRs, %.4f in PMD" % (k, a, b / max(a, 1)))
