"""Count CpG dinucleotides in each gene body (GRCh38), for the CpG-content-weighted null of the GO analysis.
Usage: python gene_cpg_counts.py <hg38.2bit> <gene table csv with gene_name,chr,start,end> <out csv>"""
import sys, pandas as pd, py2bit
tb = py2bit.open(sys.argv[1]); g = pd.read_csv(sys.argv[2], usecols=["gene_name", "chr", "start", "end"]); n = []
cl = tb.chroms()
for c, s, e in zip(g.chr, g.start, g.end):
    if c not in cl: n.append(0); continue
    s = max(int(s), 0); e = min(int(e), cl[c]); seq = tb.sequence(c, s, e).upper() if e > s else ""
    n.append(seq.count("CG"))
g["n_CpG"] = n; g.to_csv(sys.argv[3], index=False); print(g.n_CpG.describe())
