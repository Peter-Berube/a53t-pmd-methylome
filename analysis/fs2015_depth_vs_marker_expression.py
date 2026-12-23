#!/usr/bin/env python
"""Produces fs2015_depth_vs_marker_expression.csv.

Inputs are looked up by file name in $A53T_RAW (default: <repo>/raw), then in
<repo>/analysis/output, then in <repo>/data and its subfolders. Outputs go to $A53T_OUT
(default: <repo>/analysis/output). See data/README.md for where each input comes from.
"""
import os, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = Path(os.environ.get("A53T_RAW", ROOT / "raw"))
OUT = Path(os.environ.get("A53T_OUT", ROOT / "analysis" / "output"))
OUT.mkdir(parents=True, exist_ok=True)


def raw_input(name):
    for d in (RAW, OUT, ROOT / "data", ROOT / "data" / "intermediate", ROOT / "data" / "supplement"):
        if (d / name).exists():
            return str(d / name)
    sys.exit("missing input: %s (see data/README.md; looked in %s, %s and %s)" % (name, RAW, OUT, ROOT / "data"))


os.chdir(OUT)

import gzip, io, numpy as np, pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf

# Load PMD domains
PMD = pd.read_csv(raw_input("pmd_domain_fate_properties.csv"))

# Load HM450 manifest (hg38)
M = pd.read_csv(raw_input("GPL5175_table.txt"), sep='\t', skiprows=14,
                usecols=['ID', 'gene_assignment'], low_memory=False, on_bad_lines='skip', dtype=str).dropna()
M = M[M.gene_assignment != '---']
M['gene'] = M.gene_assignment.str.split(' // ').str[1].str.strip()

# We need the HM450 manifest with chr/pos info — load from GSE51921 matrix probe list
# and cpgIslandExt for open-sea annotation; both are downloaded below if absent.

# Load GSE51921 series matrix for 450K methylation data (neuron samples)
import requests, zlib

def load_series_matrix(path):
    meta = {}
    with gzip.open(path, 'rt') as fh:
        for l in fh:
            if l.startswith('!Sample_title'): meta['title'] = [x.strip('"\n') for x in l.split('\t')[1:]]
            if l.startswith('!Sample_source_name_ch1'): meta['source'] = [x.strip('"\n') for x in l.split('\t')[1:]]
            if l.startswith('!Sample_geo_accession'): meta['gsm'] = [x.strip('"\n') for x in l.split('\t')[1:]]
            if l.startswith('!series_matrix_table_begin'): break
        B = pd.read_csv(fh, sep='\t', index_col=0, comment='!', low_memory=False)
    B = B.apply(pd.to_numeric, errors='coerce')
    return meta, B

meta21, B21 = load_series_matrix(raw_input("GSE51921_series_matrix.txt.gz"))
S21 = pd.DataFrame(meta21)
S21['stage'] = np.where(S21['title'].str.contains('fibroblast'), 'fibroblast',
               np.where(S21['title'].str.contains('DAn'), 'neuron (30 d)', 'iPSC'))
S21['group'] = np.where(S21['source'].str.contains('LRRK2'), 'LRRK2-PD',
               np.where(S21['source'].str.contains('idiopathic'), 'IPD', 'control'))

# Load GSE51922 series matrix for expression data
def chars(fn):
    out = {}
    with gzip.open(fn, 'rt') as fh:
        for l in fh:
            if l.startswith('!Sample_characteristics_ch1') or l.startswith('!Sample_geo_accession') or l.startswith('!Sample_title'):
                v = [x.strip('"\n') for x in l.split('\t')[1:]]
                k = v[0].split(':')[0] if l.startswith('!Sample_char') else l.split('\t')[0]
                out[k] = [x.split(': ', 1)[-1] for x in v] if l.startswith('!Sample_char') else v
            if l.startswith('!series_matrix_table_begin'): break
    return pd.DataFrame(out)

CE = chars(raw_input("GSE51922_series_matrix.txt.gz"))

with gzip.open(raw_input("GSE51922_series_matrix.txt.gz"), 'rt') as fh:
    for l in fh:
        if l.startswith('!series_matrix_table_begin'):
            break
    E = pd.read_csv(fh, sep='\t', index_col=0, comment='!')

# Load GPL5175 platform annotation
P_plat = pd.read_csv(raw_input("GPL5175_table.txt"), sep='\t', skiprows=14,
                     usecols=['ID', 'gene_assignment'], low_memory=False, on_bad_lines='skip', dtype=str).dropna()
P_plat = P_plat[P_plat.gene_assignment != '---']
P_plat['gene'] = P_plat.gene_assignment.str.split(' // ').str[1].str.strip()

E.index = E.index.astype(str)
E = E.join(P_plat.set_index('ID').gene, how='inner')
G = E.groupby('gene').mean(numeric_only=True)

sets = {
    'DA': ['TH', 'DDC', 'SLC6A3', 'NR4A2', 'LMX1B', 'FOXA2', 'KCNJ6', 'SLC18A2', 'EN1'],
    'neuron': ['MAP2', 'TUBB3', 'SYP', 'STMN2', 'RBFOX3', 'SNAP25'],
    'prolif': ['MKI67', 'TOP2A', 'CDK1', 'CCNB1'],
    'progenitor': ['NES', 'SOX2', 'VIM', 'PAX6'],
    'glia': ['GFAP', 'S100B', 'AQP4']
}

Z = G.sub(G.mean(1), axis=0).div(G.std(1), axis=0)
sc = pd.DataFrame({k: Z.loc[[g for g in v if g in Z.index]].mean() for k, v in sets.items()})
sc['TH'] = G.loc['TH']
sc['pid2'] = CE.set_index('!Sample_geo_accession').loc[sc.index, 'patient id2'].values

# Need F (depth results) and mm (gsm to patient id2 mapping from GSE51921 neuron samples)
# F is built from the 450K methylation data at PMD-annotated probes

CHROMS = [f'chr{i}' for i in range(1, 23)]

def in_iv(chrs, pos, df, c0, s0, e0, pad=0):
    out = np.zeros(len(pos), bool)
    for c in np.unique(chrs):
        g = df[df[c0] == c].sort_values(s0)
        if g.empty:
            continue
        s = g[s0].to_numpy() - pad
        e = g[e0].to_numpy() + pad
        e = np.maximum.accumulate(e)
        ii = np.where(chrs == c)[0]
        k = np.searchsorted(s, pos[ii], side='right') - 1
        out[ii] = (k >= 0) & (pos[ii] < e[np.clip(k, 0, None)])
    return out

# Download HM450 hg38 manifest to get probe coordinates
import urllib.request, os, tempfile

manifest_url = 'https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.manifest.tsv.gz'
manifest_path = 'HM450.hg38.manifest.tsv.gz'
if not os.path.exists(manifest_path):
    urllib.request.urlretrieve(manifest_url, manifest_path)

Mprobe = pd.read_csv(manifest_path, sep='\t',
                     usecols=['CpG_chrm', 'CpG_beg', 'Probe_ID', 'mapQ_A'],
                     low_memory=False)
Mprobe = Mprobe[
    Mprobe.Probe_ID.str.startswith('cg') &
    Mprobe.CpG_chrm.isin(CHROMS) &
    (Mprobe.mapQ_A >= 30)
].set_index('Probe_ID')

# Download CpG island annotation
cgi_url = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz'
cgi_path = 'cpgIslandExt.txt.gz'
if not os.path.exists(cgi_path):
    urllib.request.urlretrieve(cgi_url, cgi_path)

cgi = pd.read_csv(cgi_path, sep='\t', header=None, usecols=[1, 2, 3], names=['chr', 's', 'e'])

chrs = Mprobe.CpG_chrm.to_numpy()
pos = Mprobe.CpG_beg.to_numpy()
Mprobe['opensea'] = ~in_iv(chrs, pos, cgi, 'chr', 's', 'e', pad=4000)
Mprobe['inPMD'] = in_iv(chrs, pos, PMD, 'chr', 'start', 'end')

Mi = Mprobe.loc[Mprobe.index.intersection(B21.index)]
Bo = B21.loc[Mi.index]
inp = Mi.inPMD.to_numpy()
sea = Mi.opensea.to_numpy()

def depth_cols(vals, inp, sea):
    o = {}
    for lab, sel in [('opensea', sea), ('all', np.ones(len(sea), bool))]:
        a_in = np.nanmean(vals[sel & inp])
        a_out = np.nanmean(vals[sel & ~inp])
        o[f'in_{lab}'] = a_in
        o[f'out_{lab}'] = a_out
        o[f'depth_{lab}'] = a_out - a_in
    o['frac_inPMD_opensea_lt06'] = (np.nanmean(vals[sea & inp] < 0.6)
                                    if np.isfinite(vals[sea & inp]).any() else np.nan)
    return o

res = []
for j, col in enumerate(B21.columns):
    r = depth_cols(Bo[col].to_numpy(), inp, sea)
    r.update(gsm=col, title=S21.title[j], stage=S21.stage[j], group=S21.group[j], cohort='FS-2015 (450K)')
    res.append(r)

# WGBS calibration at the 450K probe CpGs (Vehicle rep1 and rep2)
key = pd.DataFrame({'chr': Mi.CpG_chrm.values, 'p1': Mi.CpG_beg.values + 1, 'probe': Mi.index})

# Per-CpG count tables of the four vehicle libraries (GEO GSE319831)
import tarfile, io as _io

wgbs_files = {nm: open(raw_input("190214_Lipton_hs_21d_DA_neuron_%s.DSS.tsv.gz" % nm), "rb").read()
              for nm in ("Corrected_Vehicle_rep1", "A53T_Vehicle_rep1", "Corrected_Vehicle_rep2", "A53T_Vehicle_rep2")}

res2 = []
for nm, raw in wgbs_files.items():
    D = pd.read_csv(_io.BytesIO(gzip.decompress(raw)), sep=' ',
                    dtype={'chr': str, 'pos': np.int64, 'N': np.int32, 'X': np.int32})
    D = D[D.chr.isin(key.chr.unique())]
    a = key.merge(D, left_on=['chr', 'p1'], right_on=['chr', 'pos'], how='left')[['N', 'X']]
    b = key.assign(p2=key.p1 + 1).merge(D, left_on=['chr', 'p2'], right_on=['chr', 'pos'], how='left')[['N', 'X']]
    N = a.N.fillna(0).to_numpy() + b.N.fillna(0).to_numpy()
    X = a.X.fillna(0).to_numpy() + b.X.fillna(0).to_numpy()
    v = np.where(N >= 5, X / np.maximum(N, 1), np.nan)
    r = depth_cols(v, inp, sea)
    r.update(gsm='', title=f'Original 21 d {nm} (WGBS at 450K CpGs)',
             stage='original 21 d', group=nm.split('_')[0], cohort='this study (WGBS)',
             probe_cov=np.isfinite(v).mean())
    res2.append(r)
    del D

F = pd.concat([pd.DataFrame(res), pd.DataFrame(res2)], ignore_index=True)

# Build mm: gsm -> patient id2 mapping for neuron samples from GSE51921
CM = chars(raw_input("GSE51921_series_matrix.txt.gz"))
mm = CM[CM['!Sample_title'].str.contains('DAn')][['!Sample_geo_accession', 'patient id2']].rename(
    columns={'!Sample_geo_accession': 'gsm'})

# Join F with expression scores
J = F.merge(mm, on='gsm').merge(sc, left_on='patient id2', right_on='pid2')
J['PD'] = (J.group != 'control').astype(int)

J[['gsm', 'patient id2', 'group', 'depth_opensea', 'in_opensea', 'out_opensea',
   'DA', 'neuron', 'prolif', 'progenitor', 'glia', 'TH']].to_csv(
    'fs2015_depth_vs_marker_expression.csv', index=False)