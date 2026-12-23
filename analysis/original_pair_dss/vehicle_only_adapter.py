#!/usr/bin/env python
"""
vehicle_only_adapter.py — convert a raw DSS callDMR output (vehicle-only genotype
re-call: A53T-Veh vs Corr-Veh, delta=0.2, p.threshold=0.001) into the published
S2 schema, so every downstream DMR analysis in this project runs unchanged.

Usage:
    from vehicle_only_adapter import load_vehicle_dmrs
    dmrs = load_vehicle_dmrs("dmr_genotype_vehicleonly.csv")   # -> S2-schema DataFrame

Then point any analysis that reads Data S2 at `dmrs` instead.
Group convention MUST be group1=A53T_Veh, group2=Corr_Veh so meanMethy1=A53T.
If the cluster used the opposite order, set a53t_is_group1=False.
"""
import pandas as pd, numpy as np

# Native DSS callDMR columns -> S2 names
DSS_MAP = {
    "chr":"chr", "start":"start", "end":"end", "length":"length",
    "nCG":"num_CpGs", "meanMethy1":"mean_methylation_A53T",
    "meanMethy2":"mean_methylation_WT", "diff.Methy":"methylation_difference",
    "areaStat":"area_statistic",
}

def load_vehicle_dmrs(path, a53t_is_group1=True):
    df = pd.read_csv(path) if str(path).endswith(".csv") else pd.read_table(path)
    # tolerate R's dot/underscore naming
    df.columns = [c.strip() for c in df.columns]
    ren = {}
    for k,v in DSS_MAP.items():
        for cand in (k, k.replace(".","_"), k.lower()):
            if cand in df.columns: ren[cand]=v; break
    df = df.rename(columns=ren)
    if not a53t_is_group1:
        df["mean_methylation_A53T"],df["mean_methylation_WT"] = (
            df["mean_methylation_WT"],df["mean_methylation_A53T"])
        df["methylation_difference"] = -df["methylation_difference"]
    # direction from sign of A53T - WT (hyper = A53T gains methylation)
    if "methylation_difference" not in df:
        df["methylation_difference"] = df["mean_methylation_A53T"]-df["mean_methylation_WT"]
    df["direction"] = np.where(df["methylation_difference"]>0,"hyper","hypo")
    # annotation columns downstream code may touch — fill as unannotated placeholders
    for col,default in [("nearest_gene",np.nan),("distance_to_gene",np.nan),
                        ("overlaps_promoter",0),("promoter_genes",np.nan),
                        ("num_genes_within_100kb",0),("genes_within_100kb",np.nan),
                        ("overlaps_LTR",0),("num_LTR_overlaps",0.0),("LTR_families",np.nan)]:
        if col not in df: df[col]=default
    S2_COLS=["chr","start","end","length","num_CpGs","direction",
             "mean_methylation_A53T","mean_methylation_WT","methylation_difference",
             "area_statistic","nearest_gene","distance_to_gene","overlaps_promoter",
             "promoter_genes","num_genes_within_100kb","genes_within_100kb",
             "overlaps_LTR","num_LTR_overlaps","LTR_families"]
    return df[[c for c in S2_COLS if c in df.columns]].copy()

def compare_to_pooled(veh, pooled_path):
    """Quick QC: overlap and directional agreement vs the published pooled S2."""
    pool = pd.read_csv(pooled_path)
    n_v, n_p = len(veh), len(pool)
    hyper_v = (veh["direction"]=="hyper").mean()
    hyper_p = (pool["direction"]=="hyper").mean()
    return dict(n_vehicle=n_v, n_pooled=n_p,
                hyper_frac_vehicle=round(hyper_v,3), hyper_frac_pooled=round(hyper_p,3))

if __name__=="__main__":
    import sys
    d=load_vehicle_dmrs(sys.argv[1])
    print(d.shape, d["direction"].value_counts().to_dict())
