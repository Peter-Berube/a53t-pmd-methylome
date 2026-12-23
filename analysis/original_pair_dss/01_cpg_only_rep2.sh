#!/usr/bin/env bash
# Step 1 of the December 2026 re-run, as pasted on the Salk cluster on 3 Dec 2026.
# The per-CpG table of A53T PQ/MB replicate 2 contained about 14 million CCG-context cytosines in addition to CpG sites
# (64,905,430 rows). This keeps a row only if its position occurs in one of the other seven neuronal tables, which are CpG-only,
# and writes the copy read by 02_pooled_dss_CpGonly.R. The input folder is not modified. About 8 GB of memory.
cd /gale/netapp/home/pberube/ad3c/PD/DSS/Data_DSS_Meth/Meth_format
mkdir -p ~/a53t_dss_rerun
B=190214_Lipton_hs_21d_DA_neuron_A53T_PQ_MB_rep2.DSS.format.methcounts
awk -v bad=$B 'FILENAME!=bad{k[$1,$2];next} ($1,$2) in k' $(ls 190214_*.DSS.format.methcounts | grep -v A53T_PQ_MB_rep2) $B > ~/a53t_dss_rerun/A53T_PQ_MB_rep2.CpGonly.methcounts
wc -l ~/a53t_dss_rerun/A53T_PQ_MB_rep2.CpGonly.methcounts   # about 50.5 to 51 million rows
