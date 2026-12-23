# Pooled DSS call on CpG-only inputs (re-run of December 2026). As pasted on the Salk cluster on 3 Dec 2026 and run under SGE
# (job 9467941) from ~/a53t_dss_rerun/ in the DSS conda environment. Inputs: the eight neuronal per-CpG tables of GEO GSE319831,
# with the A53T PQ/MB replicate 2 table replaced by its CpG-only copy from 01_cpg_only_rep2.sh.
# Settings: DMLtest with smoothing; callDMR delta = 0.2, p.threshold = 0.001; DSS defaults otherwise.
# Output: dmrs_genotype_pooled.rds (DMRs; exported to data/dss/pooled_DMRs_CpGonly_chr1-22XY.csv for chromosomes 1-22, X and Y)
# and dmrs_A53T_PQMB_vs_vehicle.rds (within-A53T treatment contrast: 9 DMRs on chromosomes 1-22, X and Y).
suppressPackageStartupMessages(library(DSS))
IN  <- "/gale/netapp/home/pberube/ad3c/PD/DSS/Data_DSS_Meth/Meth_format"
OUT <- path.expand("~/a53t_dss_rerun")
nm  <- function(x) file.path(IN, paste0("190214_Lipton_hs_21d_DA_neuron_", x, ".DSS.format.methcounts"))
f <- c(A53T_Veh1 = nm("A53T_Vehicle_rep1"), A53T_Veh2 = nm("A53T_Vehicle_rep2"),
       A53T_PQ1  = nm("A53T_PQ_MB_rep1"),   A53T_PQ2  = file.path(OUT, "A53T_PQ_MB_rep2.CpGonly.methcounts"),
       Corr_Veh1 = nm("Corrected_Vehicle_rep1"), Corr_Veh2 = nm("Corrected_Vehicle_rep2"),
       Corr_PQ1  = nm("Corrected_PQ_MB_rep1"),   Corr_PQ2  = nm("Corrected_PQ_MB_rep2"))
stopifnot(all(file.exists(f)))
rd <- function(p) {
  x <- read.table(p, header = grepl("^chr[ \t]+pos", readLines(p, n = 1)), col.names = c("chr", "pos", "N", "X"),
                  colClasses = c("character", "integer", "integer", "integer"))
  cat(basename(p), nrow(x), "rows, methylation", round(sum(as.numeric(x$X)) / sum(as.numeric(x$N)), 3), "\n"); x
}
dat <- lapply(f, rd)
stopifnot(nrow(dat$A53T_PQ2) < 56e6)   # stops if the unfiltered 64.9-million-row table was read
run <- function(g1, g2, tag) {
  dml <- DMLtest(makeBSseqData(dat[c(g1, g2)], c(g1, g2)), group1 = g1, group2 = g2, smoothing = TRUE, ncores = 8)
  saveRDS(dml, file.path(OUT, paste0("dmlTest_", tag, ".rds")))
  dmr <- callDMR(dml, delta = 0.2, p.threshold = 0.001)
  saveRDS(dmr, file.path(OUT, paste0("dmrs_", tag, ".rds")))
  cat(tag, ": DMRs", if (is.null(dmr)) 0 else nrow(dmr), "\n")
}
run(c("A53T_Veh1", "A53T_Veh2", "A53T_PQ1", "A53T_PQ2"), c("Corr_Veh1", "Corr_Veh2", "Corr_PQ1", "Corr_PQ2"), "genotype_pooled")
run(c("A53T_PQ1", "A53T_PQ2"), c("A53T_Veh1", "A53T_Veh2"), "A53T_PQMB_vs_vehicle")
