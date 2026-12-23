#!/usr/bin/env Rscript
# Threshold sweep for the original pair: DSS callDMR on the vehicle-only DMLtest object over a 3 x 3 grid
# of p-value and delta thresholds (source of r2_1_callDMR_sweep_vehicleonly.csv, Figure S2).
# Usage: Rscript r2_1_callDMR_sweep.R <dmlTest_genotype_VehOnly.rds> <output.csv>
# Run on the cluster that holds the DMLtest object; not re-executed for this repository.
# Cell line: A9-hiN (Ryan 2013 line). Comparison: A53T-Vehicle vs Corrected-Vehicle.
# NOT the pooled main list, NOT hiPSC. Vehicle-only (no PQ/MB).
#
# Requires the FULL DMLtest object (has mu1/mu2/phi1/phi2/diff.se that callDMR needs).
# The thinned CSV cannot be used here — callDMR needs the full statistics.

suppressMessages(library(DSS))

args <- commandArgs(trailingOnly = TRUE)
dml <- readRDS(args[1])
# keep only primary assembly for consistency with the paper
primary <- paste0("chr", c(1:22, "X", "Y"))
dml <- dml[dml$chr %in% primary, ]

grid <- expand.grid(
  p.threshold = c(1e-2, 1e-3, 1e-5),
  delta       = c(0.1, 0.2, 0.3)
)

res <- data.frame()
for (i in seq_len(nrow(grid))) {
  p <- grid$p.threshold[i]; d <- grid$delta[i]
  dmr <- tryCatch(
    callDMR(dml, delta = d, p.threshold = p),   # real DSS caller
    error = function(e) NULL
  )
  if (is.null(dmr) || nrow(dmr) == 0) {
    res <- rbind(res, data.frame(p.threshold=p, delta=d, n_DMRs=0,
                                 pct_hyper=NA, mean_diff=NA))
    next
  }
  # DSS callDMR reports diff.Methy = meanMethy1 - meanMethy2 (group1=A53T => +=hyper)
  hyper <- mean(dmr$diff.Methy > 0) * 100
  res <- rbind(res, data.frame(
    p.threshold = p, delta = d, n_DMRs = nrow(dmr),
    pct_hyper = round(hyper, 1),
    mean_diff = round(mean(dmr$diff.Methy), 3)
  ))
  cat(sprintf("p=%.0e delta=%.1f -> %d DMRs, %.1f%% hyper\n", p, d, nrow(dmr), hyper))
}

write.csv(res, args[2], row.names = FALSE)
cat("\ndone\n")
