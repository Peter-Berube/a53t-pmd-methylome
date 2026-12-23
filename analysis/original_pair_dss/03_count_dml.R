# Count of differentially methylated loci in the pooled test (Figure S2A). Run on the cluster after 02_pooled_dss_CpGonly.R.
# Reported setting: callDML with delta = 0.2, p.threshold = 0.001 -> 2,148,838 DMLs on chromosomes 1-22, X and Y (82.7% higher in A53T).
library(DSS)
d <- readRDS("dmlTest_genotype_pooled.rds")
d <- d[d$chr %in% paste0("chr", c(1:22, "X", "Y")), ]
for (p in c(1e-3, 1e-5)) for (dl in c(0, 0.2)) {
  x <- callDML(d, delta = dl, p.threshold = p)
  cat("p", p, "delta", dl, "DMLs", nrow(x), "hyper", round(100 * mean(x$diff > 0), 1), "\n")
}
