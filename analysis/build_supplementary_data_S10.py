#!/usr/bin/env python3
"""Assemble Supplementary Data S10 (values underlying Figures 4 and S13-S14, and DMRs by chromosome class) from the analysis tables."""
import os, pandas as pd
from openpyxl.styles import Font
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D = f"{ROOT}/data"
SHEETS = [
 ("Fig4E_PMD_interior", None, "Values plotted in Figure 4E (isogenic pair)"),
 ("Fig4F_composition", "methylation_deconvolution_original_pair.csv", "Values plotted in Figure 4F"),
 ("external_hPSC_neural_WGBS", None, "PMD-interior methylation of external hPSC-derived neural WGBS samples (Figure 4E, 'Other labs, other protocols')"),
 ("FigS13A_patient_PMD_depth", None, "PMD depth at 450K open-sea CpGs (Figure S13A)"),
 ("FigS13B_depth_vs_markers", "fs2015_depth_vs_marker_expression.csv", "PMD depth and marker expression per line (Figure S13B)"),
 ("FigS13C_agreement_vs_null", "fs2015_concordance_composition_adjusted.csv", "Agreement vs marginal-preserving expectation, raw and adjusted (Figure S13C)"),
 ("Fig4B_per_line", "fs2015_concordance_by_group_and_line.csv", "Per-line and per-group correlation with the model (Figure 4B)"),
 ("FigS13D_pairwise_lines", "fs2015_pairwise_line_concordance.csv", "Pairwise line correlations (Figure S13D)"),
 ("Fig4A_agreement_WGBS_cohort", "methylation_concordance_stratified.csv", "Directional agreement by domain class, WGBS cohort (Figure 4A)"),
 ("Fig4A_agreement_array_cohort", "methylation_450k_stratified.csv", "Directional agreement by domain class, array cohort (Figure 4A)"),
 ("Fig4C_permutation_null", "fs2015_line_label_permutation.csv", "Within-PMD correlation for all 1,001 line-label assignments (Figure 4C)"),
 ("FigS14A_effect_sizes", "concordance_450k_effectsize.csv", "Model and patient methylation differences at shared probes (Figure S14A)"),
 ("FigS14B_soloWCGW", "soloWCGW_pmd_with_isogenic_pair.csv", "Solo-WCGW methylation inside PMDs (Figure S14B)"),
 ("FigS14C_top_sites", "fs2019_top5000_dmc_concordance.csv", "Top-ranked WGBS-cohort sites overlapping model DMRs (Figure S14C)"),
 ("DMRs_by_chromosome_class", "dmr_chromosome_class_summary.csv", "DMRs by chromosome class, direction and overlap with the 3,227 autosomal PMDs"),
 ("X_autosome_coverage", "sex_chromosome_coverage.csv", "CpG coverage and read-weighted methylation on autosomes and the X chromosome, four vehicle libraries"),
]
out = os.environ.get("S10_OUT", f"{ROOT}/data/supplement/Supplementary_Data_S10.xlsx")
with pd.ExcelWriter(out, engine="openpyxl") as xw:
    pd.DataFrame([(s, c) for s, _, c in SHEETS], columns=["sheet", "content"]).to_excel(xw, sheet_name="README", index=False)
    for sheet, fname, _ in SHEETS:
        t = pd.read_csv(f"{D}/S10_static/{sheet}.csv" if fname is None else f"{D}/{fname}")   # None: table kept as assembled for the submission (not affected by the DMR list)
        t.to_excel(xw, sheet_name=sheet, index=False); print(f"{sheet:30s} {t.shape}")
    for ws in xw.book.worksheets:
        for c in ws[1]: c.font = Font(bold=True)
print("wrote", out)
