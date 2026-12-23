# Analysis scripts

Each script writes the table named in its header. Inputs are found by file name: first in `raw/` (files you download; see `data/README.md`), then in `analysis/output/`, then among the tables in `data/`. Set `A53T_RAW` and `A53T_OUT` to use other folders. Scripts added in December 2026 write directly to `data/` (see the header of each script).

## The DMR list and the December 2026 re-run

The neuronal DMR list (Supplementary Data S2) comes from a DSS comparison of A53T and corrected neurons over all eight neuronal libraries (`analysis/original_pair_dss/`; settings in the Methods: smoothing on, delta = 0.2, p.threshold = 0.001). In December 2026 one of the eight per-CpG input tables (A53T, paraquat/maneb, replicate 2) was found to contain cytosines outside CpG context. All tables were restricted to CpG positions and the call was repeated with unchanged settings: 119,669 DMRs on chromosomes 1-22, X and Y (previously 103,412). 95% of the earlier regions are retained and 99.99% of those keep their direction. Every table in this repository that depends on the list was regenerated from the new list (`data/dss/pooled_DMRs_CpGonly_chr1-22XY.csv`). Analyses that use only the four vehicle libraries (vehicle-only call, threshold grid, PMD calls, per-library values) did not change.

## Scripts

Status: **re-run** = run on 4 or 5 December 2026 with the current DMR list, output is the table in `data/`; **unchanged** = does not use the DMR list, output unchanged from the earlier check (identical to the shipped table when re-run from downloaded inputs); **new** = added in December 2026, run in full, output is the table in `data/`.

| Script | What it computes | Status |
|---|---|---|
| `annotate_dmrs.py` | Supplementary Data S2 from the DSS output: direction, nearest RefSeq transcription start site to the DMR midpoint, promoter overlap (TSS +/- 2 kb); writes `original_pair_DMRs_hg38.bed.gz` and `fig2_effectsizes.npy` | new |
| `dmr_chromosome_classes.py` | DMRs by chromosome class, direction and PMD overlap; X-to-autosome coverage; tables behind Figures 1, 2B-2D | re-run |
| `fig1_stage_contrast.py` | DMR counts, direction and PMD coverage by stage (Figure 1) | re-run |
| `motif_enrichment_by_chromosome_class.py` | Known-motif enrichment (HOMER 5.1, 471 vertebrate motifs) in X-linked and autosomal hypomethylated DMRs, autosomal hypermethylated DMRs and hiPSC DMRs; Supplementary Data S4 and Figure 2E. Needs HOMER, py2bit and `hg38.2bit`; about 2 h on 8 cores | re-run |
| `fig3B_feature_enrichment.py` | DMR enrichment in PMDs, CpG islands, gene bodies and TSS +/- 5 kb against length- and chromosome-matched random regions (Figure 3B) | new; reproduces the values of the earlier list (2.88, 0.86, 0.79, 0.67) when run on that list |
| `baseline_controlled_pmd_test.py` | Methylation gain inside and outside PMDs at matched baseline methylation, from the four vehicle per-CpG tables (Figure 3C) | re-run from the per-CpG tables (vehicle libraries only; does not use the DMR list) |
| `fig3_panelC_fate_gain.py` | Methylation gain in PMDs retained or eroded in A53T neurons (Figure 3D) | re-run; reproduces the stored table exactly |
| `make_figure3_tracks.py` | Tracks for Figure 3A (10-kb bins) and the DMRs of the browser regions | re-run |
| `promoter_dmr_go_overrepresentation.py` | Over-representation of GO Biological Process 2023 terms among genes with a promoter DMR, with the hypergeometric test used by Enrichr (Figure S3A; Supplementary Data S3) | new |
| `gene_cpg_counts.py` | CpG dinucleotides per gene body (GRCh38), for the CpG-weighted null | new (needs `hg38.2bit`) |
| `gene_classes_S7.py` | Supplementary Data S7: gene classes (outside PMDs, stable PMDs, remodeled PMDs), DMR counts, DMR methylation differences and array expression changes. See the note below | new |
| `go_cpg_weighted_permutation.py` | GO enrichment corrected for per-gene CpG content (20,000 CpG-weighted draws, seed 11; Geeleher et al., 2013) for all DMR genes, DMR genes outside PMDs and remodeled-PMD genes (Figure S3B; Supplementary Data S8) | new |
| `regulatory_target_genes_by_class.py` | Putative target genes of cis-regulatory elements dysregulated in PD dopaminergic neurons (Lee et al., 2023, Table S5) by gene class, Fisher odds ratio (Figure S12) | new |
| `pdcortex_oxbs_concordance.py` | PD cortex oxidative-bisulfite arrays (GSE267937): total, 5hmC and 5mC change at probes inside model DMRs (Figure 4D, Figure S7). Replaces `choza_5hmc_stratified.py` and `concordance_choza_projection.py`, whose summary table had been typed into the script | new; the rule (probe in DMR if start + 1 < position <= end) was established on 4 December by reproducing the published values (69.8%, 69.7%, 31.9%) on the earlier list, and its output on the current list is `data/concordance_choza_projection.csv`. The standalone script has not been run end to end, because the beta matrix (760 MB) could not be downloaded again for lack of disk space |
| `methylation_concordance_stratified.py` | Agreement in direction between the patient WGBS cohort (Fernández-Santiago et al., 2019, Table S3) and model DMRs, by PMD class (Figure 4A) | re-run |
| `methylation_450k_stratified.py` | The same for the patient array cohort (Figure 4A) | re-run |
| `fs2015_concordance_by_group_and_line.py` | Correlation of each patient line with the model inside and outside PMDs (Figure 4B) | re-run |
| `fs2015_concordance_composition_adjusted.py` | Agreement with a progenitor-score covariate, expectation from marginal frequencies, exact permutation of line labels (Figures 4C, S11, S13C) | re-run |
| `fs2015_pairwise_line_concordance.py` | Every PD line against every control line, and control against control (Figure S13D) | re-run |
| `concordance_450k_effectsize.py` | Probe-level patient and model differences at shared probes (Figure S14A) | re-run |
| `fs2019_top5000_dmc_concordance.py` | Top-ranked sites of the patient WGBS cohort that overlap model DMRs (Figure S14C) | re-run |
| `original_pair_pooled_at_original_dmrs.py` | Read-weighted methylation of the vehicle libraries at hyper- and hypomethylated DMRs | re-run |
| `fs2015_450k_pmd_depth_with_calibration.py` | PMD depth for every sample of the patient array cohort (Figure S13A) | unchanged |
| `fs2015_depth_vs_marker_expression.py` | PMD depth against progenitor-marker expression (Figure S13B) | unchanged |
| `methylation_deconvolution_original_pair.py` | Methylation at neuron- and progenitor-specific loci (Figure 4F) | unchanged |
| `external_wgbs_pmd.py`, `external_wgbs_timecourse_pmd_summary.py` | PMD-interior methylation of 18 external hPSC-derived neural WGBS samples (Figure 4E) | unchanged |
| `pmd_ipsc_vs_neuron_coverage.py` | Share of the genome in PMDs per library (Figures 1C, 2C, 3E) | unchanged |
| `soloWCGW_pmd_with_isogenic_pair.py` | Solo-WCGW methylation inside PMDs (Figure S14B) | unchanged |
| `Supplementary_Data_S5_corrected.py` | Differential expression between A53T and corrected neurons from the expression arrays (GSE46798; Supplementary Data S5) | unchanged |
| `pmd_interior_methylation.py`, `dmrs_in_pmds.py` | Command-line tools: methylation inside and outside a PMD set; share of a DMR set inside PMDs | unchanged |
| `build_supplementary_data_S10.py` | Assembles the Supplementary Data S10 workbook from the tables above | new |

Gene classes (`gene_classes_S7.py`). The gene table (genes, PMD membership, LAD annotation and the DMR flag) was built for the earlier DMR list by code that is not in this repository. For the current list the flag is carried over and changed only where the gene-body overlap with DMRs differs between the two lists (1,070 genes; the flag changed for 1,042). For 162 flagged genes no DMR of the current list overlaps the gene body (147 have one within 2 kb). Applied from scratch, the overlap rule would move a small number of genes between classes.

## `original_pair_dss/`

| File | Content |
|---|---|
| `original_pair_dss/01_cpg_only_rep2.sh` | December 2026 re-run, step 1: CpG-only copy of the A53T PQ/MB replicate 2 table |
| `original_pair_dss/02_pooled_dss_CpGonly.R` | Step 2: pooled DSS call, A53T versus corrected (four libraries each), and the within-A53T treatment contrast |
| `original_pair_dss/03_count_dml.R` | Step 3: DML counts from the pooled test (Figure S2A: delta = 0.2, p.threshold = 0.001; 2,148,838 DMLs) |
| `original_pair_dss/r2_1_callDMR_sweep.R` | Threshold grid for the vehicle-only comparison (Figure S2G) |
| `original_pair_dss/vehicle_only_adapter.py` | Converts the vehicle-only DSS output to the column layout of Supplementary Data S2 |

Steps 1 to 3 were run on the Salk cluster (DSS in a conda environment; step 2 under SGE, job 9467941). The output of step 2, restricted to chromosomes 1-22, X and Y, is `data/dss/pooled_DMRs_CpGonly_chr1-22XY.csv`. The DSS command file of the original call is not in this repository; the re-run uses the settings stated in the Methods. 95% of the earlier DMRs are retained (99.99% with the same direction), and the share retained falls as the share of non-CpG rows in a region rises.

## `provenance/`

Earlier versions kept for reference: `pmd_domain_fate_properties.py` (reproduces six of the seven columns of `data/pmd_domain_fate_properties.csv`), `lee_hic_stratified.py` (Hi-C of human substantia nigra, GSE148434; not re-run, the processed contact files were not retained), `browser_GRIN2A_LMX1B.py` (superseded by `figures/build_Figure3.py`), and earlier copies of `baseline_controlled_pmd_test.py` and `fig3_panelC_fate_gain.py` (superseded by the runnable versions in `analysis/`). `vehicle_only_pmd_ltr_stratified.py` used a PMD set from another dataset and is superseded by `dmr_chromosome_classes.py`.
