# 10_revision_intermediate

Intermediate tables added in the revision of the manuscript (tag `v_revision1`).
All tables were derived from the public data described in the parent `README.md`.
Column names are self-explanatory; brief descriptions are given below.

| File | Rows | Description |
|---|---|---|
| `donor_composition_doublet_excluded.csv` | 70 | Per-donor T-cell subset counts and percentages after doublet removal (10 donors × 7 subsets: donor, group, Tsub, n, pct). |
| `donor_level_tests.csv` | 8 | Donor-level exact Wilcoxon rank-sum tests (two-sided) for Treg and CD8_exhausted percentages: median, range, per-donor values, P = 0.0095 (4 vs 6 donors, 2/210) and P = 0.0159 after excluding GSM6360688. |
| `doublet_retained_pseudobulk.csv` | 56 | Donor-level pseudobulk comparison with predicted doublets retained (sensitivity analysis; gene, subset, delta, p, n_ctrl, n_adc, min_cells, n_cells, FDR over 55 estimable tests). |
| `expr_min10_sensitivity.csv` | 56 | Donor-level pseudobulk comparison on the doublet-retained T-cell object after requiring ≥10 cells per donor per subset (gene, subset, delta, p, n_ctrl, n_adc, min_all, min_used, sig10). Only ATP6V1G2 in CD8 cytotoxic cells reached nominal significance (P = 0.031); all BH FDR values were ≥0.877 across 55 estimable tests (Table S5, columns N–R). |
| `coloc_samplesize_needed.csv` | 3 | ADC case number at which PP.H4 would reach 0.8 in the simulation for PRMT2, SERPINB6 and CMTM8 (original simulation output). |
| `squamous_difference_tests.csv` | 12,309 | Formal ADC-vs-squamous comparison for every shared gene–cell pair: b, SE and P for both endpoints, z = (b_ADC − b_SQ)/√(se_ADC² + se_SQ²), two-sided P, candidate-gene flag. 630 tests had nominal P < 0.05 (615.45 expected under the global null) and none survived BH correction across 12,309 tests (minimum q = 0.945). The test ignores the covariance induced by the shared control group and is therefore conservative. These columns are reproduced as columns M–R of Table S4 in the supplementary workbook. |
| `mhc_gene_flags.csv` | 45 | The 45 colocalization pairs with the MHC-region flag (10 pairs involving nine MHC-resident genes). |
| `first_round_sensitivity_summary.csv` | 9 | Summary of the first-round (unconditional) eQTL sensitivity analysis: estimates, nominal count, minimum q, median F, median R², λGC. |
| `first_round_sensitivity_candidates.csv` | 22 | The same sensitivity analysis restricted to PRMT2, CMTM8 and SERPINB6 across the seven T-cell subsets. |
| `spatial_toplabel_counts.csv` | 11 | Visium spots by section and top-scoring label-transfer label. |
| `spatial_marker_means_by_label.csv` | 11 | Mean SCT-scaled marker expression (VWF, PECAM1, KDR, CLDN5, DCN, COL1A1, EPCAM, KRT8, CD3D, CD3E) per section and label group. |
| `S11_palindromic_strict.csv` | 10,811 | Strict palindromic sensitivity analysis recomputed with the primary estimators (first-order Wald SE; fixed-effect IVW): 580 nominal (5.4%), no FDR-significant estimate, minimum q = 0.882, λGC = 1.048. |
| `random_effects_ivw_all.csv` | 12,309 | Multiplicative random-effects IVW sensitivity analysis (TwoSampleMR default for multi-instrument exposures): 610 nominal estimates, minimum q = 0.960. |

## scripts/

Revision analysis scripts (run on the original data paths, as elsewhere in the repository):
`first_round_mr.R`, `pb_doublet_retained.R`, `spatial_summary.R`, `spatial_detect.R`,
`stats_part1.py`, `stats_part2.R`, `make_fig3_doublet.R`, `random_effects_ivw.R`.
The strict palindromic analysis is `03_mr/07_palindromic_strict.py`.
