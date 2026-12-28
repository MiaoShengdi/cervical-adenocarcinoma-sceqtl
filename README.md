# Cervical adenocarcinoma sceQTL — analysis code

Code accompanying the manuscript **"Genetically Predicted Immune-Cell Gene Expression and
Cervical Adenocarcinoma: A Cell-Type-Resolved Mendelian Randomization Screen"** (IJMS, Article;
revised version, tag `v_revision1`).

The repository contains the scripts used for the adenocarcinoma (ADC) endpoint:
the cell-type-resolved Mendelian randomisation (MR) screen, the colocalisation
re-run, the single-cell and spatial transcriptomics checks and the exploratory
virtual-perturbation analysis, together with the intermediate tables added in
revision (`10_revision_intermediate/`) and the descriptive Human Protein Atlas
immunohistochemistry reference (`11_hpa_ihc/`). Figures 1–4 and Tables 1–3 of the
revised manuscript are generated from these outputs.

## Data

All input data are public and were not re-distributed here.

| Resource | Use | Access |
|---|---|---|
| OneK1K sc-eQTL (14 immune cell types, 982 donors) | exposure | https://onek1k.org/ |
| FinnGen release 12, endpoint `C3_CERVIX_ADENO_EXALLC` (142 cases / 222,078 controls) | outcome | https://www.finngen.fi/ |
| GSE208653 (9 samples, normal → HSIL → SCC → ADC) | single cell | GEO |
| GSE197461 (5 ADC samples) | single cell | GEO |
| GSE208654 (1 normal, 1 ADC Visium section) | spatial | GEO |
| Human Protein Atlas, version 26 (IHC on cervical cancer and normal cervix sections) | descriptive protein-level reference (not validation) | https://www.proteinatlas.org |
| TCGA-CESC, GSE44001 | exploratory analyses of an earlier version, not reported in the manuscript | GDC / GEO |

## Layout

| Folder | Contents |
|---|---|
| `01_single_cell` | annotation, T-cell re-clustering and subtyping, candidate expression, pseudotime, donor-level tests |
| `02_spatial` | Visium processing, section integration, six-lineage pie plots |
| `03_mr` | MR screen (Wald ratio / IVW), pleiotropy and FDR summaries, forest data |
| `04_coloc` | per-cell `coloc` runs and the rsID-based re-run |
| `05_perturbation` | scTenifoldKnk virtual knockout and overexpression (exploratory) |
| `06_tcga_validation` | exploratory TCGA-CESC and GSE44001 analyses; not reported in the manuscript |
| `07_figures` | panel code and the assembly script for Figures 1–4 |
| `08_tables` | derived tables that feed the figures and supplementary files |
| `09_manuscript` | archived earlier draft text and builder (superseded; its numbers are not used in the revised manuscript) |
| `10_revision_intermediate` | intermediate tables added in revision (see its own `README.md`) |
| `11_hpa_ihc` | Human Protein Atlas v26 immunohistochemistry XML, extraction script and patient-level/summary tables (Tables S14–S15; no HPA image is reproduced) |

Scripts are numbered in the order they were run inside each folder.

## Software

R 4.4.2 (Seurat 5.4.0, Harmony 2.0.2, scDblFinder 1.25.4, inferCNV 1.22.0,
coloc 5.2.3, TwoSampleMR 0.6.29, scTenifoldNet 1.4.3 with the row-scaling
modification described in `05_perturbation/PATCH_scTenifoldKnk.md`,
clusterProfiler, ggplot2, patchwork) and Python 3.11 (pandas, openpyxl,
python-docx) for stream parsing of the 21-million-row FinnGen file and for
document assembly.

## Paths

Every script keeps the absolute Windows paths of the original run
(`E:/宫颈腺癌sceqtl/...` or `setwd(...)`). They are intentional: changing them
would break the record of how the results were produced. Before re-running,
edit the `setwd()` / `base_dir` / `ROOT` object at the top of each script to
your local copy of the data.

## Two places where the released code differs from a naive re-run

1. **MR screen.** `03_mr/legacy_mr_screen_with_outcome_filter.R` is the script
   as originally written. It filters instruments on `pval.outcome > 0.05`, which
   makes a single-instrument Wald ratio non-significant by construction
   (Z = beta_Y / se_Y equals the GWAS Z). `03_mr/01_mr_screen_corrected.R` is
   the version used in the paper: the filter is removed, alleles are aligned by
   rsID, and Steiger statistics are computed but not used as a filter
   (Methods 2.4). `03_mr/06_rebuild_mr_dedup.R`
   then collapses repeated conditional records of the same variant (see below),
   which gives 12,309 estimates, 624 nominal (5.1%) and no estimate surviving
   FDR correction (minimum q = 0.936). The first-round (unconditional) eQTL
   sensitivity analysis that addresses the winner's curse of this collapse is in
   `10_revision_intermediate/scripts/first_round_mr.R` (Table S12; summary in
   `10_revision_intermediate/first_round_sensitivity_summary.csv`).
2. **Colocalisation.** The first pass matched eQTL and GWAS by genomic position
   and left the case fraction `s` at its default. `04_coloc/06_coloc_by_rsid.R`
   matches by rsID, passes N = 982, N = 222,220, s = 142/222,220 and MAF
   explicitly, and returns PP.H4 = 0.013–0.186 for the 45 pairs.

## Collapsing repeated conditional records

OneK1K reports conditional eQTL analyses: the same variant recurs across rounds
for one gene and cell type under a different conditioning set, so those rows are
not independent instruments. `03_mr/06_rebuild_mr_dedup.R` keeps one record per
gene, cell type and rsID — the round with the smallest exposure P value — and
exports the full alignment table so the step can be audited.

| Stage | n |
|---|---|
| Exposure records (19,032 in the source file, after collapsing 3,644 repeats) | 15,388 unique gene–cell–variant combinations |
| Matched to the FinnGen file | 18,077 |
| Allele-mismatch removed | 219 |
| Ambiguous palindromic removed (MAF > 0.42 in both sets) | 297 |
| Aligned records | 17,561 |
| Unique after collapsing 3,159 repeats in 1,655 groups | 14,402 |
| Gene–cell exposures with at least one instrument | 12,309 of 12,858 |
| Estimates (single instrument / two or more) | 10,831 / 1,478 |

The rule retains the strongest instrument for each pair: repeated records
differed in effect size (median 14% of the larger absolute estimate) and
reversed sign in 451 groups. This is stated in the Methods and the limitations.
A stricter sensitivity analysis removes every palindromic variant regardless of
frequency (`03_mr/07_palindromic_strict.py`), leaving 10,811 estimates. It is
recomputed with the same first-order Wald standard errors and fixed-effect
IVW as the primary analysis: 580 nominal (5.4%), no FDR-significant estimate
(minimum q = 0.882), λGC = 1.048; RAC1 remains the strongest signal
(`10_revision_intermediate/S11_palindromic_strict.csv`). A multiplicative
random-effects IVW sensitivity analysis (`10_revision_intermediate/scripts/random_effects_ivw.R`,
TwoSampleMR default for multi-instrument exposures) gave 610 nominal estimates
and minimum q = 0.960 without changing any conclusion
(`10_revision_intermediate/random_effects_ivw_all.csv`). The primary outputs
are `S7_MR_all_new.csv`, `S8_harmonised_new.csv`, `S2_sensitivity_new.csv` and
`S4_squamous_new.csv`; supplementary Tables S1–S15 and the README sheet are
distributed in the revision workbook.

Figures 2 and 3 were redrawn from the collapsed table with
`07_figures/11_fig2_v4.R`, `07_figures/12_fig3D_pph4_v4.R` and
`07_figures/13_assemble_v4.R`. Earlier scripts `07_figures/01_fig1A_pipeline_flow.R`,
`07_figures/04_fig2_forest_qq_nominal.R` and `07_figures/07_fig3D_pph4.R` are
retained for provenance only; they are superseded by the current figure scripts
and their outputs are not used in the revised manuscript.

## Virtual perturbation

`05_perturbation/01_run_scTenifoldKnk.R` applies the perturbation to the
transposed consensus network, so rows are outgoing regulatory edges. Knockout
sets the target row to zero; overexpression multiplies the same row by three
(`expfold = 3`) without changing the input expression matrix or the target's
own expression values. The overexpression step is an operational threefold
network-level gain-of-function, adapted conceptually from the virtual knockout
of `scTenifoldKnk` and implemented with the public `scTenifoldNet` routines; the
single line that differs and the shared build are documented in
`05_perturbation/PATCH_scTenifoldKnk.md`.

The corresponding source package is in
`05_perturbation/scTenifoldKnk_overexp/`. It is a modified copy of
`scTenifoldKnk` 1.0.3 with an `ifko = "over"` / `expfold` branch; the original
authors, citation and GPL-2.0 licence are retained. Console messages were
neutralised, with no change to the computation. Install with
`remotes::install_local("05_perturbation/scTenifoldKnk_overexp/scTenifoldKnk_overexp_1.0.3.tar.gz", repos = NULL, type = "source")`
and run the CMTM8 unit with `ifko = "over", expfold = 3`. See the folder
`README.md` and `NOTICE` for the exact diff and provenance.

Four units are knockouts and one is an overexpression. Each network is
built within a single group, so five units give ten networks.

## Revision (tag `v_revision1`)

The revised manuscript reports the same screen with the following changes, all
backed by files in `10_revision_intermediate/`:

- **Predicted doublets (5,615; 9.0%) are removed from all primary analyses**
  (56,964 cells, 23,023 T cells; 62,579 and 24,473 before removal). The
  doublet-retained analysis is kept as a sensitivity analysis
  (`doublet_retained_pseudobulk.csv`; Table S5). A further ≥10-cell-per-donor
  filter applied to the doublet-retained dataset is reported in Table S5
  (columns N–R; `expr_min10_sensitivity.csv`): ATP6V1G2 in CD8 cytotoxic cells
  was the only nominal association (P = 0.031; all FDR ≥ 0.877), and all ten
  donors contributed ≥25 cells to the primary CMTM8 Treg comparison, so the
  filter does not change that primary estimate.
- **Donor composition is tested at the donor level** (exact Wilcoxon, four
  normal vs six ADC donors): Treg 7.0% → 18.3%, exhausted CD8 0.3% → 8.5%,
  P = 0.0095 (2/210), P = 0.0159 after excluding GSM6360688. Per-donor values and
  tests: `donor_composition_doublet_excluded.csv`, `donor_level_tests.csv`.
- **Squamous endpoint comparison uses a formal test** of the difference between
  effect estimates, z = (b_ADC − b_SQ)/√(se_ADC² + se_SQ²), which ignores the
  shared-control covariance: `squamous_difference_tests.csv`.
- **Colocalization is reported as a sample-size question** (575–635 ADC cases
  would be needed for PP.H4 = 0.8; `coloc_samplesize_needed.csv`), and the 45
  pairs are flagged where the gene lies in the MHC region
  (`mhc_gene_flags.csv`).
- **First-round (unconditional) eQTL sensitivity** addressing the winner's
  curse of the repeated-record collapse: `first_round_sensitivity_summary.csv`,
  `first_round_sensitivity_candidates.csv`.
- **Spatial label transfer is presented as exploratory** and checked against
  marker expression at spot level: `spatial_toplabel_counts.csv`,
  `spatial_marker_means_by_label.csv`. The spatial panels are shown in
  Supplementary Figure S3 (one section per group; labels are not supported by
  marker genes and are not interpreted); the main Figure 1 contains single-cell
  panels only.
- **Descriptive HPA immunohistochemistry reference** added in `11_hpa_ihc/`:
  patient-level HPA version 26 records for PRMT2, CMTM8 and SERPINB6 in 58
  cervical cancer patient-by-antibody records (29 unique patients) and 24 normal
  cervix records; SERPINB6 protein was detected in most tumours (9/12 and 11/11
  at medium or high), whereas PRMT2 and CMTM8 were largely undetected in tumour
  cells (0/12 and 1/12; 0/11 at medium or high). These annotations are not
  linked to genotype, do not resolve T-cell subsets and are not independent
  validation (Methods 2.11, Discussion, Tables S14–S15). No HPA image is
  reproduced in the manuscript or supplement: HPA images are licensed CC BY-SA
  4.0, which is not compatible with MDPI's CC BY 4.0.

The revision scripts that produced these tables are in
`10_revision_intermediate/scripts/` and `11_hpa_ihc/extract_hpa_ihc.py`.

## Note on inferCNV

The malignant-epithelium call used inferCNV 1.22.0 on the epithelial
compartment with endothelial, fibroblast and smooth-muscle cells as three
reference groups, scoring each cell's copy-number state (−2 to +2) and
thresholding the summed score at 2,000 (Methods 2.6; the score distribution is
shown in Figure S2 of the revision: the five malignant clusters had median
scores of 2,211–4,079 and the remaining clusters 867–1,745). That step was run
interactively and its script was not archived with the other scripts; the
`infercnv` object and its outputs are kept with the project archive.

## Contact

Shengdi Miao, Hunan Normal University, miaoshengdi@hunnu.edu.cn

## License

MIT (see `LICENSE`). Third-party packages keep their own licences.
