# Cervical adenocarcinoma sceQTL — analysis code

Code accompanying the manuscript **"Genetically Predicted T-Cell Gene Expression and
Cervical Adenocarcinoma: A Hypothesis-Generating Multi-Omics Screen"** (IJMS, Article).

The repository contains every script used for the adenocarcinoma (ADC) endpoint:
the cell-type-specific Mendelian randomisation (MR) screen, the colocalisation
re-run, the single-cell and spatial transcriptomics checks, the virtual
perturbation experiments, the TCGA/GSE44001 tissue validation, and the code that
draws Figures 1–5 and Tables 1–3.

## Data

All input data are public and were not re-distributed here.

| Resource | Use | Access |
|---|---|---|
| OneK1K sc-eQTL (14 immune cell types, 982 donors) | exposure | https://onek1k.org/ |
| FinnGen release 12, endpoint `C3_CERVIX_ADENO_EXALLC` (142 cases / 222,078 controls) | outcome | https://www.finngen.fi/ |
| GSE208653 (9 samples, normal → HSIL → SCC → ADC) | single cell | GEO |
| GSE197461 (5 ADC samples) | single cell | GEO |
| GSE208654 (1 normal, 1 ADC Visium section) | spatial | GEO |
| TCGA-CESC, GSE44001 | tissue validation | GDC / GEO |

## Layout

| Folder | Contents |
|---|---|
| `01_single_cell` | annotation, T-cell re-clustering and subtyping, candidate expression, pseudotime, donor-level tests |
| `02_spatial` | Visium processing, section integration, six-lineage pie plots |
| `03_mr` | instrument-free MR screen, Steiger direction, FDR scenarios, forest data |
| `04_coloc` | per-cell `coloc` runs and the rsID-based re-run |
| `05_perturbation` | scTenifoldKnk virtual knockout and overexpression |
| `06_tcga_validation` | TCGA-CESC and GSE44001 analyses |
| `07_figures` | panel code and the assembly script for Figures 1–5 |
| `08_tables` | derived tables that feed the figures and supplementary files |
| `09_manuscript` | numbers, English/Chinese text and the docx builder |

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
   rsID, and the Steiger direction test is applied. `03_mr/06_rebuild_mr_dedup.R`
   then collapses repeated conditional records of the same variant (see below),
   which gives 12,309 estimates, 624 nominal (5.1%) and no estimate surviving
   FDR correction (minimum q = 0.936).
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
frequency (`03_mr/07_palindromic_strict.py`), leaving 10,811 estimates, 403
nominal (3.7%) and no FDR-significant estimate; RAC1 remains the strongest
signal. Outputs are `S7_MR_all_new.csv`, `S8_harmonised_new.csv`,
`S2_sensitivity_new.csv`, `S4_squamous_new.csv` and
`S11_palindromic_strict.csv`; `08_tables/05_build_supplementary_workbook.py`
assembles supplementary Tables S1–S11 from them.

Figures 2 and 3 were redrawn from the collapsed table with
`07_figures/11_fig2_v4.R`, `07_figures/12_fig3D_pph4_v4.R` and
`07_figures/13_assemble_v4.R`.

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

## Note on inferCNV

The malignant-epithelium call used inferCNV 1.22.0 on the epithelial
compartment with endothelial, fibroblast and smooth-muscle cells as three
reference groups, scoring each cell's copy-number state (−2 to +2) and
thresholding the summed score at 2,000 (Methods 2.6). That step was run
interactively and its script was not archived with the other scripts; the
`infercnv` object and its outputs are kept with the project archive.

## Contact

Shengdi Miao, Hunan Normal University, miaoshengdi@hunnu.edu.cn

## License

MIT (see `LICENSE`). Third-party packages keep their own licences.
