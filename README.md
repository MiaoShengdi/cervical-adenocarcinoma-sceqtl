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

R 4.4.2 (Seurat 5.1.0, Harmony 1.2.0, inferCNV 1.26.0, coloc 5.2.1,
TwoSampleMR 0.6.9, scTenifoldNet 1.4.3 with the row-scaling modification
described in `05_perturbation/PATCH_scTenifoldKnk.md`, clusterProfiler,
ggplot2, patchwork) and Python 3.11 (pandas, openpyxl, python-docx) for stream
parsing of the 21-million-row FinnGen file and for document assembly.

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
   rsID, and the Steiger direction test is applied. Results differ accordingly
   (12,309 estimates; 714 nominal; 9 FDR-significant).
2. **Colocalisation.** The first pass matched eQTL and GWAS by genomic position
   and left the case fraction `s` at its default. `04_coloc/06_coloc_by_rsid.R`
   matches by rsID, passes N = 982, N = 222,220, s = 142/222,220 and MAF
   explicitly, and returns PP.H4 = 0.001–0.165 for the 28 pairs.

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

The malignant-epithelium call used inferCNV 1.26.0 on the epithelial
compartment with endothelial, fibroblast and smooth-muscle cells as three
reference groups, scoring each cell's copy-number state (−2 to +2) and
thresholding the summed score at 2,000 (Methods 2.6). That step was run
interactively and its script was not archived with the other scripts; the
`infercnv` object and its outputs are kept with the project archive.

## Contact

Shengdi Miao, Hunan Normal University, miaoshengdi@hunnu.edu.cn

## License

MIT (see `LICENSE`). Third-party packages keep their own licences.
