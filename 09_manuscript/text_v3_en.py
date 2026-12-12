# -*- coding: utf-8 -*-
"""IJMS v3 英文正文（1 Introduction – 5 Conclusions，约 4000 词）。{R:key} 由构建脚本编号。"""

ART = [
 ("H1", "1. Introduction"),

 ("P", "Cervical cancer accounted for an estimated 662,000 new cases and 348,000 deaths in 2022 "
       "[{R:bray2024}], and its histological composition is changing. ADC accounts for roughly one fifth to one quarter of invasive cervical cancers in screened populations, its share has grown among women younger than 40 years, and stage-for-stage survival is poorer than that of squamous cell carcinoma (SCC) [{R:li2025epi}]. Relative to SCC, ADC is less uniformly attributable to HPV16 and more often to HPV18 and HPV45 [{R:guan2012}], and it is treated with the same chemoradiation and immunotherapy algorithms as SCC."),

 ("P", "Single-cell studies disagree about how ADC differs. In a comparison of 11 ADC and 4 SCC samples, "
       "ADC was enriched for neutrophils (20.05% versus 4.23% of cells) and T cells (41.13% versus 35.48%), "
       "harboured more regulatory T cells (Tregs) and pro-tumour neutrophils, and recruited Tregs through "
       "an ALCAM\u2013CD6 axis [{R:peng2024}]. A second study described ADC as epithelial- and stroma-rich with "
       "fewer NK and T cells than SCC, and highlighted ICOS+ Tregs, IDO1+ fibroblasts and PLVAP+ "
       "endothelium [{R:wei2025}]. Both agree that ADC carries an immunosuppressive programme; they differ "
       "on how many T cells are present, which is a question of cohort, stage and assay. Neither provides "
       "a causal anchor, because both are descriptive."),

 ("P", "The T-cell compartment is where the opposing forces of cervical cancer immunity meet. Tregs "
       "restrain effector responses, and chronically stimulated CD8 T cells acquire an exhaustion "
       "programme marked by PDCD1, HAVCR2, LAG3 and TOX, lose cytotoxic output and become refractory to "
       "checkpoint blockade. Checkpoint inhibitors benefit only a minority of patients with recurrent cervical cancer [{R:chung2019}], and no marker yet separates that minority. Markers specific to the ADC "
       "microenvironment would be more useful still, because ADC is the subtype with the worse outcome."),

 ("P", "Genetics offers an anchor that descriptive atlases cannot. Expression quantitative trait loci "
       "(eQTLs) mapped in sorted immune cells allow expression in a defined cell type to serve as an "
       "exposure in Mendelian randomization (MR). The OneK1K resource provides such instruments for 14 "
       "immune cell types from 982 donors [{R:yazar2022}], and FinnGen provides a deeply phenotyped "
       "cervical cancer endpoint [{R:kurki2023}]. The combination has been applied to cervical cancer as a single entity, yielding 10 genes across 11 immune cell types and 26 false-discovery-rate (FDR) significant gene\u2013cell associations [{R:li2024}], but that design cannot ask whether a signal is specific to ADC, because its endpoint pools histologies that differ in prognosis and immune architecture."),

 ("P", "We therefore built a screen that is explicitly about ADC and about T cells, and then tested it in "
       "tissue. First, is genetically predicted, cell-type-specific expression of any T-cell gene "
       "associated with ADC? Second, do the nominated loci share a causal variant with the disease signal, "
       "or are they independent signals that happen to lie nearby? Third, are the nominated genes "
       "expressed differently in ADC tissue? The questions were answered with MR in 14 cell types, with "
       "Bayesian colocalization, and with donor-level pseudobulk and spatial analysis, respectively."),

 ("P", "The outcome has 142 cases and the instruments explain a median of 3.9% of expression variance; "
       "the tissue comparison rests on four normal and six ADC donors. A screen under these conditions can "
       "rank hypotheses and show which of them fail; it cannot establish causality. We therefore report "
       "the screen in full and treat the candidates as hypotheses."),

 ("H1", "2. Materials and Methods"),

 ("H2", "2.1. Study design and reporting"),
 ("P", "Two analytical streams were combined. The genetic stream used public summary statistics to "
       "estimate the effect of genetically predicted expression on ADC risk and to test whether expression "
       "and disease signals share a causal variant. The tissue stream used public single-cell and spatial "
       "transcriptomes to ask whether the nominated genes behave differently in ADC. No participants were "
       "recruited, no experiments were performed, and only de-identified public data were re-analysed; "
       "ethical approval and informed consent were obtained by the investigators of the original studies. "
       "Reporting follows STROBE-MR [{R:strobe2021}] (Table S1); virtual "
       "perturbation is exploratory. The three core instrumental-variable assumptions were stated explicitly: "
       "relevance (F > 10), independence from confounders of exposure and outcome, and exclusion restriction "
       "(the variant affects ADC only through expression in the named cell type). Because exposure and "
       "outcome were assembled from different samples, sample overlap was assumed absent."),

 ("P", "The screen was organised as three sequential stages. First, gene\u2013cell estimates reaching "
       "nominal P < 0.05 in at least one of the eight T-cell or NK subsets were counted; 530 estimates "
       "covering 338 genes met this condition, and 45 genes were nominal in three or more subsets. Second, "
       "the three candidates carried forward from the first version of this analysis, together with "
       "SERPINB9 as a paralogue control, were taken to colocalization; this selection was post hoc and is "
       "not presented as the output of an executable rule. Third, donor-level expression was examined for "
       "the same genes. The PP.H4 \u2265 0.8 and FDR < 0.05 thresholds were applied as stated, but they were "
       "not fixed before the first version was analysed, and the candidate list was not regenerated from "
       "the final MR table."),

 ("H2", "2.2. Exposure: cell-type-specific eQTL instruments"),
 ("P", "Instruments came from OneK1K, a single-cell eQTL catalogue derived from 982 donors of European "
       "ancestry in which 14 immune cell types were tested separately [{R:yazar2022}]. For each gene\u2013cell "
       "pair we selected variants with P < 5 \u00d7 10\u22126 within \u00b1 1 Mb of the gene body and clumped them at "
       "r\u00b2 < 0.01, retaining one index variant per linkage-disequilibrium block; pairs were kept only when "
       "every instrument had F > 10. Clumping was run within each cell type, so the same variant could "
       "instrument the same gene in more than one subset."),

 ("P", "This gave 19,033 instrument variants across 12,858 gene\u2013cell exposures. First-stage F was taken from the "
       "OneK1K tables and converted to the variance explained as R\u00b2 = F/(F + n \u2212 2) with n = 982, so the "
       "F > 10 threshold corresponds to about 1% of expression variance. Median F was 40.2 (IQR "
       "27.3\u201374.9), the minimum was 21.1, and median R\u00b2 was 3.94% (10th\u201390th percentile 2.30\u201313.2%). "
       "Allele frequencies and effect alleles were taken from the OneK1K tables, in which \u03b2 refers to "
       "allele A2. The eight T and NK subsets are the primary set because the paper is about T-cell biology; "
       "the remaining myeloid, B and stromal subsets were carried through the same pipeline and are reported "
       "in Table S2 as a comparator rather than as a second hypothesis set."),

 ("H2", "2.3. Outcome: cervical adenocarcinoma in FinnGen"),
 ("P", "The outcome was FinnGen release 12 endpoint C3_CERVIX_ADENO_EXALLC, 142 cases and 222,078 controls "
       "of Finnish ancestry [{R:kurki2023}]. The endpoint aggregates hospital discharge diagnoses and causes "
       "of death, so it mixes prevalent and incident tumours and cannot separate screening-detected from "
       "symptom-detected disease. No restriction was placed on age, calendar "
       "year or HPV status, because HPV status is not released at the individual level. Summary statistics "
       "were on GRCh38 and were generated with the standard FinnGen pipeline. The exposure and outcome "
       "samples do not overlap, so no overlap correction was needed. Genomic inflation was described rather "
       "than corrected (\u03bbGC = median \u03c7\u00b2/0.4549)."),

 ("P", "Power was calculated from the non-centrality of a two-sided Wald test at \u03b1 = 0.05, "
       "ncp = N R\u00b2 K(1 \u2212 K)(ln OR)\u00b2 with N = 222,220 and K = 142/222,220. At the median R\u00b2 of "
       "3.9%, 80% power required an OR of 3.3; at the upper decile of instrument strength (13.2%) it "
       "required 1.9. At the median R\u00b2, an OR of 1.8 gave 28% power."),

 ("H2", "2.4. Harmonisation and Mendelian randomization"),
 ("P", "Variants were matched by rsID after checking that identifiers were unique within each file, and "
       "alleles were aligned manually rather than by position. The 19,033 variants formed 17,858 variant\u2013exposure "
       "pairs before allele filtering (one variant can instrument more than one gene). Three classes were recognised: a direct "
       "match, in which the effect allele was the same in both files; a swap, in which the alleles were "
       "reversed and the outcome \u03b2 was multiplied by \u22121; and a strand flip, in which the alleles were "
       "complemented and the frequency replaced by 1 \u2212 f. Palindromic variants in the intermediate "
       "frequency range cannot be oriented unambiguously and were removed, as were variants whose alleles "
       "did not match either file; 17,561 variant\u2013exposure pairs were retained and 297 (1.7%) were "
       "discarded. Matching to the outcome retained 12,309 gene\u2013cell exposures, each contributing one "
       "estimate: 10,268 with a single instrument and 2,041 with two or more. The remaining 549 exposures "
       "had no outcome variant in the region and were dropped."),

 ("P", "Single-instrument exposures were estimated as the Wald ratio, \u03b2MR = \u03b2Y/\u03b2X, with the standard error "
       "propagated by the delta method from the exposure effect, the outcome effect and both standard "
       "errors; multi-instrument exposures used inverse-variance weighting with weights 1/se\u00b2, giving "
       "\u03b2IVW = \u03a3wk\u03b2k/\u03a3wk with wk = 1/se(\u03b2k)\u00b2. Heterogeneity "
       "was quantified by Cochran's Q on k \u2212 1 degrees of freedom and by I\u00b2 = max(0, (Q \u2212 df)/Q), and "
       "MR-Egger regression [{R:bowden2015}] extended the weighted regression \u03b2Y = \u03b2\u2080 + \u03b2\u2081\u03b2X and tested "
       "the intercept against zero. Fits with fewer than three aligned variants, a zero or near-zero slope, or zero residual variance were treated as not estimable and set to NA rather than zero (Table S3). Direction was checked with Steiger's test [{R:hemani2017}], which "
       "compares the variance in expression explained by the instrument (r\u00b2 = Z\u00b2/(Z\u00b2 + N), N = 982) with "
       "the variance in disease explained by the same instrument. Direction is reported per estimate in "
       "Table S2 rather than used as a filter, because filtering on direction in a low-power setting removes "
       "estimates asymmetrically and biases the surviving set towards strong instruments."),

 ("P", "Sensitivity analyses were performed on the 1,053 estimates with at least three instruments and are "
       "reported for the 716 that remained estimable after alignment (Table S3). Weighted-median estimation [{R:bowden2016}] was not used "
       "as a primary method because most exposures had two instruments or fewer and the estimator is "
       "unstable below three. Given the low power, pleiotropy statistics are interpreted descriptively "
       "rather than as tests of validity. Multiple testing was controlled by Benjamini\u2013Hochberg "
       "[{R:benjamini1995}] across all 12,309 estimates, and the nominal rate was compared with the 5% "
       "expectation by cell type. Analyses used TwoSampleMR [{R:hemani2018}] in R 4.4.2."),

 ("H2", "2.5. Colocalization"),
 ("P", "For each nominated pair we asked whether the expression and disease signals share a causal "
       "variant, using the approach of Giambartolomei et al. [{R:giamba2014}] in coloc 5.2.3. The model "
       "enumerates four hypotheses: no association with either trait (H0), association with expression "
       "only (H1), with disease only (H2), with both through different variants (H3), and with both through "
       "one shared variant (H4). For each variant an approximate Bayes factor is computed from its effect "
       "and standard error, the posteriors are obtained by summing over variants with the priors p1, p2 and "
       "p12, and PP.H4 is the posterior of H4. Two inputs determine whether the calculation is meaningful: "
       "s, the proportion of cases in the disease study, and the allele frequencies, which enter the "
       "variance of the likelihood. Both were supplied explicitly here, together with the sample sizes of "
       "the two traits."),

 ("P", "The tested region was the lead eQTL \u00b1 50 kb, with variants matched by rsID, alleles aligned as "
       "above and ambiguous variants removed; variants absent from either dataset were excluded rather than imputed. The exposure was quantitative and the outcome was "
       "case\u2013control, so coloc was run with type = \"quant\" for the eQTL and type = \"cc\" for the GWAS, "
       "N = 982 and N = 222,220, s = 142/222,220 (0.000639), and minor allele frequencies taken from OneK1K "
       "rather than from the GWAS so that the two likelihoods describe the same variants. "
       "Default priors were used (p1 = p2 = 1 \u00d7 10\u22124, p12 = 1 \u00d7 10\u22125) and PP.H4 \u2265 0.8 was used as "
       "the threshold for a shared variant; the priors are not tuned to the result and PP.H1\u2013H3 are "
       "reported alongside PP.H4 in Table S4."),

 ("P", "This analysis supersedes an earlier version in which s was left at its default and regions were "
       "defined by genomic position rather than by rsID. That combination admitted variants from the wrong "
       "build and assigned the case fraction incorrectly, inflating PP.H4 to 0.56\u20130.67; after correction "
       "the same pairs gave PP.H4 \u2264 0.19. Both versions are listed in Table S4 and only corrected values "
       "are used in the text. A multiple-causal-variant extension [{R:wallace2021}] was not applied, because "
       "each region contained at most one credible eQTL signal and the disease side carried no signal to "
       "fine-map."),

 ("H2", "2.6. Single-cell RNA sequencing"),
 ("P", "GSE208653 contributed nine samples spanning normal cervix, high-grade squamous intraepithelial "
       "lesion and HPV-positive cancer; five of them were used here, four normal and one ADC [{R:guo2023}]. "
       "GSE197461 contributed five ADC samples, three HPV-positive and two HPV-negative [{R:qiu2023}]. "
       "Together these gave ten donors, four normal (two HPV-negative, two HPV-positive) and six ADC. The "
       "count matrices distributed with the datasets were read with Read10X; genes were required in at least "
       "three cells and cells were required to express at least 100 genes. Cells were then kept if they "
       "expressed fewer than 15% mitochondrial reads; 62,579 cells survived, of which 24,473 were T cells "
       "(Table S7). Doublets were called with scDblFinder 1.25.4 (5,615 predicted, 9.0%; Table S7) but retained, and "
       "ambient RNA was not corrected; both choices keep all figures on one cell set and are limitations. In a sensitivity analysis, predicted doublets were removed (23,023 T cells remained), and composition and candidate expression were recomputed (Tables S5 and S7); the conclusions were unchanged."),

 ("P", "A minimum of 10 cells per donor per subset was applied in a sensitivity analysis (Table S9); it removed donors from the CD8 memory and exhausted subsets but did not change any candidate result. Counts were log-normalised with a scale factor of 10,000, 1,500 variable genes were selected by the "
       "vst method, the data were scaled and reduced to 20 principal components, and samples were integrated "
       "with Harmony on the sample identifier [{R:korsunsky2019}]. The T-cell compartment was re-clustered on "
       "the Harmony embedding (dimensions 1\u201330) at resolutions 0.2, 0.4, 0.6 and 0.8 in Seurat 5.4.0 "
       "[{R:hao2024}]; resolution 0.4 was used because it separated the seven subsets without splitting the "
       "Treg cluster. Subsets were assigned from the average expression of canonical markers: CD4 (CD4), CD8 "
       "(CD8A, CD8B), naive/central memory (CCR7, SELL, LRRN3), CD4 effector (KLRB1, GZMK, TNFSF13B), CD8 "
       "effector (GNLY, NKG7), CD8 S100B (S100B, IL7R, LTB), Treg (FOXP3, IL2RA) and exhausted (PDCD1, "
       "LAG3, HAVCR2, CTLA4). Clusters were named from a score table built on these markers and checked "
       "against dot plots before naming. Malignant epithelium was separated with inferCNV 1.22.0 "
       "[{R:patel2014}], run on the epithelial compartment with endothelial, fibroblast and smooth-muscle "
       "cells as three reference groups; each cell received a score from its copy-number state relative to "
       "the reference mean (−2, −1, 0, +1, +2), summed across genes, and epithelial clusters above a "
       "score cut-off of 2,000 were labelled malignant. The cut-off was set after inspecting the score "
       "distribution: malignant clusters had scores around 3,800\u20134,000, whereas non-malignant epithelial "
       "and reference clusters stayed below 2,500."),

 ("P", "Dissociation-associated genes were retained, since removing them before clustering would bias the "
       "comparison the perturbation analysis was designed to make. Proportions were computed per donor and "
       "compared descriptively, because four versus six donors do not support a test. The mapping between "
       "the OneK1K cell types and the seven subsets used here is given in Table S6; it is approximate "
       "because the two schemes were defined independently, and the ambiguity is largest for the CD8 "
       "effector-memory and S100B subsets."),

 ("TAB", "tab2"),

 ("H2", "2.7. Pseudobulk expression comparison"),
 ("P", "Cell-level tests in single-cell data are anti-conservative, because cells from one donor are not "
       "independent. Expression was therefore aggregated to the donor: for each gene and subset, the mean "
       "log-normalised expression across a donor's cells was one observation, giving four normal and six "
       "ADC values. Values were donor means of log-normalised counts, not summed "
       "counts, so that each donor contributed one observation of comparable scale. Groups were compared with a two-sided Wilcoxon rank-sum test, exact where the sample "
       "sizes allowed, \u0394 (ADC minus normal) was reported as an effect size, and P values were corrected "
       "across genes and subsets by Benjamini\u2013Hochberg. No mixed model was fitted: with ten donors a "
       "variance-component estimate would be dominated by the prior, and the resulting test would be less "
       "informative than the rank test it replaced. The smallest attainable exact P is about 0.01 and power "
       "to detect a two-fold change is low, so the analysis is a check on direction and magnitude rather "
       "than a test of significance."),

 ("H2", "2.8. Spatial transcriptomics"),
 ("P", "GSE208654 provides Visium sections matched to the single-cell cohort. One HPV-positive normal "
       "cervix (GSM6360689, 1,052 spots) and one ADC (GSM6360692, 1,580 spots) were analysed. Spot "
       "proportions were estimated by anchor-based label transfer from the matched single-cell reference "
       "(Seurat FindTransferAnchors and TransferData), not from the cell2location output distributed with "
       "the dataset; they are relative prediction scores rather than absolute abundances. Lineages were "
       "collapsed from ten to six by summing the corresponding columns: T and "
       "NK cells were kept together, malignant and normal epithelium were kept apart, fibroblasts and "
       "smooth muscle were summed into stroma, endothelial cells formed the vascular group, and neutrophils, "
       "mast cells, B/plasma cells and macrophages formed other immune. Each spot was drawn as a pie of "
       "fixed radius on the registered H&E image, and a single legend was shared by the two sections so "
       "that the colours can be compared directly. Group-level inference was not attempted, because one "
       "section per group cannot separate biology from section-to-section variation."),

 ("H2", "2.9. Virtual perturbation"),
 ("P", "Perturbation was applied to the reconstructed network rather than to the expression matrix. "
       "For each subset and each group separately, the target gene was added to the 10,000 most variable "
       "genes (vst); cells were filtered at 1,000 counts and 10% mitochondrial reads, and a consensus "
       "network was reconstructed from ten principal-component-regression networks of 500 cells each "
       "(q = 0.90, three components), combined by rank-3 CANDECOMP/PARAFAC decomposition (K = 3). "
       "Directional pruning was disabled (lambda = 0) and the consensus matrix was transposed so that rows "
       "denote outgoing regulatory edges. Knockout set the whole outgoing row of the target to zero. "
       "Overexpression multiplied the same row by three, which trebles the outgoing regulatory weights of "
       "the target without altering the input expression matrix or the target's own expression values; "
       "operationally this is a threefold network-level gain-of-function of CMTM8 regulatory output. The "
       "overexpression step was adapted conceptually from the virtual knockout of scTenifoldKnk "
       "[{R:osorio2022}] and implemented with the public scTenifoldNet routines, the only change being that "
       "the row is scaled rather than zeroed; the modification and the shared build are documented in the "
       "repository. Unperturbed and perturbed networks were embedded in two dimensions, and genes were "
       "ranked by the Euclidean displacement between the two embeddings. Following the published "
       "formulation, distances were Box-Cox normalised, the squared displacement of each gene was divided "
       "by the mean squared displacement computed after excluding the gene with the largest deviation, and "
       "P values were taken from a chi-square distribution with one degree of freedom and adjusted by "
       "Benjamini-Hochberg within each network. The resulting statistic is a network perturbation score, "
       "not an expression fold change, and no direction of target-gene regulation was inferred from it."),

 ("P", "Four units used knockout (PRMT2 in CD4 memory, CD8 terminal-effector (CD8_ET) and CD8 cytotoxic cells, "
       "SERPINB6 in CD8 cytotoxic cells) and one used overexpression (CMTM8 in CD4 memory cells, fold 3). "
       "The fold was set to three because CMTM8 is detected in only 15% of CD4 memory cells and weaker "
       "scaling did not create a node. Because every network was built within a single group, the five units "
       "yielded ten networks; the comparison is therefore between group-specific networks and their "
       "dependence on the same node, not between a simulated phenotype and a wild type. The PRMT2 network in "
       "control CD4 memory cells retained only two genes after network construction and is shown for "
       "completeness rather than interpreted. Because dissociation, mitochondrial, ribosomal and "
       "immunoglobulin genes dominate such networks in tissue-derived data [{R:brink2017,oflanagan2019}], "
       "ranking was repeated after masking these four families, defined by the regular expressions "
       "HSP|DNAJ, MT-, RP[SL], IG[HKL] and FOS|JUN|IER, and both versions are reported. The procedure has no experimental "
       "counterpart here and is exploratory."),

 ("H2", "2.10. Software and reproducibility"),
 ("P", "Analyses used R 4.4.2 (Seurat 5.4.0, Harmony 2.0.2, scDblFinder 1.25.4, inferCNV 1.22.0, coloc 5.2.3, TwoSampleMR "
       "0.6.29, scTenifoldNet 1.4.3, and a single row-scaling modification of the scTenifoldNet routines for "
       "overexpression; scTenifoldKnk 1.0.3 is cited as the conceptual source of the knockout formulation) and "
       "Python 3.11 for stream parsing of the 21-million-row FinnGen file. The overexpression "
       "modification is one line: the outgoing row is multiplied by the fold instead of being set to "
       "zero. All scripts, "
       "with the patch note, are deposited at https://github.com/MiaoShengdi/cervical-adenocarcinoma-sceqtl, so that the "
       "difference between the earlier and the present colocalization values can be reproduced."),

 ("H1", "3. Results"),

 ("H2", "3.1. A single-cell and spatial map of the ADC T-cell compartment"),
 ("P", "The atlas contained 62,579 cells from ten donors, with 24,473 T cells (Figure 1A). T cells formed a "
       "larger share of ADC than of normal cells (41.9% versus 37.6% of all cells), and the compartment was reorganised: "
       "Tregs rose from 6.9% to 17.9% of T cells and CD8 exhausted cells from 0.2% to 8.4%, while CD8 "
       "effector and effector-memory fractions fell (Figure 1D, Figure 4A). The largest single donor contributed 42.4% "
       "of ADC and 39.7% of normal T cells (Table S7), so neither group was dominated by one sample. The direction matches that "
       "reported for ADC elsewhere [{R:peng2024}], although absolute fractions differ between cohorts and "
       "annotation schemes."),

 ("P", "The spatial sections added a tissue-level view. Spot proportions were estimated by anchor-based label transfer from the matched single-cell reference (Seurat FindTransferAnchors and TransferData), not from the cell2location output distributed with GSE208654, and are relative prediction scores rather than absolute abundances. In the ADC section, T cells accounted for 39.9% of "
       "spot composition, stroma 26.0%, epithelium 17.7%, malignant epithelium 5.5%, other immune cells "
       "4.0% and vascular cells 2.0%; the normal section gave 33.4%, 4.7%, 26.9%, 0%, 1.0% and 32.1% "
       "(Figure 1B,C). The ADC section was thus T-cell- and stroma-rich with little normal epithelium, "
       "whereas the normal section was dominated by epithelium and vessels; with one section per group "
       "these values describe two slides, not two populations."),

 ("FIG", "fig1"),

 ("H2", "3.2. The screen is calibrated but underpowered"),
 ("P", "The MR screen produced 12,309 gene\u2013cell estimates across 14 cell types. Of these, 714 (5.8%) "
       "reached nominal P < 0.05 against 615.5 expected, giving \u03bbGC = 1.033; the P-value distribution was "
       "close to uniform (median 0.493, 49.3% above 0.5) with mild inflation in the extreme tail (Figure "
       "2B). Nine estimates passed FDR correction (Table 1), five within the MHC: GTF2H4 in NK cells, "
       "POU5F1 in NK and memory B cells, C6orf25 in naive B cells and NRM in non-classic monocytes. The "
       "others were CTD-2196E14.4 in CD8 effector (CD8_ET) T cells, FAM26F and TGM4 in CD4 naive/central-memory "
       "T cells, and GATM in CD8 naive/central-memory T cells. Effect sizes were modest except for TGM4 "
       "(OR 5.31), and MHC signals cannot be assigned to single genes because of linkage disequilibrium."),

 ("P", "At the level of cell types, nominal rates ranged from 4.8% (CD8 effector (CD8_ET)) to 7.9% (CD8 "
       "S100B), and only the CD8 S100B rate survived Bonferroni correction for 14 tests (40/504, binomial "
       "P = 0.0031, corrected P = 0.043) (Figure 2C). The distribution is what a calibrated, low-power screen "
       "should produce: a small excess of small P values, no dominant cell type, and a candidate list "
       "dominated by the MHC."),

 ("TAB", "tab1"),

 ("H2", "3.3. Three candidate genes are nominal only"),
 ("P", "Three genes were carried forward from the first version because they were nominal in T-cell subsets "
       "and had an annotated T-cell function: PRMT2, CMTM8 and SERPINB6. PRMT2 was associated with lower risk in CD8 "
       "naive/central-memory (OR 0.47, 95% CI 0.30\u20130.73, P = 6.8 \u00d7 10\u22124), CD8 S100B (OR 0.39, "
       "P = 7.6 \u00d7 10\u22124) and CD4 effector-memory cells (OR 0.50, P = 0.014). CMTM8 was associated with "
       "higher risk in CD4 effector-memory (OR 2.65, P = 0.0063), CD4 naive/central-memory (OR 1.66, "
       "P = 0.016) and CD8 naive/central-memory cells (OR 1.96, P = 0.020). SERPINB6 was associated with "
       "lower risk in NK (OR 0.45, P = 0.0031), CD4 effector-memory (OR 0.42, P = 0.029) and CD8 "
       "naive/central-memory cells (OR 0.56, P = 0.042), but with higher risk in CD8 S100B cells (OR 4.60, "
       "P = 0.022), which is inconsistent and is reported as such. None survived FDR correction; the "
       "smallest q was 0.27 for PRMT2 in CD8 naive/central-memory cells (Table 3, Figure 2A)."),

 ("P", "Instrument strength explains why. With a median R\u00b2 of 3.9% and 142 cases, 80% power required an OR of 3.3, and only for the strongest "
       "tenth of instruments did the detectable effect fall to 1.9. Most observed ORs lay between 0.4 and "
       "2.0, inside the region where only a large effect could be seen; the three candidates are no exception. The screen is best "
       "read as a ranking of hypotheses, and nominal significance in several subsets is a reason to test a "
       "gene, not a reason to believe it. Of the 1,053 pairs submitted to Egger, 141 had fewer than three aligned variants after rsID matching, 171 a zero or near-zero slope and 25 a zero-residual fit; these were set to NA, leaving 716 estimable fits, of which 296 (41.3%) had an intercept P < 0.05 (Table S3). This instability, rather than a specific pleiotropic pathway, is why Egger is reported descriptively."),

 ("FIG", "fig2"),

 ("H2", "3.4. Colocalization does not support a shared causal variant"),
 ("P", "Forty-four gene\u2013cell pairs were taken to colocalization, comprising the original set, all nine "
       "FDR-significant pairs and every candidate pair for which eQTL data were available. In every pair the eQTL signal was "
       "strong (regional minimum P between 9.9 \u00d7 10\u221227 and 1.1 \u00d7 10\u221266) and the ADC signal weak "
       "(regional minimum P between 0.010 and 0.059, maximum |z| = 2.6). The posterior probability of a "
       "shared causal variant ranged from 0.013 to 0.186, whereas the posterior for a signal present only "
       "in the eQTL dataset ranged from 0.13 to 0.75 (Figure 3D, Table S4). No pair "
       "approached the 0.8 threshold. The candidates behaved like the rest: PP.H4 was 0.145 for PRMT2 in "
       "CD4 effector-memory, 0.123 for SERPINB6 in CD8 naive/central-memory and 0.117 for CMTM8 in CD4 "
       "effector-memory cells (Figure 3A\u2013C)."),

 ("P", "The regional plots show the pattern. In each panel the eQTL track rises one to two orders of "
       "magnitude above surrounding variants, whereas the ADC track stays near the null across the same "
       "interval, its strongest variant reaching only about 2.5 units of \u2212log10 P. The correct "
       "interpretation is not that the signals are independent but that only one is present: within these "
       "regions the ADC GWAS carries essentially no information, and no colocalization model can extract a "
       "shared variant from an absent signal. This result, not the candidate list, is what the screen "
       "establishes."),

 ("P", "A histology check tested whether the gap was specific to ADC. The same instruments were applied to "
       "C3_CERVIX_SQUAM_EXALLC (232 cases), yielding 12,438 testable gene\u2013cell exposures; 600 were "
       "nominal and 20 passed FDR (Table S8). SERPINB6 in NK cells was the strongest candidate signal (OR "
       "0.43, P = 1.4 \u00d7 10\u207b\u2074, q = 0.069), direction concordant with the ADC estimate (OR 0.45, "
       "P = 0.0031). CMTM8 was nominal in CD4 naive/central memory cells (P = 0.009, q = 0.84) and PRMT2 "
       "was not significant in any T/NK subset (all P > 0.4). The candidate direction is therefore not "
       "histology-specific, and the ADC endpoint remains the primary analysis."),

 ("FIG", "fig3"),

 ("H2", "3.5. Tissue expression differences are small and not significant"),
 ("P", "Donor-level pseudobulk comparison gave no significant difference for the three candidates in any "
       "subset in the main analysis (all P \u2265 0.067, all FDR \u2265 0.90); after doublet removal, CMTM8 in Tregs reached nominal P = 0.043 but FDR = 0.70, and no candidate survived FDR (Figure 4C, Table S5); one non-candidate, ATP6V1G2 in "
       "CD8 cytotoxic cells, reached P = 0.031 without surviving FDR. With the 10-cell-per-donor threshold, ATP6V1G2 in CD8 cytotoxic cells was again the only nominal association (P = 0.031); no candidate reached nominal significance. The largest reduction among the "
       "candidates was PRMT2 in CD8 effector-memory cells (\u0394 = \u22120.0955); CMTM8 in Tregs and SERPINB6 in "
       "CD8 effector cells fell by 0.083 and 0.071 (both P = 0.067). Direction was partly concordant with MR and "
       "partly not: SERPINB6 was lower in ADC CD8 effector cells, as the NK and CD4 estimates implied, "
       "whereas CMTM8 was lower rather than higher in ADC Tregs. With four and six donors these data can "
       "exclude large effects but cannot demonstrate small ones."),

 ("P", "The composition panel is more informative than the expression panel. The ADC compartment was "
       "shifted towards Tregs and exhausted CD8 cells in every comparison, a property of the compartment "
       "rather than of any single gene (Figure 4A,B). If the candidates act at all, they are more likely to "
       "act on the state of the compartment than on their own abundance within it."),

 ("TAB", "tab3"),

 ("FIG", "fig4"),

 ("H2", "3.6. Virtual perturbation is dominated by technical signal"),
 ("P", "Before masking, the ten strongest predicted targets of each network were dominated by genes that "
       "reflect sample processing: heat-shock and DNAJ genes, mitochondrial transcripts, ribosomal proteins "
       "and immunoglobulin genes. In ADC, the fraction was 9/10 for PRMT2 in CD4 memory cells (U1) and for the overexpressed CMTM8 network (U3), 7/10 for PRMT2 in "
       "cytotoxic cells (U4), 2/10 for PRMT2 in CD8 terminal-effector (CD8_ET) cells (U2), and 5/10 for the overexpressed "
       "CMTM8 network (U5, Figure 5A). The single overexpressed node behaved like "
       "the deleted ones, so this metric does not separate the two perturbation modes. This pattern is "
       "expected in dissociated tissue [{R:brink2017,oflanagan2019}]; an unmasked virtual knockout therefore "
       "reports mostly the stress programme of the preparation."),

 ("P", "After masking, four of five networks retained only housekeeping genes: the PRMT2 network in CD4 "
       "memory cells and the CMTM8 network each kept a single translation factor (EEF1A1); the SERPINB6 "
       "network and the PRMT2 network in cytotoxic cells kept GABARAP together with ATP6V0C, PTPRCAP, "
       "IFITM1 or ABHD17A. None of these is a plausible T-cell effector. The exception was the PRMT2 "
       "network in CD8 terminal-effector (CD8_ET) cells, which retained GPR183 (Z = 4.08) and EOMES (Z = 3.95) plus "
       "CFL1, ACTB and TNFRSF13B, genes involved in actin remodelling, cytoskeletal dynamics and B-cell "
       "signalling rather than T-cell costimulation (Figure 5B). We report this as the only interpretable prediction and treat the rest "
       "as negative results."),

 ("FIG", "fig5"),

 ("H1", "4. Discussion"),

 ("P", "This study asked whether a cell-type-resolved genetic screen could nominate T-cell genes for ADC, "
       "and then tried to break its own nominations. It could not. The screen was calibrated: small P "
       "values slightly exceeded chance, lambda was close to one, and nine estimates survived FDR "
       "correction. But no nominated locus shared a causal variant with the disease signal, and no "
       "nominated gene survived FDR correction in ADC tissue. The value of the work therefore lies in what "
       "it establishes about the design space: a screen of this size, with this endpoint, cannot convert a "
       "nominal eQTL association into a credible target, and the three layers must be reported together if "
       "the failure is to be visible."),

 ("P", "Comparison with previous work is instructive. Li et al. used the same OneK1K resource and a cervical cancer endpoint that pools histologies; with summary-data-based MR they reported 10 genes across 11 immune cell types, corresponding to 26 FDR-significant gene\u2013cell associations, and their colocalization analysis supported these associations [{R:li2024}]. We report nine FDR-significant associations and no pair reaching PP.H4 \u2265 0.8. Three differences account for most of the gap: the endpoint, since a pooled cervical cancer GWAS has more cases than ADC alone; the method, since a gene-level test borrows strength across variants whereas our per-subset Wald ratios carry the full testing penalty; and the colocalization settings, since explicit s and rsID matching change the posterior. One of their representative genes, BRK1, was nominal in six of our T/NK subsets (best P = 6.3 \u00d7 10\u207b\u00b3) but did not survive FDR (q = 0.69), which is the continuity expected when the same resource is analysed at a narrower endpoint. A histology-specific question needs a histology-specific sample size. When the same "
       "instruments were applied to a squamous endpoint, SERPINB6 in NK cells remained protective (OR 0.43, "
       "P = 1.4 \u00d7 10\u207b\u2074) while PRMT2 was null, so the candidate ranking is not histology-specific; "
       "the ADC endpoint remains the primary analysis."),

 ("P", "Colocalization failed for a statistical reason, not a biological one. The eQTL signals here are "
       "among the strongest in the catalogue, with regional minima between "
       "10\u221227 and 10\u221266, while the ADC signals in the same intervals are indistinguishable from noise. "
       "Colocalization asks whether one variant drives both traits; when one trait has no signal the answer "
       "must be no, for a statistical rather than a biological reason. This also explains why PP.H4 values "
       "cluster between 0.01 and 0.19 instead of scattering: they reflect the same near-null likelihood. A "
       "larger ADC GWAS would change the picture more than a different method would, and fine-mapping "
       "[{R:wallace2021}] would help only once the disease signal exists."),

 ("P", "The three genes remain plausible but unproven. PRMT2 encodes a type I arginine methyltransferase "
       "that modifies histone and non-histone substrates and modulates nuclear receptor and NF-\u03baB "
       "signalling; lower predicted expression was associated with higher risk in CD8 subsets, which would "
       "fit a model in which reduced methylation weakens the effector programme. CMTM8 belongs to the "
       "MARVEL domain family, influences membrane trafficking and epidermal growth factor receptor turnover, "
       "and behaved in the opposite direction. SERPINB6 is a serpin-family protease inhibitor that protects cells from cathepsin G-mediated proteolysis [{R:scott1999}]; granzyme B is instead controlled by SERPINB9 [{R:bird1998}], so the annotation is relevant to cytotoxic lymphocytes but not through granzyme B. Its estimates were concordant in NK and CD4 subsets but discordant in CD8 S100B cells, "
       "which is a reason for caution. None of these annotations is a mechanism, and none is supported here "
       "by protein-level data."),

 ("P", "The tissue data add one robust observation and several weak ones. The robust one is compositional: "
       "ADC compartments were shifted towards Tregs and exhausted CD8 cells, consistent with the "
       "immunosuppressive programme described in ADC [{R:peng2024,wei2025}]. The weak ones are gene-level "
       "differences that are small, directionally inconsistent and indistinguishable from zero. The "
       "asymmetry is informative: the relevant quantity appears to be the state of the compartment rather "
       "than the abundance of any transcript, so future work should ask whether the candidates modify "
       "T-cell state rather than whether they are up- or down-regulated in bulk."),

 ("P", "The perturbation analysis illustrates a general problem in applying network methods to "
       "tissue-derived data. Four of five networks, built either by deleting the outgoing edges of the target "
       "or by amplifying them three-fold, were dominated by dissociation, mitochondrial, ribosomal and "
       "immunoglobulin genes, and after masking almost nothing remained. The masked ranking is reported "
       "because the unmasked one measures the preparation. The single interpretable prediction, GPR183 "
       "and EOMES downstream of PRMT2 in CD8 terminal-effector (CD8_ET) cells, is a hypothesis about trafficking and "
       "effector differentiation that needs functional testing."),

 ("P", "The outcome has 142 cases, which limits power more than any "
       "analytical choice; the exposure is blood eQTL, not cervical eQTL, so instrumented expression need "
       "not match expression in the cervix; the tissue comparison rests on ten donors from three datasets "
       "collected with different protocols, and four versus six donors cannot support a variance-sensitive "
       "test; dissociation signatures dominated the networks; the spatial "
       "panel has one section per group; annotation differs between source datasets and our scheme, and the "
       "mapping in Table S6 is approximate; and no protein-level or functional validation was performed. "
       "The MR estimates also rest on the standard assumptions, and the Steiger test, weak in low-power settings, is reported rather than used as a filter. The candidate list was post hoc; the first-version colocalization omitted the nine FDR-significant pairs, and those pairs were added here. Doublets and ambient RNA were retained in the main analysis, with doublet exclusion used only as a sensitivity analysis, and the spatial proportions are label-transfer scores rather than absolute abundances."),

 ("P", "This paper reports a re-analysis of a first version. The first version used 28 colocalization pairs with a default prior; this version uses 44 pairs with explicit sample sizes and rsID matching, adds the nine FDR-significant pairs, re-estimates MR-Egger, and adds a squamous-endpoint sensitivity analysis. Values that were superseded are flagged in Table S4. The candidate list and the conclusions are unchanged: the three genes remain nominal, and neither colocalization nor donor-level expression supports them."),
 ("P", "What would make the question answerable is different data rather than a better algorithm. A "
       "histology-specific ADC GWAS of several thousand cases would raise power by an order of magnitude "
       "and allow colocalization to distinguish a shared variant from an absent one; eQTL data from "
       "cervical tissue would align the instrument with the tissue in which the disease occurs; and twenty "
       "or more ADC samples would allow the small effects observed here to be tested rather than described. "
       "Multiplex immunohistochemistry for PRMT2 and SERPINB6 in CD8 and NK compartments would be the "
       "natural next step, and functional work in organoids or reconstituted T-cell systems would be needed "
       "before any of these genes is called a target."),

 ("P", "For clinical practice, nothing here is actionable. The observation that may eventually matter is "
       "the compositional shift: if ADC is Treg-rich and exhaustion-rich independently of HPV status and "
       "stage, agents targeting Tregs or reversing exhaustion might be tested in ADC-specific cohorts "
       "rather than in unselected cervical cancer. That is a hypothesis for trial design, not a biomarker."),

 ("H1", "5. Conclusions"),
 ("P", "A cell-type-specific MR screen of T-cell gene expression in cervical adenocarcinoma yielded nine "
       "FDR-significant gene\u2013cell pairs, and three candidate genes that were nominal "
       "only. Colocalization showed that none of 44 tested pairs shares a causal variant with the disease "
       "signal, and no candidate survived FDR correction in donor-level expression. The screen "
       "is therefore a calibrated instrument that produced a shortlist of hypotheses, not a set of targets."),
 ("P", "Three practical consequences follow: genetic screens in rare histological subtypes should be sized "
       "on that subtype's case count; colocalization should be reported with explicit sample-size and "
       "allele-matching parameters, because defaults can inflate the posterior; and network perturbation in "
       "dissociated tissue should be reported after masking technical gene families. Applying these rules "
       "to ADC would require a larger histology-resolved cohort and tissue-level protein data, neither of "
       "which exists today."),
]
