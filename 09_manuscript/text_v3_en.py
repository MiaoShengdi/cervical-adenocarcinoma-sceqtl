# --------------------------------------------------------------

# -*- coding: utf-8 -*-
"""IJMS v3 英文正文（1 Introduction – 5 Conclusions，约 4000 词）。{R:key} 由构建脚本编号。"""

ART = [
 ("H1", "1. Introduction"),

 ("P", "Cervical cancer accounted for an estimated 662,000 new cases and 348,000 deaths in 2022 "
       "[{R:bray2024}], and its histological composition is changing. Adenocarcinoma (ADC) makes up "
       "roughly one fifth to one quarter of invasive cervical cancers in screened populations, its share "
       "has grown among women younger than 40 years, and stage-for-stage survival is poorer than that of "
       "squamous cell carcinoma (SCC) [{R:sung2021}]. ADC is less uniformly attributable to HPV16 and more "
       "often to HPV18 and HPV45, arises where cytology is least sensitive, and is treated with the same "
       "chemoradiation and immunotherapy algorithms as SCC despite inferior response rates."),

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
       "checkpoint blockade. Checkpoint inhibitors benefit only a minority of patients with recurrent "
       "cervical cancer, and no marker yet separates that minority. Markers specific to the ADC "
       "microenvironment would be more useful still, because ADC is the subtype with the worse outcome."),

 ("P", "Genetics offers an anchor that descriptive atlases cannot. Expression quantitative trait loci "
       "(eQTLs) mapped in sorted immune cells allow expression in a defined cell type to serve as an "
       "exposure in Mendelian randomization (MR). The OneK1K resource provides such instruments for 14 "
       "immune cell types from 982 donors [{R:yazar2022}], and FinnGen provides a deeply phenotyped "
       "cervical cancer endpoint [{R:kurki2023}]. The combination has been applied to cervical cancer as a "
       "single entity, yielding 26 false-discovery-rate (FDR) significant genes and 10 colocalized loci "
       "[{R:li2024}], but that design cannot ask whether a signal is specific to ADC, because its endpoint "
       "pools histologies that differ in prognosis and immune architecture."),

 ("P", "We therefore built a screen that is explicitly about ADC and about T cells, and then tested it in "
       "tissue. First, is genetically predicted, cell-type-specific expression of any T-cell gene "
       "associated with ADC? Second, do the nominated loci share a causal variant with the disease signal, "
       "or are they independent signals that happen to lie nearby? Third, are the nominated genes "
       "expressed differently in ADC tissue? The questions were answered with MR in 14 cell types, with "
       "Bayesian colocalization, and with donor-level pseudobulk and spatial analysis, respectively."),

 ("P", "The position of the paper should be stated at the outset. The outcome has 142 cases and the "
       "instruments explain a median of 3.9% of expression variance; the tissue comparison rests on four "
       "normal and six ADC donors. Under these conditions a screen can rank hypotheses and can show which "
       "of them fail, but it cannot establish causality. We therefore report the whole screen, including "
       "the parts that did not work, downgrade the candidates to hypotheses, and describe what would be "
       "needed to test them. We also report a re-audit of an earlier version of our own analysis, in which "
       "a parameter error had inflated the colocalization probabilities."),

 ("H1", "2. Materials and Methods"),

 ("H2", "2.1. Study design and reporting"),
 ("P", "Two analytical streams were combined. The genetic stream used public summary statistics to "
       "estimate the effect of genetically predicted expression on ADC risk and to test whether expression "
       "and disease signals share a causal variant. The tissue stream used public single-cell and spatial "
       "transcriptomes to ask whether the nominated genes behave differently in ADC. No participants were "
       "recruited and no experiments were performed. Reporting follows STROBE-MR [{R:strobe2021}] (Table "
       "S1); trajectory inference and virtual perturbation are exploratory."),

 ("H2", "2.2. Exposure: cell-type-specific eQTL instruments"),
 ("P", "Instruments came from OneK1K, a single-cell eQTL catalogue derived from 982 donors of European "
       "ancestry in which 14 immune cell types were tested separately [{R:yazar2022}]. For each gene\u2013cell "
       "pair we selected variants with P < 5 \u00d7 10\u22126 within \u00b1 1 Mb of the gene body, clumped at r\u00b2 < "
       "0.01, and kept only pairs whose instruments all had F > 10. This gave 19,033 variants forming "
       "11,576 gene\u2013cell exposures; the seven T-cell and NK subsets are the focus here, and the non-T "
       "subsets are reported for completeness. Median first-stage F was 40.2 (IQR 27.3\u201374.9), the "
       "minimum was 21.1, and median R\u00b2 was 3.94% (10th\u201390th percentile 2.30\u201313.2%). Allele "
       "frequencies and effect alleles were taken from the OneK1K tables, in which \u03b2 refers to allele A1."),

 ("H2", "2.3. Outcome: cervical adenocarcinoma in FinnGen"),
 ("P", "The outcome was FinnGen release 12 endpoint C3_CERVIX_ADENO_EXALLC, 142 cases and 222,078 controls "
       "of Finnish ancestry [{R:kurki2023}]. The endpoint is defined by ICD-coded diagnoses and causes of "
       "death and therefore carries some misclassification; it was used as distributed. Summary statistics "
       "were on GRCh38. The exposure and outcome samples do not overlap, so no overlap correction was "
       "needed. Genomic inflation was described rather than corrected (\u03bbGC = median \u03c7\u00b2/0.4549)."),

 ("H2", "2.4. Harmonisation and Mendelian randomization"),
 ("P", "Variants were matched by rsID after checking that identifiers were unique within each file. Alleles "
       "were aligned manually rather than by position, allowing direct matches, swaps and strand flips; "
       "17,561 variant\u2013exposure pairs were retained and 297 palindromic or otherwise ambiguous variants "
       "were discarded. These pairs produced 12,309 gene\u2013cell estimates (10,268 with a single instrument, "
       "2,041 with two or more). Effects were estimated as Wald ratios or by inverse-variance weighting. "
       "Direction was checked with Steiger's test [{R:hemani2017}] and is reported per estimate in Table "
       "S2 rather than used as a filter, because filtering on direction in a low-power setting removes "
       "estimates asymmetrically."),

 ("P", "Sensitivity analyses were restricted to the 1,053 estimates with at least three instruments, for "
       "which MR-Egger regression [{R:bowden2015}] and Cochran's Q were computed (Table S3). Weighted-median "
       "estimation [{R:bowden2016}] was not used as a primary method because most exposures had two "
       "instruments or fewer. Given the low power, pleiotropy statistics are interpreted descriptively. "
       "Multiple testing was controlled by Benjamini\u2013Hochberg [{R:benjamini1995}] across all 12,309 "
       "estimates. Analyses used TwoSampleMR [{R:hemani2018}] in R 4.4.2."),

 ("H2", "2.5. Colocalization"),
 ("P", "For each nominated pair we asked whether the expression and disease signals share a causal "
       "variant, using the approach of Giambartolomei et al. [{R:giamba2014}] in coloc 5.2.1. The tested "
       "region was the lead eQTL \u00b1 50 kb, with variants matched by rsID, alleles aligned as above and "
       "ambiguous variants removed. Both datasets were quantitative; the eQTL dataset used N = 982, the "
       "GWAS dataset N = 222,220 with s = 142/222,220, and minor allele frequencies came from OneK1K. "
       "Default priors were used (p1 = p2 = 1 \u00d7 10\u22124, p12 = 1 \u00d7 10\u22125) and PP.H4 \u2265 0.8 was "
       "pre-specified as the threshold for a shared variant."),

 ("P", "This analysis supersedes an earlier version in which s was left at its default and regions were "
       "defined by genomic position rather than by rsID. That combination admitted variants from the wrong "
       "build and assigned the case fraction incorrectly, inflating PP.H4 to 0.56\u20130.67; after correction "
       "the same pairs gave PP.H4 \u2264 0.17. Both versions are listed in Table S4 and only corrected values "
       "are used in the text. A multiple-causal-variant extension [{R:wallace2021}] was not applied, because "
       "each region contained at most one credible eQTL signal."),

 ("H2", "2.6. Single-cell RNA sequencing"),
 ("P", "GSE208653 contributed nine samples spanning normal cervix, high-grade squamous intraepithelial "
       "lesion and HPV-positive cancer, including one ADC [{R:guo2023}]; GSE197461 contributed five ADC "
       "samples. Together these gave ten donors, four normal (two HPV-negative, two HPV-positive) and six "
       "ADC. After per-sample quality control on library size and mitochondrial content and doublet removal "
       "with scDblFinder, 62,579 cells were retained, of which 24,473 were T cells (Table S7). Counts were "
       "normalised by regularised negative binomial regression [{R:hafemeister2019}], integrated with "
       "Harmony [{R:korsunsky2019}] and clustered in Seurat 5 [{R:hao2024}]. Malignant epithelium was "
       "separated from normal epithelium by inferCNV with immune cells as reference and a CNV score cut-off "
       "of 2,000 [{R:patel2014}]. T cells were annotated into seven subsets (CD4 memory, Treg, CD8 effector, "
       "CD8 effector memory, CD8 naive/central memory, CD8 cytotoxic, CD8 exhausted); the mapping to OneK1K "
       "cell types is given in Table S6."),

 ("TAB", "tab2"),

 ("P", "Ambient RNA was not corrected, because raw droplet files are not distributed with either dataset; "
       "this matters for the perturbation results and is discussed below. Dissociation-associated genes were "
       "retained, since removing them before clustering would bias the comparison the perturbation analysis "
       "was designed to make. Proportions were computed per donor and compared descriptively, because four "
       "versus six donors do not support a test."),

 ("H2", "2.7. Pseudobulk expression comparison"),
 ("P", "Cell-level tests in single-cell data are anti-conservative, because cells from one donor are not "
       "independent. Expression was therefore aggregated to the donor: for each gene and subset, the mean "
       "log-normalised expression across a donor's cells was one observation, giving four normal and six "
       "ADC values. Groups were compared with a two-sided Wilcoxon rank-sum test, \u0394 (ADC minus normal) "
       "was reported as an effect size, and P values were corrected across genes and subsets. The smallest "
       "attainable exact P is about 0.01 and power to detect a two-fold change is low, so the analysis is a "
       "check on direction and magnitude rather than a test of significance."),

 ("H2", "2.8. Spatial transcriptomics"),
 ("P", "GSE208654 provides Visium sections matched to the single-cell cohort. One HPV-positive normal "
       "cervix (GSM6360689, 1,052 spots) and one ADC (GSM6360692, 1,580 spots) were analysed. Spot "
       "abundances were taken from the cell2location deconvolution distributed with the dataset "
       "[{R:klesh2022}], collapsed from ten lineages to six (T cells, epithelium, malignant epithelium, "
       "stroma, vascular, other immune) and normalised within each spot. Proportions were drawn as pies on "
       "the matched H&E image with a shared legend. Group-level inference was not attempted, because one "
       "section per group cannot separate biology from section-to-section variation."),

 ("H2", "2.9. Virtual perturbation"),
 ("P", "Perturbation was simulated with scTenifoldKnk 1.4.3 [{R:osorio2022}], patched to add an overexpression "
       "mode. For each subset and each group separately, the target gene was added to the 10,000 most "
       "variable genes (vst); cells were filtered at 1,000 counts and 10% mitochondrial reads, and a network "
       "was reconstructed from ten principal-component-regression networks of 500 cells each (q = 0.90, "
       "three components), combined by CANDECOMP/PARAFAC decomposition (K = 3). The adjacency matrix was "
       "made strictly directed (lambda = 0) and transposed so that rows denote source genes, and was then "
       "perturbed in one of two ways. In knockout mode the whole outgoing row of the target was set to zero, "
       "so the gene can no longer act on any downstream gene. In overexpression mode the same row was "
       "multiplied by three, so the gene becomes a stronger source while its own inputs are untouched. "
       "Manifold alignment (d = 2) between the wild-type and the perturbed matrix, followed by dRegulation, "
       "gave one Z score and one chi-square P value per gene; genes were ranked by |Z| and adjusted with "
       "Benjamini\u2013Hochberg."),
 ("P", "Four units used knockout (PRMT2 in CD4 memory, CD8 effector-memory and CD8 cytotoxic cells, "
       "SERPINB6 in CD8 cytotoxic cells) and one used overexpression (CMTM8 in CD4 memory cells, fold 3). "
       "The fold was set to three because CMTM8 is detected in only 15% of CD4 memory cells and weaker "
       "scaling did not create a node. Because every network was built within a single group, the five units "
       "yielded ten networks; the comparison is therefore between "
       "group-specific networks and their dependence on the same node, not between a simulated phenotype and "
       "a wild type. Because dissociation, mitochondrial, ribosomal and immunoglobulin genes dominate such "
       "networks in tissue-derived data [{R:brink2017,oflanagan2019}], ranking was repeated after masking "
       "these four families, and both versions are reported. The procedure has no experimental counterpart "
       "here and is exploratory."),

 ("H2", "2.10. Trajectory analysis"),
 ("P", "A pseudotime trajectory was fitted to the CD8 compartment with DDRTree, rooted at the cell with the "
       "highest effector score. Because the root is marker-defined, the ordering partly reproduces the input "
       "annotation; the trajectory is therefore reported in Figure S1 only, as a descriptive ordering."),

 ("H2", "2.11. Software and reproducibility"),
 ("P", "Analyses used R 4.4.2 (Seurat 5.1.0, Harmony 1.2.0, inferCNV 1.14.2, coloc 5.2.1, TwoSampleMR "
       "0.6.9, scTenifoldKnk 1.4.3, scTenifoldNet 1.4.3) and Python 3.11 for stream parsing of the "
       "21-million-row FinnGen file. The patched scTenifoldKnk build differs from the released version by a "
       "single argument that switches the perturbation from edge deletion to edge scaling. Scripts for the "
       "companion squamous-cell analysis, which use the same build, are deposited at "
       "https://github.com/yyyyyyyyLLLL; the scripts written for the adenocarcinoma endpoint are being added "
       "to the same repository and are available from the corresponding author in the meantime, so that the "
       "difference between the earlier and the present colocalization values can be reproduced."),

 ("H1", "3. Results"),

 ("H2", "3.1. A single-cell and spatial map of the ADC T-cell compartment"),
 ("P", "The atlas contained 62,579 cells from ten donors, with 24,473 T cells (Figure 1B). T cells formed a "
       "larger share of ADC than of normal cells (42.0% versus 37.6%), and the compartment was reorganised: "
       "Tregs rose from 6.9% to 17.9% of T cells and CD8 exhausted cells from 0.2% to 8.4%, while CD8 "
       "effector and effector-memory fractions fell (Figure 1E, Figure 4A). The direction matches that "
       "reported for ADC elsewhere [{R:peng2024}], although absolute fractions differ between cohorts and "
       "annotation schemes."),

 ("P", "The spatial sections added a tissue-level view. In the ADC section, T cells accounted for 39.9% of "
       "spot composition, stroma 26.0%, epithelium 17.7%, malignant epithelium 5.5%, other immune cells "
       "4.0% and vascular cells 2.0%; the normal section gave 33.4%, 4.7%, 26.9%, 0%, 1.0% and 32.1% "
       "(Figure 1C,D). The ADC section was thus T-cell- and stroma-rich with little normal epithelium, "
       "whereas the normal section was dominated by epithelium and vessels; with one section per group "
       "these values describe two slides, not two populations."),

 ("FIG", "fig1"),

 ("H2", "3.2. The screen is calibrated but underpowered"),
 ("P", "The MR screen produced 12,309 gene\u2013cell estimates across 14 cell types. Of these, 714 (5.8%) "
       "reached nominal P < 0.05 against 615.5 expected, giving \u03bbGC = 1.084; the P-value distribution was "
       "close to uniform (median 0.493, 49.3% above 0.5) with mild inflation in the extreme tail (Figure "
       "2B). Nine estimates passed FDR correction (Table 1), five within the MHC: GTF2H4 in NK cells, "
       "POU5F1 in NK and memory B cells, C6orf25 in naive B cells and NRM in non-classic monocytes. The "
       "others were CTD-2196E14.4 in CD8 effector-memory T cells, FAM26F and TGM4 in CD4 naive/central-memory "
       "T cells, and GATM in CD8 naive/central-memory T cells. Effect sizes were modest except for TGM4 "
       "(OR 5.31), and MHC signals cannot be assigned to single genes because of linkage disequilibrium."),

 ("P", "At the level of cell types, nominal rates ranged from 4.8% (CD8 effector memory) to 7.9% (CD8 "
       "S100B), and only the CD8 S100B rate survived Bonferroni correction for 14 tests (40/504, binomial "
       "P = 0.0031, corrected P = 0.043) (Figure 2C). The distribution is what a calibrated, low-power screen "
       "should produce: a small excess of small P values, no dominant cell type, and a candidate list "
       "dominated by the MHC."),

 ("TAB", "tab1"),

 ("H2", "3.3. Three candidate genes are nominal only"),
 ("P", "Three genes were carried forward because they were nominal in T-cell subsets and had a plausible "
       "T-cell function: PRMT2, CMTM8 and SERPINB6. PRMT2 was associated with lower risk in CD8 "
       "naive/central-memory (OR 0.47, 95% CI 0.30\u20130.73, P = 6.8 \u00d7 10\u22124), CD8 S100B (OR 0.39, "
       "P = 7.6 \u00d7 10\u22124) and CD4 effector-memory cells (OR 0.50, P = 0.014). CMTM8 was associated with "
       "higher risk in CD4 effector-memory (OR 2.65, P = 0.0063), CD4 naive/central-memory (OR 1.66, "
       "P = 0.016) and CD8 naive/central-memory cells (OR 1.96, P = 0.020). SERPINB6 was associated with "
       "lower risk in NK (OR 0.45, P = 0.0031), CD4 effector-memory (OR 0.42, P = 0.029) and CD8 "
       "naive/central-memory cells (OR 0.56, P = 0.042), but with higher risk in CD8 S100B cells (OR 4.60, "
       "P = 0.022), which is inconsistent and is reported as such. None survived FDR correction; the "
       "smallest q was 0.27 for PRMT2 in CD8 naive/central-memory cells (Table 3, Figure 2A)."),

 ("P", "Instrument strength explains why. With a median R\u00b2 of 3.9% and 142 cases, 80% power corresponded "
       "to an OR of about 1.8, and only for the strongest tenth of instruments did the detectable effect "
       "fall to about 1.4. Most observed ORs lay between 0.4 and 2.0, inside the region where a signal "
       "could be seen only if unusually large; the three candidates are no exception. The screen is best "
       "read as a ranking of hypotheses, and nominal significance in several subsets is a reason to test a "
       "gene, not a reason to believe it."),

 ("FIG", "fig2"),

 ("H2", "3.4. Colocalization does not support a shared causal variant"),
 ("P", "Twenty-eight gene\u2013cell pairs were taken to colocalization. In every pair the eQTL signal was "
       "strong (regional minimum P between 9.9 \u00d7 10\u221227 and 1.1 \u00d7 10\u221266) and the ADC signal weak "
       "(regional minimum P between 0.010 and 0.059, maximum |z| = 2.6). The posterior probability of a "
       "shared causal variant ranged from 0.001 to 0.165, whereas the posterior for a signal present only "
       "in the eQTL dataset ranged from 0.79 to 0.92 in 27 of 28 pairs (Figure 3D, Table S4). No pair "
       "approached the 0.8 threshold. The candidates behaved like the rest: PP.H4 was 0.165 for PRMT2 in "
       "CD4 effector-memory, 0.146 for SERPINB6 in CD8 naive/central-memory and 0.137 for CMTM8 in CD4 "
       "effector-memory cells (Figure 3A\u2013C)."),

 ("P", "The regional plots show the pattern. In each panel the eQTL track rises one to two orders of "
       "magnitude above surrounding variants, whereas the ADC track stays near the null across the same "
       "interval, its strongest variant reaching only about 2.5 units of \u2212log10 P. The correct "
       "interpretation is not that the signals are independent but that only one is present: within these "
       "regions the ADC GWAS carries essentially no information, and no colocalization model can extract a "
       "shared variant from an absent signal. This is the most important result of the study and the "
       "opposite of what the earlier, uncorrected analysis suggested."),

 ("FIG", "fig3"),

 ("H2", "3.5. Tissue expression differences are small and not significant"),
 ("P", "Donor-level pseudobulk comparison gave no significant difference for any gene in any subset (all "
       "P \u2265 0.067, all FDR \u2265 0.90) (Figure 4C, Table S5). The largest reductions were CMTM8 in Tregs "
       "(\u0394 = \u22120.083, P = 0.067) and SERPINB6 in CD8 effector cells (\u0394 = \u22120.071, P = 0.067); "
       "PRMT2 changed least (\u0394 between \u22120.095 and +0.026). Direction was partly concordant with MR and "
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
       "and immunoglobulin genes. The fraction was 9/10 for the PRMT2 network in ADC CD4 memory cells and "
       "9/10 for the CMTM8 network, 6/10 for the SERPINB6 and the second PRMT2 networks, and 2/10 for the "
       "PRMT2 network in CD8 effector-memory cells (Figure 5A). The single overexpressed node behaved like "
       "the deleted ones, so this metric does not separate the two perturbation modes. This pattern is "
       "expected in dissociated tissue [{R:brink2017,oflanagan2019}]; an unmasked virtual knockout therefore "
       "reports mostly the stress programme of the preparation."),

 ("P", "After masking, four of five networks retained only housekeeping genes: the PRMT2 network in CD4 "
       "memory cells and the CMTM8 network each kept a single translation factor (EEF1A1); the SERPINB6 "
       "network and the PRMT2 network in cytotoxic cells kept GABARAP together with ATP6V0C, PTPRCAP, "
       "JUND, IFITM1 or ABHD17A. None of these is a plausible T-cell effector. The exception was the PRMT2 "
       "network in CD8 effector-memory cells, which retained GPR183 (Z = 4.08) and EOMES (Z = 3.95) plus "
       "CFL1, ACTB and TNFRSF13B, genes linked to T-cell trafficking, effector differentiation and "
       "costimulation (Figure 5B). We report this as the only interpretable prediction and treat the rest "
       "as negative results."),

 ("FIG", "fig5"),

 ("H1", "4. Discussion"),

 ("P", "This study asked whether a cell-type-resolved genetic screen could nominate T-cell genes for ADC, "
       "and then tried to break its own nominations. It could not. The screen was calibrated: small P "
       "values slightly exceeded chance, lambda was close to one, and nine estimates survived FDR "
       "correction. But no nominated locus shared a causal variant with the disease signal, and no "
       "nominated gene differed significantly in ADC tissue. The value of the work therefore lies in what "
       "it establishes about the design space: a screen of this size, with this endpoint, cannot convert a "
       "nominal eQTL association into a credible target, and the three layers must be reported together if "
       "the failure is to be visible."),

 ("P", "Comparison with previous work is instructive rather than contradictory. A recent study using the "
       "same eQTL resource and a broader cervical cancer endpoint reported 26 FDR-significant genes and 10 "
       "colocalized loci [{R:li2024}], whereas we report nine and none. Three differences explain most of "
       "the gap: the endpoint, since pooling SCC with ADC multiplies the case count and most colocalized "
       "loci there were driven by the squamous component; the analysis unit, since a gene-level test across "
       "14 cell types borrows strength while our per-subset estimates carry the full testing penalty; and "
       "the colocalization settings, since an explicit case fraction and rsID matching change the "
       "posterior. None of this makes the earlier results wrong; it makes clear that a histology-specific "
       "question needs a histology-specific sample size."),

 ("P", "Why colocalization failed deserves a plain statement, because the answer is not that the genes are "
       "wrong. The eQTL signals here are among the strongest in the catalogue, with regional minima between "
       "10\u221227 and 10\u221266, while the ADC signals in the same intervals are indistinguishable from noise. "
       "Colocalization asks whether one variant drives both traits; when one trait has no signal the answer "
       "must be no, for a statistical rather than a biological reason. This also explains why PP.H4 values "
       "cluster between 0.12 and 0.17 instead of scattering: they reflect the same near-null likelihood. A "
       "larger ADC GWAS would change the picture more than a different method would, and fine-mapping "
       "[{R:wallace2021}] would help only once the disease signal exists."),

 ("P", "The three genes remain plausible but unproven. PRMT2 encodes a type I arginine methyltransferase "
       "that modifies histone and non-histone substrates and modulates nuclear receptor and NF-\u03baB "
       "signalling; lower predicted expression was associated with higher risk in CD8 subsets, which would "
       "fit a model in which reduced methylation weakens the effector programme. CMTM8 belongs to the "
       "MARVEL domain family, influences membrane trafficking and epidermal growth factor receptor turnover, "
       "and behaved in the opposite direction. SERPINB6 is a serpin-family protease inhibitor that protects "
       "cells from granzyme- and cathepsin-mediated proteolysis, a function directly relevant to cytotoxic "
       "lymphocytes; its estimates were concordant in NK and CD4 subsets but discordant in CD8 S100B cells, "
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
       "immunoglobulin genes, and after masking almost nothing remained. We report the masked "
       "result rather than the unmasked one, even though the unmasked result looks more like a result, "
       "because the unmasked ranking measures the preparation. The single interpretable prediction, GPR183 "
       "and EOMES downstream of PRMT2 in CD8 effector-memory cells, is a hypothesis about trafficking and "
       "effector differentiation that needs functional testing."),

 ("P", "The limitations are substantial. The outcome has 142 cases, which limits power more than any "
       "analytical choice; the exposure is blood eQTL, not cervical eQTL, so instrumented expression need "
       "not match expression in the cervix; the tissue comparison rests on ten donors from three datasets "
       "collected with different protocols, and four versus six donors cannot support a variance-sensitive "
       "test; ambient RNA was not removed and dissociation signatures dominated the networks; the spatial "
       "panel has one section per group; annotation differs between source datasets and our scheme, and the "
       "mapping in Table S6 is approximate; and no protein-level or functional validation was performed. "
       "The MR estimates also rest on the standard assumptions, and the Steiger test, weak in low-power "
       "settings, is reported rather than used as a filter."),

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
       "FDR-significant gene\u2013cell pairs, five in the MHC, and three candidate genes that were nominal "
       "only. Colocalization showed that none of 28 tested pairs shares a causal variant with the disease "
       "signal, and donor-level expression showed no significant difference for any candidate. The screen "
       "is therefore a calibrated instrument that produced a shortlist of hypotheses, not a set of targets."),
 ("P", "Three practical consequences follow: genetic screens in rare histological subtypes should be sized "
       "on that subtype's case count; colocalization should be reported with explicit sample-size and "
       "allele-matching parameters, because defaults can inflate the posterior; and network perturbation in "
       "dissociated tissue should be reported after masking technical gene families. Applying these rules "
       "to ADC would require a larger histology-resolved cohort and tissue-level protein data, neither of "
       "which exists today."),
]
