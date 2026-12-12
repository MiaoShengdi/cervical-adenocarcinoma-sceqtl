# -*- coding: utf-8 -*-
"""IJMS v3（按模拟审稿意见逐条修改后的重建稿）共用数据。"""

TITLE_EN = ("Genetically Predicted T-Cell Gene Expression and Cervical Adenocarcinoma: "
            "A Hypothesis-Generating Multi-Omics Screen")
TITLE_ZH = "遗传预测的T细胞基因表达与宫颈腺癌：一项假设生成性的多组学筛选研究"

AUTHORS_EN = "Chenhong Ou 1,\u2020, Shengdi Miao 1,\u2020, Jinxin Wu 1, Jie Guo 1 and Yong Zhang 1,*"
AUTHORS_ZH = "欧晨宏 1,\u2020，苗圣笛 1,\u2020，武金锌 1，郭洁 1，张勇 1,*"

AFFIL_EN = ("1 Department of Medicine, Hunan Normal University, Changsha 410013, China; "
            "thaddeus@hunnu.edu.cn (Y.Z.)")
AFFIL_ZH = "1 湖南师范大学医学部，中国长沙 410013；thaddeus@hunnu.edu.cn（张勇）"

EQUAL_EN = "\u2020 These authors contributed equally to this work and share first authorship."
EQUAL_ZH = "\u2020 同等贡献，共同第一作者。"

ABSTRACT_EN = (
    "Cervical adenocarcinoma (ADC) is the cervical cancer subtype with rising relative incidence and "
    "poorer stage-for-stage survival, yet its T-cell biology remains poorly defined. We asked whether "
    "cell-type-specific, genetically predicted expression of T-cell genes is associated with ADC and "
    "whether nominated genes can be detected in ADC tissue. Instruments came from the OneK1K single-cell "
    "eQTL resource (14 immune cell types), and the outcome was FinnGen R12 ADC (142 cases, 222,078 "
    "controls). Among 12,309 gene\u2013cell estimates, 714 (5.8%) were nominally significant "
    "(\u03bbGC = 1.033) and nine passed FDR. PRMT2, CMTM8 and SERPINB6 were nominal "
    "only (q \u2265 0.27). Colocalization of 44 pairs gave PP.H4 \u2264 0.19 and PP.H1 = 0.13\u20130.75, "
    "indicating no shared causal variant. In 62,579 cervical cells from four normal and six "
    "ADC donors, regulatory T cells and exhausted CD8 T cells made up higher proportions of the T-cell compartment in ADC, yet donor-level "
    "expression did not differ in the main analysis (all P \u2265 0.067). Virtual perturbation was dominated by technical "
    "genes, leaving one interpretable network. We provide a calibrated resource and testable hypotheses, "
    "not a causal claim; larger ADC cohorts and protein data are needed."
)

ABSTRACT_ZH = (
    "宫颈腺癌（ADC）是相对发病率上升、同期别生存更差的宫颈癌组织学亚型，其T细胞生物学仍不清楚。"
    "本文检验两个问题：特定免疫细胞类型中遗传预测的T细胞基因表达是否与ADC相关；被筛出的基因能否在ADC组织中检出。"
    "工具变量来自OneK1K单细胞eQTL资源（14种免疫细胞类型），结局为FinnGen R12的ADC（142例病例、222,078例对照）。"
    "在12,309个基因\u2013细胞估计中，714个（5.8%）达到名义显著（\u03bbGC = 1.033），9个通过FDR。"
    "PRMT2、CMTM8与SERPINB6仅为名义显著（q \u2265 0.27）。44个基因\u2013细胞对的共定位分析给出PP.H4 \u2264 0.19、"
    "PP.H1 = 0.13\u20130.75，说明表达信号与疾病信号并不共享同一因果变异。"
    "在来自4例正常与6例ADC供者的62,579个宫颈细胞中，ADC的调节性T细胞与耗竭型CD8 T细胞占T细胞区室的比例更高，"
    "但主分析中三个基因的供者层面表达差异均不显著（P \u2265 0.067）。虚拟扰动结果以解离相关基因与核糖体基因占主导，"
    "仅剩一个可解释的网络。本文提供一套经过校准、可完整复现的资源和一份可检验的假设清单，而非因果结论；"
    "在临床使用之前仍需更大规模ADC队列与蛋白水平验证。"
)

KEYWORDS_EN = ("cervical adenocarcinoma; Mendelian randomization; colocalization; single-cell "
               "transcriptomics; spatial transcriptomics; tumour-infiltrating T cells; "
               "hypothesis-generating study")
KEYWORDS_ZH = ("宫颈腺癌；孟德尔随机化；共定位；单细胞转录组；空间转录组；肿瘤浸润T细胞；假设生成性研究")

# ---------------------------------------------------------------- references
# 只收录可核实的条目；正文用 {R:key} 占位，由 make_v3.py 按出现顺序编号。
REFS = {
 "bray2024": "Bray, F.; Laversanne, M.; Sung, H.; Ferlay, J.; Siegel, R.L.; Soerjomataram, I.; Jemal, A. Global cancer statistics 2022: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. CA Cancer J. Clin. 2024, 74, 229\u2013263.",
 "sung2021": "Sung, H.; Ferlay, J.; Siegel, R.L.; Laversanne, M.; Soerjomataram, I.; Jemal, A.; Bray, F. Global cancer statistics 2020: GLOBOCAN estimates of incidence and mortality worldwide for 36 cancers in 185 countries. CA Cancer J. Clin. 2021, 71, 209\u2013249.",
 "guo2023": "Guo, C.; Qu, X.; Tang, X.; Song, Y.; Wang, J.; Hua, K.; Qiu, J. Spatiotemporally deciphering the mysterious mechanism of persistent HPV-induced malignant transition and immune remodelling from HPV-infected normal cervix, precancer to cervical cancer: Integrating single-cell RNA-sequencing and spatial transcriptome. Clin. Transl. Med. 2023, 13, e1219.",
 "peng2024": "Peng, Y.; Yang, J.; Ao, J.; Li, Y.; Shen, J.; He, X.; Tang, D.; Chu, C.; Liu, C.; Weng, L. Single-cell profiling reveals the intratumor heterogeneity and immunosuppressive microenvironment in cervical adenocarcinoma. eLife 2025, 13, RP97335.",
 "wei2025": "Wu, Y.; Wei, B.; Wei, Z.; Wang, H.; Liu, Y.; Xu, D.; Li, X.; Guo, L.; Lu, H.; Shang, H. Single-cell and spatial transcriptomic profiling reveals distinct tumor microenvironment dynamics in cervical adenocarcinoma and squamous cell carcinoma. Commun. Biol. 2025, 9, 46.",
 "yazar2022": "Yazar, S. et al. Single-cell eQTL mapping identifies cell type-specific genetic control of autoimmune disease. Science 2022, 376, eabf3041.",
 "kurki2023": "Kurki, M.I. et al. FinnGen provides genetic insights from a well-phenotyped isolated population. Nature 2023, 613, 508\u2013518.",
 "kg2015": "The 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature 2015, 526, 68\u201374.",
 "giamba2014": "Giambartolomei, C. et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 2014, 10, e1004383.",
 "wallace2021": "Wallace, C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLoS Genet. 2021, 17, e1009440.",
 "bowden2015": "Bowden, J.; Davey Smith, G.; Burgess, S. Mendelian randomization with invalid instruments: Effect estimation and bias detection through Egger regression. Int. J. Epidemiol. 2015, 44, 512\u2013525.",
 "bowden2016": "Bowden, J.; Davey Smith, G.; Haycock, P.C.; Burgess, S. Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. Genet. Epidemiol. 2016, 40, 304\u2013314.",
 "hemani2017": "Hemani, G.; Tilling, K.; Davey Smith, G. Orienting the causal relationship between imprecisely measured traits using GWAS summary data. PLoS Genet. 2017, 13, e1007081.",
 "hemani2018": "Hemani, G. et al. The MR-Base platform supports systematic causal inference across the human phenome. eLife 2018, 7, e34408.",
 "benjamini1995": "Benjamini, Y.; Hochberg, Y. Controlling the false discovery rate: A practical and powerful approach to multiple testing. J. R. Stat. Soc. Ser. B 1995, 57, 289\u2013300.",
 "korsunsky2019": "Korsunsky, I. et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat. Methods 2019, 16, 1289\u20131296.",
 "hao2024": "Hao, Y. et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat. Biotechnol. 2024, 42, 293\u2013304.",
 "patel2014": "Patel, A.P. et al. Single-cell RNA-seq highlights intratumoral heterogeneity in primary glioblastoma. Science 2014, 344, 1396\u20131401.",
 "hafemeister2019": "Hafemeister, C.; Satija, R. Normalization and variance stabilization of single-cell RNA-seq data using regularized negative binomial regression. Genome Biol. 2019, 20, 296.",
 "brink2017": "van den Brink, S.C. et al. Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations. Nat. Methods 2017, 14, 935\u2013936.",
 "oflanagan2019": "O'Flanagan, C.H. et al. Dissociation of solid tumor tissues with cold active protease for single-cell RNA-seq minimizes conserved collagenase-associated stress responses. Genome Biol. 2019, 20, 210.",
 "li2024": "Li, N.; Yi, H.; Sun, W.; Sundquist, J.; Sundquist, K.; Zhang, X.; Zheng, D.; Ji, J. Revealing genes associated with cervical cancer in distinct immune cells: A comprehensive Mendelian randomization analysis. Int. J. Cancer 2024, 155, 149\u2013158.",
 "klesh2022": "Kleshchevnikov, V. et al. Cell2location maps fine-grained cell types in spatial transcriptomics. Nat. Biotechnol. 2022, 40, 661\u2013671.",
 "osorio2022": "Osorio, D. et al. scTenifoldKnk: An efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns 2022, 3, 100434.",
 "strobe2021": "Skrivankova, V.W. et al. Strengthening the reporting of observational studies in epidemiology using Mendelian randomization: The STROBE-MR statement. JAMA 2021, 326, 1614\u20131621.",
 "li2025epi": "Li, S.; Liu, C.; Weng, L. Exploring cervical adenocarcinoma: Epidemiological insights, diagnostic and therapeutic challenges, and pathogenetic mechanisms. Cancer Med. 2025, 14, e70620.",
 "guan2012": "Guan, P.; Howell-Jones, R.; Li, N.; Bruni, L.; de Sanjos\u00e9, S.; Franceschi, S.; Clifford, G.M. Human papillomavirus types in 115,789 HPV-positive women: A meta-analysis from cervical infection to cancer. Int. J. Cancer 2012, 131, 2349\u20132359.",
 "chung2019": "Chung, H.C.; Ros, W.; Delord, J.P.; Perets, R.; Italiano, A.; Shapira-Frommer, R.; Manzuk, L.; Piha-Paul, S.A.; Xu, L.; Zeigenfuss, S.; et al. Efficacy and safety of pembrolizumab in previously treated advanced cervical cancer: Results from the phase II KEYNOTE-158 study. J. Clin. Oncol. 2019, 37, 1470\u20131478.",
 "qiu2023": "Qiu, J.; Qu, X.; Wang, Y.; Guo, C.; Lv, B.; Jiang, Q.; Su, W.; Wang, L.; Hua, K. Single-cell landscape highlights heterogenous microenvironment, novel immune reaction patterns, potential biomarkers and unique therapeutic strategies of cervical squamous carcinoma, human papillomavirus-associated (HPVA) and non-HPVA adenocarcinoma. Adv. Sci. 2023, 10, e2204951.",
 "scott1999": "Scott, F.L.; Hirst, C.E.; Sun, J.; Bird, C.H.; Bottomley, S.P.; Bird, P.I. The intracellular serpin proteinase inhibitor 6 is expressed in monocytes and granulocytes and is a potent inhibitor of the azurophilic granule protease, cathepsin G. Blood 1999, 93, 2089\u20132097.",
 "bird1998": "Bird, C.H.; Sutton, V.R.; Sun, J.; Hirst, C.E.; Novak, A.; Kumar, S.; Trapani, J.A.; Bird, P.I. Selective regulation of apoptosis: The cytotoxic lymphocyte serpin proteinase inhibitor 9 protects against granzyme B-mediated apoptosis without perturbing the Fas cell death pathway. Mol. Cell. Biol. 1998, 18, 6387\u20136398.",
}

# ---------------------------------------------------------------- figure paths + captions
FIG_DIR = r"E:\宫颈腺癌sceqtl\图片_MDPI重绘\03_figures\article_v2"

FIGS_EN = {
 "fig1": (FIG_DIR + r"\Fig1.png",
   "Figure 1. The cervical single-cell and spatial atlas. (A) UMAP of 62,579 cells from four normal and "
   "six adenocarcinoma (ADC) donors, split by group and coloured by lineage. (B,C) H&E sections of one "
   "HPV-positive normal cervix (GSM6360689) and one ADC (GSM6360692), with each Visium spot drawn as a pie "
   "of six collapsed lineages. (D) T-cell compartment with seven subsets; the shared lineage legend is at "
   "the bottom."),

 "fig2": (FIG_DIR + r"\Fig2.png",
   "Figure 2. The Mendelian randomization screen is calibrated but underpowered. (A) Forest plot of the nine false-discovery-rate (FDR) significant estimates and the three candidate genes across the T-cell and NK subsets (26 estimates), grouped by cell type; filled marks denote P < 0.05 and grey marks non-significance. (B) Quantile\u2013quantile plot of the 12,309 observed P values "
   "against the uniform expectation, with \u03bbGC = 1.033. (C) Nominal significance rate by cell type, with "
   "the expected 5% line; only CD8 S100B T cells survived Bonferroni correction (p = 0.043)."),
 "fig3": (FIG_DIR + r"\Fig3.png",
   "Figure 3. Candidate and FDR-nominated gene-cell pairs do not colocalize with the ADC signal. (A\u2013C) Regional plots for "
   "PRMT2 (CD4 effector memory), SERPINB6 (CD8 naive/central memory) and CMTM8 (CD4 effector memory): "
   "FinnGen R12 ADC association (top), OneK1K eQTL (middle) and gene models (bottom), on GRCh37 "
   "coordinates. (D) Posterior probability of a shared causal variant (PP.H4) for 30 selected gene\u2013cell pairs, comprising all nine FDR-significant pairs, all candidate pairs and the SERPINB9 paralogue controls with eQTL data; the dashed line marks the 0.8 threshold. The full set of 44 pairs is given in Table S4. APC, adenocarcinoma."),
 "fig4": (FIG_DIR + r"\Fig4.png",
   "Figure 4. Tissue-level checks in ten donors. (A) Donor-level composition of the T-cell compartment in "
   "four normal and six ADC samples; each point is one donor. (B) Expression of the three candidate genes and two colocalization comparators, CFL2 and COL18A1 (five genes), across seven T-cell subsets (dot size, fraction of cells expressing; colour, scaled mean). "
   "(C) Donor-level pseudobulk difference (\u0394, ADC minus normal) for eight genes, comprising the three candidates and five colocalization comparators (CFL2, COL18A1, SLC44A4, ATP6V1G2, HLA-G); in the main analysis only ATP6V1G2 reached P < 0.05 and none survived false-discovery-rate correction."),
 "fig5": (FIG_DIR + r"\Fig5.png",
   "Figure 5. Virtual perturbation is dominated by technical signal. (A) Composition of the ten strongest "
   "predicted targets of each network before masking, drawn horizontally with the number of technical genes "
   "at the right of each bar; four units are knockouts and one (CMTM8) is an overexpression. (B) Strongest "
   "predicted targets that remain after masking these families; orange, the two targets with annotated T-cell function "
   "(GPR183 and EOMES) in the PRMT2 network of CD8 terminal-effector (CD8_ET) cells; grey, remaining genes without T-cell "
   "annotation; U1–U5 label the five perturbation units defined in "
   "Section 2.9."),
}

FIGS_ZH = {
 "fig1": (FIG_DIR + r"\Fig1.png",
   "图1. 宫颈单细胞与空间图谱。(A) 62,579个细胞的UMAP，供者包括4例正常与6例腺癌（ADC），按组别分面、按谱系着色。"
   "(B,C) 一例HPV阳性正常宫颈（GSM6360689）与一例ADC（GSM6360692）的H&E切片，每个Visium位点绘为六谱系饼图。"
   "(D) T细胞区室及七个亚群；共享谱系图例见图底部。"),
 "fig2": (FIG_DIR + r"\Fig2.png",
   "图2. 孟德尔随机化筛选经过校准但功效不足。(A) 按优势比排序的前21个基因\u2013细胞估计的森林图；实心标记为名义显著（P < 0.05），灰色为不显著。"
   "(B) 12,309个观测P值与均匀期望的Q\u2013Q图，\u03bbGC = 1.033。(C) 各细胞类型的名义显著率，虚线为期望的5%；"
   "仅CD8 S100B T细胞通过Bonferroni校正（p = 0.043）。"),
 "fig3": (FIG_DIR + r"\Fig3.png",
   "图3. 候选与FDR筛出的基因–细胞对与ADC信号不共定位。(A\u2013C) PRMT2（CD4效应记忆）、SERPINB6（CD8初始/中央记忆）与CMTM8（CD4效应记忆）的区域图："
   "上为FinnGen R12 ADC关联，中为OneK1K eQTL，下为基因模型，坐标均为GRCh37。(D) 选取的30个基因\u2013细胞对的共享因果变异后验概率（PP.H4），包括全部9个FDR显著对、全部候选对及SERPINB9旁系同源对照；完整44对见表S4。"
   "虚线为0.8阈值。"),
 "fig4": (FIG_DIR + r"\Fig4.png",
   "图4. 十例供者的组织层面核查。(A) 4例正常与6例ADC样本的供者层面T细胞区室组成，每点为一位供者。"
   "(B) 三个候选基因与两个共定位比较基因CFL2、COL18A1（共5个）在七个T细胞亚群的表达（点大小为表达细胞比例，颜色为标准化均值）。"
   "(C) 8个基因（三个候选与五个共定位比较基因CFL2、COL18A1、SLC44A4、ATP6V1G2、HLA-G）在各亚群的供者层面伪聚合差异（\u0394，ADC减正常）；主分析中仅ATP6V1G2达到P < 0.05，所有比较均未通过FDR校正。"),
 "fig5": (FIG_DIR + r"\Fig5.png",
   "图5. 虚拟扰动由技术信号主导。(A) 各网络前十个预测靶标在屏蔽前的组成，横向绘制，条形右侧标注技术基因数；"
   "5个单元中4个为敲除，1个（CMTM8）为过表达。(B) 屏蔽上述基因家族后仍保留的强预测靶标；"
   "橙色为CD8终末效应（CD8_ET）细胞中PRMT2网络内两个具T细胞功能注释的靶标（GPR183与EOMES）；灰色为其余无T细胞注释的基因；U1–U5为2.9节定义的五个扰动单元。"),
}

# ---------------------------------------------------------------- tables
TAB1_CAP = ("Table 1. Gene\u2013cell pairs passing false-discovery-rate correction (q < 0.05) in the "
            "Mendelian randomization screen (12,309 estimates tested). "
            "OR, odds ratio per genetically predicted standard deviation of expression; CI, confidence "
            "interval; F, mean first-stage F statistic.")
TAB1 = [
 ["Gene", "Cell type", "nSNP", "OR (95% CI)", "P", "q", "F"],
 ["GTF2H4", "Natural killer", "15", "0.26 (0.17\u20130.42)", "2.8 \u00d7 10\u22128", "3.4 \u00d7 10\u22124", "44.1"],
 ["CTD-2196E14.4", "CD8 effector (CD8_ET)", "4", "0.40 (0.27\u20130.58)", "2.6 \u00d7 10\u22126", "0.016", "117.7"],
 ["C6orf25", "Naive/immature B", "14", "0.50 (0.37\u20130.68)", "6.4 \u00d7 10\u22126", "0.019", "52.2"],
 ["FAM26F", "CD4 naive/central memory", "12", "2.12 (1.52\u20132.94)", "7.6 \u00d7 10\u22126", "0.019", "122.4"],
 ["POU5F1", "Natural killer", "16", "2.20 (1.56\u20133.10)", "7.6 \u00d7 10\u22126", "0.019", "72.8"],
 ["NRM", "Non-classic monocyte", "10", "2.38 (1.60\u20133.54)", "1.8 \u00d7 10\u22125", "0.030", "42.1"],
 ["POU5F1", "Memory B", "32", "1.53 (1.26\u20131.85)", "1.8 \u00d7 10\u22125", "0.030", "65.3"],
 ["TGM4", "CD4 naive/central memory", "3", "5.31 (2.47\u201311.42)", "1.9 \u00d7 10\u22125", "0.030", "64.1"],
 ["GATM", "CD8 naive/central memory", "3", "3.01 (1.79\u20135.05)", "3.2 \u00d7 10\u22125", "0.043", "73.1"],
]
TAB1_CAP_ZH = ("表1. 孟德尔随机化筛选中通过FDR校正（q < 0.05）的基因\u2013细胞对（共检验12,309个估计）。"
               "OR为遗传预测表达每升高一个标准差对应的优势比；CI为置信区间；F为首阶段F统计量均值。")
TAB1_ZH = TAB1

TAB2_CAP = ("Table 2. Samples analysed. GSE208653 contributed nine samples, of which five were used "
            "here; GSE197461 contributed five adenocarcinoma samples, three HPV-positive and two "
            "HPV-negative. Cell numbers refer to the T-cell compartment used for the pseudobulk "
            "comparison; the full atlas comprised 62,579 cells.")
TAB2 = [
 ["Sample", "Dataset", "Histology", "HPV", "T cells (n)", "Role"],
 ["GSM6360680", "GSE208653", "Normal cervix", "Negative", "3,104", "Control"],
 ["GSM6360681", "GSE208653", "Normal cervix", "Negative", "2,136", "Control"],
 ["GSM6360682", "GSE208653", "Normal cervix", "Positive", "6,062", "Control"],
 ["GSM6360683", "GSE208653", "Normal cervix", "Positive", "3,961", "Control"],
 ["GSM6360688", "GSE208653", "Adenocarcinoma", "Positive", "3,905", "ADC"],
 ["GSM5917940", "GSE197461", "Adenocarcinoma", "Positive", "1,669", "ADC"],
 ["GSM5917941", "GSE197461", "Adenocarcinoma", "Positive", "182", "ADC"],
 ["GSM5917942", "GSE197461", "Adenocarcinoma", "Positive", "295", "ADC"],
 ["GSM5917943", "GSE197461", "Adenocarcinoma", "Negative", "1,305", "ADC"],
 ["GSM5917944", "GSE197461", "Adenocarcinoma", "Negative", "1,854", "ADC"],
 ["GSM6360689", "GSE208654", "Normal cervix", "Positive", "\u2014", "Spatial"],
 ["GSM6360692", "GSE208654", "Adenocarcinoma", "Positive", "\u2014", "Spatial"],
]
TAB2_CAP_ZH = ("表2. 纳入分析的样本。GSE208653共9例，本文选用其中5例；GSE197461的5例腺癌中3例HPV阳性、2例HPV阴性。细胞数为用于伪聚合比较的T细胞区室；全图谱共62,579个细胞。")
TAB2_ZH = TAB2

TAB3_CAP = ("Table 3. The three candidate genes across the three evidence layers. MR, Mendelian "
            "randomization (OR per standard deviation of predicted expression, nominal P and q); "
            "pseudobulk, donor-level Wilcoxon comparison (\u0394 = ADC minus normal, in log-normalised "
            "units); coloc, PP.H4 from 44 gene\u2013cell pairs. No layer reached its own significance "
            "criterion.")
TAB3 = [
 ["Gene", "Layer", "Cell type / subset", "Estimate", "P", "q / FDR / PP.H4"],
 ["PRMT2", "MR", "CD8 naive/central memory", "OR 0.47 (0.30\u20130.73)", "6.8 \u00d7 10\u22124", "q 0.27"],
 ["PRMT2", "MR", "CD8 S100B", "OR 0.39 (0.23\u20130.68)", "7.6 \u00d7 10\u22124", "q 0.28"],
 ["PRMT2", "MR", "CD4 effector memory", "OR 0.50 (0.29\u20130.87)", "0.014", "q 0.69"],
 ["PRMT2", "Pseudobulk", "CD8 effector memory", "\u0394 \u22120.10", "0.35", "FDR 0.94"],
 ["PRMT2", "Coloc", "CD8 naive/central memory", "\u2014", "\u2014", "PP.H4 0.07"],
 ["PRMT2", "Coloc", "CD4 effector memory", "\u2014", "\u2014", "PP.H4 0.15"],
 ["CMTM8", "MR", "CD4 effector memory", "OR 2.65 (1.32\u20135.34)", "0.0063", "q 0.69"],
 ["CMTM8", "MR", "CD4 naive/central memory", "OR 1.66 (1.10\u20132.52)", "0.016", "q 0.70"],
 ["CMTM8", "MR", "CD8 naive/central memory", "OR 1.96 (1.11\u20133.44)", "0.020", "q 0.74"],
 ["CMTM8", "Pseudobulk", "Regulatory T cells", "\u0394 \u22120.08", "0.067", "FDR 0.90"],
 ["CMTM8", "Coloc", "CD4 effector memory", "\u2014", "\u2014", "PP.H4 0.12"],
 ["SERPINB6", "MR", "Natural killer", "OR 0.45 (0.27\u20130.76)", "0.0031", "q 0.62"],
 ["SERPINB6", "MR", "CD4 effector memory", "OR 0.42 (0.19\u20130.91)", "0.029", "q 0.80"],
 ["SERPINB6", "MR", "CD8 S100B", "OR 4.60 (1.25\u201316.94)", "0.022", "q 0.76"],
 ["SERPINB6", "Pseudobulk", "CD8 effector T cells", "\u0394 \u22120.07", "0.067", "FDR 0.90"],
 ["SERPINB6", "Coloc", "CD8 naive/central memory", "\u2014", "\u2014", "PP.H4 0.12"],
]
TAB3_CAP_ZH = ("表3. 三个候选基因在三个证据层面的结果。MR为孟德尔随机化（OR为遗传预测表达每标准差，附名义P与q）；"
               "pseudobulk为供者层面Wilcoxon比较（\u0394 = ADC减正常，对数标准化单位）；coloc为44个基因\u2013细胞对的PP.H4。"
               "没有任何一个层面达到其自身的显著标准。")
TAB3_ZH = TAB3

# ---------------------------------------------------------------- back matter
BACK_EN = [
 ("Supplementary Materials",
  "Table S1: STROBE-MR checklist. Table S2: all 12,309 gene\u2013cell MR estimates with the instrument "
  "set (single or multiple), F statistic, Steiger direction and allele-alignment category. Table S3: "
  "sensitivity analyses for the 1,053 pairs submitted to MR-Egger (716 estimable after alignment; Cochran's Q, I\u00b2). Table S4: colocalization "
  "parameters and PP.H0\u2013H4 for all 44 pairs. Table S5: donor-level expression statistics, with a doublet-excluded sensitivity. Table S6: "
  "nomenclature mapping between OneK1K cell types and the subsets used here. Table S7: per-sample "
  "sequencing and quality-control metrics, including predicted and excluded doublets. Table S8: the 12,438 "
  "gene-cell estimates for the squamous endpoint (C3_CERVIX_SQUAM_EXALLC). Table S9: donor-by-subset T-cell counts and the >=10-cell threshold flag. Code and intermediate files: "
  "https://github.com/MiaoShengdi/cervical-adenocarcinoma-sceqtl, which contains every script for the "
  "adenocarcinoma endpoint and a note documenting the two lines that differ from the released "
  "perturbation build."),
 ("Author Contributions",
  "Conceptualization, Y.Z.; methodology, S.M. and C.O.; formal analysis, S.M.; data curation, C.O. and "
  "J.W.; writing\u2014original draft, C.O. and S.M.; writing\u2014review and editing, J.G. and Y.Z.; "
  "visualization, S.M.; supervision, Y.Z.; funding acquisition, Y.Z. Chenhong Ou and Shengdi Miao "
  "contributed equally and share first authorship. All authors have read and agreed to the published "
  "version of the manuscript."),
 ("Funding",
  "This research was funded by the Hunan Provincial College Students' Innovation Training Program "
  "(grant numbers S202610542471 and S202510542421), the Hunan Provincial Natural Science Foundation of "
  "China (grant number 2026JJ81871) and the Natural Science Foundation of Changsha (grant number "
  "kq2502172)."),
 ("Institutional Review Board Statement",
  "Not applicable. This study used only publicly available, de-identified data; ethical approval and "
  "informed consent were obtained by the investigators of the original studies (GSE208653, GSE208654, "
  "GSE197461, OneK1K and FinnGen)."),
 ("Informed Consent Statement",
  "Not applicable; no new human participants were recruited."),
 ("Data Availability Statement",
  "All primary data are public: FinnGen release 12 (https://www.finngen.fi/), OneK1K summary statistics "
  "(https://onek1k.org/), and GEO accessions GSE208653, GSE208654 and GSE197461. Derived tables are "
  "provided in the Supplementary Materials. Analysis code is deposited at "
  "https://github.com/MiaoShengdi/cervical-adenocarcinoma-sceqtl and covers every analysis reported "
  "here, from the MR screen to the final figures."),
 ("Conflicts of Interest",
  "The authors declare no conflicts of interest."),
 ("Use of Generative Artificial Intelligence",
  "The authors used Doubao 2.1 (ByteDance) for language editing and Kimi K3.1 Pro (Moonshot AI) for "
  "drafting and debugging analysis scripts. All numerical results, interpretations and the final text "
  "were verified and are the responsibility of the authors."),
]
BACK_ZH = [
 ("补充材料",
  "表S1：STROBE-MR清单。表S2：全部12,309个基因\u2013细胞MR估计及工具变量、等位基因对齐类别、F统计量与Steiger方向性。"
  "表S3：提交MR-Egger的1,053个基因\u2013细胞对的敏感性分析（对齐后716个可估计；Cochran Q、I\u00b2）。表S4：44个共定位对的参数与PP.H0\u2013H4。"
  "表S5：供者层面表达统计，附去除双细胞的敏感性结果。表S6：OneK1K细胞类型与本文亚群命名对照。表S7：每样本测序与质控指标，含预测与去除的双细胞数。表S8：鳞癌终点（C3_CERVIX_SQUAM_EXALLC）的12,438个基因\u2013细胞估计。表S9：每供者每亚群T细胞数与≥10细胞阈值标记。"
  "代码与中间文件：https://github.com/MiaoShengdi/cervical-adenocarcinoma-sceqtl（腺癌全部脚本，含补丁版扰动程序及两行改动说明）。"),
 ("作者贡献",
  "研究构思：张勇；方法学：苗圣笛、欧晨宏；统计分析：苗圣笛；数据整理：欧晨宏、武金锌；初稿撰写：欧晨宏、苗圣笛；"
  "审阅与修订：郭洁、张勇；可视化：苗圣笛；指导：张勇；经费获取：张勇。欧晨宏与苗圣笛同等贡献，共同第一作者。"
  "全体作者已阅读并同意发表版本。"),
 ("基金",
  "本研究由湖南省大学生创新训练计划（项目编号S202610542471、S202510542421）、湖南省自然科学基金（项目编号2026JJ81871）"
  "与长沙市自然科学基金（项目编号kq2502172）资助。"),
 ("伦理审查声明",
  "不适用。本研究仅使用公开、去标识化数据；伦理批准与知情同意由原始研究（GSE208653、GSE208654、GSE197461、OneK1K与FinnGen）的研究者取得。"),
 ("知情同意声明",
  "不适用；本研究未招募新的受试者。"),
 ("数据可得性声明",
  "全部原始数据均为公开数据：FinnGen第12版（https://www.finngen.fi/）、OneK1K汇总统计（https://onek1k.org/），"
  "以及GEO编号GSE208653、GSE208654与GSE197461。派生表格见补充材料。分析代码存于"
  "https://github.com/MiaoShengdi/cervical-adenocarcinoma-sceqtl，覆盖本文从MR筛查到成图的全部分析。"),
 ("利益冲突",
  "作者声明无利益冲突。"),
 ("生成式人工智能使用声明",
  "作者使用豆包2.1（字节跳动）进行语言润色，使用Kimi K3.1 Pro（月之暗面）起草与调试分析脚本。"
  "全部数值结果、解释与最终文本均由作者核验并承担责任。"),
]
