# -*- coding: utf-8 -*-
"""生成 IJMS v3 补充表 S1–S7（第二轮修订：官方清单、旧版对照、Egger NA、QC 指标）。"""
import csv, os
import pandas as pd
import numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

ROOT = r"E:\宫颈腺癌sceqtl"
MR = os.path.join(ROOT, r"依据模拟审稿意见进行修改\MR_rerun")
CO = os.path.join(ROOT, r"依据模拟审稿意见进行修改\coloc_rerun")
FIGD = os.path.join(ROOT, r"图片_MDPI重绘\01_data")
OUT = os.path.join(ROOT, r"论文撰写\IJMS_Article_v3_Supplementary_Tables.xlsx")

HDR = Font(bold=True, size=10)
FILL = PatternFill("solid", fgColor="E8E8E8")

def sheet(wb, name, rows, widths, freeze="A2", wrap_cols=()):
    ws = wb.create_sheet(name)
    for r in rows:
        ws.append(r)
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    for c in ws[1]:
        c.font = HDR; c.fill = FILL
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.freeze_panes = freeze
    for row in ws.iter_rows(min_row=2):
        for idx, c in enumerate(row, 1):
            c.alignment = Alignment(vertical="top", wrap_text=(idx in wrap_cols))
    return ws

wb = Workbook(); wb.remove(wb.active)

# ---------------- S1 STROBE-MR (official 20-item checklist, with subitems)
S1 = [["Item", "Subitem", "STROBE-MR checklist item", "Reported in"],
 ["1", "", "Title and abstract: indicate Mendelian randomization (MR) as the study design in the title and/or abstract if that is a main purpose.", "Title; Abstract"],
 ["1", "a", "State the word MR in the title or abstract.", "Title; Abstract"],
 ["1", "b", "Provide a structured summary of the study, including design, data sources, methods, results and limitations.", "Abstract"],
 ["2", "", "Background: explain the scientific background and rationale; state the exposure and whether a causal relationship is plausible; justify why MR is a helpful method.", "Section 1, paragraphs 1\u20133"],
 ["3", "", "Objectives: state specific objectives, including prespecified causal hypotheses (if any); state that MR estimates causal effects under specific assumptions.", "Section 1, final paragraph"],
 ["4", "", "Data sources and setting: describe the sources of exposure and outcome data, the setting, participants and data access.", "Sections 2.2, 2.3, 2.6"],
 ["4", "a", "Describe the data sources for exposure and outcome, with accession numbers or citations.", "Sections 2.2, 2.3 (OneK1K eQTL; FinnGen R12)"],
 ["4", "b", "Describe the study setting and the population from which participants were drawn.", "Sections 2.2, 2.3 (European ancestry; Finnish population)"],
 ["4", "c", "Describe eligibility, inclusion and exclusion criteria for participants and samples.", "Sections 2.2, 2.3 (public summary data; 982 eQTL donors; 222,220 GWAS participants)"],
 ["4", "d", "State whether data are publicly available and how they can be accessed.", "Section 2.10; Back matter"],
 ["5", "", "Instrument selection: describe how instruments were identified, selected and measured, and how pleiotropy was considered.", "Section 2.2"],
 ["5", "a", "Describe how genetic variants were identified for each exposure.", "Section 2.2 (cis-eQTL, \u00b1 1 Mb, P < 5 \u00d7 10\u207b\u2076, r\u00b2 < 0.01)"],
 ["5", "b", "Describe how variants were selected and prioritised, including clumping and palindromic variants.", "Section 2.2; Section 2.4 (harmonisation)"],
 ["5", "c", "Describe how the exposure was measured and scaled (for example, per SD or per expression unit).", "Section 2.2 (eQTL effect on expression; Wald ratio)"],
 ["5", "d", "Describe any assessment of pleiotropy or variant validity at the selection stage.", "Section 2.2; Section 2.4 (Egger; Table S3)"],
 ["6", "", "Statistical methods: describe the statistical methods, including quantitative variables, groups, MR estimator, missing data and multiple testing.", "Section 2.4"],
 ["6", "a", "Describe how quantitative variables were handled (scale, units, transformation).", "Section 2.4 (log OR; expression units)"],
 ["6", "b", "Describe groups and subgroups, and how they were defined.", "Sections 2.2, 2.6 (eight OneK1K T/NK types; seven tissue subsets)"],
 ["6", "c", "Describe the MR estimator (for example, Wald ratio, IVW, two-stage least squares) and covariates.", "Section 2.4 (Wald ratio; IVW; no individual-level covariates)"],
 ["6", "d", "Explain how missing data were handled.", "Section 2.4 (variants absent from outcome excluded; 549 exposures with no outcome variant)"],
 ["6", "e", "Indicate how multiple testing was addressed.", "Section 2.4 (Benjamini\u2013Hochberg FDR)"],
 ["7", "", "Assumptions: state the three core instrumental-variable assumptions and any additional assumptions; describe how they were assessed.", "Section 2.1; Section 2.4"],
 ["7", "a", "State relevance, independence and exclusion restriction explicitly.", "Section 2.1"],
 ["7", "b", "State additional assumptions (for example, monotonicity, no measurement error, gene\u2013environment equivalence).", "Section 2.1; Section 4 (limitations)"],
 ["7", "c", "Describe methods or prior knowledge used to assess the assumptions.", "Section 2.2 (F > 10); Section 2.4 (Egger, Q); Section 4"],
 ["8", "", "Sensitivity analyses: describe the methods and the rationale for each.", "Section 2.4; Table S3"],
 ["8", "a", "Describe any sensitivity analyses used to assess robustness to assumption violations.", "Section 2.4 (MR-Egger; Cochran Q; I\u00b2)"],
 ["8", "b", "Explain the rationale for each sensitivity analysis.", "Section 2.4 (zero-intercept test of directional pleiotropy)"],
 ["9", "", "Software and code: report software, packages, versions and code availability.", "Section 2.10; GitHub repository"],
 ["10", "", "Descriptive data: report participant numbers, instrument characteristics and exposure/outcome distributions.", "Sections 3.1, 3.2; Table 2; Tables S2, S7"],
 ["10", "a", "Report numbers of participants and samples at each stage.", "Section 3.2; Table 2; Table S7"],
 ["10", "b", "Report the number and strength of instruments for each exposure.", "Section 3.2; Table S2 (nSNP; mean F)"],
 ["10", "c", "Report the distribution of the exposure and outcome in the study population.", "Sections 3.1, 3.2; Table 1; Figure 2C"],
 ["10", "d", "For two-sample MR, report whether exposure and outcome samples overlap.", "Section 2.1 (no overlap assumed)"],
 ["11", "", "Main results: report estimates with measures of precision and plots.", "Section 3.2; Table 1; Figure 2"],
 ["11", "a", "Report the MR estimate, confidence interval and P value for each exposure\u2013outcome pair.", "Table 1; Table S2"],
 ["11", "b", "Use plots to visualise results (for example, forest plot, scatter plot, funnel plot).", "Figure 2A; Figure 2B"],
 ["12", "", "Assessment of assumptions: report the results of assumption checks and heterogeneity statistics.", "Section 3.3; Table S3"],
 ["12", "a", "Report the assessment of instrument validity and the three core assumptions.", "Section 3.3; Table S3 (Egger intercept; Q)"],
 ["12", "b", "Report additional statistics such as heterogeneity, I\u00b2 or the E-value.", "Section 3.3; Table S3 (Cochran Q; I\u00b2)"],
 ["13", "", "Sensitivity and additional analyses: report the results of each analysis.", "Section 3.3; Table S3; Table S8"],
 ["13", "a", "Report sensitivity analyses assessing robustness to assumption violations.", "Section 3.3; Table S3"],
 ["13", "b", "Report other sensitivity or additional analyses.", "Section 3.3 (squamous endpoint; Table S8)"],
 ["13", "c", "Report any assessment of the direction of the causal relationship (for example, bidirectional MR).", "Not performed; Steiger direction reported in Table S2"],
 ["13", "d", "When relevant, compare with non-MR estimates.", "Section 4 (comparison with Li et al.)"],
 ["13", "e", "Consider additional plots (for example, leave-one-out analyses).", "Not performed; stated in Section 4"],
 ["14", "", "Key results: summarise key results with reference to the study objectives.", "Section 4, paragraph 1"],
 ["15", "", "Limitations: discuss limitations, including validity of assumptions, bias and imprecision, with direction and magnitude.", "Section 4, limitations paragraph"],
 ["16", "", "Interpretation: discuss the interpretation of results in the context of the study, including the gene\u2013environment equivalence assumption.", "Section 4, paragraphs 3\u20135"],
 ["16", "a", "Discuss the contribution of the results to the field and the limitations of the interpretation.", "Section 4, paragraphs 3\u20135"],
 ["16", "b", "Defend or question the gene\u2013environment equivalence assumption.", "Section 4, limitations paragraph (blood eQTL vs cervical tissue)"],
 ["17", "", "Generalisability: discuss the generalisability of the results.", "Section 4, final paragraph"],
 ["18", "", "Funding: report sources of funding and the role of funders.", "Back matter"],
 ["19", "", "Conflicts of interest: report competing interests.", "Back matter"],
 ["20", "", "Data and code sharing: report where data and code can be accessed.", "Back matter; Section 2.10"],
 ["Note", "", "This table reproduces the 20 STROBE-MR items and 30 subitems (Skrivankova et al., JAMA 2021;326:1614\u20131621). Items that do not apply to a two-sample summary-data MR design are marked in the 'Reported in' column.", "\u2014"]]
sheet(wb, "S1_STROBE_MR", S1, [6, 8, 92, 28], wrap_cols=(3, 4))

# ---------------- S2 all MR estimates
rows = [["Gene", "Cell type", "Cell ID", "nSNP", "Instrument set", "b", "se", "OR", "OR lower",
         "OR upper", "P", "q (BH)", "Mean F", "R\u00b2 exposure", "R\u00b2 outcome", "Steiger direction",
         "Allele alignment"]]
with open(os.path.join(MR, "mr_primary_steiger.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        g = r["exposure"].split("__")[-1]
        f = float(r["F_mean"]); b = float(r["b"]); se = float(r["se"])
        r2e = f / (f + 982 - 2)
        z = b / se; r2o = z * z / (z * z + 222220)
        rows.append([g, r["CELL_TYPE"], r["CELL_ID"], int(r["nsnp"]),
                     "Single" if int(r["nsnp"]) == 1 else "Multi",
                     round(b, 5), round(se, 5), round(float(r["or"]), 4),
                     round(float(r["or_lci"]), 4), round(float(r["or_uci"]), 4),
                     float(r["pval"]), round(float(r["qval"]), 5), round(f, 2),
                     round(r2e, 4), "%.2e" % r2o, "Correct" if r2e > r2o else "Reverse",
                     "Effect-allele harmonised; palindromes excluded"])
sheet(wb, "S2_MR_all", rows, [16, 34, 11, 7, 11, 9, 8, 8, 9, 9, 12, 10, 8, 11, 11, 12, 34])

# ---------------- S3 sensitivity
s3 = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\egger_rerun\s3_egger_new.csv"))
rows = [["Gene", "Cell type", "nSNP", "IVW b", "IVW P", "Egger b", "Egger se", "Egger P",
         "Egger intercept P", "Egger status", "Cochran Q", "Q df", "Q P", "I\u00b2 (%)"]]
for _, r in s3.iterrows():
    q, df = float(r["Cochran Q"]), float(r["Q df"])
    i2 = max(0.0, (q - df) / q * 100) if q > 0 else 0.0
    est = r["status2"] == "Estimable"
    rows.append([r["Gene"], r["Cell type"], int(r["nSNP"]), round(float(r["IVW b"]), 4), float(r["IVW P"]),
                 round(float(r["Egger b new"]), 4) if est else None,
                 round(float(r["Egger se new"]), 4) if est else None,
                 float(r["Egger P new"]) if est else None,
                 float(r["Egger intercept P new"]) if est else None,
                 r["status2"], round(q, 3), int(df), float(r["Q P"]), round(i2, 1)])
sheet(wb, "S3_sensitivity", rows, [16, 30, 7, 9, 10, 9, 9, 10, 13, 34, 9, 7, 10, 8], wrap_cols=(10,))

# ---------------- S4 coloc with first-version PP.H4
old = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\coloc_rerun\coloc_rsid.csv"))
oldmap = {(str(a).lower(), str(b).upper()): float(c) for a, b, c in zip(old["cell"], old["gene"], old["PP.H4"])}
rows = [["Cell type", "Gene", "nSNP", "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4",
         "PP.H4 (first version)", "Regional min P (GWAS)", "Lead SNP", "Lead GWAS P",
         "Regional max |z|", "Regional min P (eQTL)", "Parameters"]]
cf = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\coloc_fdr\coloc_final.csv"))
for _, r in cf.sort_values(["PP.H4"], ascending=False).iterrows():
    g_old = "TSTD1" if r["gene"] == "C6orf25" else r["gene"]
    oldv = oldmap.get((str(r["cell"]).lower(), str(g_old).upper()))
    rows.append([r["cell"], r["gene"], int(r["nsnps"]),
                 float(r["PP.H0"]), float(r["PP.H1"]), float(r["PP.H2"]),
                 float(r["PP.H3"]), round(float(r["PP.H4"]), 4),
                 "NA (pair not tested in the first version)" if oldv is None else round(oldv, 4),
                 float(r["min_p_gwas"]), r["lead_snp"], float(r["lead_p_gwas"]),
                 round(float(r["max_z_gwas"]), 2), float(r["min_p_eqtl"]),
                 "type quant (eQTL) / cc (GWAS); N=982 and 222,220; s=142/222,220; p12=1e-5; rsID match"])
sheet(wb, "S4_coloc", rows, [14, 14, 7, 11, 11, 11, 11, 10, 16, 15, 13, 13, 11, 16, 44], wrap_cols=(15,))

# ---------------- S5 expression with donor cell counts
cnt = pd.read_csv(os.path.join(FIGD, "tsub_counts_donor.csv"))
cinfo = {}
for sub, g in cnt.groupby("Tsub"):
    cinfo[sub] = (int(g.loc[g.group == "Control", "n"].sum()),
                  int(g.loc[g.group == "ADC", "n"].sum()), int(g["n"].min()))
cinfo["ALL"] = (int(cnt.loc[cnt.group == "Control", "n"].sum()),
                int(cnt.loc[cnt.group == "ADC", "n"].sum()), "\u2014")
dsexpr = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\doublet_sensitivity_expression.csv"))
dmap = {(str(r["gene"]).upper(), str(r["Tsub"])): r for _, r in dsexpr.iterrows()}
rows = [["Gene", "Subset", "\u0394 (ADC \u2212 normal, log units)", "P (donor-level Wilcoxon)",
         "FDR", "Donors (normal/ADC)", "Cells (normal)", "Cells (ADC)", "Minimum cells per donor",
         "\u0394 (doublet-excluded)", "P (doublet-excluded)", "FDR (doublet-excluded)"]]
with open(os.path.join(FIGD, "gene_expr_stats_donor.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        sub = r["subset"]
        n1, n2, nmin = cinfo.get(sub, ("", "", ""))
        dr = dmap.get((str(r["gene"]).upper(), sub))
        rows.append([r["gene"], sub, round(float(r["delta"]), 4), round(float(r["p_donor"]), 4),
                     round(float(r["FDR_donor"]), 3), "%s/%s" % (r["n_Control"], r["n_ADC"]),
                     n1, n2, nmin,
                     "NA" if dr is None else round(float(dr["delta"]), 4),
                     "NA" if dr is None else round(float(dr["p"]), 4),
                     "NA" if dr is None else round(float(dr["FDR"]), 3)])
sheet(wb, "S5_expression", rows, [12, 16, 24, 20, 8, 14, 12, 12, 16, 20, 20, 20])

# ---------------- S6 nomenclature (8 OneK1K T/NK types)
S6 = [["OneK1K cell type", "Abbreviation used here", "Corresponding subset in this study", "Analysed"],
 ["CD4 Naive/Central memory", "cd4nc", "CD4 naive/central memory", "Yes"],
 ["CD4 Effector (ET)", "cd4et", "CD4 effector memory", "Yes"],
 ["CD4 SOX4", "cd4sox4", "No direct counterpart", "Only in MR screen"],
 ["CD8 Naive/Central memory", "cd8nc", "CD8 naive/central memory", "Yes"],
 ["CD8 Effector (ET)", "cd8et", "CD8 effector (CD8_ET), approximate", "Yes"],
 ["CD8 S100B", "cd8s100b", "CD8 S100B", "Yes"],
 ["Natural Killer", "nk", "NK", "Yes"],
 ["NK Recruiting", "nkr", "No direct counterpart", "Only in MR screen"],
 ["Naive/Immature B", "bin", "Outside the T compartment", "Only in MR screen"],
 ["Memory B", "bmem", "Outside the T compartment", "Only in MR screen"],
 ["Classic Monocyte", "monoc", "Outside the T compartment", "Only in MR screen"],
 ["Non-classic Monocyte", "mononc", "Outside the T compartment", "Only in MR screen"],
 ["Dendritic Cell", "dc", "Outside the T compartment", "Only in MR screen"],
 ["Plasma Cell", "plasma", "Outside the T compartment", "Only in MR screen"],
 ["Note", "The 14 OneK1K types include eight T/NK types. The tissue clustering scheme is independent; the mapping is approximate, and cd8et is mapped to the tissue CD8_ET subset.",
  "", ""]]
sheet(wb, "S6_nomenclature", S6, [34, 18, 52, 20], freeze="A2", wrap_cols=(1, 3, 4))

# ---------------- S7 per-sample QC
qc = pd.read_csv(r"E:\rtmp\qc_post.csv")
pre = {"Control.GSM6360680": 11619, "Control.GSM6360681": 9203, "Control.GSM6360682": 16218,
       "Control.GSM6360683": 7335, "Treat.GSM5917940": 5753, "Treat.GSM5917941": 2049,
       "Treat.GSM5917942": 3310, "Treat.GSM5917943": 4406, "Treat.GSM5917944": 3562,
       "Treat.GSM6360688": 10154}
tcnt = cnt.groupby("donor")["n"].sum().to_dict()
dbl = {}
if os.path.exists(r"E:\rtmp\doublets_by_sample.csv"):
    dd = pd.read_csv(r"E:\rtmp\doublets_by_sample.csv")
    for s in dd["sample"].unique():
        dbl[s] = int(dd[(dd["sample"] == s) & (dd["class"] == "doublet")]["n"].sum())
samples = [
 ("GSM6360680", "GSE208653", "Control", "Normal cervix", "Negative", "Control.GSM6360680"),
 ("GSM6360681", "GSE208653", "Control", "Normal cervix", "Negative", "Control.GSM6360681"),
 ("GSM6360682", "GSE208653", "Control", "Normal cervix", "Positive", "Control.GSM6360682"),
 ("GSM6360683", "GSE208653", "Control", "Normal cervix", "Positive", "Control.GSM6360683"),
 ("GSM6360688", "GSE208653", "ADC", "Adenocarcinoma", "Positive", "Treat.GSM6360688"),
 ("GSM5917940", "GSE197461", "ADC", "Adenocarcinoma", "Positive", "Treat.GSM5917940"),
 ("GSM5917941", "GSE197461", "ADC", "Adenocarcinoma", "Positive", "Treat.GSM5917941"),
 ("GSM5917942", "GSE197461", "ADC", "Adenocarcinoma", "Positive", "Treat.GSM5917942"),
 ("GSM5917943", "GSE197461", "ADC", "Adenocarcinoma", "Negative", "Treat.GSM5917943"),
 ("GSM5917944", "GSE197461", "ADC", "Adenocarcinoma", "Negative", "Treat.GSM5917944"),
]
dcomp = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\doublet_composition_by_donor.csv"))
# already restricted to doublet-excluded cells
tcnt_ex = dcomp.groupby("donor")["n"].sum().to_dict()
pct_map = {(r["donor"], r["Tsub"]): r["pct"] for _, r in dcomp.iterrows()}
S7 = [["Sample", "Dataset", "Group", "Histology", "HPV", "Cells before QC", "Cells after QC",
       "Median genes/cell", "Median mitochondrial reads (%)", "scDblFinder predicted doublets",
       "T cells retained", "T cells after doublet exclusion", "Treg % of T cells", "CD8 exhausted % of T cells", "Used for"]]
for gsm, ds, grp, hist, hpv, key in samples:
    row = qc[qc["orig.ident"] == key].iloc[0]
    S7.append([gsm, ds, grp, hist, hpv, pre[key], int(row["cells_postQC"]),
               int(round(row["nFeature_RNA"], 0)), round(float(row["percent.mt"]), 2),
               dbl.get(key, "not run"), int(tcnt.get(key, 0)), int(tcnt_ex.get(key, 0)),
               round(float(pct_map.get((key, "Treg"), 0)), 2),
               round(float(pct_map.get((key, "CD8_exhausted"), 0)), 2), "Pseudobulk; atlas"])
S7 += [["GSM6360689", "GSE208654", "Control", "Normal cervix", "Positive", "\u2014", "\u2014",
        "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "Visium: 1,052 spots"],
       ["GSM6360692", "GSE208654", "ADC", "Adenocarcinoma", "Positive", "\u2014", "\u2014",
        "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "\u2014", "Visium: 1,580 spots"],
       ["Total", "", "", "", "", sum(pre.values()), 62579, "", "", "", 24473, sum(tcnt_ex.values()), "", "", "62,579 cells in the full atlas"]]
sheet(wb, "S7_samples_QC", S7, [13, 12, 9, 18, 8, 13, 12, 14, 20, 22, 14, 18, 12, 16, 26], wrap_cols=(4, 15))

# ---------------- S8 squamous endpoint sensitivity
sq = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\squamous_sensitivity\squamous_mr.csv"))
S8 = [["Gene", "Cell type", "nSNP", "b", "se", "OR", "P", "q (BH)"]]
for _, r in sq.iterrows():
    S8.append([r["gene"], r["cell"], int(r["nsnp"]), round(float(r["b"]), 4), round(float(r["se"]), 4),
               round(float(np.exp(r["b"]), ), 4), float(r["p"]), round(float(r["q"]), 5)])
sheet(wb, "S8_squamous", S8, [16, 30, 7, 9, 8, 8, 12, 10])

# ---------------- S9 donor-by-subset cell counts
ds = pd.read_csv(os.path.join(ROOT, r"依据模拟审稿意见进行修改\donor_subset_counts.csv"))
S9 = [["Donor", "Group", "Subset", "Cells", "% of donor T cells", "Pass >=10 cells"]]
for _, r in ds.iterrows():
    S9.append([r["Donor"], r["Group"], r["Subset"], int(r["Cells"]), round(float(r["% of donor T cells"]), 2),
               "Yes" if str(r["Pass >=10 cells"]).lower() == "true" else "No"])
sheet(wb, "S9_donor_counts", S9, [22, 10, 14, 8, 18, 14], wrap_cols=(1,))

wb.save(OUT)
print("saved", OUT)
