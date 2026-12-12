# -*- coding: utf-8 -*-
"""生成 IJMS v3 补充表 S1–S7。"""
import csv, os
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
        c.font = HDR
        c.fill = FILL
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.freeze_panes = freeze
    for row in ws.iter_rows(min_row=2):
        for idx, c in enumerate(row, 1):
            c.alignment = Alignment(vertical="top", wrap_text=(idx in wrap_cols))
    return ws


wb = Workbook()
wb.remove(wb.active)

# ---------------- S1 STROBE-MR
S1 = [["Item", "Recommendation", "Where reported"],
 ["1", "Title and abstract: indicate MR design", "Title; Abstract"],
 ["2", "Introduction: rationale for MR", "Section 1, paragraphs 4\u20136"],
 ["3", "Aims and objectives", "Section 1, paragraph 5"],
 ["4", "Data sources: exposure", "Section 2.2; OneK1K, 982 donors, 14 cell types"],
 ["5", "Data sources: outcome", "Section 2.3; FinnGen R12, 142/222,078"],
 ["6", "Data sources: overlap", "Section 2.3; no overlap"],
 ["7", "Participants and setting", "Section 2.3 (Finnish ancestry; ICD-coded endpoint)"],
 ["8", "Exposure definition", "Section 2.2 (cis-eQTL within \u00b11 Mb, P < 5 \u00d7 10\u22126)"],
 ["9", "Outcome definition", "Section 2.3 (C3_CERVIX_ADENO_EXALLC)"],
 ["10", "Instrument selection and validation", "Section 2.2 (r\u00b2 < 0.01 clumping; F > 10; median F 40.2)"],
 ["11", "Sample size and power", "Section 3.3 (80% power for OR \u2248 1.8 at median R\u00b2)"],
 ["12", "Statistical model", "Section 2.4 (Wald ratio; IVW)"],
 ["13", "Pleiotropy assessment", "Section 2.4; Table S3 (MR-Egger, Cochran Q)"],
 ["14", "Direction of effect", "Section 2.4; Table S2 (Steiger, reported not filtered)"],
 ["15", "Multiple testing", "Section 2.4 (Benjamini\u2013Hochberg across 12,309 estimates)"],
 ["16", "Software and code", "Section 2.11"],
 ["17", "Descriptive statistics", "Section 3.2; Figure 2B,C"],
 ["18", "Main results", "Section 3.2; Table 1; Table S2"],
 ["19", "Sensitivity analyses", "Section 3.3; Table S3"],
 ["20", "Subgroup or cell-type analyses", "Section 3.2; Figure 2C; Table S2"],
 ["21", "Key results and interpretation", "Section 4"],
 ["22", "Limitations", "Section 4, penultimate paragraph"],
 ["23", "Generalisability", "Section 4, final two paragraphs"],
 ["24", "Funding, conflicts, data availability", "Back matter"]]
sheet(wb, "S1_STROBE_MR", S1, [6, 60, 55], wrap_cols=(2, 3))

# ---------------- S2 all MR estimates
rows = [["Gene", "Cell type", "nSNP", "b", "se", "OR", "OR lower", "OR upper", "P", "q (BH)", "Mean F"]]
with open(os.path.join(MR, "mr_primary_steiger.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        g = r["exposure"].split("__")[-1]
        rows.append([g, r["CELL_TYPE"], int(r["nsnp"]),
                     round(float(r["b"]), 5), round(float(r["se"]), 5),
                     round(float(r["or"]), 4), round(float(r["or_lci"]), 4), round(float(r["or_uci"]), 4),
                     float(r["pval"]), round(float(r["qval"]), 5), round(float(r["F_mean"]), 2)])
sheet(wb, "S2_MR_all", rows, [16, 34, 7, 9, 8, 8, 9, 9, 12, 10, 9])

# ---------------- S3 sensitivity
rows = [["Gene", "Cell type", "nSNP", "IVW b", "IVW P", "Egger b", "Egger se", "Egger P",
         "Egger intercept P", "Cochran Q", "Q df", "Q P", "I\u00b2 (%)"]]
with open(os.path.join(MR, "mr_sensitivity_nsnp3.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        parts = r["id.exposure"].split("__")
        g, ct = parts[-1], (parts[1] if len(parts) > 1 else "")
        q, df = float(r["Q"]), float(r["Q_df"])
        i2 = max(0.0, (q - df) / q * 100) if q > 0 else 0.0
        rows.append([g, ct, int(r["nsnp"]), round(float(r["ivw_b"]), 4), float(r["ivw_p"]),
                     round(float(r["egger_b"] or 0), 4), round(float(r["egger_se"] or 0), 4), float(r["egger_p"] or 0),
                     float(r["egger_int_p"] or 0), round(q, 3), int(df), float(r["Q_p"]), round(i2, 1)])
sheet(wb, "S3_sensitivity", rows, [16, 30, 7, 9, 10, 9, 9, 10, 13, 9, 7, 10, 8])

# ---------------- S4 coloc
rows = [["Cell type", "Gene", "nSNP", "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4",
         "Regional min P (GWAS)", "Lead SNP", "Lead GWAS P", "Regional max |z|", "Regional min P (eQTL)",
         "Parameters"]]
with open(os.path.join(CO, "coloc_rsid.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        rows.append([r["cell"], r["gene"], int(r["nsnps"]),
                     float(r["PP.H0"]), float(r["PP.H1"]), float(r["PP.H2"]),
                     float(r["PP.H3"]), round(float(r["PP.H4"]), 4),
                     float(r["min_p_gwas"]), r["lead_snp"], float(r["lead_p_gwas"]),
                     round(float(r["max_z_gwas"]), 2), float(r["min_p_eqtl"]),
                     "N=982; s=142/222,220; p12=1e-5; rsID match"])
sheet(wb, "S4_coloc", rows, [14, 14, 7, 11, 11, 11, 11, 10, 15, 13, 13, 11, 16, 34])

# ---------------- S5 expression
rows = [["Gene", "Subset", "\u0394 (ADC \u2212 normal, log units)", "P (donor-level Wilcoxon)",
         "FDR", "Donors (normal/ADC)"]]
with open(os.path.join(FIGD, "gene_expr_stats_donor.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        rows.append([r["gene"], r["subset"], round(float(r["delta"]), 4), round(float(r["p_donor"]), 4),
                     round(float(r["FDR_donor"]), 3), "%s/%s" % (r["n_Control"], r["n_ADC"])])
sheet(wb, "S5_expression", rows, [12, 16, 22, 18, 8, 14])

# ---------------- S6 nomenclature
S6 = [["OneK1K cell type", "Abbreviation used here", "Corresponding subset in this study", "Analysed"],
 ["CD4 Effector memory/TEMRA", "cd4et", "CD4 memory (CD4_M)", "Yes"],
 ["CD4 Naive/Central memory", "cd4nc", "CD4 naive/central memory", "Yes"],
 ["CD8 Effector memory", "cd8et", "CD8 effector (CD8_ET)", "Yes"],
 ["CD8 Effector memory (TEMRA)", "cd8em", "CD8 effector memory (CD8_EM)", "Yes"],
 ["CD8 Naive/Central memory", "cd8nc", "CD8 naive/central memory", "Yes"],
 ["CD8 S100B", "cd8s100b", "CD8 S100B", "Yes"],
 ["Natural Killer", "nk", "NK", "Yes"],
 ["NK Recruiting", "nkr", "No direct counterpart", "Only in MR screen"],
 ["Naive/Immature B", "bin", "Outside the T compartment", "Only in MR screen"],
 ["Memory B", "bmem", "Outside the T compartment", "Only in MR screen"],
 ["Classic Monocyte", "monoc", "Outside the T compartment", "Only in MR screen"],
 ["Non-classic Monocyte", "mononc", "Outside the T compartment", "Only in MR screen"],
 ["Dendritic Cell", "dc", "Outside the T compartment", "Only in MR screen"],
 ["Plasma Cell", "plasma", "Outside the T compartment", "Only in MR screen"],
 ["Note", "Subset labels follow the source datasets; the mapping is approximate because clustering schemes differ.",
  "", ""]]
sheet(wb, "S6_nomenclature", S6, [34, 18, 34, 20], freeze="A2", wrap_cols=(1, 3, 4))

# ---------------- S7 per-sample
S7 = [["Sample", "Dataset", "Group", "Histology", "HPV", "T cells retained", "Used for"],
 ["GSM6360680", "GSE208653", "Control", "Normal cervix", "Negative", 3104, "Pseudobulk; atlas"],
 ["GSM6360681", "GSE208653", "Control", "Normal cervix", "Negative", 2136, "Pseudobulk; atlas"],
 ["GSM6360682", "GSE208653", "Control", "Normal cervix", "Positive", 6062, "Pseudobulk; atlas"],
 ["GSM6360683", "GSE208653", "Control", "Normal cervix", "Positive", 3961, "Pseudobulk; atlas"],
 ["GSM6360688", "GSE208653", "ADC", "Adenocarcinoma", "Positive", 3905, "Pseudobulk; atlas"],
 ["GSM5917940", "GSE197461", "ADC", "Adenocarcinoma", "Positive", 1669, "Pseudobulk; atlas"],
 ["GSM5917941", "GSE197461", "ADC", "Adenocarcinoma", "Positive", 182, "Pseudobulk; atlas"],
 ["GSM5917942", "GSE197461", "ADC", "Adenocarcinoma", "Positive", 295, "Pseudobulk; atlas"],
 ["GSM5917943", "GSE197461", "ADC", "Adenocarcinoma", "Positive", 1305, "Pseudobulk; atlas"],
 ["GSM5917944", "GSE197461", "ADC", "Adenocarcinoma", "Positive", 1854, "Pseudobulk; atlas"],
 ["GSM6360689", "GSE208654", "Control", "Normal cervix", "Positive", "\u2014", "Visium: 1,052 spots"],
 ["GSM6360692", "GSE208654", "ADC", "Adenocarcinoma", "Positive", "\u2014", "Visium: 1,580 spots"],
 ["Total", "", "", "", "", 24473, "62,579 cells in the full atlas"]]
sheet(wb, "S7_samples_QC", S7, [13, 12, 9, 18, 9, 15, 26], wrap_cols=(4, 7))

wb.save(OUT)
print("saved", OUT)
