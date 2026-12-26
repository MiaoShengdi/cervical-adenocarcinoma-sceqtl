# -*- coding: utf-8 -*-
"""按去重口径重建补充材料 S2/S4/S7/S8，并修 S3 Cis window"""
import csv, statistics
from pathlib import Path
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

SRC = Path(r"E:\宫颈腺癌sceqtl\12.14最新版\03_补充材料_IJMS_Article_v3_Supplementary_Tables.xlsx")
OUT = Path(r"E:\宫颈腺癌sceqtl\预计投稿版\03_补充材料_IJMS_Article_v3_Supplementary_Tables.xlsx")
MR = Path(r"E:\宫颈腺癌sceqtl\论文撰写\_build\section_restructure_work\final_mr")

wb = openpyxl.load_workbook(str(SRC))

HFONT = Font(bold=True, size=10, color="FFFFFF")
HFILL = PatternFill("solid", fgColor="2C4E63")
HALIGN = Alignment(horizontal="center", vertical="center", wrap_text=True)
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(bottom=THIN)


def fnum(x, nd=4):
    if x in ("", None, "NA", "NaN"):
        return None
    try:
        v = float(x)
    except ValueError:
        return x
    if v != v:
        return None
    return round(v, nd)


def clear_sheet(ws):
    ws.delete_rows(1, ws.max_row)


def write_sheet(ws, header, rows, widths, numfmt=None):
    clear_sheet(ws)
    ws.append(header)
    for c in ws[1]:
        c.font, c.fill, c.alignment, c.border = HFONT, HFILL, HALIGN, BORDER
    ws.row_dimensions[1].height = 32
    for r in rows:
        ws.append(r)
    for i, w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.freeze_panes = "B2"


def load(name):
    with open(MR / name, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


s7 = load("S7_MR_all_new.csv")
s2 = load("S2_sensitivity_new.csv")
s4 = load("S4_squamous_new.csv")
s8 = load("S8_harmonised_new.csv")
print("rows", len(s7), len(s2), len(s4), len(s8))

key = lambda d: d["id.exposure"]
s2map = {key(d): d for d in s2}

# ---------- S7 ----------
rows = []
for d in s7:
    gene = d["exposure"].split("__")[-1]
    ci = f'{fnum(d["or_lci"],3)}–{fnum(d["or_uci"],3)}'
    rows.append([gene, d["CELL_TYPE"], d["CELL_ID"], int(float(d["nsnp"])), d["method"],
                 fnum(d["b"]), fnum(d["se"]), fnum(d["or"], 3), ci,
                 float(d["pval"]), fnum(d["qval"], 3) if d["qval"] else None,
                 round(float(d["F_mean"]), 1) if d["F_mean"] else None])
ws7 = wb["S7_MR_all"]
write_sheet(ws7,
            ["Gene", "Cell type", "Cell ID", "nSNP", "Method", "b", "SE",
             "OR", "OR 95% CI", "P", "q (BH)", "Mean F"],
            rows, [13, 30, 9, 6, 14, 10, 9, 9, 18, 11, 9, 9])
for row in ws7.iter_rows(min_row=2, min_col=10, max_col=11):
    for c in row:
        c.number_format = "0.00E+00"

# ---------- S2 ----------
rows = []
for d in s7:
    k = key(d)
    a = s2map.get(k, {})
    gene = d["exposure"].split("__")[-1]
    rows.append([gene, d["CELL_TYPE"], d["CELL_ID"], int(float(d["nsnp"])),
                 fnum(d["b"]), fnum(d["se"]), float(d["pval"]),
                 fnum(a.get("Q", "")), fnum(a.get("Q_df", ""), 0), fnum(a.get("Q_p", "")),
                 fnum(a.get("I2", ""), 3),
                 fnum(a.get("egger_b", "")), fnum(a.get("egger_se", "")), fnum(a.get("egger_p", "")),
                 fnum(a.get("egger_int_b", "")), fnum(a.get("egger_int_se", "")),
                 fnum(a.get("egger_int_p", "")), a.get("egger_status", "")])
ws2 = wb["S2_sensitivity"]
write_sheet(ws2,
            ["Gene", "Cell type", "Cell ID", "nSNP", "IVW b", "IVW SE", "IVW P",
             "Q", "Q df", "Q P", "I²", "Egger b", "Egger SE", "Egger P",
             "Egger intercept b", "Egger intercept SE", "Egger intercept P", "Egger status"],
            rows, [13, 30, 9, 6] + [10] * 12 + [30])
for row in ws2.iter_rows(min_row=2, min_col=7, max_col=17):
    for c in row:
        c.number_format = "0.00E+00"

# ---------- S4 ----------
rows = []
for d in s4:
    gene = d["exposure"].split("__")[-1]
    ci = f'{fnum(d["or_lci"],3)}–{fnum(d["or_uci"],3)}'
    rows.append([gene, d["CELL_TYPE"], d["CELL_ID"], int(float(d["nsnp"])), d["method"],
                 fnum(d["b"]), fnum(d["se"]), fnum(d["or"], 3), ci,
                 float(d["pval"]), fnum(d["qval"], 3) if d["qval"] else None,
                 round(float(d["F_mean"]), 1) if d["F_mean"] else None])
ws4 = wb["S4_squamous"]
write_sheet(ws4,
            ["Gene", "Cell type", "Cell ID", "nSNP", "Method", "b", "SE",
             "OR", "OR 95% CI", "P", "q (BH)", "Mean F"],
            rows, [13, 30, 9, 6, 14, 10, 9, 9, 18, 11, 9, 9])
for row in ws4.iter_rows(min_row=2, min_col=10, max_col=11):
    for c in row:
        c.number_format = "0.00E+00"

# ---------- S8 ----------
rows = []
for d in s8:
    gene = d["exposure"].split("__")[-1]
    rows.append([d["SNP"], gene, d["CELL_TYPE"], d["CELL_ID"],
                 d["effect_allele.exposure"], d["other_allele.exposure"],
                 d["effect_allele.outcome"], d["other_allele.outcome"],
                 fnum(d["eaf.exposure"]), fnum(d["eaf.outcome"]),
                 fnum(d["beta.exposure"]), fnum(d["se.exposure"]), fnum(d["pval.exposure"]),
                 fnum(d["beta.outcome"]), fnum(d["se.outcome"]), fnum(d["pval.outcome"]),
                 d["palindromic"], d["ambiguous"], d["alignable"], d["alignment"],
                 d["retained"], d["dup_record"], d["used"]])
ws8 = wb["S8_instruments"]
write_sheet(ws8,
            ["SNP", "Gene", "Cell type", "Cell ID", "eQTL effect allele", "eQTL other allele",
             "GWAS effect allele", "GWAS other allele", "eQTL EAF", "GWAS EAF",
             "eQTL beta", "eQTL SE", "eQTL P", "GWAS beta", "GWAS SE", "GWAS P",
             "Palindromic", "Ambiguous", "Alignable", "Alignment",
             "Retained", "Duplicate record", "Used in MR"],
            rows, [14, 13, 26, 9, 9, 9, 9, 9, 9, 9, 10, 9, 10, 10, 9, 10, 9, 9, 9, 12, 9, 9, 9])

# ---------- S3: Cis window ----------
ws3 = wb["S3_coloc"]
hdr = [c.value for c in ws3[1]]
ci_win = hdr.index("Cis window") + 1
n = 0
for r in range(2, ws3.max_row + 1):
    if ws3.cell(r, ci_win).value:
        ws3.cell(r, ci_win).value = "Gene body ± 1 Mb"
        n += 1
span_i = hdr.index("Cis span (kb)") + 1
spans = [ws3.cell(r, span_i).value for r in range(2, ws3.max_row + 1)
         if isinstance(ws3.cell(r, span_i).value, (int, float))]
print("S3 cis window updated:", n, "| span median kb:", statistics.median(spans) if spans else None)

wb.save(str(OUT))
print("saved", OUT)