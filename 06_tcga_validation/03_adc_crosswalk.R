## --------------------------------------------------------------

## 03.ADC_crosswalk.R — 对齐 GDC primary_diagnosis 与 Xena histological_type，确定 ADC 纳入清单
dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
json <- jsonlite::fromJSON(file.path(dir, "data", "CESC_cases_raw.json"))
clin <- read.delim(file.path(dir, "data", "CESC_clinicalMatrix.tsv.gz"),
                   sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "")

json$patient <- substr(json$submitter_id, 1, 12)
gdc <- data.frame(
  patient = json$patient,
  gdc_dx  = sapply(json$diagnoses, function(x) {
    if (is.data.frame(x)) x$primary_diagnosis[1] else NA_character_
  }),
  stringsAsFactors = FALSE)

xena <- data.frame(
  patient = substr(clin$sampleID, 1, 12),
  sampleID = clin$sampleID,
  xena_hist = clin$histological_type,
  sample_type = clin$sample_type,
  stringsAsFactors = FALSE)

mw <- merge(xena, gdc, by = "patient", all.x = TRUE)

## 纳入规则
adc_main <- function(g, x) {
  g_main <- c("Adenocarcinoma, endocervical type", "Adenocarcinoma, NOS")
  x_main <- c("Endocervical Type of Adenocarcinoma",
              "Endocervical Adenocarcinoma of the Usual Type")
  if (!is.na(g) && g %in% g_main) return("ADC")
  if (!is.na(x) && x %in% x_main) return("ADC")
  g_muc <- c("Mucinous adenocarcinoma, endocervical type", "Mucinous adenocarcinoma")
  x_muc <- "Mucinous Adenocarcinoma of Endocervical Type"
  if (!is.na(g) && g %in% g_muc) return("ADC_mucinous")
  if (!is.na(x) && x %in% x_muc) return("ADC_mucinous")
  if (!is.na(g) && g == "Adenosquamous carcinoma") return("ADS")
  if (!is.na(x) && x == "Adenosquamous") return("ADS")
  if (grepl("Endometrioid", paste(g, x))) return("Endometrioid")
  if (grepl("Squamous", paste(g, x))) return("SCC")
  if (is.na(g) && is.na(x)) return("Unknown") else "Other"
}
mw$adc_group <- mapply(adc_main, mw$gdc_dx, mw$xena_hist)

write.table(mw, file.path(dir, "tables", "07.GDC_Xena_诊断对照.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(dir, "tables", "08.ADC纳入清单核对.txt"))
cat("=== Xena 样本 × GDC 诊断 交叉表 ===\n")
print(table(mw$xena_hist, mw$gdc_dx, useNA = "ifany"))
cat("\n=== 分组计数（表达矩阵样本）===\n")
print(table(mw$adc_group, mw$sample_type, useNA = "ifany"))
cat("\n=== ADC 主组样本清单 ===\n")
print(mw[mw$adc_group == "ADC", c("sampleID", "gdc_dx", "xena_hist")])
cat("\n=== ADC 黏液组样本清单 ===\n")
print(mw[mw$adc_group == "ADC_mucinous", c("sampleID", "gdc_dx", "xena_hist")])
sink()
message("crosswalk done")
