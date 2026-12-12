## --------------------------------------------------------------

## 04.ADC_concordance.R — 双来源一致才纳入 ADC；不一致单列审计
dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
mw <- read.delim(file.path(dir, "tables", "07.GDC_Xena_诊断对照.tsv"),
                 stringsAsFactors = FALSE, check.names = FALSE)

adc_gdc <- c("Adenocarcinoma, endocervical type", "Adenocarcinoma, NOS")
adc_xena <- c("Endocervical Type of Adenocarcinoma",
              "Endocervical Adenocarcinoma of the Usual Type")
muc_gdc <- c("Mucinous adenocarcinoma, endocervical type", "Mucinous adenocarcinoma")
muc_xena <- "Mucinous Adenocarcinoma of Endocervical Type"

cls <- function(g, x) {
  g_na <- is.na(g) || g == ""
  x_na <- is.na(x) || x == ""
  g_adc <- !g_na && g %in% adc_gdc
  x_adc <- !x_na && x %in% adc_xena
  g_muc <- !g_na && g %in% muc_gdc
  x_muc <- !x_na && x %in% muc_xena
  if (g_adc && x_adc) return("ADC")
  if (g_muc && x_muc) return("ADC_mucinous")
  if ((g_adc || x_adc) && !(g_adc && x_adc)) return("Discordant_ADC")
  if ((g_muc || x_muc) && !(g_muc && x_muc)) return("Discordant_mucinous")
  if (grepl("Squamous", paste(g, x))) return("SCC")
  if (!g_na && g == "Adenosquamous carcinoma") return("ADS")
  if (!x_na && x == "Adenosquamous") return("ADS")
  if (grepl("Endometrioid", paste(g, x))) return("Endometrioid")
  "Other"
}
mw$final_group <- mapply(cls, mw$gdc_dx, mw$xena_hist)

write.table(mw, file.path(dir, "tables", "07b.双来源诊断对照_终分组.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(dir, "tables", "09.ADC一致性审计.txt"))
cat("=== 终分组 × 样本类型 ===\n")
print(table(mw$final_group, mw$sample_type, useNA = "ifany"))
cat("\n=== 不一致样本（排除出 ADC 主分析）===\n")
disc <- mw[grepl("Discordant", mw$final_group), ]
print(disc[, c("sampleID", "sample_type", "gdc_dx", "xena_hist", "final_group")])
cat("\n=== ADC 一致纳入（原发肿瘤）===\n")
print(mw[mw$final_group == "ADC" & mw$sample_type == "Primary Tumor",
         c("sampleID", "gdc_dx", "xena_hist")])
cat("\n=== 黏液腺癌一致纳入（原发肿瘤）===\n")
print(mw[mw$final_group == "ADC_mucinous" & mw$sample_type == "Primary Tumor",
         c("sampleID", "gdc_dx", "xena_hist")])
sink()
message("concordance done")
