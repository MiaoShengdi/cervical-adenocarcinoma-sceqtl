## --------------------------------------------------------------

## 01.cohort.R — 构建 TCGA-CESC 队列：表型 + PRMT2 + 四程序评分
## 输入：data/CESC_clinicalMatrix.tsv.gz（Xena，plain TSV）；data/CESC_HiSeqV2.gz（Xena log2 标准化表达）
## 输出：tables/01.TCGA_CESC_cohort_PRMT2.tsv；tables/02.队列构成计数.txt

dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
clin_f <- file.path(dir, "data", "CESC_clinicalMatrix.tsv.gz")
expr_f <- file.path(dir, "data", "CESC_HiSeqV2.gz")
out_tab <- file.path(dir, "tables", "01.TCGA_CESC_cohort_PRMT2.tsv")
out_cnt <- file.path(dir, "tables", "02.队列构成计数.txt")

clin <- read.delim(clin_f, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                   check.names = FALSE, quote = "")

## ---- 表达矩阵：行=基因符号，列=样本 ----
expr <- read.table(expr_f, sep = "\t", header = TRUE, row.names = 1,
                   stringsAsFactors = FALSE, check.names = FALSE, quote = "")
expr <- as.matrix(expr)
message("expr dim: ", nrow(expr), " x ", ncol(expr))

## 重复基因符号取均值
if (any(duplicated(rownames(expr)))) {
  expr <- rowsum(expr, group = rownames(expr)) /
    as.vector(table(rownames(expr))[rownames(rowsum(expr, group = rownames(expr)))])
}

## ---- 四程序基因集（与单细胞分析一致）----
sets <- list(
  cytotoxic    = c("GZMB","GZMA","GZMH","GZMK","PRF1","NKG7","GNLY","CTSW","KLRD1","GZMM"),
  activation   = c("CD69","ICOS","IL2RA","HLA-DRA","TNFRSF4","TNFRSF9","CD44"),
  chronic      = c("PDCD1","LAG3","HAVCR2","CTLA4","TIGIT","TOX","CXCL13","ENTPD1","EOMES"),
  proliferation= c("MKI67","TOP2A","PCNA","STMN1","MCM2","MCM4","MCM6","CDK1","CCNB1","UBE2C","TYMS","RRM2")
)

## 每基因跨样本 z-score，再取集内均值；记录集内可用基因数
zexpr <- t(scale(t(expr)))
score_set <- function(genes) {
  g <- intersect(genes, rownames(zexpr))
  if (length(g) == 0) return(list(score = rep(NA, ncol(zexpr)), n = 0L))
  list(score = colMeans(zexpr[g, , drop = FALSE], na.rm = TRUE), n = length(g))
}
scores <- lapply(sets, score_set)

## ---- 表型整理 ----
clin$patient <- substr(clin$sampleID, 1, 12)
clin$OS <- ifelse(clin$vital_status == "DECEASED", 1L,
                  ifelse(clin$vital_status == "LIVING", 0L, NA_integer_))
clin$OS.time <- suppressWarnings(
  ifelse(clin$OS == 1, as.numeric(clin$days_to_death),
         as.numeric(clin$days_to_last_followup)))

hist_group <- function(ht, st) {
  if (st == "Solid Tissue Normal") return("Normal")
  switch(ht,
    "Endocervical Type of Adenocarcinoma"                       = "ADC",
    "Endocervical Adenocarcinoma of the Usual Type"             = "ADC",
    "Mucinous Adenocarcinoma of Endocervical Type"              = "ADC_mucinous",
    "Adenosquamous"                                             = "ADS",
    "Endometrioid Adenocarcinoma of Endocervix"                 = "Endometrioid",
    "Cervical Squamous Cell Carcinoma"                          = "SCC",
    "Unknown")
}
clin$hist_group <- mapply(hist_group, clin$histological_type, clin$sample_type)

## ---- 与表达矩阵对齐 ----
common <- intersect(clin$sampleID, colnames(expr))
message("clin n=", nrow(clin), " expr samples=", ncol(expr), " overlap=", length(common))
clin <- clin[match(common, clin$sampleID), ]

cohort <- data.frame(
  sampleID   = clin$sampleID,
  patient    = clin$patient,
  sample_type= clin$sample_type,
  histology  = clin$histological_type,
  hist_group = clin$hist_group,
  age        = suppressWarnings(as.numeric(clin$age_at_initial_pathologic_diagnosis)),
  stage      = clin$clinical_stage,
  grade      = clin$neoplasm_histologic_grade,
  OS         = clin$OS,
  OS.time    = clin$OS.time,
  PRMT2      = as.numeric(expr["PRMT2", common]),
  stringsAsFactors = FALSE
)
for (nm in names(scores)) {
  cohort[[paste0("score_", nm)]] <- scores[[nm]]$score
}
attr_scores_n <- sapply(scores, function(x) x$n)

write.table(cohort, out_tab, sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 构成计数 ----
sink(out_cnt)
cat("=== 表达矩阵匹配样本数:", nrow(cohort), "===\n\n")
cat("--- sample_type ---\n"); print(table(cohort$sample_type, useNA = "ifany"))
cat("\n--- hist_group（全部样本）---\n"); print(table(cohort$hist_group, useNA = "ifany"))
cat("\n--- 肿瘤内 hist_group ---\n")
print(table(cohort$hist_group[cohort$sample_type != "Solid Tissue Normal"], useNA = "ifany"))
cat("\n--- 生存完整度（原发肿瘤）---\n")
tum <- cohort[cohort$sample_type == "Primary Tumor", ]
print(table(tum$OS, useNA = "ifany"))
cat("OS.time 非空:", sum(!is.na(tum$OS.time)), "/", nrow(tum), "\n")
cat("\n--- 程序集可用基因数 ---\n"); print(attr_scores_n)
cat("\n--- PRMT2 表达分布（log2 标准化尺度）---\n")
print(summary(cohort$PRMT2))
sink()

message("cohort written: ", out_tab)
