## --------------------------------------------------------------

## 01.patient_level_PRMT2.R
## 患者（orig.ident）× T 亚群层面的 PRMT2 表达 / 检出 / 细胞数 / ADC vs Control 效应量与 CI
## 输入：data/Seurat.Tsub.Rdata（24,473 T 细胞，log-normalized data 层）——只读，不回写
## 输出：18.患者级PRMT2核查/tables 与 figs
## 口径：
##   - 患者 = orig.ident（6 ADC / 4 Control）；Type=Treat 记为 ADC
##   - 表达：该患者×亚群内全部细胞的 mean log-normalized expression（含未检出 0）
##   - 检出比例：PRMT2>0 细胞数 / 该患者×亚群细胞数
##   - 效应量：患者 pseudobulk 均值的组间差（ADC−Control），Welch 95% CI；另附 Cohen d
##   - 亚群内 n<10 细胞的格子不进入组间检验，仅保留描述计数表

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析"
setwd(workDir)
OUT <- "18.患者级PRMT2核查"
dir.create(file.path(OUT, "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT, "figs"),   showWarnings = FALSE, recursive = TRUE)

load("data/Seurat.Tsub.Rdata")
stopifnot(exists("t_sub"))

## ---------- 1. 程序基因集（四个方向） ----------
sets <- list(
  cytotoxic    = c("GZMB","GZMA","GZMH","GZMK","PRF1","NKG7","GNLY","CTSW","KLRD1","GZMM"),
  activation   = c("CD69","ICOS","IL2RA","HLA-DRA","TNFRSF4","TNFRSF9","CD44"),
  chronic      = c("PDCD1","LAG3","HAVCR2","CTLA4","TIGIT","TOX","CXCL13","ENTPD1","EOMES"),
  proliferation= c("MKI67","TOP2A","PCNA","STMN1","MCM2","MCM4","MCM6","CDK1","CCNB1","UBE2C","TYMS","RRM2")
)
sets <- lapply(sets, function(g) g[g %in% rownames(t_sub)])
sink(file.path(OUT, "tables", "program_gene_sets.txt"))
for (nm in names(sets)) cat(sprintf("%s\t%s\n", nm, paste(sets[[nm]], collapse = ",")))
sink()

PRMT2 <- "PRMT2"
genes_need <- unique(c(PRMT2, unlist(sets)))
expr <- as.matrix(GetAssayData(t_sub, assay = "RNA", layer = "data")[genes_need, , drop = FALSE])

md <- t_sub@meta.data
md$patient <- as.character(md$orig.ident)
md$group   <- ifelse(as.character(md$Type) == "Treat", "ADC", "Control")
md$Tsub    <- as.character(md$Tsub)
md$nCount  <- as.numeric(md$nCount_RNA)
md$nFeature<- as.integer(md$nFeature_RNA)

## 细胞级程序评分：集内基因 log-normalized 表达的算术平均
score_cell <- sapply(sets, function(g) colMeans(expr[g, , drop = FALSE]))
rownames(score_cell) <- colnames(t_sub)

tsub_levels <- c("CD4_M", "Treg", "CD8_EM", "CD8_ET",
                  "CD8_cytotoxic", "CD8_M", "CD8_exhausted")

## ---------- 2. 患者 × 亚群 汇总长表 ----------
split_cells <- split(seq_len(nrow(md)), list(md$patient, md$Tsub), drop = TRUE)
rows <- lapply(names(split_cells), function(nm) {
  ix <- split_cells[[nm]]
  d <- md[ix, ]
  g <- d$group[1]; sub <- d$Tsub[1]; pat <- d$patient[1]
  v <- expr[PRMT2, ix]
  data.frame(
    patient = pat, group = g, Tsub = sub,
    n_cells = length(ix),
    n_prmt2_pos = sum(v > 0),
    pct_detected = 100 * mean(v > 0),
    mean_log_expr = mean(v),
    mean_log_expr_pos = if (any(v > 0)) mean(v[v > 0]) else NA_real_,
    median_nCount = median(d$nCount),
    median_nFeature = median(d$nFeature),
    pct_mt = mean(d$percent.mt),
    score_cytotoxic = mean(score_cell[ix, "cytotoxic"]),
    score_activation = mean(score_cell[ix, "activation"]),
    score_chronic = mean(score_cell[ix, "chronic"]),
    score_proliferation = mean(score_cell[ix, "proliferation"]),
    stringsAsFactors = FALSE)
})
pat_tsub <- do.call(rbind, rows)
pat_tsub$Tsub <- factor(pat_tsub$Tsub, levels = tsub_levels)
pat_tsub <- pat_tsub[order(pat_tsub$group, pat_tsub$patient, pat_tsub$Tsub), ]
write.table(pat_tsub, file.path(OUT, "tables", "01.患者×亚群_PRMT2与程序评分.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## 患者整体（跨亚群合并）一行/患者，供 ALL 口径组间比较
pat_all <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$patient), function(ix) {
  d <- md[ix, ]; v <- expr[PRMT2, ix]
  data.frame(patient = d$patient[1], group = d$group[1],
             n_cells = length(ix), n_prmt2_pos = sum(v > 0),
             pct_detected = 100 * mean(v > 0), mean_log_expr = mean(v),
             median_nCount = median(d$nCount), median_nFeature = median(d$nFeature),
             pct_mt = mean(d$percent.mt),
             score_cytotoxic = mean(score_cell[ix, "cytotoxic"]),
             score_activation = mean(score_cell[ix, "activation"]),
             score_chronic = mean(score_cell[ix, "chronic"]),
             score_proliferation = mean(score_cell[ix, "proliferation"]),
             stringsAsFactors = FALSE)
}))

## ---------- 3. 患者构成表：Treg / 耗竭样 CD8，分母写清 ----------
pat_rows <- lapply(split(seq_len(nrow(md)), md$patient), function(ix) {
  d <- md[ix, ]
  tsub <- d$Tsub
  n_tot <- length(ix)
  n_treg <- sum(tsub == "Treg")
  n_exh  <- sum(tsub == "CD8_exhausted")
  n_cd4  <- sum(tsub %in% c("CD4_M", "Treg"))
  n_cd8  <- sum(tsub %in% c("CD8_EM","CD8_ET","CD8_cytotoxic","CD8_M","CD8_exhausted"))
  data.frame(patient = d$patient[1], group = d$group[1], n_T_total = n_tot,
             n_Treg = n_treg, pct_Treg_allT = 100 * n_treg / n_tot,
             n_CD4_lineage = n_cd4, pct_Treg_CD4 = 100 * n_treg / n_cd4,
             n_exhausted = n_exh, pct_exh_allT = 100 * n_exh / n_tot,
             n_CD8_lineage = n_cd8, pct_exh_CD8 = 100 * n_exh / n_cd8,
             stringsAsFactors = FALSE)
})
pat_comp <- do.call(rbind, pat_rows)
pat_comp <- pat_comp[order(pat_comp$group, pat_comp$patient), ]
write.table(pat_comp, file.path(OUT, "tables", "02.患者_Treg与耗竭CD8构成.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("=== patient composition ===\n"); print(pat_comp, row.names = FALSE)

## ---------- 4. ADC vs Control 效应量（患者 pseudobulk，Welch CI） ----------
welch <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 3 || n2 < 3) return(c(diff=NA, lo=NA, hi=NA, p=NA, d=NA, n1=n1, n2=n2,
                                 mean_ADC=NA, mean_Control=NA))
  v1 <- var(x); v2 <- var(y); m1 <- mean(x); m2 <- mean(y)
  se <- sqrt(v1/n1 + v2/n2)
  df <- (v1/n1 + v2/n2)^2 / ((v1/n1)^2/(n1-1) + (v2/n2)^2/(n2-1))
  tc <- qt(0.975, df)
  p <- tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)
  sp <- sqrt(((n1-1)*v1 + (n2-1)*v2) / (n1+n2-2))
  d <- (m1 - m2) / sp
  c(diff = m1 - m2, lo = (m1-m2) - tc*se, hi = (m1-m2) + tc*se,
    p = p, d = d, n1 = n1, n2 = n2, mean_ADC = m1, mean_Control = m2)
}

eff_rows <- list()
scopes <- c("ALL", tsub_levels)
for (sc in scopes) {
  d <- if (sc == "ALL") pat_all else pat_tsub[pat_tsub$Tsub == sc, ]
  d <- d[d$n_cells >= 10, ]
  a_expr <- d$mean_log_expr[d$group == "ADC"]
  c_expr <- d$mean_log_expr[d$group == "Control"]
  a_pct  <- d$pct_detected[d$group == "ADC"]
  c_pct  <- d$pct_detected[d$group == "Control"]
  we <- welch(a_expr, c_expr); wp <- welch(a_pct, c_pct)
  eff_rows[[length(eff_rows)+1]] <- data.frame(
    scope = sc,
    expr_n_ADC = we["n1"], expr_n_Control = we["n2"],
    expr_mean_ADC = we["mean_ADC"], expr_mean_Control = we["mean_Control"],
    expr_diff = we["diff"], expr_ci_lo = we["lo"], expr_ci_hi = we["hi"],
    expr_cohend = we["d"], expr_p = we["p"],
    pct_n_ADC = wp["n1"], pct_n_Control = wp["n2"],
    pct_mean_ADC = wp["mean_ADC"], pct_mean_Control = wp["mean_Control"],
    pct_diff_pp = wp["diff"], pct_ci_lo = wp["lo"], pct_ci_hi = wp["hi"],
    pct_p = wp["p"], stringsAsFactors = FALSE)
}
eff <- do.call(rbind, eff_rows)
eff$expr_FDR <- p.adjust(eff$expr_p, method = "BH")
eff$pct_FDR  <- p.adjust(eff$pct_p,  method = "BH")
write.table(eff, file.path(OUT, "tables", "03.亚群_ADC_vs_Control_效应量CI.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== effect size ===\n"); print(eff, row.names = FALSE)

## ---------- 5. 亚群内 PRMT2 ↔ 程序评分关联（连续变量，不切高低） ----------
## 主口径：患者×亚群 pseudobulk，Spearman；探索性 lm 校正 log10 深度与检出率
prog_cols <- c("score_cytotoxic", "score_activation", "score_chronic", "score_proliferation")
assoc_rows <- list()
for (sub in tsub_levels) {
  d <- pat_tsub[pat_tsub$Tsub == sub & pat_tsub$n_cells >= 10, ]
  if (nrow(d) < 6) next
  for (pc in prog_cols) {
    rho <- suppressWarnings(cor.test(d$mean_log_expr, d[[pc]], method = "spearman",
                                     exact = FALSE))
    fit <- tryCatch(lm(as.formula(paste(pc, "~ mean_log_expr + log10(median_nCount) + pct_detected")),
                       data = d), error = function(e) NULL)
    beta <- NA_real_; bp <- NA_real_
    if (!is.null(fit)) {
      co <- coef(summary(fit))
      beta <- co["mean_log_expr", "Estimate"]; bp <- co["mean_log_expr", "Pr(>|t|)"]
    }
    assoc_rows[[length(assoc_rows)+1]] <- data.frame(
      Tsub = sub, program = pc, n_patient = nrow(d),
      spearman_rho = unname(rho$estimate), spearman_p = rho$p.value,
      lm_beta_depth_adj = beta, lm_p = bp, stringsAsFactors = FALSE)
  }
}
assoc <- do.call(rbind, assoc_rows)
assoc$spearman_FDR <- p.adjust(assoc$spearman_p, method = "BH")
write.table(assoc, file.path(OUT, "tables", "04.亚群内_PRMT2与程序评分_患者级关联.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## 细胞级敏感性（注明：存在伪重复，仅作参考）
cell_rows <- list()
for (sub in tsub_levels) {
  ix <- which(md$Tsub == sub)
  if (length(ix) < 100) next
  pr <- expr[PRMT2, ix]
  for (pc in prog_cols) {
    pc_base <- sub("score_", "", pc)
    sc <- score_cell[ix, pc_base]
    rho <- suppressWarnings(cor.test(pr, sc, method = "spearman", exact = FALSE))
    cell_rows[[length(cell_rows)+1]] <- data.frame(
      Tsub = sub, program = pc, n_cells = length(ix),
      spearman_rho = unname(rho$estimate), spearman_p = rho$p.value,
      stringsAsFactors = FALSE)
  }
}
cell_assoc <- do.call(rbind, cell_rows)
write.table(cell_assoc, file.path(OUT, "tables", "05.细胞级关联_敏感性参考.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== DONE ===\n")
