## --------------------------------------------------------------

## 07.GSE44001_analysis.R
## 外部混合早期宫颈癌队列 GSE44001（DFS 终点）PRMT2 生存复核
## 口径：PRMT2 连续变量进 Cox；中位分割仅作可视化；结果阴阳如实报告
## 注意：该队列无组织学亚型字段，为鳞/腺混合，终点为 DFS（复发），非 OS，
##       不能作为宫颈腺癌专属预后证据，仅作混合宫颈探索性参照。

suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(patchwork)
})

dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
f <- file.path(dir, "data", "external", "GSE44001_series_matrix.txt.gz")
lin <- readLines(gzfile(f), warn = FALSE)

clean <- function(x) gsub('^"|"$', '', x)

meta_row <- function(prefix) {
  hit <- lin[grepl(paste0("^", prefix), lin)]
  stopifnot(length(hit) == 1)
  clean(strsplit(hit, "\t")[[1]][-1])  # 去掉行名单元格 + 逐条去引号
}

titles <- meta_row("!Sample_title")
gsms   <- meta_row("!Sample_geo_accession")

## 四条 characteristics 行按关键词归位
char_rows <- lin[grepl("^!Sample_characteristics_ch1", lin)]
parse_char <- function(rows, key) {
  row <- rows[grepl(paste0('"', key, ":"), rows, fixed = TRUE)][1]
  v <- strsplit(row, "\t")[[1]][-1]
  v <- clean(v)
  sapply(strsplit(v, ": "), function(x) x[length(x)])
}
stage    <- parse_char(char_rows, "Stage")
diam     <- parse_char(char_rows, "largest diameter")
dfs_mo   <- parse_char(char_rows, "disease_free_survival_(dfs)_(months)")
dfs_stat <- parse_char(char_rows, "status_of_dfs")

## 患者号：title 前缀（去掉末尾 _A…_L 后缀）
pid <- sub("_[A-Z]$", "", titles)

## 表达矩阵：只取 PRMT2 三个探针
prmt2_probes <- c("ILMN_2259119", "ILMN_2393544", "ILMN_1675038")
beg <- grep("^!series_matrix_table_begin", lin)
end <- grep("^!series_matrix_table_end", lin)
expr_vals <- vector("list", length(prmt2_probes)); names(expr_vals) <- prmt2_probes
for (i in (beg + 1):(end - 1)) {
  parts <- strsplit(lin[i], "\t")[[1]]
  id <- clean(parts[1])
  if (id %in% prmt2_probes) expr_vals[[id]] <- as.numeric(parts[-1])
}
stopifnot(all(sapply(expr_vals, length) == length(gsms)))
prmt2_sample <- rowMeans(do.call(rbind, expr_vals), na.rm = TRUE)

meta <- data.frame(
  gsm = gsms, title = titles, pid = pid,
  stage = stage, diameter = suppressWarnings(as.numeric(diam)),
  dfs_months = suppressWarnings(as.numeric(dfs_mo)),
  status = suppressWarnings(as.integer(dfs_stat)),
  PRMT2 = prmt2_sample, stringsAsFactors = FALSE
)

## 审计：同一数字前缀下临床信息是否一致（判断前缀是否为患者主键）
conflict <- list()
for (p in unique(meta$pid)) {
  sub <- meta[meta$pid == p, ]
  if (nrow(sub) > 1) {
    if (length(unique(sub$stage)) > 1) conflict[[length(conflict)+1]] <- c(p, "stage")
    if (length(unique(sub$dfs_months)) > 1) conflict[[length(conflict)+1]] <- c(p, "dfs")
    if (length(unique(sub$status)) > 1) conflict[[length(conflict)+1]] <- c(p, "status")
  }
}

## 证据：同前缀样本的分期/DFS/状态互相不一致 → 前缀不是患者重复测量，
## 每条 GSM 为独立分析单位（300 例），不做前缀级合并。
agg <- meta[complete.cases(meta[, c("dfs_months", "status", "PRMT2")]), ]
agg$PRMT2_z <- as.numeric(scale(agg$PRMT2))

## ---- 生存建模（预设口径）----
fit_uni <- coxph(Surv(dfs_months, status) ~ PRMT2_z, data = agg)
s_uni <- summary(fit_uni)

fit_adj <- tryCatch(
  coxph(Surv(dfs_months, status) ~ PRMT2_z + diameter, data = agg),
  error = function(e) e)

## 中位分割 logrank（可视化用）
med <- median(agg$PRMT2, na.rm = TRUE)
agg$grp <- ifelse(agg$PRMT2 >= med, "High", "Low")
lr <- survdiff(Surv(dfs_months, status) ~ grp, data = agg)
lr_p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
fit_km <- survfit(Surv(dfs_months, status) ~ grp, data = agg)

hr_line <- function(s) {
  c(n = s$n, events = s$nevent,
    HR = s$coefficients["PRMT2_z", "exp(coef)"],
    lo = s$conf.int["PRMT2_z", "lower .95"],
    hi = s$conf.int["PRMT2_z", "upper .95"],
    p = s$coefficients["PRMT2_z", "Pr(>|z|)"])
}
res_uni <- hr_line(s_uni)
res_adj <- if (inherits(fit_adj, "error")) c(NA, NA, NA, NA, NA, NA) else hr_line(summary(fit_adj))

## ---- 落表 ----
write.table(agg, file.path(dir, "tables", "14.GSE44001_DFS_PRMT2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(dir, "tables", "15.GSE44001审计与生存.txt"))
cat("GSE44001（Lee YY et al. Gynecol Oncol 2013; PMID 24145113）外部复核\n")
cat("ƽ̨ GPL14951 Illumina HumanHT-12 WG-DASL V4.0 R2\n")
cat("终点：DFS（无病生存/复发），单位月；非 OS。\n")
cat("组织学：来源名全部 cervical cancer，无腺癌/鳞癌亚型字段，混合队列。\n\n")
cat("样本数（GSM，分析单位）：", nrow(meta), "\n")
cat("纳入建模样本数：", nrow(agg), "\n")
cat("DFS 事件数：", sum(agg$status), "\n")
cat("中位 DFS（月）：", median(agg$dfs_months), "\n")
cat("分期分布：\n"); print(table(agg$stage, useNA = "ifany"))
cat("最大径(cm)：中位 ", median(agg$diameter, na.rm = TRUE),
    " 范围 ", range(agg$diameter, na.rm = TRUE), "\n")
cat("同一数字前缀内临床信息不一致的前缀数：", length(conflict),
    "（前缀非患者主键，每条 GSM 独立建模）\n")
if (length(conflict) > 0) print(do.call(rbind, conflict))
cat("\nPRMT2 探针：", paste(prmt2_probes, collapse = ", "), "\n\n")

cat("== 单因素 Cox（PRMT2 标准化连续值）==\n")
cat("n=", res_uni["n"], " events=", res_uni["events"],
    " HR=", round(res_uni["HR"], 3),
    " 95%CI ", round(res_uni["lo"], 3), "-", round(res_uni["hi"], 3),
    " p=", signif(res_uni["p"], 3), "\n")
cat("\n== 多因素 Cox（校正肿瘤最大径；分期事件稀疏存在分离，未纳入）==\n")
if (inherits(fit_adj, "error")) {
  cat("模型未收敛/失败：", fit_adj$message, "\n")
} else {
  cat("n=", res_adj["n"], " events=", res_adj["events"],
      " HR=", round(res_adj["HR"], 3),
      " 95%CI ", round(res_adj["lo"], 3), "-", round(res_adj["hi"], 3),
      " p=", signif(res_adj["p"], 3), "\n")
  print(summary(fit_adj)$coefficients)
}
cat("\n== 中位分割 KM logrank（仅可视化）==\n")
cat("High/Low n：", sum(agg$grp == "High"), "/", sum(agg$grp == "Low"),
    " logrank p=", signif(lr_p, 3), "\n")
sink()

## ---- KM 图（Nature 风，黑白友好）----
p <- ggsurvplot <- NULL
km_df <- data.frame(time = fit_km$time, surv = fit_km$surv,
                    lower = fit_km$lower, upper = fit_km$upper,
                    grp = sub("^grp=", "", rep(names(fit_km$strata), fit_km$strata)))
p <- ggplot(km_df, aes(time, surv, color = grp, fill = grp)) +
  geom_step(linewidth = 0.7) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
  scale_color_manual(values = c("High" = "#C0392B", "Low" = "#2C3E50"), name = "PRMT2") +
  scale_fill_manual(values = c("High" = "#C0392B", "Low" = "#2C3E50"), guide = "none") +
  labs(x = "DFS time (months)", y = "Disease-free survival",
       title = sprintf("GSE44001 mixed cervical cancer (DFS), logrank p=%.3f", lr_p)) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), plot.title = element_text(size = 10),
        legend.position = "right")
ggsave(file.path(dir, "figs", "07.GSE44001_DFS_KM.pdf"), p, width = 5, height = 4, dpi = 300)
ggsave(file.path(dir, "figs", "07.GSE44001_DFS_KM.png"), p, width = 5, height = 4, dpi = 300)

cat("DONE. patients=", nrow(agg), " events=", sum(agg$status),
    " uni HR=", round(res_uni["HR"], 3), " p=", signif(res_uni["p"], 3), "\n")
