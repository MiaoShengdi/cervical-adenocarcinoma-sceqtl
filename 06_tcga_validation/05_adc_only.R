## --------------------------------------------------------------

## 05.ADC_only.R — 仅宫颈腺癌（ADC）口径的 PRMT2 复核
## 纳入：双来源一致的 ADC 主组；黏液腺癌作敏感性；SCC/ADS/子宫内膜样/不一致/转移全部排除出推断
dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
suppressPackageStartupMessages({ library(dplyr); library(survival); library(ggplot2) })

cohort <- read.delim(file.path(dir, "tables", "01.TCGA_CESC_cohort_PRMT2.tsv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
conc <- read.delim(file.path(dir, "tables", "07b.双来源诊断对照_终分组.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)

dat <- merge(cohort, conc[, c("sampleID", "final_group", "gdc_dx", "xena_hist")],
             by = "sampleID", all.x = TRUE)

adc <- dat %>% filter(final_group == "ADC", sample_type == "Primary Tumor")
adc_fam <- dat %>% filter(final_group %in% c("ADC", "ADC_mucinous"),
                          sample_type == "Primary Tumor")
norm <- dat %>% filter(sample_type == "Solid Tissue Normal")

message("ADC main=", nrow(adc), " ADC family=", nrow(adc_fam), " normal=", nrow(norm))

## ---------- 统计辅助 ----------
cmp_stats <- function(x, y, label) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  n1 <- length(x); n2 <- length(y)
  tt <- t.test(x, y)
  sp <- sqrt(((n1-1)*var(x) + (n2-1)*var(y))/(n1+n2-2))
  wt <- tryCatch(wilcox.test(x, y, exact = FALSE)$p.value, error = function(e) NA_real_)
  data.frame(comparison = label, n_tumor = n1, n_normal = n2,
             mean_tumor = mean(x), mean_normal = mean(y), mean_diff = mean(x)-mean(y),
             ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
             welch_p = tt$p.value, cohens_d = (mean(x)-mean(y))/sp,
             wilcox_p = wt, stringsAsFactors = FALSE)
}

res_cmp <- bind_rows(
  cmp_stats(adc$PRMT2, norm$PRMT2, "ADC vs Normal"),
  cmp_stats(adc_fam$PRMT2, norm$PRMT2, "ADC family (ADC+mucinous) vs Normal")
)
write.table(res_cmp, file.path(dir, "tables", "10.ADC组间比较_PRMT2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- ADC 内部：年龄/分级/分期 ----------
age_cor <- cor.test(adc$PRMT2, adc$age, method = "spearman", use = "complete.obs")
grade_num <- suppressWarnings(as.numeric(gsub("G", "", adc$grade)))
gkeep <- !is.na(grade_num) & grade_num %in% 1:4
grade_cor <- if (sum(gkeep) >= 4)
  cor.test(adc$PRMT2[gkeep], grade_num[gkeep], method = "spearman") else NULL

## ---------- ADC 生存 ----------
sv <- adc %>% filter(!is.na(OS.time), !is.na(OS), OS.time > 0)
sv$zPRMT2 <- as.numeric(scale(sv$PRMT2))
cox_adc <- tryCatch({
  c <- coxph(Surv(OS.time, OS) ~ zPRMT2, data = sv); s <- summary(c)
  data.frame(stratum = "ADC main", n = nrow(sv), events = sum(sv$OS),
             HR = s$coefficients[1,"exp(coef)"], ci_low = s$conf.int[1,"lower .95"],
             ci_high = s$conf.int[1,"upper .95"], p = s$coefficients[1,"Pr(>|z|)"],
             stringsAsFactors = FALSE)
}, error = function(e) data.frame(stratum = "ADC main", n = nrow(sv),
  events = sum(sv$OS), HR = NA, ci_low = NA, ci_high = NA, p = NA))

med <- median(sv$PRMT2)
sv$group <- ifelse(sv$PRMT2 >= med, "High", "Low")
lr <- survdiff(Surv(OS.time, OS) ~ group, data = sv)
lr_p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
cox_adc$logrank_median_split_p <- lr_p

sv_fam <- adc_fam %>% filter(!is.na(OS.time), !is.na(OS), OS.time > 0)
sv_fam$zPRMT2 <- as.numeric(scale(sv_fam$PRMT2))
cox_fam <- tryCatch({
  c <- coxph(Surv(OS.time, OS) ~ zPRMT2, data = sv_fam); s <- summary(c)
  data.frame(stratum = "ADC family", n = nrow(sv_fam), events = sum(sv_fam$OS),
             HR = s$coefficients[1,"exp(coef)"], ci_low = s$conf.int[1,"lower .95"],
             ci_high = s$conf.int[1,"upper .95"], p = s$coefficients[1,"Pr(>|z|)"],
             stringsAsFactors = FALSE)
}, error = function(e) data.frame(stratum = "ADC family", n = nrow(sv_fam),
  events = sum(sv_fam$OS), HR = NA, ci_low = NA, ci_high = NA, p = NA))
cox_out <- bind_rows(cox_adc, cox_fam)
write.table(cox_out, file.path(dir, "tables", "11.ADC生存分析_PRMT2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- ADC 内程序相关 ----------
prog <- c("cytotoxic", "activation", "chronic", "proliferation")
cor_one <- function(df, label) {
  do.call(bind_rows, lapply(prog, function(g) {
    cc <- cor.test(df$PRMT2, df[[paste0("score_", g)]],
                   method = "spearman", use = "complete.obs")
    data.frame(stratum = label, program = g, n = nrow(df),
               rho = unname(cc$estimate), p = cc$p.value, stringsAsFactors = FALSE)
  }))
}
cor_tab <- bind_rows(cor_one(adc, "ADC main"), cor_one(adc_fam, "ADC family"))
cor_tab$BH <- unlist(lapply(split(cor_tab, cor_tab$stratum),
                            function(d) p.adjust(d$p, method = "BH")))
write.table(cor_tab, file.path(dir, "tables", "12.ADC内_PRMT2与程序相关.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- 审计摘要 ----------
sink(file.path(dir, "tables", "13.ADC分析审计摘要.txt"))
cat("=== ADC main n=", nrow(adc), "；ADC family n=", nrow(adc_fam),
    "；Normal n=", nrow(norm), "===\n\n", sep = "")
cat("--- ADC main 样本清单 ---\n")
print(adc$sampleID)
cat("\n--- ADC 生存完整度 ---\n"); print(table(adc$OS, useNA = "ifany"))
cat("OS.time 非空:", sum(!is.na(adc$OS.time)), "/", nrow(adc), "\n")
cat("\n--- ADC 分级 ---\n"); print(table(adc$grade, useNA = "ifany"))
cat("\n--- ADC 分期 ---\n"); print(table(adc$stage, useNA = "ifany"))
cat("\n--- ADC 年龄 Spearman ---\n"); print(age_cor)
cat("\n--- ADC 分级 Spearman ---\n"); if (!is.null(grade_cor)) print(grade_cor) else cat("分级可用样本不足\n")
cat("\n--- 正常样本归属 ---\n")
print(norm[, c("sampleID", "final_group", "gdc_dx", "xena_hist")])
sink()

## ---------- 图（仅 ADC 口径）----------
## ͼ4 ADC vs Normal
fig_df <- bind_rows(
  data.frame(group = "ADC", PRMT2 = adc$PRMT2),
  data.frame(group = "Normal", PRMT2 = norm$PRMT2))
fig_df$group <- factor(fig_df$group, levels = c("Normal", "ADC"))
g4 <- ggplot(fig_df, aes(x = group, y = PRMT2, fill = group)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.6, alpha = 0.7) +
  scale_fill_manual(values = c(Normal = "grey60", ADC = "#E45756"), guide = "none") +
  scale_x_discrete(labels = c(Normal = paste0("Normal\nn=", sum(fig_df$group=="Normal")),
                              ADC = paste0("ADC\nn=", sum(fig_df$group=="ADC")))) +
  labs(x = NULL, y = "PRMT2 expression (log2 normalized)",
       title = "PRMT2 in cervical adenocarcinoma vs normal") +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(dir, "figs", "04.ADC_PRMT2_肿瘤vs正常.pdf"), g4, width = 5, height = 4.5)
ggsave(file.path(dir, "figs", "04.ADC_PRMT2_肿瘤vs正常.png"), g4, width = 5, height = 4.5, dpi = 300)

## ͼ5 ADC KM
if (nrow(sv) >= 4 && sum(sv$OS) >= 1) {
  km <- survfit(Surv(OS.time, OS) ~ group, data = sv)
  km_df <- data.frame(time = km$time, surv = km$surv,
                      group = rep(gsub("group=", "", names(km$strata)), km$strata))
  g5 <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
    geom_step(linewidth = 0.8) +
    scale_color_manual(values = c(Low = "#4C78A8", High = "#E45756")) +
    labs(x = "Time (days)", y = "Overall survival", color = "PRMT2",
         title = paste0("ADC OS by median split (logrank p=", signif(lr_p, 2), ")")) +
    theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
  ggsave(file.path(dir, "figs", "05.ADC_PRMT2_KM.pdf"), g5, width = 6, height = 4.5)
  ggsave(file.path(dir, "figs", "05.ADC_PRMT2_KM.png"), g5, width = 6, height = 4.5, dpi = 300)
}

## 图6 ADC 程序相关
plots <- lapply(prog, function(g) {
  d <- cor_tab[cor_tab$stratum == "ADC main" & cor_tab$program == g, ]
  ggplot(adc, aes(x = PRMT2, y = .data[[paste0("score_", g)]])) +
    geom_point(size = 1.5, alpha = 0.7, color = "#E45756") +
    geom_smooth(method = "lm", se = TRUE, color = "#4C78A8", linewidth = 0.7) +
    labs(x = "PRMT2", y = g, title = paste0("rho=", signif(d$rho, 2),
         ", p=", signif(d$p, 2))) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
})
if (requireNamespace("patchwork", quietly = TRUE)) {
  g6 <- patchwork::wrap_plots(plots, nrow = 2)
} else g6 <- do.call(gridExtra::grid.arrange, c(plots, nrow = 2))
ggsave(file.path(dir, "figs", "06.ADC_PRMT2与程序相关.pdf"), g6, width = 8, height = 6)
ggsave(file.path(dir, "figs", "06.ADC_PRMT2与程序相关.png"), g6, width = 8, height = 6, dpi = 300)

message("ADC-only analysis done.")
