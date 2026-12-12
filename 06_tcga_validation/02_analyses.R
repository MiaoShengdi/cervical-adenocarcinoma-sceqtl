## --------------------------------------------------------------

## 02.analyses.R — PRMT2 在 TCGA-CESC 的组间比较、生存与程序关联
## 输入：tables/01.TCGA_CESC_cohort_PRMT2.tsv
## 输出：tables/03 组间比较、04 生存、05 程序相关；figs/01-03

dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
cohort <- read.delim(file.path(dir, "tables", "01.TCGA_CESC_cohort_PRMT2.tsv"),
                     stringsAsFactors = FALSE, check.names = FALSE)

suppressPackageStartupMessages({
  library(dplyr); library(survival); library(ggplot2)
})
has_survminer <- requireNamespace("survminer", quietly = TRUE)

tum <- cohort %>% filter(sample_type == "Primary Tumor")
met <- cohort %>% filter(sample_type == "Metastatic")
message("primary=", nrow(tum), " metastatic=", nrow(met),
        " normal=", sum(cohort$sample_type == "Solid Tissue Normal"))

## ---------- 统计辅助 ----------
cmp_stats <- function(x, y, label) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  n1 <- length(x); n2 <- length(y)
  mx <- mean(x); my <- mean(y)
  diff <- mx - my
  tt <- t.test(x, y)
  se <- sqrt(var(x)/n1 + var(y)/n2)
  ci <- tt$conf.int
  sp <- sqrt(((n1-1)*var(x) + (n2-1)*var(y))/(n1+n2-2))
  d <- diff/sp
  wt <- tryCatch(wilcox.test(x, y, exact = FALSE)$p.value, error = function(e) NA_real_)
  data.frame(comparison = label, n_x = n1, n_y = n2,
             mean_x = mx, mean_y = my, mean_diff = diff,
             ci_low = ci[1], ci_high = ci[2], welch_p = tt$p.value,
             cohens_d = d, wilcox_p = wt, stringsAsFactors = FALSE)
}

res_cmp <- bind_rows(
  cmp_stats(tum$PRMT2,
            cohort$PRMT2[cohort$hist_group == "Normal"],
            "Primary tumor vs Normal (all tumors)"),
  cmp_stats(tum$PRMT2[tum$hist_group == "ADC"],
            tum$PRMT2[tum$hist_group == "SCC"],
            "ADC vs SCC"),
  cmp_stats(tum$PRMT2[tum$hist_group %in% c("ADC", "ADC_mucinous")],
            tum$PRMT2[tum$hist_group == "SCC"],
            "ADC family (ADC+Mucinous) vs SCC"),
  cmp_stats(tum$PRMT2[tum$hist_group == "ADC_mucinous"],
            tum$PRMT2[tum$hist_group == "SCC"],
            "ADC_mucinous vs SCC")
)
write.table(res_cmp, file.path(dir, "tables", "03.组间比较_PRMT2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- 分期 / 分级 / 年龄 ----------
stage_clean <- sub(".*Stage\\s*", "", tum$stage)
stage_clean[!stage_clean %in% c("I", "II", "III", "IV")] <- NA
tum$stage_r4 <- stage_clean
kw_stage <- kruskal.test(PRMT2 ~ stage_r4, data = tum)
cor_age <- cor.test(tum$PRMT2, tum$age, method = "spearman", use = "complete.obs")

## 分级（G1-G4 有序，剔除 GX/缺失）
grade_num <- suppressWarnings(as.numeric(gsub("G", "", tum$grade)))
keep <- !is.na(grade_num) & grade_num %in% 1:4
grade_df <- data.frame(PRMT2 = tum$PRMT2[keep], grade = factor(grade_num[keep]))
kw_grade <- kruskal.test(PRMT2 ~ grade, data = grade_df)
cor_grade <- cor.test(grade_df$PRMT2, as.numeric(as.character(grade_df$grade)),
                      method = "spearman")

## ---------- 生存 ----------
sv <- tum %>% filter(!is.na(OS.time), !is.na(OS), OS.time > 0)
sv$zPRMT2 <- as.numeric(scale(sv$PRMT2))

cox_all <- coxph(Surv(OS.time, OS) ~ zPRMT2, data = sv)
cx <- summary(cox_all)
cox_tab <- data.frame(
  stratum = "All primary tumors", n = nrow(sv), events = sum(sv$OS),
  HR = cx$coefficients[1, "exp(coef)"],
  ci_low = cx$conf.int[1, "lower .95"], ci_high = cx$conf.int[1, "upper .95"],
  p = cx$coefficients[1, "Pr(>|z|)"], stringsAsFactors = FALSE)

## 中位分组
med <- median(sv$PRMT2)
sv$group <- ifelse(sv$PRMT2 >= med, "High", "Low")
km <- survfit(Surv(OS.time, OS) ~ group, data = sv)
lr <- survdiff(Surv(OS.time, OS) ~ group, data = sv)
lr_p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)

## ADC 亚组（描述性，事件少）
sv_adc <- sv %>% filter(hist_group == "ADC")
cox_adc <- tryCatch({
  c <- coxph(Surv(OS.time, OS) ~ zPRMT2, data = sv_adc)
  s <- summary(c)
  data.frame(stratum = "ADC only", n = nrow(sv_adc), events = sum(sv_adc$OS),
             HR = s$coefficients[1, "exp(coef)"],
             ci_low = s$conf.int[1, "lower .95"], ci_high = s$conf.int[1, "upper .95"],
             p = s$coefficients[1, "Pr(>|z|)"], stringsAsFactors = FALSE)
}, error = function(e) data.frame(stratum = "ADC only", n = nrow(sv_adc),
  events = sum(sv_adc$OS), HR = NA, ci_low = NA, ci_high = NA, p = NA))

cox_tab <- bind_rows(cox_tab, cox_adc)
cox_tab$logrank_median_split_p <- c(lr_p, NA)
write.table(cox_tab, file.path(dir, "tables", "04.生存分析_PRMT2.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- 程序评分相关 ----------
prog <- c("cytotoxic", "activation", "chronic", "proliferation")
cor_one <- function(df, label) {
  do.call(bind_rows, lapply(prog, function(g) {
    cc <- cor.test(df$PRMT2, df[[paste0("score_", g)]],
                   method = "spearman", use = "complete.obs")
    data.frame(stratum = label, program = g, n = sum(!is.na(df[[paste0("score_", g)]])),
               rho = unname(cc$estimate), p = cc$p.value, stringsAsFactors = FALSE)
  }))
}
cor_tab <- bind_rows(cor_one(tum, "All primary tumors"),
                     cor_one(tum %>% filter(hist_group == "SCC"), "SCC"),
                     cor_one(tum %>% filter(hist_group == "ADC"), "ADC"))
cor_tab$BH_within_stratum <- unlist(
  lapply(split(cor_tab, cor_tab$stratum), function(d) p.adjust(d$p, method = "BH")))
write.table(cor_tab, file.path(dir, "tables", "05.PRMT2与程序评分相关.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---------- 控制台摘要 ----------
sink(file.path(dir, "tables", "06.分析运行摘要.txt"))
cat("=== 分期 Kruskal-Wallis PRMT2 ===\n"); print(kw_stage)
cat("\n=== PRMT2 与年龄 Spearman ===\n"); print(cor_age)
cat("\n=== 分期分布 ===\n"); print(table(tum$stage_r4, useNA = "ifany"))
cat("\n=== 分级分布 ===\n"); print(table(tum$grade, useNA = "ifany"))
cat("\n=== 分级 Kruskal-Wallis PRMT2（G1-G4）===\n"); print(kw_grade)
cat("\n=== PRMT2 与分级 Spearman ===\n"); print(cor_grade)
cat("\n=== 生存中位分组 n ===\n"); print(table(sv$group, sv$OS))
cat("\n=== KM 中位分割 logrank p =", lr_p, "===\n")
sink()

## ---------- ͼ ----------
col_map <- c(Normal = "grey60", SCC = "#4C78A8", ADC = "#E45756",
             ADC_mucinous = "#F58518", ADS = "#B279A2", Endometrioid = "#54A24B",
             Unknown = "grey80")

## Fig1 组间表达（Normal 置首，按预设顺序）
ord <- c("Normal", "SCC", "ADC", "ADC_mucinous", "ADS", "Endometrioid")
fig1_df <- cohort %>% filter(hist_group %in% ord)
fig1_df$hist_group <- factor(fig1_df$hist_group, levels = ord)
n_lab <- table(fig1_df$hist_group)
xlabs <- paste0(names(n_lab), "\nn=", as.integer(n_lab))
g1 <- ggplot(fig1_df, aes(x = hist_group, y = PRMT2, fill = hist_group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.6) +
  scale_fill_manual(values = col_map, guide = "none") +
  scale_x_discrete(labels = xlabs) +
  labs(x = NULL, y = "PRMT2 expression (log2 normalized)",
       title = "PRMT2 across TCGA-CESC histology groups") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(dir, "figs", "01.PRMT2_组间表达.pdf"), g1, width = 6.5, height = 4.5)
ggsave(file.path(dir, "figs", "01.PRMT2_组间表达.png"), g1, width = 6.5, height = 4.5, dpi = 300)

## Fig2 KM
km_df <- data.frame(time = km$time, surv = km$surv,
                    group = rep(gsub("group=", "", names(km$strata)), km$strata))
g2 <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
  geom_step(linewidth = 0.8) +
  scale_color_manual(values = c(Low = "#4C78A8", High = "#E45756")) +
  labs(x = "Time (days)", y = "Overall survival",
       color = "PRMT2", title = paste0("OS by median split (logrank p=",
        signif(lr_p, 2), ")")) +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(dir, "figs", "02.PRMT2_中位分组_KM.pdf"), g2, width = 6, height = 4.5)
ggsave(file.path(dir, "figs", "02.PRMT2_中位分组_KM.png"), g2, width = 6, height = 4.5, dpi = 300)

## Fig3 程序相关（全部原发肿瘤）
cor_long <- cor_tab %>% filter(stratum == "All primary tumors") %>%
  mutate(label = paste0("rho=", signif(rho, 2), ", p=", signif(p, 2)))
## 四面板程序相关
plots <- lapply(prog, function(g) {
  d <- cor_long[cor_long$program == g, ]
  ggplot(tum, aes(x = PRMT2, y = .data[[paste0("score_", g)]])) +
    geom_point(size = 1.3, alpha = 0.5, color = "#4C78A8") +
    geom_smooth(method = "lm", se = TRUE, color = "#E45756", linewidth = 0.7) +
    labs(x = "PRMT2", y = g, title = d$label) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
})
if (requireNamespace("patchwork", quietly = TRUE)) {
  g3 <- patchwork::wrap_plots(plots, nrow = 2)
} else {
  g3 <- do.call(gridExtra::grid.arrange, c(plots, nrow = 2))
}
ggsave(file.path(dir, "figs", "03.PRMT2与程序评分相关.pdf"), g3, width = 8, height = 6)
ggsave(file.path(dir, "figs", "03.PRMT2与程序评分相关.png"), g3, width = 8, height = 6, dpi = 300)

message("done.")
