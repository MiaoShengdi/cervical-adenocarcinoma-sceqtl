## --------------------------------------------------------------

########################################################################
# 03_tsub_panels_v2.R —— 按审稿意见重做 T 细胞面板
#   Fig4A 逐供者亚群比例（每样本一点）
#   Fig4B 候选基因点图（不变，重出）
#   Fig4C Δ表达热图：改为供者层面 Wilcoxon + BH（不再用细胞层面伪重复）
# 附：01_data/pseudobulk_donor_mean.csv、gene_expr_stats_donor.csv
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(tidyr); library(dplyr)
})

e <- new.env()
load("E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析/data/Seurat.Tsub.Rdata", envir = e)
o <- e$t_sub
o$Tsub  <- factor(as.character(o$Tsub), levels = names(pal_tsub))
o$group <- factor(as.character(o$Type), levels = c("Control", "Treat"),
                  labels = c("Control", "ADC"))
o$donor <- factor(as.character(o$orig.ident))
cat("cells:", ncol(o), " donors:", nlevels(o$donor), "\n")
print(table(o$donor, o$group))

subsets <- names(pal_tsub)
genes_all <- c("PRMT2", "SERPINB6", "CMTM8", "CFL2", "COL18A1",
               "SLC44A4", "ATP6V1G2", "HLA-G", "HCG27", "A2M-AS1")
genes_all <- genes_all[genes_all %in% rownames(o)]
expr <- as.matrix(GetAssayData(o, layer = "data")[genes_all, , drop = FALSE])

## ---------------- 供者 × 亚群 平均表达 ----------------
donor_mean <- expand.grid(donor = levels(o$donor), subset = subsets,
                          gene = genes_all, stringsAsFactors = FALSE)
donor_mean$mean_expr <- NA_real_
donor_mean$pct_expr  <- NA_real_
donor_mean$n_cells   <- 0L
for (i in seq_len(nrow(donor_mean))) {
  idx <- as.character(o$donor) == donor_mean$donor[i] &
         as.character(o$Tsub) == donor_mean$subset[i]
  if (!any(idx)) next
  v <- expr[donor_mean$gene[i], idx]
  donor_mean$mean_expr[i] <- mean(v)
  donor_mean$pct_expr[i]  <- 100 * mean(v > 0)
  donor_mean$n_cells[i]   <- sum(idx)
}
donor_mean$group <- ifelse(grepl("^Control", donor_mean$donor), "Control", "ADC")
write.csv(donor_mean, "01_data/pseudobulk_donor_mean.csv", row.names = FALSE)

## ---------------- 供者层面检验 ----------------
test_one <- function(g, ss) {
  if (ss == "ALL") {
    d <- do.call(rbind, lapply(subsets, function(s) {
      x <- donor_mean[donor_mean$gene == g & donor_mean$subset == s, ]
      x$w <- x$n_cells
      x
    }))
    d <- d[d$n_cells >= 5, ]
    d <- d %>% group_by(donor, group) %>%
      summarise(mean_expr = weighted.mean(mean_expr, w), .groups = "drop")
    d$donor <- as.character(d$donor)
  } else {
    d <- donor_mean[donor_mean$gene == g & donor_mean$subset == ss &
                    donor_mean$n_cells >= 10, ]
  }
  if (nrow(d) < 6 || min(table(d$group)) < 3) return(NULL)
  p <- suppressWarnings(wilcox.test(mean_expr ~ group, data = d, exact = TRUE)$p.value)
  data.frame(gene = g, subset = ss,
             delta = mean(d$mean_expr[d$group == "ADC"]) -
                     mean(d$mean_expr[d$group == "Control"]),
             p_donor = p, n_donor = nrow(d),
             n_Control = sum(d$group == "Control"), n_ADC = sum(d$group == "ADC"))
}
res_list <- list()
for (g in genes_all) for (ss in c("ALL", subsets)) {
  r <- test_one(g, ss)
  if (!is.null(r)) res_list[[length(res_list) + 1]] <- r
}
res <- do.call(rbind, res_list)
res$FDR_donor <- p.adjust(res$p_donor, method = "BH")
write.csv(res, "01_data/gene_expr_stats_donor.csv", row.names = FALSE)
cat("\n--- donor-level tests ---\n")
print(res[res$gene %in% c("PRMT2","SERPINB6","CMTM8"), ])

## ---------------- Fig4A 逐供者组成 ----------------
tb <- as.data.frame(table(o$donor, o$Tsub))
colnames(tb) <- c("donor", "Tsub", "n")
tb <- tb %>% group_by(donor) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
tb$group <- ifelse(grepl("^Control", tb$donor), "Control", "ADC")
tb$Tsub <- factor(tb$Tsub, levels = rev(names(pal_tsub)))
write.csv(tb, "01_data/tsub_counts_donor.csv", row.names = FALSE)

pA <- ggplot(tb, aes(x = Tsub, y = pct, colour = group)) +
  geom_boxplot(aes(group = Tsub), width = 0.52, outlier.shape = NA,
               fill = NA, colour = "grey55", linewidth = 0.25, size = 0.2) +
  geom_point(aes(fill = group), shape = 21, size = 1.25, stroke = 0.22,
             position = position_jitter(width = 0.14, height = 0, seed = 1)) +
  scale_fill_manual(values = c(Control = pal_group[["Control"]],
                               ADC = pal_group[["ADC"]]), name = NULL) +
  scale_colour_manual(values = c(Control = pal_group[["Control"]],
                                 ADC = pal_group[["ADC"]]), guide = "none") +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100),
                     expand = expansion(mult = c(0.02, 0.04))) +
  scale_x_discrete(labels = tsub_disp[levels(tb$Tsub)]) +
  labs(x = NULL, y = "Cells within T compartment (%)") +
  theme_mdpi(6.2, legend = "top") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 5.4),
        legend.key.size = unit(2.2, "mm"),
        legend.text = element_text(size = 5.0),
        legend.title = element_blank(),
        legend.position = c(0.02, 0.99),
        legend.justification = c(0, 1),
        legend.direction = "horizontal")
save_panel(pA, "Fig4A_composition_donor", w = 60, h = 62)

## ---------------- Fig4B 点图 ----------------
genes_dot <- c("PRMT2", "SERPINB6", "CMTM8", "CFL2", "COL18A1")
dot <- expand.grid(gene = genes_dot, subset = subsets, stringsAsFactors = FALSE)
dot$pct <- NA; dot$avg <- NA
for (i in seq_len(nrow(dot))) {
  idx <- as.character(o$Tsub) == dot$subset[i]
  v <- expr[dot$gene[i], idx]
  dot$avg[i] <- mean(v); dot$pct[i] <- 100 * mean(v > 0)
}
dot$gene <- factor(dot$gene, levels = rev(genes_dot))
dot$subset <- factor(dot$subset, levels = subsets)
dot$avg_sc <- ave(dot$avg, dot$gene, FUN = function(x) {
  r <- range(x); if (diff(r) < 1e-9) rep(0, length(x)) else (x - r[1]) / diff(r)
})
pB <- ggplot(dot, aes(subset, gene)) +
  geom_point(aes(size = pct, colour = avg_sc)) +
  scale_size_area(max_size = 3.6, breaks = c(5, 20, 40), name = "% expressed") +
  scale_colour_gradientn(colours = col_seq_teal, name = "Scaled mean\nexpression") +
  scale_x_discrete(labels = tsub_disp[subsets]) +
  labs(x = NULL, y = NULL) +
  theme_mdpi(6.6) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.9),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.35),
        legend.key.height = unit(2.4, "mm"),
        legend.text = element_text(size = 5.0),
        legend.title = element_text(size = 5.4))
save_panel(pB, "Fig4B_dotplot", w = 56, h = 62)

## ---------------- Fig4C Δ 热图（供者层面） ----------------
hm <- res
hm$subset <- factor(hm$subset, levels = c("ALL", subsets))
hm$gene <- factor(hm$gene, levels = rev(genes_all))
hm$star <- cut(hm$FDR_donor, c(-Inf, 0.001, 0.01, 0.05, Inf),
               labels = c("***", "**", "*", ""))
pC <- ggplot(hm, aes(subset, gene)) +
  geom_tile(aes(fill = delta), colour = "grey88", linewidth = 0.3) +
  geom_text(aes(label = star), size = 1.8, family = FONT, vjust = 0.78) +
  scale_fill_gradient2(low = col_div[["low"]], mid = col_div[["mid"]],
                       high = col_div[["high"]], midpoint = 0,
                       name = "\u0394 mean log\nexpression") +
  scale_x_discrete(labels = c("ALL", tsub_disp[subsets])) +
  labs(x = NULL, y = NULL) +
  theme_mdpi(7) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.7),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = unit(2.4, "mm"))
save_panel(pC, "Fig4C_heatmap_donor", w = 50, h = 62)

## ---------------- 补充：逐供者表达条带 ----------------
pd <- donor_mean[donor_mean$gene %in% genes_dot & donor_mean$n_cells >= 10, ]
pd$gene <- factor(pd$gene, levels = genes_dot)
pd$subset <- factor(pd$subset, levels = subsets)
pd$group <- factor(pd$group, levels = c("Control", "ADC"))
pD <- ggplot(pd, aes(x = subset, y = mean_expr, colour = group)) +
  geom_point(size = 0.9, alpha = 0.95,
             position = position_jitter(width = 0.16, height = 0, seed = 7)) +
  stat_summary(aes(group = subset), fun = median, geom = "crossbar",
               width = 0.42, colour = "grey40", linewidth = 0.25, size = 0.2) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = c(Control = pal_group[["Control"]],
                                 ADC = pal_group[["ADC"]]), name = NULL) +
  scale_x_discrete(labels = tsub_disp[subsets]) +
  labs(x = NULL, y = "Mean log-normalised expression") +
  theme_mdpi(6.4, legend = "top") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 4.8),
        strip.text = element_text(size = 5.8, face = "bold"),
        panel.spacing.x = unit(1.2, "mm"),
        legend.text = element_text(size = 5.2))
save_panel(pD, "FigS4_expr_by_donor", w = 170, h = 44, dir = "04_supplementary")

cat("done\n")
