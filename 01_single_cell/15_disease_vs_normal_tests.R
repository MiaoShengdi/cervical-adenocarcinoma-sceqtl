## --------------------------------------------------------------

## 13.wilcox_ADC_vs_Control.R —— 候选基因 ADC vs Control 表达量对比
## 输入：data/Seurat.Tsub.Rdata（24,473 T 细胞，log-normalized data 层）
## 两种检验口径：
##   ① 细胞级 Wilcoxon（主表，n 大但存在伪重复，只作描述性证据）
##   ② pseudobulk（按 orig.ident 样本聚合后 Wilcoxon，n = 样本数，更保守）
## 输出：
##   - tables/13.疾病组vs正常组_Wilcoxon_细胞级.txt        基因 × 范围（ALL/各亚群）细胞级检验
##   - tables/13.疾病组vs正常组_Wilcoxon_样本级.txt  同上的样本级 pseudobulk 检验
##   - figs/13.Wilcoxon热图_基因与亚群.pdf/png   Δ mean log expr 热图（标 FDR 星号）
##   - figs/13.Wilcoxon_表达率差异.pdf/png      表达率点线图（Control 空心 / ADC 实心）

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)

load("data/Seurat.Tsub.Rdata")
stopifnot(exists("t_sub"))

GENES <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2",
           "ATP6V1G2", "SLC44A4", "HLA-G", "HCG27", "A2M-AS1")
GENES <- GENES[GENES %in% rownames(t_sub)]
cat("genes used:", paste(GENES, collapse = ", "), "\n")

e  <- GetAssayData(t_sub, assay = "RNA", layer = "data")[GENES, , drop = FALSE]
e  <- as.matrix(e)
md <- t_sub@meta.data
md$Type   <- as.character(md$Type)
md$Tsub   <- as.character(md$Tsub)
md$SampleID <- as.character(md$orig.ident)

cat("=== samples per group ===\n"); print(table(md$SampleID, md$Type))

## ---------- ① 细胞级 Wilcoxon ----------
cell_rows <- list()
scopes <- c("ALL", sort(unique(md$Tsub)))
for (g in GENES) {
  v <- as.numeric(e[g, ])
  for (sc in scopes) {
    ix <- if (sc == "ALL") seq_len(nrow(md)) else which(md$Tsub == sc)
    a <- v[ix][md$Type[ix] == "Treat"]
    c_ <- v[ix][md$Type[ix] == "Control"]
    if (length(a) < 10 || length(c_) < 10) next
    p <- suppressWarnings(wilcox.test(a, c_, exact = FALSE)$p.value)
    cell_rows[[length(cell_rows) + 1]] <- data.frame(
      gene = g, scope = sc, n_ADC = length(a), n_Control = length(c_),
      mean_ADC = round(mean(a), 3), mean_Control = round(mean(c_), 3),
      delta = round(mean(a) - mean(c_), 3),
      pct_ADC = round(mean(a > 0) * 100, 2), pct_Control = round(mean(c_ > 0) * 100, 2),
      pct_delta = round(mean(a > 0) * 100 - mean(c_ > 0) * 100, 2),
      p = signif(p, 3))
  }
}
cell <- do.call(rbind, cell_rows)
cell$FDR <- signif(p.adjust(cell$p, method = "BH"), 3)
cell <- cell[order(cell$gene, match(cell$scope, scopes)), ]
write.table(cell, "tables/13.疾病组vs正常组_Wilcoxon_细胞级.txt", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== cell-level, ALL T cells ===\n")
print(cell[cell$scope == "ALL", ], row.names = FALSE)
cat("\n=== cell-level, FDR<0.05 ===\n")
print(cell[cell$FDR < 0.05, c("gene", "scope", "delta", "pct_delta", "FDR")], row.names = FALSE)

## ---------- ② pseudobulk（按样本聚合） ----------
pb_rows <- list()
for (g in GENES) {
  v <- as.numeric(e[g, ])
  for (sc in scopes) {
    ix <- if (sc == "ALL") seq_len(nrow(md)) else which(md$Tsub == sc)
    agg <- aggregate(v[ix], by = list(SampleID = md$SampleID[ix], Type = md$Type[ix]), FUN = mean)
    a <- agg$x[agg$Type == "Treat"]; c_ <- agg$x[agg$Type == "Control"]
    if (length(a) < 3 || length(c_) < 3) next
    p <- suppressWarnings(wilcox.test(a, c_, exact = FALSE)$p.value)
    pb_rows[[length(pb_rows) + 1]] <- data.frame(
      gene = g, scope = sc, n_sample_ADC = length(a), n_sample_Control = length(c_),
      pb_mean_ADC = round(mean(a), 3), pb_mean_Control = round(mean(c_), 3),
      pb_delta = round(mean(a) - mean(c_), 3),
      p_pb = signif(p, 3))
  }
}
pb <- do.call(rbind, pb_rows)
pb$FDR_pb <- signif(p.adjust(pb$p_pb, method = "BH"), 3)
write.table(pb, "tables/13.疾病组vs正常组_Wilcoxon_样本级.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== pseudobulk, ALL T cells ===\n")
print(pb[pb$scope == "ALL", ], row.names = FALSE)

## ---------- 出图 ----------
star <- function(fdr) ifelse(is.na(fdr), "", ifelse(fdr < 0.001, "***",
               ifelse(fdr < 0.01, "**", ifelse(fdr < 0.05, "*", ""))))
hm <- cell
hm$label <- paste0(sprintf("%.2f", hm$delta), star(hm$FDR))
hm$absd <- abs(hm$delta)
hm$scope <- factor(hm$scope, levels = c("ALL", sort(unique(md$Tsub))))
hm$gene  <- factor(hm$gene, levels = rev(GENES))

W <- 190 / 25.4; H <- 105 / 25.4
p1 <- ggplot(hm, aes(scope, gene)) +
  geom_tile(aes(fill = absd), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.6) +
  scale_fill_gradient(low = "grey96", high = "grey72", name = "|delta|") +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(x = NULL, y = NULL, title = "ADC - Control (mean log expr)") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.line = element_blank())
ggsave("figs/13.Wilcoxon热图_基因与亚群.pdf", p1, width = W, height = H)
ggsave("figs/13.Wilcoxon热图_基因与亚群.png", p1, width = W, height = H, dpi = 300, bg = "white")

## 表达率点线图（只取主候选）
keep <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2")
dp <- cell[cell$gene %in% keep, ]
dp2 <- rbind(
  data.frame(gene = dp$gene, scope = dp$scope, grp = "Control", pct = dp$pct_Control),
  data.frame(gene = dp$gene, scope = dp$scope, grp = "ADC",     pct = dp$pct_ADC))
dp2$scope <- factor(dp2$scope, levels = c("ALL", sort(unique(md$Tsub))))
dp2$gene  <- factor(dp2$gene, levels = keep)
p2 <- ggplot(dp2, aes(scope, pct, group = grp)) +
  geom_line(colour = "grey55", linewidth = 0.35) +
  geom_point(aes(shape = grp, fill = grp), size = 1.9, stroke = 0.4) +
  scale_shape_manual(values = c(Control = 21, ADC = 22), name = NULL) +
  scale_fill_manual(values = c(Control = "white", ADC = "grey25"), name = NULL) +
  facet_wrap(~gene, ncol = 5, scales = "free_y") +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(x = NULL, y = "Expressing cells (%)") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        legend.position = "bottom") +
  guides(fill = guide_legend(override.aes = list(size = 2.4)))
ggsave("figs/13.Wilcoxon_表达率差异.pdf", p2, width = W, height = H * 0.62)
ggsave("figs/13.Wilcoxon_表达率差异.png", p2, width = W, height = H * 0.62, dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
