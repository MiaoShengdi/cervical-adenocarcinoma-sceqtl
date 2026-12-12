## --------------------------------------------------------------

## 03.candidate_expr.R  —— Layer 2b：候选基因 × T 亚群表达核查
## 输入：Seurat.Tsub.Rdata（t_sub 已带 Tsub 标签）
## 输出：
##   - 03.候选基因_按亚群统计.txt          gene × Tsub 表达率 / 平均表达
##   - 03.候选基因_按亚群与样本统计.txt 再按 ADC / Control 分层
##   - figs/03.候选基因点图_按亚群.pdf/png  候选基因 × 亚群 DotPlot
##   - figs/03.候选基因小提琴图.pdf/png         Top 候选 VlnPlot
##
## OneK1K 亚群 → 本数据 Tsub 对齐（参考用）：
##   cd4et / cd4nc      → CD4_M
##   cd8nc / cd8s100b   → CD8_M
##   cd8et              → CD8_ET / CD8_EM
##   MR 三命中 CMTM8:   cd4et+cd4nc+cd8nc  → CD4_M + CD8_M
##   PRMT2:             cd4et+cd4nc         → CD4_M

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Tsub.Rdata")

cand <- c("CMTM8", "PRMT2", "SERPINB6", "COL18A1",
          "ATP6V1G2", "SLC44A4", "CFL2", "HLA-G")
cand <- cand[cand %in% rownames(t_sub)]
cat("=== candidates in matrix:", paste(cand, collapse = ", "), "===\n")

## ---- 取表达矩阵（log-normalized data）----
expr <- GetAssayData(t_sub, assay = "RNA", layer = "data")[cand, , drop = FALSE]
tsub <- as.character(t_sub$Tsub)
sample <- as.character(t_sub$Sample)

## ---- 长表：gene × Tsub ----
calc_stat <- function(grp) {
  split_cells <- split(seq_len(ncol(expr)), grp)
  do.call(rbind, lapply(cand, function(g) {
    do.call(rbind, lapply(names(split_cells), function(k) {
      ix <- split_cells[[k]]
      v <- expr[g, ix]
      data.frame(gene = g, Tsub = k, n = length(ix),
                 pct = round(mean(v > 0) * 100, 2),
                 avg_log = round(mean(v), 3))
    }))
  }))
}

by_tsub <- calc_stat(tsub)
write.table(by_tsub, "tables/03.候选基因_按亚群统计.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

## ---- 长表：gene × Tsub × Sample ----
grp2 <- paste(tsub, sample, sep = "||")
by_two <- calc_stat(grp2)
colnames(by_two)[colnames(by_two) == "Tsub"] <- "group"
by_two$Tsub <- sub("\\|\\|.*", "", by_two$group)
by_two$Sample <- sub(".*\\|\\|", "", by_two$group)
by_two$group <- NULL
write.table(by_two, "tables/03.候选基因_按亚群与样本统计.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("\n=== candidate expression by Tsub ===\n")
print(by_tsub, row.names = FALSE)

## ---- 宽表：pct / avg 透视（base R，避免 reshape2 依赖）----
pct_w <- xtabs(pct ~ gene + Tsub, data = by_tsub)
avg_w <- xtabs(avg_log ~ gene + Tsub, data = by_tsub)
write.table(as.data.frame.matrix(pct_w), "tables/03.候选基因_表达率_宽表.txt",
            sep = "\t", quote = FALSE, row.names = TRUE)
write.table(as.data.frame.matrix(avg_w), "tables/03.候选基因_平均表达_宽表.txt",
            sep = "\t", quote = FALSE, row.names = TRUE)

## ---- 图 1：候选基因 × 亚群 DotPlot ----
W <- 180 / 25.4; H <- 120 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

p_dot <- DotPlot(t_sub, features = cand, group.by = "Tsub") +
  coord_flip() + theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL)
ggsave("figs/03.候选基因点图_按亚群.pdf", p_dot, width = W, height = H)
ggsave("figs/03.候选基因点图_按亚群.png", p_dot, width = W, height = H,
       dpi = 300, bg = "white")

## ---- 图 2：Top 候选 VlnPlot（PRMT2 / CMTM8 / SERPINB6）----
top <- c("PRMT2", "CMTM8", "SERPINB6")
top <- top[top %in% rownames(t_sub)]
p_vln <- VlnPlot(t_sub, features = top, group.by = "Tsub",
                 pt.size = 0, combine = TRUE) &
  theme_nature & theme(legend.position = "none")
ggsave("figs/03.候选基因小提琴图.pdf", p_vln, width = W * 1.2, height = H)
ggsave("figs/03.候选基因小提琴图.png", p_vln, width = W * 1.2, height = H,
       dpi = 300, bg = "white")

## ---- 图 3：候选基因按 Sample 分面的 DotPlot（ADC vs Control）----
p_dot2 <- DotPlot(t_sub, features = cand, group.by = "Tsub",
                  split.by = "Sample") +
  coord_flip() + theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figs/03.候选基因点图_按样本.pdf", p_dot2, width = W * 1.2, height = H)
ggsave("figs/03.候选基因点图_按样本.png", p_dot2, width = W * 1.2, height = H,
       dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
