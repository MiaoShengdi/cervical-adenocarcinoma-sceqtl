## --------------------------------------------------------------

## 01.Trecluster.R  —— 路径 A：T 细胞亚群重聚类与注释
## 输入：Seurat.Rdata（含 62,579 细胞，T cells 24,473）
## 输出：
##   - figs/01.T细胞亚群_UMAP.pdf/png           T 细胞亚群 UMAP
##   - figs/01.T细胞亚群_marker点图.pdf/png      参考 marker DotPlot
##   - figs/01.候选基因_UMAP特征图.pdf   候选基因 FeaturePlot
##   - 01.T细胞亚群_marker基因.txt                 每个 cluster 的 marker 表
##   - 01.T细胞数_按亚群.txt                  亚群 × 样本计数
##   - Seurat.Tsub.Rdata                   回写 Tsub 标签的完整对象

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
dir.create("figs", showWarnings = FALSE)
load("data/Seurat.Rdata")

## ---- helper：列不存在时取 0 ----
g0 <- function(df, g) { if (is.null(df[[g]]) || length(df[[g]]) == 0) 0 else df[[g]] }

## ============ 1. 提取 T 细胞子集 ============
t_sub <- subset(pbmc, cells = colnames(pbmc)[as.character(pbmc$cellType) == "T cells"])
cat("=== T subset:", ncol(t_sub), "cells ===\n")

## ============ 2. 重新归一化 + HVG + Scale + PCA ============
t_sub <- NormalizeData(t_sub, normalization.method = "LogNormalize",
                       scale.factor = 10000, verbose = FALSE)
t_sub <- FindVariableFeatures(t_sub, selection.method = "vst",
                              nfeatures = 2000, verbose = FALSE)
t_sub <- ScaleData(t_sub, verbose = FALSE)
t_sub <- RunPCA(t_sub, npcs = 30, verbose = FALSE)

## ============ 3. 多样本整合（orig.ident） ============
if (!requireNamespace("harmony", quietly = TRUE)) {
  install.packages("harmony", repos = "https://cloud.r-project.org")
}
library(harmony)
t_sub <- RunHarmony(t_sub, group.by.vars = "orig.ident", verbose = FALSE)

## ============ 4. 邻域图 + 多 resolution 聚类 + UMAP ============
t_sub <- FindNeighbors(t_sub, reduction = "harmony", dims = 1:30, verbose = FALSE)
for (res in c(0.2, 0.4, 0.6, 0.8)) {
  t_sub <- FindClusters(t_sub, resolution = res, verbose = FALSE)
}
t_sub$Tsub_0.4 <- t_sub$RNA_snn_res.0.4
Idents(t_sub) <- "Tsub_0.4"
t_sub <- RunUMAP(t_sub, reduction = "harmony", dims = 1:30, verbose = FALSE)

## ============ 5. 找每个 cluster 的 marker ============
t_markers <- FindAllMarkers(t_sub, only.pos = FALSE, min.pct = 0.25,
                            logfc.threshold = 0.25, verbose = FALSE)
write.table(t_markers, "tables/01.T细胞亚群_marker基因.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

## ============ 6. 按参考 marker 给 cluster 命名 ============
ref_markers <- list(
  CD4        = c("CD4"),
  CD8        = c("CD8A", "CD8B"),
  NC         = c("CCR7", "SELL", "LRRN3"),
  ET_CD4     = c("KLRB1", "GZMK", "TNFSF13B"),
  SOX4       = c("SOX4", "ID2"),
  ET_CD8     = c("GNLY", "NKG7"),
  S100B      = c("S100B", "IL7R", "LTB"),
  Treg       = c("FOXP3", "IL2RA"),
  Exhausted  = c("PDCD1", "LAG3", "HAVCR2", "CTLA4")
)
all_ref <- unique(unlist(ref_markers))
all_ref <- all_ref[all_ref %in% rownames(t_sub)]
cat("=== ref markers present:", length(all_ref), "/", length(unique(unlist(ref_markers))), "===\n")

avg <- AverageExpression(t_sub, features = all_ref, assays = "RNA",
                         slot = "data", verbose = FALSE)$RNA
avg <- as.data.frame(t(avg))

score_cluster <- function(df) {
  s <- list()
  s$CD4      <- g0(df, "CD4")
  s$CD8      <- mean(c(g0(df, "CD8A"), g0(df, "CD8B")), na.rm = TRUE)
  s$NC       <- mean(c(g0(df, "CCR7"), g0(df, "SELL"), g0(df, "LRRN3")), na.rm = TRUE)
  s$ET_CD4   <- mean(c(g0(df, "KLRB1"), g0(df, "GZMK"), g0(df, "TNFSF13B")), na.rm = TRUE)
  s$SOX4     <- mean(c(g0(df, "SOX4"), g0(df, "ID2")), na.rm = TRUE)
  s$ET_CD8   <- mean(c(g0(df, "GNLY"), g0(df, "NKG7")), na.rm = TRUE)
  s$S100B    <- mean(c(g0(df, "S100B"), g0(df, "IL7R"), g0(df, "LTB")), na.rm = TRUE)
  s$Treg     <- mean(c(g0(df, "FOXP3"), g0(df, "IL2RA")), na.rm = TRUE)
  s$Exhausted <- mean(c(g0(df, "PDCD1"), g0(df, "LAG3"), g0(df, "HAVCR2"), g0(df, "CTLA4")), na.rm = TRUE)
  unlist(s)
}

scores <- t(sapply(seq_len(nrow(avg)), function(i) score_cluster(avg[i, , drop = FALSE])))
rownames(scores) <- rownames(avg)
cat("\n=== cluster scores (avg log expression) ===\n")
print(round(scores, 2))

## 人工命名（基于 scores 表，跑完 DotPlot/UMAP 再微调）
## g0  CD4+ CCR7/LTB/IL7R 中等 → CD4 记忆
## g1  CD8+ KLRB1/GZMK/GNLY/NKG7 中 → CD8 效应记忆
## g10 CD8+ ET_CD8=9 exhausted 略高 → CD8_EM
## g2  CD8++ GNLY/NKG7=10 → CD8_ET
## g3  CD8++ GNLY/NKG7=12.6 → CD8_ET
## g4  CD4++ FOXP3/IL2RA=3.27 → Treg
## g5  CD8+ LTB/IL7R=15.2 最高, KLRB1/GZMK → CD8_S100B
## g6  CD8 低但 GNLY/NKG7=76 → CD8_cytotoxic
## g7  CD8+ GNLY/NKG7=60 → CD8_cytotoxic
## g8  CD8+ GNLY/NKG7=24 → CD8_ET
## g9  CD8+++ PDCD1/LAG3/HAVCR2=3.3 → CD8_exhausted
manual_map <- c(
  g0  = "CD4_M",
  g1  = "CD8_EM",
  g10 = "CD8_EM",
  g2  = "CD8_ET",
  g3  = "CD8_ET",
  g4  = "Treg",
  g5  = "CD8_M",
  g6  = "CD8_cytotoxic",
  g7  = "CD8_cytotoxic",
  g8  = "CD8_ET",
  g9  = "CD8_exhausted"
)
cluster_names <- manual_map[rownames(scores)]
cat("\n=== cluster -> name mapping (manual) ===\n")
print(cluster_names)
stopifnot(!any(is.na(cluster_names)))

t_sub$Tsub <- factor(unname(cluster_names[as.character(t_sub$Tsub_0.4)]))
Idents(t_sub) <- "Tsub"

## 先保存一次（避免出图阶段再报错丢结果）
pbmc$Tsub <- NA_character_
pbmc$Tsub[match(colnames(t_sub), colnames(pbmc))] <- as.character(t_sub$Tsub)
save(pbmc, t_sub, t_markers, cluster_names, scores,
     file = "data/Seurat.Tsub.Rdata")
cat("=== intermediate save OK ===\n")

## ============ 7. 出图 ============
W <- 180 / 25.4; H <- 140 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

## 7a. 亚群 UMAP
p1 <- DimPlot(t_sub, reduction = "umap", label = TRUE, repel = TRUE) +
      ggtitle(NULL) + theme_nature
ggsave("figs/01.T细胞亚群_UMAP.pdf", p1, width = W, height = H)
ggsave("figs/01.T细胞亚群_UMAP.png", p1, width = W, height = H, dpi = 300, bg = "white")

## 7b. 参考 marker DotPlot
dot_genes <- c("CD3D","CD4","CD8A","CCR7","SELL","LRRN3",
               "KLRB1","GZMK","TNFSF13B","SOX4","ID2",
               "GNLY","NKG7","S100B","IL7R","LTB","PASK",
               "FOXP3","IL2RA","PDCD1","LAG3","HAVCR2","CTLA4")
dot_genes <- dot_genes[dot_genes %in% rownames(t_sub)]
p2 <- DotPlot(t_sub, features = dot_genes) +
      coord_flip() + theme_nature +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figs/01.T细胞亚群_marker点图.pdf", p2, width = W, height = H * 1.3)
ggsave("figs/01.T细胞亚群_marker点图.png", p2, width = W, height = H * 1.3, dpi = 300, bg = "white")

## 7c. 候选基因 FeaturePlot
cand <- c("CMTM8","PRMT2","SERPINB6","COL18A1","ATP6V1G2","SLC44A4","CFL2","HLA-G")
cand <- cand[cand %in% rownames(t_sub)]
p3 <- FeaturePlot(t_sub, features = cand, ncol = 3, reduction = "umap") &
      theme_nature & theme(legend.position = "right")
ggsave("figs/01.候选基因_UMAP特征图.pdf", p3, width = W * 1.2, height = H * 1.5)
ggsave("figs/01.候选基因_UMAP特征图.png", p3, width = W * 1.2, height = H * 1.5, dpi = 300, bg = "white")

## ============ 8. 亚群计数表 × 样本 ============
cnt <- as.data.frame.matrix(table(t_sub$Tsub, t_sub$orig.ident))
cnt$TOTAL <- rowSums(cnt)
write.table(cnt, "tables/01.T细胞数_按亚群.txt", sep = "\t", quote = FALSE, row.names = TRUE)
cat("\n=== Tsub counts ===\n"); print(cnt)

cnt2 <- as.data.frame.matrix(table(t_sub$Tsub, t_sub$Sample))
write.table(cnt2, "tables/01.T细胞数_按亚群与样本.txt", sep = "\t", quote = FALSE, row.names = TRUE)
cat("\n=== Tsub by Sample ===\n"); print(cnt2)

## ============ 9. 最终保存（含出图结果） ============
save(pbmc, t_sub, t_markers, cluster_names, scores,
     file = "data/Seurat.Tsub.Rdata")

cat("\n=== DONE ===\n")
