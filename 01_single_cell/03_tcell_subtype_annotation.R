## --------------------------------------------------------------

## 02.Trelabel.R  —— 修复 Tsub 命名映射并重新出图（不重跑聚类）
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Tsub.Rdata")

## 手动映射：cluster 编号（0-10）→ 亚群名
## 与 01.Trecluster.R 中 manual_map 对应
manual_map <- c(
  "0"  = "CD4_M",
  "1"  = "CD8_EM",
  "10" = "CD8_EM",
  "2"  = "CD8_ET",
  "3"  = "CD8_ET",
  "4"  = "Treg",
  "5"  = "CD8_M",
  "6"  = "CD8_cytotoxic",
  "7"  = "CD8_cytotoxic",
  "8"  = "CD8_ET",
  "9"  = "CD8_exhausted"
)

cl <- as.character(t_sub$Tsub_0.4)
cat("=== cluster levels in t_sub ===\n")
print(table(cl, useNA = "ifany"))
cat("=== manual_map names ===\n")
print(names(manual_map))
lab <- manual_map[cl]
cat("=== NA in labels:", sum(is.na(lab)), "===\n")

## v5 下 $<- 偶发 meta 校验，直接用 AddMetaData 显式带 rownames
t_sub <- AddMetaData(t_sub,
  metadata = data.frame(row.names = colnames(t_sub),
                        Tsub = factor(lab,
                          levels = c("CD4_M", "Treg",
                                     "CD8_EM", "CD8_ET", "CD8_cytotoxic",
                                     "CD8_M", "CD8_exhausted"))))
Idents(t_sub) <- "Tsub"

cat("=== Tsub distribution ===\n")
print(table(t_sub$Tsub, useNA = "ifany"))

## ---- 出图 ----
W <- 180 / 25.4; H <- 140 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

## 1. 亚群 UMAP
p1 <- DimPlot(t_sub, reduction = "umap", label = TRUE, repel = TRUE) +
      ggtitle(NULL) + theme_nature
ggsave("figs/01.T细胞亚群_UMAP.pdf", p1, width = W, height = H)
ggsave("figs/01.T细胞亚群_UMAP.png", p1, width = W, height = H, dpi = 300, bg = "white")

## 2. 参考 marker DotPlot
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

## 3. 候选基因 FeaturePlot
cand <- c("CMTM8","PRMT2","SERPINB6","COL18A1","ATP6V1G2","SLC44A4","CFL2","HLA-G")
cand <- cand[cand %in% rownames(t_sub)]
p3 <- FeaturePlot(t_sub, features = cand, ncol = 3, reduction = "umap") &
      theme_nature & theme(legend.position = "right")
ggsave("figs/01.候选基因_UMAP特征图.pdf", p3, width = W * 1.2, height = H * 1.5)
ggsave("figs/01.候选基因_UMAP特征图.png", p3, width = W * 1.2, height = H * 1.5, dpi = 300, bg = "white")

## 4. 计数表
cnt <- as.data.frame.matrix(table(t_sub$Tsub, t_sub$orig.ident))
cnt$TOTAL <- rowSums(cnt)
write.table(cnt, "tables/01.T细胞数_按亚群.txt", sep = "\t", quote = FALSE, row.names = TRUE)
cat("\n=== Tsub × orig.ident ===\n"); print(cnt)

cnt2 <- as.data.frame.matrix(table(t_sub$Tsub, t_sub$Sample))
write.table(cnt2, "tables/01.T细胞数_按亚群与样本.txt", sep = "\t", quote = FALSE, row.names = TRUE)
cat("\n=== Tsub × Sample ===\n"); print(cnt2)

## 5. 保存（pbmc 回写 Tsub 列在单独步骤做，避免 v5 meta 校验报错）
t_sub_meta <- data.frame(row.names = colnames(t_sub), Tsub = as.character(t_sub$Tsub))
save(pbmc, t_sub, t_sub_meta, t_markers, cluster_names, scores, manual_map,
     file = "data/Seurat.Tsub.Rdata")

cat("\n=== DONE ===\n")
