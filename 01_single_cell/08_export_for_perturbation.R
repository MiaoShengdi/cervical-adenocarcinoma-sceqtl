## --------------------------------------------------------------

## 07.export_aligned.R —— 导出与原始 Seurat.Rdata 同构的 T 细胞子集对象
## 输入：Seurat.Tsub.Rdata（t_sub 为 24,473 个 T 细胞）
## 输出：export/Seurat.Rdata
##   封装变量与原始一致：pbmc, cellAnn, clusterAnn, sig.markers, sig.cellMarkers, allGroupMarkers
##   对象 meta 列名/类型对齐原始：orig.ident, nCount_RNA, nFeature_RNA, percent.mt,
##     RNA_snn_res.0.4, seurat_clusters, cellType, Type, Sample, group（另保留 Tsub 亚群列）

suppressPackageStartupMessages({
  library(Seurat); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
dir.create("data/export", showWarnings = FALSE, recursive = TRUE)

load("data/Seurat.Tsub.Rdata")
stopifnot(exists("t_sub"))
cat("=== loaded t_sub:", ncol(t_sub), "cells ===\n")

## ---------- 1. 以 t_sub 为导出对象 ----------
exp <- t_sub

## ---------- 2. meta 列对齐原始口径 ----------
## 2.1 删除中间诊断列（原始 meta 不含备用 res 与 Tsub_0.4）
for (cc in c("RNA_snn_res.0.2", "RNA_snn_res.0.6", "RNA_snn_res.0.8", "Tsub_0.4")) {
  if (cc %in% colnames(exp@meta.data)) exp@meta.data[[cc]] <- NULL
}

## 2.2 cellType 写入 7 亚群标签（对齐原始"人工注释标签"角色）；Tsub 列保留 factor
stopifnot("Tsub" %in% colnames(exp@meta.data))
ct <- as.character(exp$Tsub)
exp <- AddMetaData(exp, metadata = data.frame(
  row.names = colnames(exp),
  cellType = ct
))

## 2.3 列类型对齐原始；seurat_clusters 对齐主聚类 res.0.4（原始口径二者同值）
exp$seurat_clusters <- exp$RNA_snn_res.0.4
exp$orig.ident      <- as.factor(exp$orig.ident)
exp$nCount_RNA       <- as.numeric(exp$nCount_RNA)
exp$nFeature_RNA    <- as.integer(exp$nFeature_RNA)
exp$percent.mt      <- as.numeric(exp$percent.mt)
exp$RNA_snn_res.0.4  <- as.factor(exp$RNA_snn_res.0.4)
exp$seurat_clusters  <- as.factor(exp$seurat_clusters)
exp$cellType         <- as.character(exp$cellType)
exp$Type             <- as.character(exp$Type)
exp$Sample           <- as.character(exp$Sample)
exp$group            <- as.character(exp$group)

## 2.4 active.ident = cellType（对齐原始 Idents=cellType）
Idents(exp) <- "cellType"

## ---------- 3. 附属向量/表 ----------
## 3.1 cellAnn：按细胞名顺序的标签向量（对齐原始 character 口径）
cellAnn <- as.character(exp$cellType)
names(cellAnn) <- colnames(exp)

## 3.2 clusterAnn：cluster 编号 -> 亚群映射（id, labels）
mm <- manual_map
names(mm) <- gsub("^g", "", names(mm))  # 兼容 g0 / 0 两种命名
cl_levels <- levels(exp$seurat_clusters)
clusterAnn <- data.frame(
  id     = cl_levels,
  labels = unname(mm[cl_levels]),
  stringsAsFactors = FALSE
)
stopifnot(!any(is.na(clusterAnn$labels)))

## 3.3 sig.markers：T 重聚类 cluster marker（阈值对齐原始 |log2FC|>1 & p_adj<0.05）
sig.markers <- t_markers
sig.markers <- sig.markers[abs(as.numeric(sig.markers$avg_log2FC)) > 1 &
                           as.numeric(sig.markers$p_val_adj) < 0.05, ]
sig.markers <- sig.markers[, c("p_val", "avg_log2FC", "pct.1", "pct.2",
                               "p_val_adj", "cluster", "gene")]

## 3.4 sig.cellMarkers：按 7 亚群重算 marker
cell.markers <- FindAllMarkers(exp, only.pos = FALSE, min.pct = 0.25,
                               logfc.threshold = 0.25, verbose = FALSE)
sig.cellMarkers <- cell.markers[abs(as.numeric(cell.markers$avg_log2FC)) > 1 &
                                as.numeric(cell.markers$p_val_adj) < 0.05, ]
sig.cellMarkers <- sig.cellMarkers[, c("p_val", "avg_log2FC", "pct.1", "pct.2",
                                       "p_val_adj", "cluster", "gene")]

## 3.5 allGroupMarkers：逐亚群 Treat vs Control（对齐原始 group 比较口径）
exp$group_sub <- paste0(exp$Type, "_", exp$Tsub)
allGroupMarkers <- data.frame()
for (sub in unique(as.character(exp$Tsub))) {
  tname <- paste0("Treat_", sub)
  cname <- paste0("Control_", sub)
  if (sum(exp$group_sub == tname) > 10 && sum(exp$group_sub == cname) > 10) {
    mk <- tryCatch(
      FindMarkers(exp, ident.1 = tname, ident.2 = cname,
                  group.by = "group_sub", logfc.threshold = 0.1, verbose = FALSE),
      error = function(e) NULL)
    if (!is.null(mk) && nrow(mk) > 0) {
      mk$gene <- rownames(mk)
      mk$cluster <- sub
      allGroupMarkers <- rbind(allGroupMarkers, mk)
    }
  } else {
    cat("=== skip group compare (n<=10):", sub, "===\n")
  }
}
exp$group_sub <- NULL
if (nrow(allGroupMarkers) > 0) {
  allGroupMarkers <- allGroupMarkers[, c("p_val", "avg_log2FC", "pct.1", "pct.2",
                                        "p_val_adj", "gene", "cluster")]
}

## ---------- 4. 对象变量名对齐原始：pbmc ----------
pbmc <- exp

## ---------- 5. 自检 ----------
cat("\n=== export self-check ===\n")
cat("dim:", paste(dim(pbmc), collapse = " x "), "\n")
cat("assays:", paste(names(pbmc@assays), collapse = ", "), "\n")
cat("reductions:", paste(names(pbmc@reductions), collapse = ", "), "\n")
cat("meta colnames:", paste(colnames(pbmc@meta.data), collapse = ", "), "\n")
cat("meta classes:\n"); print(sapply(pbmc@meta.data, class))
cat("cellType table:\n"); print(table(pbmc$cellType, useNA = "ifany"))
cat("Type table:\n"); print(table(pbmc$Type, useNA = "ifany"))
cat("Sample table:\n"); print(table(pbmc$Sample, useNA = "ifany"))
cat("group table:\n"); print(table(pbmc$group, useNA = "ifany"))
cat("cellAnn length:", length(cellAnn), " match cells:",
    identical(names(cellAnn), colnames(pbmc)), "\n")
cat("clusterAnn rows:", nrow(clusterAnn), "\n"); print(clusterAnn)
cat("sig.markers rows:", nrow(sig.markers), "\n")
cat("sig.cellMarkers rows:", nrow(sig.cellMarkers), "\n")
cat("allGroupMarkers rows:", nrow(allGroupMarkers), "\n")

## ---------- 6. 保存（文件名与原始对应；上传服务器后替换同名 Seurat.Rdata） ----------
save(pbmc, cellAnn, clusterAnn, sig.markers, sig.cellMarkers, allGroupMarkers,
     file = "data/export/Seurat.Rdata")
cat("\n=== DONE: data/export/Seurat.Rdata ===\n")
