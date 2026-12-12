## --------------------------------------------------------------

## ============================================================
## 01_TransferData.R
## 单细胞 -> 空间转录组 deconvolution，得到每个 spot 的细胞类型比例矩阵
## 用法（命令行）:
##   Rscript 01_TransferData.R Control
##   Rscript 01_TransferData.R Treat
## 说明：ST.Rdata 中 stData 只有 Spatial / SCT，没有 predictions，
##       所以本脚本重跑 FindTransferAnchors + TransferData，
##       只把「比例矩阵」存成 RDS，后面画饼图直接读，不用重复计算。
## ============================================================

args <- commandArgs(trailingOnly = TRUE)
type <- if (length(args) >= 1) args[1] else "Control"   # "Control" / "Treat"
stopifnot(type %in% c("Control", "Treat"))

## ---------- 路径 ----------
base_dir <- "E:/宫颈腺癌sceqtl/2..空间转录组学/10.空转Integration"
sample_dir <- file.path(base_dir,
                        ifelse(type == "Control", "Control.GSM6360689", "Treat.GSM6360692"))
out_dir <- file.path(base_dir, "11.大饼图")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
setwd(sample_dir)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(dplyr)
})
options(future.globals.maxSize = 10 * 1024^3)   # 10 GB
set.seed(123)

cat(">>> 样本:", type, "\n>>> 工作目录:", getwd(), "\n")

## ---------- 1. 载入空间数据与单细胞数据 ----------
load("ST.Rdata")      # stData
load("Seurat.Rdata")  # pbmc 等
cat(">>> 空间数据:", ncol(stData), "spots x", nrow(stData), "genes\n")
cat(">>> 单细胞数据:", ncol(pbmc), "cells x", nrow(pbmc), "genes\n")

## ---------- 2. 取该样本对应的单细胞亚群作为 reference ----------
pbmc <- subset(x = pbmc, subset = (Type == type))
pbmc$group <- gsub(paste0(type, "_"), "", pbmc$group)
## 注意: Treat 里的 "ADC‑mal" 用的是非 ASCII 连字符(U+2011)，统一成普通 "-"，避免后续匹配出错
pbmc$group <- gsub("\u2011", "-", pbmc$group)
Idents(pbmc) <- "group"
cat(">>> reference 细胞类型:\n"); print(table(pbmc$group))

## ---------- 3. reference 预处理 ----------
scData_reference <- SCTransform(pbmc, ncells = 3000, verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:30, verbose = FALSE)
rm(pbmc); gc()

## ---------- 4. 空间数据预处理（若 ST.Rdata 已含 PCA 则跳过重复计算）----------
if (!"pca" %in% names(stData@reductions)) {
  stData <- SCTransform(stData, assay = "Spatial", verbose = FALSE) %>%
    RunPCA(verbose = FALSE)
}

## ---------- 5. 找 anchors 并迁移标签 ----------
anchors <- FindTransferAnchors(reference = scData_reference,
                               query = stData,
                               normalization.method = "SCT",
                               dims = 1:30)
predictions.assay <- TransferData(anchorset = anchors,
                                  refdata = scData_reference$group,
                                  prediction.assay = TRUE,
                                  weight.reduction = stData[["pca"]],
                                  dims = 1:30)
stData[["predictions"]] <- predictions.assay
DefaultAssay(stData) <- "predictions"

## ---------- 6. 取出比例矩阵并保存 ----------
anno <- stData@assays[["predictions"]]@data   # 行=细胞类型(含 max)，列=spot
anno <- as.matrix(anno)
anno <- anno[rownames(anno) != "max", , drop = FALSE]

mat <- t(anno)                                # 行=spot，列=细胞类型
mat <- as.data.frame(mat)

pred_file <- file.path(out_dir, paste0("predictions_", type, ".rds"))
saveRDS(mat, pred_file)
cat(">>> 比例矩阵:", nrow(mat), "spots x", ncol(mat), "cell types ->", pred_file, "\n")
cat(">>> 列名:", paste(colnames(mat), collapse = " | "), "\n")

## 每个 spot 的主导细胞类型统计
dom <- colnames(mat)[max.col(mat, ties.method = "first")]
print(table(dom))

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, paste0("sessionInfo_", type, ".txt")))
cat("\n>>> DONE:", type, "\n")
