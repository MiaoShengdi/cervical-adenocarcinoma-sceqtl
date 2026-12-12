## --------------------------------------------------------------

#install.packages("Seurat")
#install.packages("ggplot2")
#install.packages("patchwork")
#install.packages("dplyr")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install('glmGamPoi')

#引用包
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

#设置工作目录

#导入数据
load("Seurat.Rdata")
load("ST.Rdata")

#对单细胞数据进行处理
pbmc=subset(x = pbmc, subset = (Type=="Treat"))
pbmc$group=gsub("Treat_", "", pbmc$group)
options(future.globals.maxSize = 1000 * 1024^2)
scData_reference <- SCTransform(pbmc, ncells = 3000, verbose = FALSE) %>%
    RunPCA(verbose = FALSE) %>%
    RunUMAP(dims = 1:30)
#可视化，得到单细胞聚类的图形
DimPlot(scData_reference, group.by = "group", label = TRUE)

#对空间转录组数据进行整理
stData <- SCTransform(stData, assay = "Spatial", verbose = FALSE) %>%
    RunPCA(verbose = FALSE)

#数据合并
anchors <- FindTransferAnchors(reference=scData_reference, query=stData,
			normalization.method = "SCT")
predictions.assay <- TransferData(anchorset = anchors,
			refdata = scData_reference$group, prediction.assay = TRUE,
			weight.reduction = stData[["pca"]], dims = 1:30)
stData[["predictions"]] <- predictions.assay
DefaultAssay(stData) <- "predictions"

#对细胞进行循环, 得到每个细胞的图形
for(cell in unique(pbmc$group)){
	pdf(file=paste0("Cell.", cell, ".pdf"), width=7, height=7)
	plot=SpatialFeaturePlot(stData, features = cell, pt.size.factor = 1.6, ncol = 1, crop = TRUE)
	print(plot)
	dev.off()
}
