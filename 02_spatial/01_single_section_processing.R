## --------------------------------------------------------------

#install.packages("Seurat")
#install.packages("ggplot2")
#install.packages("patchwork")
#install.packages("dplyr")
#install.packages('Rfast2')

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(Rfast2)

sampleName="GC1"       #设置图形中展示样品的名称

#读取空间转录组数据
data = Read10X(".")
image2 <- Read10X_Image(image.dir = "spatial", filter.matrix = TRUE)

#创建Seurat对象
stData <- CreateSeuratObject(counts=data, assay="Spatial", project=sampleName)
image2 <- image2[Cells(x = stData)]
DefaultAssay(stData = image2) <- "Spatial"
stData[["slice1"]] <- image2
#如果没有报错，无需进行转化
#for (i in colnames((stData@images$slice1@coordinates))) {
#  stData@images$slice1@coordinates[[i]] <- as.integer(stData@images$slice1@coordinates[[i]])
#}
#SpatialFeaturePlot(stData, features = "nFeature_Spatial")

#数据预处理
plot1 <- VlnPlot(stData, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(stData, features = "nCount_Spatial") + theme(legend.position = "right")
pdf(file="ST01.FeaturePlot.pdf", width=9, height=6)
wrap_plots(plot1, plot2)
dev.off()

#数据矫正
stData <- SCTransform(stData, assay = "Spatial", verbose = FALSE)

#数据降维和数据聚类
stData <- RunPCA(stData, assay = "SCT", verbose = FALSE)
stData <- FindNeighbors(stData, reduction = "pca", dims = 1:30)
stData <- FindClusters(stData, verbose = FALSE)
stData <- RunUMAP(stData, reduction = "pca", dims = 1:30)

#输出聚类的图形
p1 <- DimPlot(stData, reduction = "umap", label = TRUE)
#stData <- RunTSNE(stData, reduction = "pca", dims = 1:30)
#p1 <- DimPlot(stData, reduction = "tsne", label = TRUE)
p2 <- SpatialDimPlot(stData, label = TRUE, label.size = 3)
pdf(file="ST02.SpatialDimPlot.pdf", width=12, height=6)
p1 + p2
dev.off()

#每个聚类单独作图
pdf(file="ST03.singleDimPlot.pdf", width=12, height=8)
SpatialDimPlot(stData, cells.highlight = CellsByIdentities(object = stData,
    idents = levels(stData$seurat_clusters)), facet.highlight = TRUE, ncol = 4)
dev.off()

#保存空间转录组的对象
save(stData, file="ST.Rdata")

#聚类差异分析
logFCfilter=1           #logFC的过滤条件
adjPvalFilter=0.05     #矫正后的pvalue的过滤条件
de_markers <- FindAllMarkers(object = stData,
                   only.pos = FALSE,
                   min.pct = 0.1,
                   logfc.threshold = logFCfilter)
sig.markers=de_markers[(abs(as.numeric(as.vector(de_markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(de_markers$p_val_adj))<adjPvalFilter),]
write.table(sig.markers,file="ST04.clusterMarkers.txt",sep="\t",row.names=F,quote=F)

#对差异最显著前三个基因进行可视化
pdf(file="ST05.clusterGene.pdf", width=10, height=8)
SpatialFeaturePlot(object = stData, features = rownames(de_markers)[1:3], alpha = c(0.1, 1), ncol = 3)
dev.off()

#空间位置差异分析
stData <- FindSpatiallyVariableFeatures(stData, assay = "SCT",
			features = VariableFeatures(stData)[1:100],
			selection.method = "moransi")
#对空间位置差异最显著前三个基因进行可视化
top.features <- head(SpatiallyVariableFeatures(stData, method = "moransi"), 3)
pdf(file="ST07.SpatialGene.pdf", width=10, height=8)
SpatialFeaturePlot(stData, features = top.features, ncol=3, alpha=c(0.1, 1))
dev.off()

#指定基因进行可视化
geneName="FTL"      #输入基因名称
p1 <- SpatialDimPlot(stData, label = TRUE, label.size = 3)
p2 <- SpatialFeaturePlot(stData, features = geneName, alpha=c(0.1, 1))
pdf(file=paste0("ST08.", geneName, ".pdf"), width=10, height=8)
p1+p2
dev.off()
