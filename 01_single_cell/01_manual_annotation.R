## --------------------------------------------------------------

#install.packages("clustree")
#install.packages("Seurat")
#install.packages("harmony")
#install.packages("tidyverse")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("GSVA")
#BiocManager::install("GSEABase")
#BiocManager::install("limma")
#BiocManager::install("SingleR")
#BiocManager::install("celldex")
#BiocManager::install("monocle")

#install.packages("devtools")
#devtools::install_github('immunogenomics/presto')

#install.packages("assertthat")
#install.packages("SCpubr")

#######################01.数据前期处理和矫正#######################
#引用包
library(limma)
library(Seurat)
library(dplyr)
library(magrittr)
library(celldex)
library(SingleR)
library(monocle)
library(clustree)
library(harmony)
library(assertthat)
 library(tidyverse)
library(SCpubr)

logFCfilter=1           #logFC的过滤条件
adjPvalFilter=0.05     #矫正后的pvalue的过滤条件
diseaseName="ADC"        #疾病组的名称

#设置工作目录
workDir="E:\\宫颈腺癌sceqtl\\单细胞"
setwd(workDir)

#读取数据
dirs=list.dirs(workDir)
dirs_sample=dirs[-1]
names(dirs_sample)=gsub(".+\\/(.+)", "\\1", dirs_sample)
counts <- Read10X(data.dir = dirs_sample)
pbmc = CreateSeuratObject(counts, min.cells=3, min.features=100)

#使用PercentageFeatureSet函数计算线粒体基因的百分比
pbmc[["percent.mt"]] <- PercentageFeatureSet(object = pbmc, pattern = "^MT-")
#绘制基因特征的小提琴图
pdf(file="01.featureViolin.pdf", width=10, height=6.5)
VlnPlot(object = pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol=3)
dev.off()
pbmc=subset(x = pbmc, subset = nFeature_RNA > 50 & percent.mt < 15)    #对数据进行过滤

#绘制测序深度相关性的图形
pdf(file="01.featureCor.pdf", width=13, height=7)
plot1 <- FeatureScatter(object = pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",pt.size=1.5)
plot2 <- FeatureScatter(object = pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt",,pt.size=1.5)
CombinePlots(plots = list(plot1, plot2))
dev.off()

#对数据进行标准化
pbmc <- NormalizeData(object=pbmc, normalization.method="LogNormalize", scale.factor=10000)
#提取细胞间变异系数较大的基因
pbmc <- FindVariableFeatures(object=pbmc, selection.method="vst", nfeatures=1500)
#输出特征方差图
top10 <- head(x = VariableFeatures(object = pbmc), 10)
pdf(file="01.featureVar.pdf", width=10, height=6)
plot1 <- VariableFeaturePlot(object = pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
CombinePlots(plots = list(plot1, plot2))
dev.off()

#######################02.PCA主成分分析#######################
##PCA分析
pbmc=ScaleData(pbmc)        #PCA降维之前的标准预处理步骤
pbmc=RunPCA(object= pbmc, npcs=20, pc.genes=VariableFeatures(object=pbmc))     #PCA分析
pbmc=RunHarmony(pbmc, "orig.ident")

#绘制每个PCA成分的特征基因
pdf(file="02.pcaGene.pdf", width=10, height=8)
VizDimLoadings(object = pbmc, dims = 1:4, reduction = "pca", nfeatures=20)
dev.off()

#绘制PCA图形
pdf(file="02.PCA.pdf", width=7.5, height=5)
DimPlot(object=pbmc, reduction="pca")
dev.off()

#PCA的热图
pdf(file="02.pcaHeatmap.pdf", width=10, height=8)
DimHeatmap(object=pbmc, dims=1:4, cells=500, balanced=TRUE, nfeatures=30, ncol=2)
dev.off()

#得到每个PC的p值分布
pbmc <- JackStraw(object=pbmc, num.replicate=100)
pbmc <- ScoreJackStraw(object = pbmc, dims = 1:20)
pdf(file="02.pcaJackStraw.pdf",width=8,height=6)
JackStrawPlot(object=pbmc, dims=1:20)
dev.off()

#######################03.细胞聚类分析和marker基因#######################
##聚类分析
pcSelect=20
pbmc <- FindNeighbors(object = pbmc, dims = 1:pcSelect)     #计算邻接距离

#对细胞分组,对细胞标准模块化
pbmc <- FindClusters(object = pbmc, resolution=0.4)
#输出聚类图形
pdf(file="03.cluster.pdf", width=7, height=6)
pbmc <-RunUMAP(object = pbmc, dims = 1:pcSelect)        #UMAP聚类
DimPlot(pbmc, reduction = "umap", pt.size = 2, label = TRUE)      #UMAP可视化
dev.off()
write.table(pbmc$seurat_clusters,file="03.Cluster.txt",quote=F,sep="\t",col.names=F)

##查找每个聚类的差异基因
pbmc.markers <- FindAllMarkers(object = pbmc,
                               only.pos = FALSE,
                               min.pct = 0.25,
                               logfc.threshold = logFCfilter)
sig.markers=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
write.table(sig.markers,file="03.clusterMarkers.txt",sep="\t",row.names=F,quote=F)

top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
#绘制marker在每个聚类的热图
pdf(file="03.clusterHeatmap.pdf",width=15, height=15)
DoHeatmap(object = pbmc, features = top10$gene) + NoLegend()
dev.off()

#######################04.人工注释细胞类型#######################
af <- pbmc
genes <- list()
#读取注释文件
refMarker=read.table("ref.cellMarker.txt", header=F, sep="\t", check.names=F)
for(i in 1:nrow(refMarker)){
	genes[[refMarker[i,1]]]=unlist(strsplit(refMarker[i,2], "\\,"))
}
#绘制marker基因的气泡图
pdf(file = "03.markerBubble.pdf",width =16,height = 8)
do_DotPlot(sample = af,features = genes,dot.scale = 12,sequential.palette = "YlGnBu",legend.length = 50,
           legend.framewidth = 2, font.size =12)
dev.off()

#需根据图形手动填写
annCells <- c("T cells",         #0
			"neutrophils",     #1
			"T cells",     #2
			"macrophages",     #3
			"Normal-squ epi",      #4
			"fibroblasts",      #5
			"Normal-squ epi",      #6
			"T cells",      #7
			"B or plasma cells",      #8
			"Normal-squ epi",      #9
			"T cells",      #10
			"B or plasma cells",      #11
			"endothelial cells",      #12
			"fibroblasts",      #13
			"AdenoCA-mal epi",      #14
			"AdenoCA-mal epi",      #15
			"mast cells",      #16
			"B or plasma cells",      #17
			"Normal-squ epi",      #18
			"Normal-squ epi",     #19
			"SMC",     #20
			"T cells",     #21
			"Normal-squ epi",     #22
			"Normal-squ epi",     #23
			"AdenoCA-mal epi",     #24
			"AdenoCA-mal epi"     #25
)
clusterAnn=data.frame(id=levels(Idents(af)), labels=annCells)
clusterAnn=clusterAnn[,c("id", "labels")]
#clusterAnn$labels=gsub("_", " ", clusterAnn$labels)
write.table(clusterAnn,file="04.clusterAnn.txt",quote=F,sep="\t", row.names=F)

#输出细胞注释的结果

cellAnn <- clusterAnn[match(pbmc$seurat_clusters, clusterAnn[,1]), 2]

#====================新增代码开始====================
## 需求：Control组样本中，标签为HSIL重命名为epithelial cells；疾病组保持HSIL不变
# 获取每个细胞对应的样本分组orig.ident
cell_sample <- pbmc$orig.ident
# 判断：样本为Control，并且cellAnn是HSIL，替换为epithelial cells
cellAnn[cell_sample=="Control" & cellAnn=="HSIL"] <- "epithelial cells"
#====================新增代码结束====================

cellAnnOut=cbind(names(pbmc$seurat_clusters), cellAnn)
colnames(cellAnnOut)=c("id", "labels")
write.table(cellAnnOut, file="04.cellAnn.txt", quote=F, sep="\t", row.names=F)

#细胞注释后的可视化
#newLabels=gsub("_", " ", annCells)
newLabels=annCells
names(newLabels)=levels(pbmc)
pbmc=RenameIdents(pbmc, newLabels)
pbmc$cellType=Idents(pbmc)
pdf(file="04.cellAnn.pdf", width=7.5, height=6)
DimPlot(pbmc, reduction = "umap", pt.size = 2, label = TRUE)     #UMAP可视化
dev.off()

#分组可视化
Type=gsub("(.*?)\\..*", "\\1", colnames(pbmc))
names(Type)=colnames(pbmc)
pbmc=AddMetaData(object=pbmc, metadata=Type, col.name="Type")
pbmc$Sample=ifelse(pbmc$Type=="Control", "Control", diseaseName)
pdf(file="04.group.cellAnn.pdf", width=11, height=6)
DimPlot(pbmc, reduction = "umap", pt.size = 2, label = TRUE, split.by="Sample")       #UMAP可视化
dev.off()

#细胞类型的差异分析
cell.markers=FindAllMarkers(object = pbmc,
                            only.pos = FALSE,
                            min.pct = 0.25,
                            logfc.threshold = logFCfilter)
sig.cellMarkers=cell.markers[(abs(as.numeric(as.vector(cell.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(cell.markers$p_val_adj))<adjPvalFilter),]
write.table(sig.cellMarkers,file="04.cellMarkers.txt",sep="\t",row.names=F,quote=F)

#细胞组间差异分析
pbmc.markers=FindMarkers(pbmc, ident.1="Treat", ident.2="Control", group.by='Type', logfc.threshold=0.1)
sig.markersGroup=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
sig.markersGroup=cbind(Gene=row.names(sig.markersGroup), sig.markersGroup)
write.table(sig.markersGroup,file=paste0("05.",diseaseName,"_","all.diffGene.txt"),sep="\t",row.names=F,quote=F)

#每种细胞单独进行差异分析
groups=gsub("(.*?)\\..*", "\\1", colnames(pbmc))
groups=paste0(groups, "_", cellAnn)
names(groups)=colnames(pbmc)
pbmc=AddMetaData(object=pbmc, metadata=groups, col.name="group")
allGroupMarkers=data.frame()
for(cellName in unique(cellAnn)){
	conName=paste0("Control_", cellName)
	treatName=paste0("Treat_", cellName)
	if( (length(groups[groups==conName])>10) & (length(groups[groups==treatName])>10) ){
		pbmc.markers=FindMarkers(pbmc, ident.1=treatName, ident.2=conName, group.by='group', logfc.threshold=0.1)
		pbmc.markers$gene=row.names(pbmc.markers)
		pbmc.markers$cluster=cellName
		allGroupMarkers=rbind(allGroupMarkers, pbmc.markers)
		sig.markersGroup=pbmc.markers[(abs(as.numeric(as.vector(pbmc.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(pbmc.markers$p_val_adj))<adjPvalFilter),]
		sig.markersGroup=cbind(Gene=row.names(sig.markersGroup), sig.markersGroup)
		write.table(sig.markersGroup,file=paste0("05.",diseaseName,"_",cellName,".diffGene.txt"),sep="\t",row.names=F,quote=F)
	}
}

#保存单细胞数据的对象
save(pbmc, cellAnn, clusterAnn, sig.markers, sig.cellMarkers, allGroupMarkers, file="Seurat.Rdata")
