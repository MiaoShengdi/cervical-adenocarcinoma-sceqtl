## --------------------------------------------------------------

# install.packages("remotes")
remotes::install_github('cailab-tamu/scTenifoldKnk')
# install.packages("Seurat")
# install.packages("ggplot2")
# install.packages("dplyr")
# install.packages("ggrepel")

library(scTenifoldKnk)
library(Seurat)
library(ggplot2)
library(dplyr)
library(igraph)
library(ggrepel)
set.seed(123)

targetGene="PRMT2"
cellName="CD8_ET"

load("Seurat.Rdata")
pbmc <- subset(pbmc, subset = Type == "Treat")
pbmc <- subset(pbmc, subset = cellType == cellName)

#提取表达矩阵
countMat = GetAssayData(pbmc, layer = "counts")
pbmc <- FindVariableFeatures(object=pbmc, selection.method="vst", nfeatures=10000)
hvgs <- VariableFeatures(pbmc)
data=as.data.frame(countMat[unique(c(targetGene,hvgs)),])

#cell_mean <- colMeans(data, na.rm = TRUE)
#top_cell_idx <- order(cell_mean, decreasing = TRUE)[1:min(20000, length(cell_mean))]
#data <- data[, top_cell_idx]
rm(pbmc, countMat);gc()

#执行虚拟敲除
result <- scTenifoldKnk(countMatrix = data,
                        gKO = targetGene,          #需要敲除的基因
                        qc_mtThreshold = 0.1,
                        qc_minLSize = 1000,
                        nc_nNet = 10,
                        nc_nCells = 500,
                        ifko = "KO"   #新增1 over为过表达，KO为敲除
                         #新增2 设置过表达倍数
                        )

df=result$diffRegulation
df <- df[df$gene != targetGene, ]
outTab=df[df$p.adj<0.05,]
write.table(outTab, file="sigDiff.txt", sep="\t", quote=F, row.names=F)

top_genes <- head(df[order(-df$FC), ], 20)
p1=ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='#5A9BD4') +
  coord_flip() +
  labs(title="Top 20 Differentially Regulated Genes", x="Gene", y="FC") +
  theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
#输出图形
pdf(file="barplot.pdf", width=6, height=5)
print(p1)
dev.off()

#准备火山图的数据
df$log_p.adj <- -log10(df$p.adj)
df$significant <- ifelse(df$p.adj < 0.05, "Significant", "Not significant")
label_genes <- subset(df, p.adj < 0.05)

y_upper <- quantile(df$log_p.adj, 0.999, na.rm = TRUE)
p2=ggplot(df, aes(x=Z, y=log_p.adj, color=significant)) +
  geom_point(alpha=0.7, size=1) +  # 设置点的透明度和大小
  scale_color_manual(values = c("Significant" = "red", "Not significant" = "gray50")) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  geom_text_repel(data=label_genes, aes(label=gene), size=3, max.overlaps=50) +
  labs(title="", x="Z-score", y="-log10(p.adj)") +
  theme_classic() +
  coord_cartesian(ylim = c(0, y_upper)) + theme(legend.position = "none")
#输出图形
pdf(file="vol.pdf", width=6, height=5)
print(p2)
dev.off()

###########################饼图###########################
#准备饼图数据
sig_count <- table(df$significant)
sig_df <- as.data.frame(sig_count)
colnames(sig_df) <- c("category", "count")
sig_df$percentage <- paste0(round(sig_df$count / sum(sig_df$count) * 100, 1), "%")
# 绘制饼图
p3 <- ggplot(sig_df, aes(x="", y=count, fill=category)) +
  geom_bar(stat="identity", width=1) +
  geom_text(aes(label=percentage), position=position_stack(vjust=0.5), size=4) +
  coord_polar("y", start=0) +
  scale_fill_manual(values=c("Significant"="red", "Not significant"="lightgray")) +
  labs(title="Proportion of Significant Genes", fill="") +
  theme_minimal() +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text = element_blank(),
    panel.grid = element_blank(), legend.position = "right", plot.title = element_text(hjust = 0.5))
# 输出饼图
pdf(file="pie.pdf", width=6, height=5)
print(p3)
dev.off()
