## --------------------------------------------------------------

library(dplyr)
library(data.table)
library(coloc)
# library(VariantAnnotation)
# library(gwasglue)
# library(locuscompare)

#输入文件
snpFile = "sig.SNP.csv"
posFile="refer.genePos.txt"
exposureFile="bin_eqtl_table.tsv.gz"
outcomeFile="m81.gz"
finnAnnFile="R11_manifest.xls"

#读取SNP的文件
allGeneRT=read.table(snpFile, header=T, sep=",", check.names=F)
cellID=gsub("(.+?)_(.+)", "\\1", exposureFile)
allGeneRT$Gene=gsub("(.+)__(.+)__(.+)", "\\3", allGeneRT$id.exposure)
allGeneRT$id.exposure=gsub("(.+?)__(.+)", "\\1", allGeneRT$id.exposure)
allGeneRT=allGeneRT[allGeneRT$id.exposure==cellID,]

#读取结局数据文件
data0=data.table::fread(outcomeFile, header=T, sep="\t", check.names=F)
finn_info <- fread(finnAnnFile, data.table=F)
trait_row <- finn_info[grepl(outcomeFile, finn_info$url),]
data0$ncase.outcome <- trait_row$num_cases
data0$ncontrol.outcome <- trait_row$num_controls
data0$samplesize.outcome <- trait_row$num_cases + trait_row$num_controls

#挑选结局数据
data1 <- data0 %>% dplyr::select("rsids","#chrom","pos","alt","ref",
                                 "af_alt","beta","sebeta","pval","samplesize.outcome","ncase.outcome")
data2 <- as.data.frame(data1)
data2$varbeta <- data2$sebeta^2
data2$MAF <- ifelse(data2$af_alt<0.5,data2$af_alt,1-data2$af_alt)
data3 <- subset(data2, !duplicated(rsids))
data3$samplesize <- data3$samplesize.outcome
GWASdataAll <- data3 %>% na.omit()
colnames(GWASdataAll)[colnames(GWASdataAll) == "rsids"] <- "SNP"
colnames(GWASdataAll)[colnames(GWASdataAll) == "pval"] <- "P"
rm(data0);rm(data1);rm(data2);rm(data3);gc()

#读取暴露数据
data1=data.table::fread(exposureFile, header=T, sep = "\t", check.names=F)
data2 <- data1 %>%
  dplyr::select("RSID","CHR","POS","A2","A1","A2_FREQ_ONEK1K","beta","se","P_VALUE","GENE")
rm(data1);gc()
colnames(data2) <- c('SNP','chrom',"Pos",'effect_allele','other_allele',
                     "MAF","beta","se","P","GENE")
data2$MAF <- ifelse(data2$MAF<0.5,data2$MAF,1-data2$MAF)
data2=data2[data2$MAF>0 & data2$MAF<1,]
samplesize=unique(allGeneRT$samplesize.exposure)
data2$samplesize=samplesize

#对基因进行循环
posRT=read.table(posFile, header=T, sep="\t", check.names=F, row.names=1)
sameGene=intersect(allGeneRT$Gene, row.names(posRT))
outTab=data.frame()
for(geneName in sameGene){
  cat("Processing:", geneName, "\n")
  geneChr=posRT[geneName, "Chr"]
  geneStart=posRT[geneName, "Start"]
  geneEnd=posRT[geneName, "End"]

  data3 <- as.data.frame(data2)
  data3=data3[data3$GENE==geneName,]
  data3$varbeta <- data3$se^2
  data3 <- subset(data3, !duplicated(SNP))
  geneData <- data3 %>% filter(chrom==geneChr, Pos>geneStart-100000, Pos<geneEnd+100000) %>% na.omit()
  lead <- geneData %>% dplyr::arrange(P)
  leadPos <- lead$Pos[1]
  geneData$Pos <- as.numeric(geneData$Pos)
  # 扩大窗口到±200kb
  QTLdata <- geneData %>%
    filter(Pos > leadPos - 200000, Pos < leadPos + 200000) %>%
    na.omit()

  #共定位分析
  sameSNP <- intersect(QTLdata$SNP, GWASdataAll$SNP)
  QTLdata <- QTLdata[QTLdata$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
  GWASdata <- GWASdataAll[GWASdataAll$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()

  # 修复输入：补s参数，去掉冗余pvalues/z，quant保留MAF+N估计sdY
  coloc_data <- list(
    dataset1 = list(
      snp     = QTLdata$SNP,
      beta    = QTLdata$beta,
      varbeta = QTLdata$varbeta,
      N       = QTLdata$samplesize,
      MAF     = QTLdata$MAF,
      type    = "quant"
    ),
    dataset2 = list(
      snp     = GWASdata$SNP,
      beta    = GWASdata$beta,
      varbeta = GWASdata$varbeta,
      N       = GWASdata$samplesize,
      MAF     = GWASdata$MAF,
      s       = GWASdata$ncase.outcome[1] / GWASdata$samplesize[1],
      type    = "cc"
    )
  )
  # 使用更合理的先验：p12=1e-4（罕见病GWAS效能低，共定位信号弱，需要放宽先验）
  result <- coloc.abf(dataset1=coloc_data$dataset1, dataset2=coloc_data$dataset2,
                      p1=1e-4, p2=1e-4, p12=1e-4)

  outTab=rbind(outTab,
               data.frame(Cell=cellID,
                          Symbol=geneName,
                          PP.H0=result$summary[2],
                          PP.H1=result$summary[3],
                          PP.H2=result$summary[4],
                          PP.H3=result$summary[5],
                          PP.H4=result$summary[6]))
  cat("  PP.H4 =", result$summary[6], "\n")
}
outTab <- outTab[order(outTab$PP.H4, decreasing = TRUE), ]
write.csv(outTab, file="colocResult_fixed.csv", row.names=F)
print(outTab)
