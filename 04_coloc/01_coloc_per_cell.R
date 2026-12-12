## --------------------------------------------------------------

###### 由 sceQTL17.coloc.R 改写：coloc 计算不变，画图改用 drugGene13.coloc.R 的 geni.plots::fig_region_stack
###### 目的：绕开 locuscomparer（只发在 GitHub，装不上时无法连库）

#install.packages(c("dplyr","data.table","coloc"))
#if (!require("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")
#BiocManager::install("VariantAnnotation")
#install.packages("devtools")
#devtools::install_github("mrcieu/ieugwasr",force = TRUE)
#devtools::install_github("mrcieu/gwasglue", force = TRUE)
#devtools::install_github("mrcieu/gwasvcf", force = TRUE)
#install.packages("ggplot2")
#install.packages("patchwork")
# geni.plots 与 13 号脚本用的是同一个包，本地已有即可

library(dplyr)
library(data.table)
library(coloc)
library(VariantAnnotation)
library(gwasglue)
library(ggplot2)
library(patchwork)
library(geni.plots)

#输入文件
snpFile = "sig.SNP.csv"                              #显著SNP的文件
posFile = "refer.genePos.txt"                        #基因的参考文件
exposureFile = "cd4et_eqtl_table.tsv.gz"             #暴露数据文件
outcomeFile = "finngen_R12_C3_CERVIX_ADENO_EXALLC.gz" #结局数据文件
finnAnnFile = "R11_manifest.xls"

#作图设置
PPH4plot = 0      #PPH4 达到多少才画图，0 表示全部基因都画；想只画高置信的可设 0.75
buildUse = 37     #eQTL 位置是 GRCh37 就填 37，GRCh38 填 38

#LD 设置（决定点有没有颜色）
#点的颜色按 LD 的 r2 上色，没有 LD 矩阵就只有一个颜色。按这个顺序取：
#  1) 本地 1000G 参考面板 + plink（默认走这条，不联网）
#  2) OpenGWAS 的 ld_matrix，需要 token
#  3) LDlinkR，需要 token
refBfile  = "E:/宫颈腺癌sceqtl/3.sceqtl/data_maf0.01_rs_ref/data_maf0.01_rs_ref"
plinkBin  = "E:/宫颈腺癌sceqtl/3.sceqtl/plink_win64/plink.exe"
opengwas_token = ""      #留空表示不用这一路
ldlink_token = ""        #留空表示不用这一路
ld_pop = "EUR"           #人群

#用本地参考面板算 r2 矩阵（plink --r square 输出的就是 r2）
getLD_local <- function(snps, refBfile, plinkBin){
  if (!file.exists(paste0(refBfile, ".bed")) || !file.exists(plinkBin)) return(NULL)
  tmp <- tempfile(pattern="ld_")
  snpFile <- paste0(tmp, ".txt")
  writeLines(snps, snpFile)
  out <- paste0(tmp, "_out")
  system2(plinkBin,
          c("--bfile", refBfile, "--extract", snpFile, "--r2", "square",
            "--write-snplist", "--keep-allele-order", "--out", out),
          stdout=FALSE, stderr=FALSE)
  ldFile <- paste0(out, ".ld")
  listFile <- paste0(out, ".snplist")
  if (!file.exists(ldFile) || !file.exists(listFile)) return(NULL)
  #plink 的 .ld 没有行列名，按 .snplist 的顺序补上
  ids <- readLines(listFile, warn=FALSE)
  ld <- as.matrix(data.table::fread(ldFile, header=FALSE))
  if (nrow(ld) != length(ids)) return(NULL)
  rownames(ld) <- ids
  colnames(ld) <- ids
  unlink(c(snpFile, ldFile, listFile, paste0(out, ".log"), paste0(out, ".nosex")))
  return(ld)
}

#读取SNP的文件
allGeneRT = read.table(snpFile, header=T, sep=",", check.names=F)
cellID = gsub("(.+?)_(.+)", "\\1", exposureFile)
allGeneRT$Gene = gsub("(.+)__(.+)__(.+)", "\\3", allGeneRT$id.exposure)
allGeneRT$id.exposure = gsub("(.+?)__(.+)", "\\1", allGeneRT$id.exposure)
allGeneRT = allGeneRT[allGeneRT$id.exposure==cellID,]

#读取结局数据文件
data0 = data.table::fread(outcomeFile, header=T, sep="\t", check.names=F)
finn_info <- fread(finnAnnFile, data.table=F)
trait_row <- finn_info[grepl(outcomeFile, finn_info$url),]
data0$ncase.outcome <- trait_row$num_cases
data0$ncontrol.outcome <- trait_row$num_controls
data0$samplesize.outcome <- trait_row$num_cases + trait_row$num_controls

#挑选结局数据
data1 <- data0 %>% dplyr::select("rsids","#chrom","pos","alt","ref",
                                 "af_alt","beta","sebeta","pval","samplesize.outcome","ncase.outcome")
data1$samplesize = unique(allGeneRT$samplesize.outcome)
data2 <- as.data.frame(data1)
data2$varbeta <- data2$sebeta^2
data2$samplesize <- unique(allGeneRT$samplesize.outcome)
data2$MAF <- ifelse(data2$af_alt<0.5, data2$af_alt, 1-data2$af_alt)
data3 <- subset(data2, !duplicated(rsids))
data3$z = data3$beta/data3$sebeta
data3$samplesize <- data3$samplesize.outcome
GWASdataAll <- data3 %>% na.omit()
colnames(GWASdataAll)[colnames(GWASdataAll) == "rsids"] <- "SNP"
colnames(GWASdataAll)[colnames(GWASdataAll) == "pval"] <- "P"
rm(data0); rm(data1); rm(data2); rm(data3); gc()

#读取暴露数据
data1 = data.table::fread(exposureFile, header=T, sep="\t", check.names=F)
data2 <- data1 %>%
  dplyr::select("RSID","CHR","POS","A2","A1","A2_FREQ_ONEK1K","beta","se","P_VALUE","GENE")
rm(data1); gc()
colnames(data2) <- c('SNP','chrom',"Pos",'effect_allele','other_allele',
                     "MAF","beta","se","P","GENE")
data2$MAF <- ifelse(data2$MAF<0.5, data2$MAF, 1-data2$MAF)
data2 = data2[data2$MAF>0 & data2$MAF<1,]
samplesize = unique(allGeneRT$samplesize.exposure)
data2$samplesize = samplesize

#本地 LD 矩阵（兼容旧的 ld_pos.rds，没有就跳过）
ld_pos <- NULL
if (file.exists("ld_pos.rds")) ld_pos <- readRDS("ld_pos.rds")

#如果填了 OpenGWAS 的 token，写进环境里
if (nzchar(opengwas_token)) ieugwasr::set_opengwas_token(opengwas_token)
if (nzchar(ldlink_token)) ldlinkr_set <- TRUE else ldlinkr_set <- FALSE

#对基因进行循环
posRT = read.table(posFile, header=T, sep="\t", check.names=F, row.names=1)
sameGene = intersect(allGeneRT$Gene, row.names(posRT))
outTab = data.frame()
for (geneName in sameGene) {
  #基因的位置信息
  geneChr = posRT[geneName, "Chr"]
  geneStart = posRT[geneName, "Start"]
  geneEnd = posRT[geneName, "End"]

  #整理共定位所需数据
  data3 <- as.data.frame(data2)
  data3 = data3[data3$GENE==geneName,]
  data3$varbeta <- data3$se^2
  data3$z = data3$beta/data3$se
  data3 <- subset(data3, !duplicated(SNP))
  geneData <- data3 %>% filter(chrom==geneChr, Pos>geneStart-100000, Pos<geneEnd+100000) %>% na.omit()
  lead <- geneData %>% dplyr::arrange(P)
  leadPos <- lead$Pos[1]
  geneData$Pos <- as.numeric(geneData$Pos)
  QTLdata <- geneData %>%
    filter(Pos > leadPos - 50000, Pos < leadPos + 50000) %>%
    na.omit()

  #共定位分析
  sameSNP <- intersect(QTLdata$SNP, GWASdataAll$SNP)
  QTLdata <- QTLdata[QTLdata$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
  GWASdata <- GWASdataAll[GWASdataAll$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
  coloc_data <- list(dataset1=list(snp=QTLdata$SNP,beta=QTLdata$beta,varbeta=QTLdata$varbeta,
                                   N=QTLdata$samplesize,MAF=QTLdata$MAF,z = QTLdata$z,
                                   pvalues=QTLdata$P,type="quant"),
                     dataset2=list(snp=GWASdata$SNP,beta=GWASdata$beta,varbeta=GWASdata$varbeta,
                                   N=GWASdata$samplesize,MAF=GWASdata$MAF,z = GWASdata$z,
                                   pvalues=GWASdata$P,type="cc"))
  result <- coloc.abf(dataset1=coloc_data$dataset1, dataset2=coloc_data$dataset2)
  result$results %>% dplyr::arrange(desc(SNP.PP.H4))
  outTab = rbind(outTab,
                 data.frame(Cell=cellID,
                            Symbol=geneName,
                            PP.H0=result$summary[2],
                            PP.H1=result$summary[3],
                            PP.H2=result$summary[4],
                            PP.H3=result$summary[5],
                            PP.H4=result$summary[6]))

  #===== 画图：改用 geni.plots::fig_region_stack（与 13 号脚本同一套） =====
  if (result$summary[6] >= PPH4plot) {
    pFile = paste0(geneName, "_coloc.pdf")
    try({
      #1) 合并两个 trait 的 p 值与位置
      plotDat <- merge(
        GWASdata[, c("SNP","pos","P")] %>% dplyr::rename(pos_gwas = pos, P_gwas = P),
        QTLdata[, c("SNP","Pos","P")] %>% dplyr::rename(pos_qtl = Pos, P_qtl = P),
        by = "SNP"
      )
      plotDat <- as.data.frame(plotDat)
      plotDat$pos_gwas <- as.numeric(plotDat$pos_gwas)
      plotDat$P_gwas   <- as.numeric(plotDat$P_gwas)
      plotDat$P_qtl    <- as.numeric(plotDat$P_qtl)

      #2) lead SNP = SNP.PP.H4 最高
      topRow <- result$results %>% dplyr::arrange(desc(SNP.PP.H4)) %>% head(1)
      topSNP <- topRow$snp

      #3) 构造 geni.plots 期望的 assoc 数据框（pos 必须是 integer）
      assoc_df <- data.frame(
        marker   = plotDat$SNP,
        chr      = as.integer(gsub("chr", "", as.character(geneChr))),
        pos      = as.integer(plotDat$pos_gwas),
        pvalue_1 = plotDat$P_gwas,
        pvalue_2 = plotDat$P_qtl
      )

      #4) 取 LD：本地 plink 面板 → 旧 ld_pos.rds → OpenGWAS → LDlink
      corr <- NULL

      #本地 1000G 面板算 r2
      if (is.null(corr)) {
        ldLocal <- try(getLD_local(assoc_df$marker, refBfile, plinkBin), silent=TRUE)
        if (!inherits(ldLocal, "try-error") && !is.null(ldLocal)) {
          keep <- intersect(assoc_df$marker, rownames(ldLocal))
          if (length(keep) > 5 && topSNP %in% keep) {
            assoc_df <- assoc_df[match(keep, assoc_df$marker), ]
            corr <- ldLocal[keep, keep, drop=FALSE]
          }
        }
      }
      if (!is.null(ld_pos)) {
        ld_poss <- as.integer(rownames(ld_pos))
        our_pos_int <- as.integer(assoc_df$pos)
        nearest <- sapply(our_pos_int, function(p) ld_poss[which.min(abs(ld_poss - p))])
        dist <- abs(nearest - our_pos_int)
        keep <- dist <= 200
        if (sum(keep) > 5) {
          keep_idx <- which(keep)
          dup <- duplicated(nearest[keep_idx])
          if (any(dup)) keep_idx <- keep_idx[!dup]
          map_pos <- as.character(nearest[keep_idx])
          if (topSNP %in% assoc_df$marker[keep_idx]) {
            corr <- ld_pos[map_pos, map_pos, drop=FALSE]
            rownames(corr) <- colnames(corr) <- assoc_df$marker[keep_idx]
            assoc_df <- assoc_df[keep_idx, ]
          }
        }
      }

      #OpenGWAS 的 ld_matrix
      if (is.null(corr) && nzchar(opengwas_token)) {
        ldTry <- try(ieugwasr::ld_matrix(assoc_df$marker, pop=ld_pop, with_alleles=FALSE),
                     silent=TRUE)
        if (!inherits(ldTry, "try-error") && !is.null(ldTry)) {
          keep <- intersect(assoc_df$marker, rownames(ldTry))
          if (length(keep) > 5 && topSNP %in% keep) {
            corr <- ldTry[keep, keep, drop=FALSE]
            assoc_df <- assoc_df[match(keep, assoc_df$marker), ]
          }
        }
      }

      #LDlinkR 的 LDmatrix
      if (is.null(corr) && ldlinkr_set) {
        ldTry <- try(LDlinkR::LDmatrix(snps = assoc_df$marker, pop = ld_pop,
                                       token = ldlink_token, genome_build = "grch37"),
                     silent=TRUE)
        if (!inherits(ldTry, "try-error") && !is.null(ldTry)) {
          rn <- as.character(ldTry[[1]])
          ldMat <- as.matrix(ldTry[, -1, drop=FALSE])
          ldMat <- apply(ldMat, 2, as.numeric)
          rownames(ldMat) <- rn
          colnames(ldMat) <- rn
          keep <- intersect(assoc_df$marker, rn)
          if (length(keep) > 5 && topSNP %in% keep) {
            corr <- ldMat[keep, keep, drop=FALSE]
            assoc_df <- assoc_df[match(keep, assoc_df$marker), ]
          }
        }
      }

      if (is.null(corr)) {
        cat("没有 LD 数据，", geneName, "这张图只能单色。填 opengwas_token 后重跑即可上色。\n")
      }

      #5) 画图
      p <- fig_region_stack(
        data       = assoc_df,
        corr       = corr,
        traits     = c(paste0("GWAS:", outcomeFile), paste0("eQTL:", geneName, " (", cellID, ")")),
        top_marker = topSNP,
        r2         = TRUE,
        build      = buildUse,
        genebar    = FALSE,
        girafe     = FALSE,
        legend     = TRUE
      )
      pdf(file=pFile, width=9, height=8)
      print(p)
      dev.off()
    }, silent=TRUE)
    if (!file.exists(pFile)) cat("画图失败：", geneName, "\n")
  }
}
#输出共定位分析的结果
outTab <- outTab[order(outTab$PP.H4, decreasing = TRUE), ]
write.csv(outTab, file="colocResult.csv", row.names=F)
