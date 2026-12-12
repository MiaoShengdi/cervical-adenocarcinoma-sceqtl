## --------------------------------------------------------------

# ============================================================
# Master runner: replicates sceQTL17.coloc_fixed.R logic for all
# 10 cell types. Keeps analysis identical:
#   - eQTL window: gene +/- 100kb -> lead SNP +/- 200kb
#   - priors: p1=1e-4, p2=1e-4, p12=1e-4
#   - coloc.abf with dataset1 (quant) + dataset2 (cc, s = ncase/N)
# Changes vs user's fixed script:
#   1. outcomeFile -> finngen_R12_C3_CERVIX_ADENO_EXALLC.gz (the file
#      actually present; "m81.gz" matches nothing in the manifest)
#   2. fread(select=...) to read only needed columns (memory-safe for
#      multi-GB gz tables); identical selected fields as original.
# Usage: Rscript run_coloc_all.R [cell1 cell2 ...]   (default: all 10)
# ============================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(coloc)
})

rootDir  <- "E:/宫颈腺癌sceqtl/共定位wuhaojieguo/腺癌共定位"
cells    <- c("bin","bmem","cd4et","cd4nc","cd8et","cd8nc",
              "cd8s100b","monoc","mononc","nk")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) cells <- args

# ---------- outcome (GWAS) data, shared by all cell types ----------
# Use the first cell dir's copy (identical file in every dir)
outcomeFile <- "finngen_R12_C3_CERVIX_ADENO_EXALLC.gz"
finnAnnFile <- "R11_manifest.xls"

cat("== Loading outcome GWAS + manifest ==", "\n")
data0 <- data.table::fread(file.path(rootDir, cells[1], outcomeFile),
                           header = TRUE, sep = "\t", check.names = FALSE,
                           select = c("rsids","#chrom","pos","alt","ref",
                                      "af_alt","beta","sebeta","pval"))
finn_info <- fread(file.path(rootDir, cells[1], finnAnnFile), data.table = FALSE)
trait_row <- finn_info[grepl(outcomeFile, finn_info$url), ]
stopifnot(nrow(trait_row) == 1)
data0$ncase.outcome    <- trait_row$num_cases
data0$ncontrol.outcome <- trait_row$num_controls
data0$samplesize.outcome <- trait_row$num_cases + trait_row$num_controls
cat("  trait:", trait_row$phenocode,
    " ncase:", trait_row$num_cases,
    " nctrl:", trait_row$num_controls, "\n")

data1 <- data0 %>% dplyr::select("rsids","#chrom","pos","alt","ref",
                                 "af_alt","beta","sebeta","pval",
                                 "samplesize.outcome","ncase.outcome")
data2 <- as.data.frame(data1)
data2$varbeta <- data2$sebeta^2
data2$MAF <- ifelse(data2$af_alt < 0.5, data2$af_alt, 1 - data2$af_alt)
data3 <- subset(data2, !duplicated(rsids))
data3$samplesize <- data3$samplesize.outcome
GWASdataAll <- data3 %>% na.omit()
colnames(GWASdataAll)[colnames(GWASdataAll) == "rsids"] <- "SNP"
colnames(GWASdataAll)[colnames(GWASdataAll) == "pval"]  <- "P"
rm(data0, data1, data2, data3); gc()
cat("  GWAS rows after dedup/na.omit:", nrow(GWASdataAll), "\n")

# ---------- loop over cell types ----------
for (cellID in cells) {
  cat("\n############################################################\n")
  cat("## Cell type:", cellID, "\n")
  cat("############################################################\n")
  setwd(file.path(rootDir, cellID))

  snpFile     <- "sig.SNP.csv"
  posFile     <- "refer.genePos.txt"
  exposureFile <- paste0(cellID, "_eqtl_table.tsv.gz")

  allGeneRT <- read.table(snpFile, header = TRUE, sep = ",", check.names = FALSE)
  allGeneRT$Gene <- gsub("(.+)__(.+)__(.+)", "\\3", allGeneRT$id.exposure)
  allGeneRT$id.exposure <- gsub("(.+?)__(.+)", "\\1", allGeneRT$id.exposure)
  allGeneRT <- allGeneRT[allGeneRT$id.exposure == cellID, ]
  cat("  significant genes:", nrow(allGeneRT), "\n")

  # exposure (eQTL) data - select only needed columns
  data1 <- data.table::fread(exposureFile, header = TRUE, sep = "\t",
                             check.names = FALSE,
                             select = c("RSID","CHR","POS","A2","A1",
                                        "A2_FREQ_ONEK1K","beta","se",
                                        "P_VALUE","GENE"))
  data2 <- data1 %>%
    dplyr::select("RSID","CHR","POS","A2","A1","A2_FREQ_ONEK1K","beta","se","P_VALUE","GENE")
  rm(data1); gc()
  colnames(data2) <- c('SNP','chrom',"Pos",'effect_allele','other_allele',
                       "MAF","beta","se","P","GENE")
  data2$MAF <- ifelse(data2$MAF < 0.5, data2$MAF, 1 - data2$MAF)
  data2 <- data2[data2$MAF > 0 & data2$MAF < 1, ]
  samplesize <- unique(allGeneRT$samplesize.exposure)
  stopifnot(length(samplesize) == 1)
  data2$samplesize <- samplesize
  cat("  eQTL rows:", nrow(data2), " N(eQTL):", samplesize, "\n")

  posRT <- read.table(posFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
  sameGene <- intersect(allGeneRT$Gene, row.names(posRT))
  cat("  genes to test:", paste(sameGene, collapse = ", "), "\n")

  outTab <- data.frame()
  for (geneName in sameGene) {
    cat("  Processing:", geneName, "\n")
    geneChr   <- posRT[geneName, "Chr"]
    geneStart <- posRT[geneName, "Start"]
    geneEnd   <- posRT[geneName, "End"]

    data3 <- as.data.frame(data2)
    data3 <- data3[data3$GENE == geneName, ]
    data3$varbeta <- data3$se^2
    data3 <- subset(data3, !duplicated(SNP))
    geneData <- data3 %>% filter(chrom == geneChr,
                                 Pos > geneStart - 100000,
                                 Pos < geneEnd + 100000) %>% na.omit()
    lead <- geneData %>% dplyr::arrange(P)
    leadPos <- lead$Pos[1]
    geneData$Pos <- as.numeric(geneData$Pos)
    QTLdata <- geneData %>%
      filter(Pos > leadPos - 200000, Pos < leadPos + 200000) %>%
      na.omit()

    sameSNP <- intersect(QTLdata$SNP, GWASdataAll$SNP)
    QTLdata <- QTLdata[QTLdata$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()
    GWASdata <- GWASdataAll[GWASdataAll$SNP %in% sameSNP, ] %>% dplyr::arrange(SNP) %>% na.omit()

    if (nrow(QTLdata) < 2 | nrow(GWASdata) < 2) {
      cat("    WARNING: too few shared SNPs (", nrow(QTLdata), "); skipping\n")
      next
    }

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
    result <- coloc.abf(dataset1 = coloc_data$dataset1,
                        dataset2 = coloc_data$dataset2,
                        p1 = 1e-4, p2 = 1e-4, p12 = 1e-4)

    outTab <- rbind(outTab,
                    data.frame(Cell = cellID,
                               Symbol = geneName,
                               PP.H0 = result$summary[2],
                               PP.H1 = result$summary[3],
                               PP.H2 = result$summary[4],
                               PP.H3 = result$summary[5],
                               PP.H4 = result$summary[6]))
    cat("    PP.H4 =", result$summary[6], "\n")
  }

  if (nrow(outTab) > 0) {
    outTab <- outTab[order(outTab$PP.H4, decreasing = TRUE), ]
    write.csv(outTab, file = "colocResult_fixed.csv", row.names = FALSE)
    cat("  >> wrote colocResult_fixed.csv with", nrow(outTab), "genes\n")
    print(outTab)
  } else {
    cat("  !! no coloc results for", cellID, "\n")
  }
  rm(data2, data3, outTab); gc()
}

cat("\n== ALL DONE ==", "\n")
