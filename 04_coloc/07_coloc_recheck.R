## --------------------------------------------------------------

########################################################################
# 共定位复核：按原始规则（lead eQTL ±50 kb）重算，显式给出
#   N、s（病例比例）、MAF、varbeta、等位基因对齐，并输出 PP.H0–H4、
#   区域 SNP 数、GWAS 最小 P、lead 变异 GWAS P
########################################################################
suppressPackageStartupMessages({ library(data.table); library(coloc) })
setwd("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/coloc_rerun")

finn <- fread("finn_subset.csv")
setnames(finn, c("#chrom","pos","ref","alt","rsids","beta","sebeta","pval","af_alt"),
                c("chr","pos","ref","alt","SNP","b_g","se_g","p_g","af_g"))
finn <- finn[!is.na(SNP) & SNP != ""][!duplicated(SNP)]

comp <- c(A="T", T="A", C="G", G="C")
res <- list()
files <- list.files(".", pattern = "^eqtl_.*\\.csv\\.gz$")
cat("files:", files, "\n")
for (f in files) {
  cell <- sub("eqtl_", "", sub("\\.csv\\.gz", "", f))
  q <- fread(f)
  setnames(q, c("RSID","A1","A2","A2_FREQ_ONEK1K","P_VALUE","beta","se"),
                c("SNP","a1","a2","eaf","p_q","b_q","se_q"))
  q <- q[!is.na(SNP) & SNP != ""]
  for (g in unique(q$GENE)) {
    d <- q[GENE == g]
    d <- d[!duplicated(SNP)]
    if (nrow(d) < 5) next
    lead <- d[which.min(p_q)]
    d <- d[abs(POS - lead$POS) <= 50000]
    m <- merge(d, finn, by = "SNP")
    if (nrow(m) < 5) {
      cat("skip", cell, g, "merged", nrow(m), "\n"); next
    }
    # 等位基因对齐（eQTL a1/a2 vs GWAS alt/ref）
    direct  <- m$a1 == m$alt & m$a2 == m$ref
    swap    <- m$a1 == m$ref & m$a2 == m$alt
    strandS <- comp[m$a1] == m$ref & comp[m$a2] == m$alt
    strandD <- comp[m$a1] == m$alt & comp[m$a2] == m$ref
    keep <- direct | swap | strandS | strandD
    m <- m[keep]
    flip <- swap[keep] | strandS[keep]
    m[flip, `:=`(b_g = -b_g, af_g = 1 - af_g)]
    if (nrow(m) < 5) { cat("skip(align)", cell, g, "\n"); next }

    d1 <- list(snp = m$SNP, beta = m$b_q, varbeta = m$se_q^2,
               N = 982, MAF = pmin(m$eaf, 1 - m$eaf), type = "quant")
    d2 <- list(snp = m$SNP, beta = m$b_g, varbeta = m$se_g^2,
               N = 222220, s = 142 / 222220,
               MAF = pmin(m$af_g, 1 - m$af_g), type = "cc")
    r <- try(coloc.abf(d1, d2), silent = TRUE)
    if (inherits(r, "try-error")) { cat("fail", cell, g, r, "\n"); next }
    res[[length(res) + 1]] <- data.table(
      cell = cell, gene = g, nSNP = r$summary[["nsnps"]],
      min_gwas_p = min(m$p_g), lead_gwas_p = m$p_g[m$SNP == lead$SNP][1],
      PPH0 = r$summary[["PP.H0.abf"]], PPH1 = r$summary[["PP.H1.abf"]],
      PPH2 = r$summary[["PP.H2.abf"]], PPH3 = r$summary[["PP.H3.abf"]],
      PPH4 = r$summary[["PP.H4.abf"]])
  }
}
out <- rbindlist(res)
fwrite(out, "coloc_recheck.csv")
print(out[order(-PPH4)])
cat("done\n")
