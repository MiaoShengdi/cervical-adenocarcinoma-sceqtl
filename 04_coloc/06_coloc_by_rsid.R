## --------------------------------------------------------------

## coloc.abf re-analysis with RSID-based matching and explicit N / s / MAF
## output: coloc_rsid.csv (one row per cell x gene)

suppressPackageStartupMessages({library(data.table); library(coloc)})

setwd("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/coloc_rerun")
finn <- fread("finn_rsid_all.csv")
setnames(finn, c("key","cell_f","gene_f","rsid","ref_f","alt_f","af_f","beta_f","se_f","p_f","chrom","pos"))
finn[, cell_f := sub("\\.$", "", cell_f)]

COMP <- c(A="T", T="A", C="G", G="C")
out <- list()

files <- list.files(pattern = "^eqtl_.*\\.csv\\.gz$")
for (f in files) {
  cell <- sub("^eqtl_", "", sub("\\.csv\\.gz$", "", f))
  e <- fread(f)
  for (g in unique(e$GENE)) {
    ee <- e[GENE == g]
    ff <- finn[cell_f == cell & gene_f == g]
    if (nrow(ff) == 0) { cat("NO GWAS", cell, g, "\n"); next }
    ee <- ee[!duplicated(RSID)]
    ff <- ff[!duplicated(rsid)]
    m <- merge(ee, ff, by.x = "RSID", by.y = "rsid")

    ## allele alignment: eQTL effect allele = A1, other = A2
    a1 <- toupper(m$A1); a2 <- toupper(m$A2)
    rf <- toupper(m$ref_f); al <- toupper(m$alt_f)
    palin <- (a1 == COMP[a2])                      # A/T or C/G
    direct <- a1 == al & a2 == rf
    swap   <- a1 == rf & a2 == al
    strandS <- COMP[a1] == al & COMP[a2] == rf
    strandD <- COMP[a1] == rf & COMP[a2] == al
    keep <- !palin & (direct | swap | strandS | strandD)

    bg <- ifelse(direct | strandS,  m$beta_f, -m$beta_f)
    af <- ifelse(direct | strandS,  m$af_f, 1 - m$af_f)
    maf <- pmin(m$A2_FREQ_ONEK1K, 1 - m$A2_FREQ_ONEK1K)

    d <- data.table(snp = m$RSID, beta_e = m$beta, se_e = m$se,
                    beta_g = bg, se_g = m$se_f, maf = maf,
                    p_g = m$p_f, p_e = m$P_VALUE)[keep]
    d <- d[!is.na(beta_g) & !is.na(se_g) & se_g > 0 & se_e > 0 & maf > 0 & maf < 0.5]
    if (nrow(d) < 5) { cat("TOO FEW", cell, g, nrow(d), "\n"); next }

    D1 <- list(snp = d$snp, beta = d$beta_e, varbeta = d$se_e^2, type = "quant",
               N = 982, MAF = d$maf, sdY = 1)
    D2 <- list(snp = d$snp, beta = d$beta_g, varbeta = d$se_g^2, type = "quant",
               N = 222220, s = 142/222220, MAF = d$maf, sdY = 1)
    res <- try(coloc.abf(D1, D2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5), silent = TRUE)
    if (inherits(res, "try-error")) { cat("FAIL", cell, g, "\n"); next }
    s <- res$summary
    ns <- as.integer(s["nsnps"])
    lead <- d[which.min(p_g)]
    out[[length(out) + 1]] <- data.table(
      cell = cell, gene = g, nsnps = ns,
      PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]], PP.H2 = s[["PP.H2.abf"]],
      PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]],
      min_p_gwas = min(d$p_g), lead_snp = lead$snp, lead_p_gwas = lead$p_g,
      max_z_gwas = max(abs(d$beta_g / d$se_g)),
      min_p_eqtl = min(d$p_e))
    cat(sprintf("%-10s %-10s n=%3d H4=%.3f H3=%.3f H1=%.3f\n", cell, g, ns,
                s[["PP.H4.abf"]], s[["PP.H3.abf"]], s[["PP.H1.abf"]]))
  }
}
ans <- rbindlist(out, fill = TRUE)
fwrite(ans, "coloc_rsid.csv")
cat("\nWROTE coloc_rsid.csv rows:", nrow(ans), "\n")
print(ans[order(-PP.H4)][1:10])
