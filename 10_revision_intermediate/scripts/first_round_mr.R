## First-round (unconditional) eQTL sensitivity analysis: use ROUND==1 statistics for the same instrument SNPs
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
setwd("E:/宫颈腺癌sceqtl")
outdir <- "C:/Users/miaos/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/rev"

comp <- c(A = "T", T = "A", C = "G", G = "C")
harmonise_pairs <- function(exp, out, label) {
  out <- out[!is.na(SNP) & SNP != ""][!duplicated(SNP)]
  m <- merge(exp, out, by = "SNP", all = FALSE)
  ea <- m$effect_allele.exposure; eb <- m$other_allele.exposure
  oa <- m$effect_allele.outcome;  ob <- m$other_allele.outcome
  pal <- (ea %in% c("A","T") & eb %in% c("A","T")) | (ea %in% c("C","G") & eb %in% c("C","G"))
  amb <- pal & (pmin(m$eaf.exposure, 1 - m$eaf.exposure) > 0.42) &
               (pmin(m$eaf.outcome,  1 - m$eaf.outcome)  > 0.42)
  direct  <- ea == oa & eb == ob
  swap    <- ea == ob & eb == oa
  strandS <- comp[ea] == ob & comp[eb] == oa
  strandD <- comp[ea] == oa & comp[eb] == ob
  ok <- direct | swap | strandS | strandD
  m[, `:=`(palindromic = pal, ambiguous = amb, alignable = ok,
           alignment = fifelse(direct, "direct",
                fifelse(swap, "swap",
                fifelse(strandS, "strand flip + swap",
                fifelse(strandD, "strand flip", "mismatch")))))]
  m[, retained := ok & !ambiguous]
  m[, dup_record := FALSE]
  setorder(m, id.exposure, SNP, pval.exposure, na.last = TRUE)
  m[retained == TRUE, dup_record := duplicated(paste(id.exposure, SNP))]
  m[, used := retained & !dup_record]
  keep <- m[used == TRUE]
  flip <- keep$alignment %in% c("swap", "strand flip + swap")
  keep[flip, `:=`(beta.outcome = -beta.outcome, eaf.outcome = 1 - eaf.outcome,
                  effect_allele.outcome = other_allele.outcome,
                  other_allele.outcome = effect_allele.outcome)]
  cat(sprintf("[%s] exposure rows %d | matched %d | retained %d | ambiguous %d | mismatch %d | duplicates dropped %d | used %d\n",
              label, nrow(exp), nrow(m), sum(m$retained), sum(m$ambiguous),
              sum(!m$alignable), sum(m$retained & m$dup_record), sum(m$used)))
  list(all = m, keep = keep)
}
run_mr <- function(keep, label) {
  keep[, `:=`(bx = beta.exposure, by = beta.outcome, sx = se.exposure, sy = se.outcome)]
  prim <- keep[, {
    if (.N == 1L) list(nsnp = 1L, method = "Wald ratio", b = by / bx, se = sy / abs(bx))
    else list(nsnp = .N, method = "IVW",
              b = sum(bx * by / sy^2) / sum(bx^2 / sy^2),
              se = sqrt(1 / sum(bx^2 / sy^2)))
  }, by = .(id.exposure, exposure)]
  prim[, pval := 2 * pnorm(-abs(b / se))]
  prim[, `:=`(or = exp(b), or_lci = exp(b - 1.96 * se), or_uci = exp(b + 1.96 * se))]
  prim[, qval := p.adjust(pval, method = "BH")]
  prim[, F_mean := keep[, mean(bx^2 / sx^2), by = id.exposure][match(prim$id.exposure, id.exposure), V1]]
  cell <- unique(keep[, .(id.exposure, CELL_ID, CELL_TYPE)])
  prim <- merge(prim, cell, by = "id.exposure", all.x = TRUE)
  cat(sprintf("[%s] estimates %d | nSNP sum %d | single %d | multi %d | nominal %d (%.1f%%) | min q %.3g | q<0.05 %d\n",
              label, nrow(prim), sum(prim$nsnp), sum(prim$nsnp == 1), sum(prim$nsnp > 1),
              sum(prim$pval < 0.05), 100 * mean(prim$pval < 0.05), min(prim$qval), sum(prim$qval < 0.05)))
  chisq <- qchisq(1 - prim$pval, 1)
  cat(sprintf("[%s] lambdaGC = %.4f | median P = %.4f | frac P>0.5 = %.3f\n",
              label, median(chisq) / qchisq(0.5, 1), median(prim$pval), mean(prim$pval > 0.5)))
  prim
}

exp0 <- fread("3.sceqtl/1.MR/exposure.5e-06_1000kb_0.01r2.csv")
r1 <- fread(file.path(outdir, "round1_exposure_records.tsv"))
setnames(r1, c("CELL_ID","GENE","RSID"), c("CELL_ID","Gene","SNP"))
cat("exposure rows", nrow(exp0), " round1 records", nrow(r1), "\n")
m <- merge(exp0, r1[, .(CELL_ID, Gene, SNP, P1, B1, SE1)], by = c("CELL_ID","Gene","SNP"), all.x = TRUE)
cat("merged rows", nrow(m), " unmatched", sum(is.na(m$P1)), "\n")
cat("round1 P >= 5e-6 rows:", sum(m$P1 >= 5e-6), "\n")
cat("identical to exposure p:", sum(abs(m$P1 - m$pval.exposure) < 1e-12), "of", nrow(m), "\n")
m[, `:=`(beta.exposure = B1, se.exposure = SE1, pval.exposure = P1)]
m <- m[!is.na(P1) & P1 < 5e-6]
cat("rows kept (round1 P<5e-6):", nrow(m), " unique id:", uniqueN(m$id.exposure), "\n")
cat("duplicate (id,SNP) after round1:", sum(duplicated(paste(m$id.exposure, m$SNP))), "\n")

out <- fread("3.sceqtl/1.MR/finngen_R12_C3_CERVIX_ADENO_EXALLC.gz",
             select = c("rsids","ref","alt","beta","sebeta","pval","af_alt"))
setnames(out, c("rsids","ref","alt","beta","sebeta","pval","af_alt"),
              c("SNP","other_allele.outcome","effect_allele.outcome",
                "beta.outcome","se.outcome","pval.outcome","eaf.outcome"))
h <- harmonise_pairs(m, out, "ADC-round1")
prim <- run_mr(copy(h$keep), "ADC-round1")

Fvec <- prim$F_mean
R2 <- Fvec / (Fvec + 980)
cat("median F:", median(Fvec), " IQR:", quantile(Fvec, c(.25,.75)), " min:", min(Fvec), "\n")
cat("median R2 %:", 100*median(R2), " 10-90%:", 100*quantile(R2, c(.1,.9)), "\n")
cat("nSNP distr:\n"); print(table(prim$nsnp))
print(prim[order(pval)][1:12, .(exposure, nsnp, or = round(or,2), pval = signif(pval,3), qval = signif(qval,3))])
for (g in c("RAC1","PRMT2","CMTM8","SERPINB6")) {
  cat("\n==", g, "\n")
  print(prim[grepl(paste0("__", g, "$"), exposure)][order(pval), .(cell = CELL_TYPE, nsnp, or = round(or,2), or_lci = round(or_lci,2), or_uci = round(or_uci,2), pval = signif(pval,3), qval = signif(qval,3))])
}
fwrite(prim, file.path(outdir, "first_round_sensitivity_MR.csv"))