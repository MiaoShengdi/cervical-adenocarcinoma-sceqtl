## --------------------------------------------------------------

########################################################################
# 手工等位基因对齐 + Steiger + 向量化 Wald/IVW（分钟级）
########################################################################
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
setwd("E:/宫颈腺癌sceqtl")
outdir <- "依据模拟审稿意见进行修改/MR_rerun"

exp <- fread("3.sceqtl/1.MR/exposure.5e-06_1000kb_0.01r2.csv",
             select = c("CELL_ID","CELL_TYPE","SNP","id.exposure","exposure",
                        "chr.exposure","pos.exposure","effect_allele.exposure",
                        "other_allele.exposure","beta.exposure","se.exposure",
                        "eaf.exposure","pval.exposure","samplesize.exposure"))
out <- fread("3.sceqtl/1.MR/finngen_R12_C3_CERVIX_ADENO_EXALLC.gz",
             select = c("rsids","ref","alt","beta","sebeta","pval","af_alt"))
setnames(out, c("rsids","ref","alt","beta","sebeta","pval","af_alt"),
              c("SNP","other_allele.outcome","effect_allele.outcome",
                "beta.outcome","se.outcome","pval.outcome","eaf.outcome"))
out <- out[!is.na(SNP) & SNP != ""][!duplicated(SNP)]

m <- merge(exp, out, by = "SNP", all = FALSE)
cat("matched rows:", nrow(m), "\n")

comp <- c(A = "T", T = "A", C = "G", G = "C")
ea <- m$effect_allele.exposure; eb <- m$other_allele.exposure
oa <- m$effect_allele.outcome;  ob <- m$other_allele.outcome
pal <- (ea %in% c("A","T") & eb %in% c("A","T")) | (ea %in% c("C","G") & eb %in% c("C","G"))
amb <- pal & (pmin(m$eaf.exposure, 1 - m$eaf.exposure) > 0.42) &
             (pmin(m$eaf.outcome, 1 - m$eaf.outcome) > 0.42)

direct  <- ea == oa & eb == ob
swap    <- ea == ob & eb == oa
strandS <- comp[ea] == ob & comp[eb] == oa
strandD <- comp[ea] == oa & comp[eb] == ob

keep <- (direct | swap | strandS | strandD) & !amb
cat("direct", sum(direct), "swap", sum(swap), "strandS", sum(strandS),
    "strandD", sum(strandD), "ambiguous dropped", sum(amb), "kept", sum(keep), "\n")

m <- m[keep]
flip <- swap[keep] | strandS[keep]
m[flip, `:=`(beta.outcome = -beta.outcome, eaf.outcome = 1 - eaf.outcome)]

dat <- as.data.frame(m)
dat$units.exposure <- "SD"
dat$units.outcome <- "log odds"
dat$samplesize.outcome <- 222220
dat$ncase.outcome <- 142
dat$ncontrol.outcome <- 222078
dat$id.outcome <- "finngen_ADC"
dat$outcome <- "Cervical adenocarcinoma"
dat$mr_keep <- TRUE
dat <- steiger_filtering(dat)
cat("steiger done; kept", sum(dat$mr_keep == "TRUE"), "/", nrow(dat), "\n")

DT <- as.data.table(dat)[mr_keep == "TRUE"]
DT[, `:=`(bx = beta.exposure, by = beta.outcome, sy = se.outcome, sx = se.exposure)]
prim <- DT[, {
  if (.N == 1L) {
    list(nsnp = 1L, method = "Wald ratio",
         b = by / bx, se = sy / abs(bx))
  } else {
    list(nsnp = .N, method = "IVW",
         b = sum(bx * by / sy^2) / sum(bx^2 / sy^2),
         se = sqrt(1 / sum(bx^2 / sy^2)))
  }
}, by = .(id.exposure, exposure)]
prim[, pval := 2 * pnorm(-abs(b / se))]
prim[, `:=`(or = exp(b), or_lci = exp(b - 1.96*se), or_uci = exp(b + 1.96*se))]
prim[, qval := p.adjust(pval, method = "BH")]
prim[, neglog10P := -log10(pval)]
prim[, Fmean := DT[, mean(bx^2 / sx^2), by = id.exposure][match(prim$id.exposure, id.exposure), V1]]
setnames(prim, "Fmean", "F_mean")

cell <- unique(exp[, .(id.exposure, CELL_ID, CELL_TYPE)])
prim <- merge(prim, cell, by = "id.exposure", all.x = TRUE)
fwrite(prim, file.path(outdir, "mr_primary_steiger.csv"))

## 敏感性（nsnp>=3）
sens <- DT[, if (.N >= 3L) {
  w <- bx^2 / sy^2
  b_f <- sum(bx * by / sy^2) / sum(bx^2 / sy^2)
  se_f <- sqrt(1 / sum(bx^2 / sy^2))
  fit <- lm(by ~ bx, weights = 1 / sy^2)
  cf <- summary(fit)$coefficients
  Q <- sum(w * (by / bx - b_f)^2)
  list(nsnp = .N, ivw_b = b_f, ivw_p = 2*pnorm(-abs(b_f/se_f)),
       egger_b = cf[2,1], egger_se = cf[2,2], egger_p = cf[2,4],
       egger_int_p = cf[1,4], Q = Q, Q_df = .N-1,
       Q_p = pchisq(Q, .N-1, lower.tail = FALSE))
} else NULL, by = .(id.exposure)]
fwrite(sens, file.path(outdir, "mr_sensitivity_nsnp3.csv"))

cat("\n=== summary ===\n")
cat("exposures tested:", nrow(prim), "\n")
cat("single-SNP:", sum(prim$nsnp == 1), " multi-SNP:", sum(prim$nsnp > 1), "\n")
cat("nominal P<0.05:", sum(prim$pval < 0.05),
    sprintf("(%.2f%%)\n", 100*mean(prim$pval < 0.05)), "\n")
cat("FDR q<0.05:", sum(prim$qval < 0.05), " min q:", signif(min(prim$qval), 3), "\n")
print(prim[pval < 0.05, .N, by = CELL_TYPE][order(-N)])
fwrite(prim[pval < 0.05], file.path(outdir, "mr_nominal_steiger.csv"))
cat("done\n")
