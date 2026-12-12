## --------------------------------------------------------------

########################################################################
# MR 重跑：删除 “剔除结局 P<0.05” 的错误过滤，改用 Steiger 过滤
########################################################################
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })

setwd("E:/宫颈腺癌sceqtl")
outdir <- "依据模拟审稿意见进行修改/MR_rerun"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

message("== read exposure")
exp <- fread("3.sceqtl/1.MR/exposure.5e-06_1000kb_0.01r2.csv")
cat("cols:", paste(names(exp), collapse=" | "), "\n")

exposure_dat <- data.frame(
  SNP = exp$SNP,
  beta.exposure = exp$beta.exposure,
  se.exposure = exp$se.exposure,
  pval.exposure = exp$pval.exposure,
  effect_allele.exposure = exp$effect_allele.exposure,
  other_allele.exposure = exp$other_allele.exposure,
  eaf.exposure = exp$eaf.exposure,
  id.exposure = exp$id.exposure,
  exposure = exp$exposure,
  samplesize.exposure = exp$samplesize.exposure,
  chr.exposure = exp$chr.exposure,
  pos.exposure = exp$pos.exposure,
  mr_keep.exposure = TRUE,
  pval_origin.exposure = "reported",
  stringsAsFactors = FALSE
)
cat("exposures:", length(unique(exposure_dat$id.exposure)),
    " SNPs:", nrow(exposure_dat), "\n")

message("== read outcome (FinnGen R12 ADC)")
out <- fread("3.sceqtl/1.MR/finngen_R12_C3_CERVIX_ADENO_EXALLC.gz",
             select = c("rsids", "ref", "alt", "beta", "sebeta", "pval", "af_alt"))
out <- out[!is.na(rsids) & rsids != ""]
out <- out[!duplicated(rsids)]
out <- out[rsids %in% exposure_dat$SNP]
cat("outcome rows matched:", nrow(out), "\n")

outcome_dat <- data.frame(
  SNP = out$rsids,
  beta.outcome = out$beta, se.outcome = out$sebeta, pval.outcome = out$pval,
  effect_allele.outcome = out$alt,
  other_allele.outcome = out$ref,
  eaf.outcome = out$af_alt,
  outcome = "Cervical adenocarcinoma",
  id.outcome = "finngen_R12_C3_CERVIX_ADENO_EXALLC",
  samplesize.outcome = 222220,
  ncase.outcome = 142,
  ncontrol.outcome = 222078,
  stringsAsFactors = FALSE
)

message("== harmonise (action = 2)")
dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
cat("harmonised rows:", nrow(dat), "\n")

message("== Steiger filtering")
dat$units.exposure <- "SD"
dat$units.outcome <- "log odds"
dat <- steiger_filtering(dat)

message("== MR")
res <- mr(dat)

message("== primary estimate per exposure")
res_dt <- as.data.table(res)
prim <- res_dt[method %in% c("Wald ratio", "Inverse variance weighted")]
prim[, priority := fifelse(method == "Wald ratio", 1L, 2L)]
setorder(prim, id.exposure, priority)
prim <- prim[, .SD[1], by = id.exposure]
prim[, qval := p.adjust(pval, method = "BH")]
prim[, neglog10P := -log10(pval)]

fwrite(prim, file.path(outdir, "mr_primary_steiger.csv"))
fwrite(res_dt, file.path(outdir, "mr_all_methods_steiger.csv"))

cat("\n=== summary ===\n")
cat("exposures tested:", nrow(prim), "\n")
cat("nominal P<0.05:", sum(prim$pval < 0.05),
    sprintf("(%.2f%%)\n", 100*mean(prim$pval < 0.05)))
cat("FDR q<0.05:", sum(prim$qval < 0.05), "\n")
cat("min q:", min(prim$qval), "\n")

cell <- unique(exp[, .(id.exposure, CELL_TYPE)])
prim2 <- merge(prim, cell, by = "id.exposure", all.x = TRUE)
nom <- prim2[pval < 0.05]
print(nom[, .N, by = CELL_TYPE][order(-N)])
fwrite(nom, file.path(outdir, "mr_nominal_steiger.csv"))

cat("steiger kept:", paste(table(dat$mr_keep), collapse=" / "), "\n")
fwrite(dat[, .(SNP, id.exposure, exposure, beta.exposure, se.exposure,
               beta.outcome, se.outcome, pval.outcome, mr_keep, steiger_dir,
               steiger_pval)],
       file.path(outdir, "harmonised_snps_steiger.csv"))

fwrite(prim[, .(id.exposure, exposure, pval, neglog10P)],
       file.path(outdir, "qq_points.csv"))

cat("done\n")
