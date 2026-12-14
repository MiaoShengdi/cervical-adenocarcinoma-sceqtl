## ============================================================
## 第五轮：按 (gene, cell, rsID) 去重后重跑主分析，并导出可核查的对齐数据
## 输出：S7/S8/S2/S4 新表 + 摘要所需汇总数字
## ============================================================
suppressPackageStartupMessages({ library(data.table); library(TwoSampleMR) })
setwd("E:/宫颈腺癌sceqtl")
outdir <- "论文撰写/_build/section_restructure_work/final_mr"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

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
  ## 去重：同一 (exposure, SNP) 只保留暴露 P 最小的那条（即该变异进入条件模型的那一轮）
  m[, dup_record := FALSE]
  setorder(m, id.exposure, SNP, pval.exposure, na.last = TRUE)
  m[retained == TRUE, dup_record := duplicated(paste(id.exposure, SNP))]
  m[, used := retained & !dup_record]
  keep <- m[used == TRUE]
  flip <- keep$alignment %in% c("swap", "strand flip + swap")
  keep[flip, `:=`(beta.outcome = -beta.outcome, eaf.outcome = 1 - eaf.outcome,
                  effect_allele.outcome = other_allele.outcome,
                  other_allele.outcome = effect_allele.outcome)]
  cat(sprintf("[%s] matched %d | retained %d | ambiguous %d | mismatch %d | duplicates dropped %d | used %d\n",
              label, nrow(m), sum(m$retained), sum(m$ambiguous),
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

## ---------------- ADC ----------------
exp <- fread("3.sceqtl/1.MR/exposure.5e-06_1000kb_0.01r2.csv",
             select = c("CELL_ID","CELL_TYPE","SNP","id.exposure","exposure",
                        "effect_allele.exposure","other_allele.exposure",
                        "beta.exposure","se.exposure","eaf.exposure","pval.exposure"))
out <- fread("3.sceqtl/1.MR/finngen_R12_C3_CERVIX_ADENO_EXALLC.gz",
             select = c("rsids","ref","alt","beta","sebeta","pval","af_alt"))
setnames(out, c("rsids","ref","alt","beta","sebeta","pval","af_alt"),
              c("SNP","other_allele.outcome","effect_allele.outcome",
                "beta.outcome","se.outcome","pval.outcome","eaf.outcome"))

h <- harmonise_pairs(exp, out, "ADC")
prim <- run_mr(copy(h$keep), "ADC")

## ---- 敏感性（去重后 >=3 个不同变异）----
h$keep[, `:=`(bx = beta.exposure, by = beta.outcome, sx = se.exposure, sy = se.outcome)]
sen <- h$keep[, {
  n <- .N
  if (n >= 3) {
    w <- bx^2 / sy^2
    b_ivw <- sum(bx * by / sy^2) / sum(bx^2 / sy^2)
    Q <- sum(w * (by / bx - b_ivw)^2); df <- n - 1
    eg <- try(mr_egger_regression(b_exp = bx, b_out = by, se_exp = sx, se_out = sy,
                                  parameters = default_parameters()), silent = TRUE)
    if (inherits(eg, "try-error") || !is.finite(eg$b)) {
      list(nsnp = as.numeric(n), Q = as.numeric(Q), Q_df = as.numeric(df), Q_p = as.numeric(pchisq(Q, df, lower.tail = FALSE)),
           egger_b = NA_real_, egger_se = NA_real_, egger_p = NA_real_,
           egger_int_b = NA_real_, egger_int_se = NA_real_, egger_int_p = NA_real_,
           egger_status = "not estimable (collinear or zero slope)")
    } else {
      list(nsnp = as.numeric(n), Q = as.numeric(Q), Q_df = as.numeric(df),
           Q_p = as.numeric(pchisq(Q, df, lower.tail = FALSE)),
           egger_b = as.numeric(eg$b), egger_se = as.numeric(eg$se), egger_p = as.numeric(eg$pval),
           egger_int_b = as.numeric(eg$b_i), egger_int_se = as.numeric(eg$se_i),
           egger_int_p = as.numeric(eg$pval_i), egger_status = "estimable")
    }
  } else {
    list(nsnp = as.numeric(n), Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_,
         egger_b = NA_real_, egger_se = NA_real_, egger_p = NA_real_,
         egger_int_b = NA_real_, egger_int_se = NA_real_, egger_int_p = NA_real_,
         egger_status = "fewer than 3 distinct variants")
  }
}, by = .(id.exposure)]
sen[, I2 := fifelse(!is.na(Q) & Q > 0, pmax(0, (Q - Q_df) / Q * 100), NA_real_)]
cat(sprintf("[ADC] sensitivity rows %d | estimable %d | intercept P<0.05 %d | Q P<0.05 %d\n",
            nrow(sen), sum(sen$egger_status == "estimable"),
            sum(sen$egger_int_p < 0.05, na.rm = TRUE), sum(sen$Q_p < 0.05, na.rm = TRUE)))

## ---- 每个生成文件用的变异数（S7 的 nSNP 应等于去重后计数）----
fwrite(prim, file.path(outdir, "S7_MR_all_new.csv"))
fwrite(sen,  file.path(outdir, "S2_sensitivity_new.csv"))
fwrite(h$all, file.path(outdir, "S8_harmonised_new.csv"))

## ---- 细胞类型层面的名义率 ----
prim[, cell_lab := CELL_TYPE]
by_cell <- prim[, .(n = .N, n_nominal = sum(pval < 0.05),
                    pct = 100 * mean(pval < 0.05),
                    binom_p = binom.test(sum(pval < 0.05), .N, 0.05)$p.value), by = cell_lab]
by_cell[, bonf := p.adjust(binom_p, "bonferroni")]
print(by_cell[order(-pct)])

## ---- top nominal ----
top <- prim[order(pval)][1:15, .(Gene = sub("^.*__", "", exposure), Cell = CELL_TYPE,
                                 nsnp, or, or_lci, or_uci, pval, qval, F_mean)]
print(top)

## ---------------- 鳞癌敏感性 ----------------
sq_out <- fread("依据模拟审稿意见进行修改/squamous_sensitivity/outcome_selected.csv")
setnames(sq_out, c("SNP","ref","alt","betaY","seY","afY"),
              c("SNP","other_allele.outcome","effect_allele.outcome",
                "beta.outcome","se.outcome","eaf.outcome"))
h2 <- harmonise_pairs(exp, sq_out[, .(SNP, other_allele.outcome, effect_allele.outcome,
                                      beta.outcome, se.outcome, eaf.outcome)], "SQUAM")
prim2 <- run_mr(copy(h2$keep), "SQUAM")
fwrite(prim2, file.path(outdir, "S4_squamous_new.csv"))

## 共享对与相关性
mg <- merge(prim[, .(id.exposure, b_adc = b, p_adc = pval, q_adc = qval)],
            prim2[, .(id.exposure, b_sq = b, p_sq = pval, q_sq = qval)], by = "id.exposure")
cat(sprintf("[shared] %d pairs | r = %.3f\n", nrow(mg), cor(mg$b_adc, mg$b_sq)))
cat(sprintf("[shared] ADC q<0.05 %d | SQUAM q<0.05 %d | both %d\n",
            sum(mg$q_adc < 0.05), sum(mg$q_sq < 0.05), sum(mg$q_adc < 0.05 & mg$q_sq < 0.05)))
cat("done\n")