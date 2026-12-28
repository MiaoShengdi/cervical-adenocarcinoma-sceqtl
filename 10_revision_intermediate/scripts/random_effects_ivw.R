# Multiplicative random-effects IVW sensitivity analysis (Section 3.3)
#
# Run from the repository root:
#   Rscript 10_revision_intermediate/scripts/random_effects_ivw.R
#
# Reads the harmonised instrument table, rounds beta/SE values to four
# decimals to match the distributed supplementary tables, and uses the
# TwoSampleMR default mr_ivw() for multi-instrument exposures (a weighted
# regression with its standard error scaled by sigma when sigma > 1, i.e.
# multiplicative random effects). Single-instrument exposures use the
# first-order Wald ratio standard error used in the primary analysis.

suppressMessages(library(TwoSampleMR))

s8_path <- "E:/宫颈腺癌sceqtl/论文撰写/_build/section_restructure_work/final_mr/S8_harmonised_new.csv"
out_dir <- "10_revision_intermediate"

d <- read.csv(s8_path, check.names = FALSE, stringsAsFactors = FALSE)
d <- d[d$used == TRUE, ]
d$beta.exposure <- round(as.numeric(d$beta.exposure), 4)
d$beta.outcome <- round(as.numeric(d$beta.outcome), 4)
d$se.outcome <- round(as.numeric(d$se.outcome), 4)
d$beta.outcome[d$alignment %in% c("swap", "strand flip + swap")] <-
  -d$beta.outcome[d$alignment %in% c("swap", "strand flip + swap")]

res <- do.call(rbind, lapply(split(d, d$id.exposure), function(x) {
  if (nrow(x) == 1) {
    b <- x$beta.outcome / x$beta.exposure
    se <- x$se.outcome / abs(x$beta.exposure)
    p <- 2 * pnorm(abs(b / se), lower.tail = FALSE)
  } else {
    fit <- mr_ivw(x$beta.exposure, x$beta.outcome, x$se.exposure, x$se.outcome)
    b <- fit$b
    se <- fit$se
    p <- fit$pval
  }
  data.frame(id.exposure = x$id.exposure[1], nSNP = nrow(x), b = b, SE = se, P = p,
             stringsAsFactors = FALSE)
}))

res$q_BH <- p.adjust(res$P, method = "BH")
res <- res[order(res$P), ]
write.csv(res, file.path(out_dir, "random_effects_ivw_all.csv"), row.names = FALSE, quote = TRUE)

cat("estimates:", nrow(res), "\n")
cat("nominal:", sum(res$P < 0.05), "\n")
cat("minimum q:", signif(min(res$q_BH), 4), "\n")