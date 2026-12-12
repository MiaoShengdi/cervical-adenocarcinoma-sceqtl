## --------------------------------------------------------------

## 03.optimized_tests.R
## 小样本（6 ADC / 4 Control）患者 pseudobulk 组间检验优化：
##   主检验：Welch 双样本 t 检验（均值差 + 95% CI + p）
##   敏感性：Mann-Whitney/Wilcoxon（精确）+ 精确置换检验（均值差，穷举所有分组）
##   效应量：Cohen's d（合并 SD）、秩二列相关 r_rb
##   多重校正：BH-FDR 与 Holm-FWER 并列（均按 8 个范围：ALL + 7 亚群）
## 输入：data/Seurat.Tsub.Rdata（只读）；输出：tables/06.*
## 说明：患者为独立单位，细胞不进入检验，避免伪重复。

suppressPackageStartupMessages(library(Seurat))
workDir <- "E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析"
setwd(workDir)
OUT <- "18.患者级PRMT2核查"

load("data/Seurat.Tsub.Rdata")
stopifnot(exists("t_sub"))

md <- t_sub@meta.data
md$patient <- as.character(md$orig.ident)
md$group   <- ifelse(as.character(md$Type) == "Treat", "ADC", "Control")
md$Tsub    <- as.character(md$Tsub)

prmt2 <- as.matrix(GetAssayData(t_sub, assay="RNA", layer="data")["PRMT2", , drop=FALSE])[1, ]

## ---------- 患者 × 亚群 pseudobulk ----------
rows <- lapply(split(seq_len(nrow(md)), list(md$patient, md$Tsub), drop=TRUE), function(ix) {
  d <- md[ix, ]; v <- prmt2[ix]
  data.frame(patient=d$patient[1], group=d$group[1], Tsub=d$Tsub[1],
             n_cells=length(ix),
             mean_log=mean(v), pct_det=100*mean(v>0),
             stringsAsFactors=FALSE)
})
pt <- do.call(rbind, rows)

## 患者整体（ALL）一行/患者
pt_all <- do.call(rbind, lapply(split(seq_len(nrow(md)), md$patient), function(ix) {
  d <- md[ix, ]; v <- prmt2[ix]
  data.frame(patient=d$patient[1], group=d$group[1], Tsub="ALL",
             n_cells=length(ix), mean_log=mean(v), pct_det=100*mean(v>0),
             stringsAsFactors=FALSE)
}))
pt <- rbind(pt_all, pt)

tsub_levels <- c("CD4_M","Treg","CD8_EM","CD8_ET",
                 "CD8_cytotoxic","CD8_M","CD8_exhausted")
scopes <- c("ALL", tsub_levels)

## ---------- 精确置换检验（均值差，穷举） ----------
perm_mean_diff <- function(x, y) {
  n1 <- length(x); n2 <- length(y); n <- n1 + n2
  z <- c(x, y); obs <- mean(x) - mean(y)
  comb <- combn(seq_len(n), n1)
  diffs <- apply(comb, 2, function(ci) mean(z[ci]) - mean(z[-ci]))
  B <- length(diffs)
  p <- (sum(abs(diffs) >= abs(obs) - 1e-12) + 1) / (B + 1)
  c(perm_p=p, n_perm=B)
}

cohend <- function(x, y) {
  n1 <- length(x); n2 <- length(y)
  sp <- sqrt(((n1-1)*var(x) + (n2-1)*var(y)) / (n1+n2-2))
  (mean(x)-mean(y))/sp
}

one_scope <- function(d, metric) {
  a <- d[[metric]][d$group=="ADC"]; c_ <- d[[metric]][d$group=="Control"]
  a <- a[is.finite(a)]; c_ <- c_[is.finite(c_)]
  n1 <- length(a); n2 <- length(c_)
  out <- data.frame(metric=metric, n_ADC=n1, n_Control=n2,
    mean_ADC=NA_real_, mean_Control=NA_real_, diff=NA_real_,
    ci_lo=NA_real_, ci_hi=NA_real_, welch_p=NA_real_,
    wilcox_p=NA_real_, r_rb=NA_real_, perm_p=NA_real_, n_perm=NA_integer_,
    cohend=NA_real_)
  if (n1 < 3 || n2 < 3) return(out)
  tt <- tryCatch(t.test(a, c_), error=function(e) NULL)
  wt <- tryCatch(wilcox.test(a, c_, exact=TRUE, paired=FALSE), error=function(e) NULL)
  pm <- perm_mean_diff(a, c_)
  out$mean_ADC <- mean(a); out$mean_Control <- mean(c_)
  out$diff <- mean(a) - mean(c_)
  if (!is.null(tt)) {
    out$ci_lo <- tt$conf.int[1]; out$ci_hi <- tt$conf.int[2]; out$welch_p <- tt$p.value
  }
  if (!is.null(wt)) {
    out$wilcox_p <- wt$p.value
    U <- unname(wt$statistic)  # R 返回的即 Mann-Whitney U（x 相对 y 的秩和计数）
    out$r_rb <- 2*U/(n1*n2) - 1
  }
  out$perm_p <- pm["perm_p"]; out$n_perm <- pm["n_perm"]
  out$cohend <- cohend(a, c_)
  out
}

res <- list()
for (sc in scopes) {
  d <- if (sc=="ALL") pt[pt$Tsub=="ALL",] else pt[pt$Tsub==sc, ]
  d <- d[d$n_cells >= 10, ]
  for (metric in c("mean_log", "pct_det")) {
    r <- one_scope(d, metric); r$scope <- sc
    res[[length(res)+1]] <- r
  }
}
res <- do.call(rbind, res)
res <- res[, c("scope","metric","n_ADC","n_Control","mean_ADC","mean_Control","diff",
               "ci_lo","ci_hi","welch_p","wilcox_p","r_rb","perm_p","n_perm","cohend")]

## 多重校正：BH 与 Holm，分别按 metric、按 scope 家族（8 个范围）
for (m in c("mean_log","pct_det")) {
  ix <- res$metric==m
  res$welch_FDR[ix] <- p.adjust(res$welch_p[ix], method="BH")
  res$welch_holm[ix]<- p.adjust(res$welch_p[ix], method="holm")
  res$wilcox_FDR[ix]<- p.adjust(res$wilcox_p[ix], method="BH")
  res$perm_FDR[ix]  <- p.adjust(res$perm_p[ix], method="BH")
  res$perm_holm[ix] <- p.adjust(res$perm_p[ix], method="holm")
}
res <- res[order(factor(res$scope, levels=scopes), res$metric), ]
write.table(res, file.path(OUT,"tables","06.优化_组间检验_Welch_Wilcoxon_置换.txt"),
            sep="\t", quote=FALSE, row.names=FALSE)

cat("=== optimized group comparison ===\n")
print(res, row.names=FALSE)

## ---------- 患者级关联：Spearman + 置换 p（10000 次） ----------
assoc <- read.table(file.path(OUT,"tables","04.亚群内_PRMT2与程序评分_患者级关联.txt"),
                    header=TRUE, sep="\t", stringsAsFactors=FALSE)
set.seed(42)
prog_cols <- c(score_cytotoxic="score_cytotoxic", score_activation="score_activation",
               score_chronic="score_chronic", score_proliferation="score_proliferation")
pat <- read.table(file.path(OUT,"tables","01.患者×亚群_PRMT2与程序评分.txt"),
                  header=TRUE, sep="\t", stringsAsFactors=FALSE)
perm_rho <- function(x, y, B=10000) {
  obs <- suppressWarnings(cor(x, y, method="spearman"))
  n <- length(x)
  per <- replicate(B, suppressWarnings(cor(x, sample(y), method="spearman")))
  (sum(abs(per) >= abs(obs)-1e-12) + 1)/(B+1)
}
ar <- list()
for (sub in tsub_levels) {
  d <- pat[pat$Tsub==sub & pat$n_cells>=10, ]
  if (nrow(d) < 6) next
  for (pc in names(prog_cols)) {
    pp <- perm_rho(d$mean_log_expr, d[[pc]])
    ar[[length(ar)+1]] <- data.frame(Tsub=sub, program=pc, n_patient=nrow(d),
                                      perm_p=pp)
  }
}
ar <- do.call(rbind, ar)
assoc <- merge(assoc, ar, by=c("Tsub","program"), all.x=TRUE)
names(assoc)[names(assoc)=="n_patient.x"] <- "n_patient"
assoc$n_patient.y <- NULL
assoc$perm_FDR <- p.adjust(assoc$perm_p, method="BH")
write.table(assoc, file.path(OUT,"tables","07.优化_关联_置换p补充.txt"),
            sep="\t", quote=FALSE, row.names=FALSE)
cat("\n=== association permutation p ===\n"); print(assoc, row.names=FALSE)
cat("\n=== DONE ===\n")
