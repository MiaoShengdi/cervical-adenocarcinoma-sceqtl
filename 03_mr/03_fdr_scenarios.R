## --------------------------------------------------------------

## 25.mr_fdr_scenarios.R —— 不同检验家族下的 FDR 结果，用于决定怎么写
f <- "E:/宫颈腺癌sceqtl/14.forest/table.MRresult.csv"
m <- read.csv(f, stringsAsFactors = FALSE)
ivw <- m[m$method == "Inverse variance weighted", ]
ivw$cell <- sub("__.*", "", ivw$exposure)
ivw$gene <- sub(".*__", "", ivw$exposure)
cat("IVW 总数:", nrow(ivw), "\n\n")

rep1 <- function(d, tag) {
  d$FDR <- p.adjust(d$pval, "BH")
  d$BONF <- p.adjust(d$pval, "bonferroni")
  cat(sprintf("%-22s n=%5d  名义<0.05=%2d  BH<0.05=%2d  BH<0.25=%2d  Bonf<0.05=%2d\n",
              tag, nrow(d), sum(d$pval < 0.05), sum(d$FDR < 0.05),
              sum(d$FDR < 0.25), sum(d$BONF < 0.05)))
  invisible(d)
}

rep1(ivw, "全部 14 细胞类型")

## 只保留 T 细胞（论文聚焦 T 细胞）
tcells <- c("cd4et", "cd4nc", "cd8et", "cd8nc", "cd8s100b")
rep1(ivw[ivw$cell %in% tcells, ], "限定 T 细胞 5 亚群")

## 按细胞类型分别做 BH
cat("\n=== 按细胞类型各自 BH ===\n")
res <- do.call(rbind, lapply(split(ivw, ivw$cell), function(x) {
  x$FDR <- p.adjust(x$pval, "BH")
  data.frame(cell = x$cell[1], n = nrow(x), nom = sum(x$pval < 0.05),
             bh05 = sum(x$FDR < 0.05), bh25 = sum(x$FDR < 0.25),
             min_p = signif(min(x$pval), 2))
}))
print(res, row.names = FALSE)

## 提高工具变量强度后的暴露数（现有 nsnp 分布）
cat("\n=== 现有 nsnp 分布 ===\n"); print(table(ivw$nsnp))
cat("nsnp>=2:", sum(ivw$nsnp >= 2), " nsnp>=3:", sum(ivw$nsnp >= 3), "\n")

## 若只用 nsnp>=2 的暴露做 BH
rep1(ivw[ivw$nsnp >= 2, ], "限定 nsnp>=2")
