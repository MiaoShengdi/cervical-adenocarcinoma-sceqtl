## --------------------------------------------------------------

## 27.rebuild_U2ADC.R —— 从 .RData 里补回 sigDiff.txt
f <- "E:/宫颈腺癌sceqtl/虚拟扰动/结果/U2_ADC/.RData"
e <- new.env()
load(f, envir = e)
cat("对象:", paste(ls(e), collapse = ", "), "\n")
res <- if (exists("result", envir = e)) e$result else NULL
if (is.null(res)) {
  for (n in ls(e)) {
    obj <- get(n, envir = e)
    if (is.list(obj) && !is.null(obj$diffRegulation)) { res <- obj; cat("使用对象:", n, "\n"); break }
  }
}
if (is.null(res)) stop("没找到 diffRegulation")
df <- res$diffRegulation
cat("diffRegulation 行数:", nrow(df), " 列:", paste(names(df), collapse = ", "), "\n")
df <- df[df$gene != "PRMT2", ]   # 与原始脚本一致：剔除被敲除的靶基因本身
out <- df[df$p.adj < 0.05, ]
write.table(out, "E:/宫颈腺癌sceqtl/虚拟扰动/结果/U2_ADC/sigDiff.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("sigDiff 写出行数:", nrow(out), "\n"); print(out)
legend <- c("gene", "FC", "p.value", "p.adj", "distance", "Z")
write.table(out[, intersect(legend, names(out))],
            "E:/宫颈腺癌sceqtl/虚拟扰动/结果/U2_ADC/sigDiff_clean.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
