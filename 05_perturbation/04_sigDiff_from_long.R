## --------------------------------------------------------------

## 从全量长表里取每个网络的 p.adj<0.05 基因（排除被扰动的靶基因）
f <- "E:/宫颈腺癌sceqtl/虚拟扰动/表格/perturbation_full_long.txt"
d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
target <- c(U1 = "PRMT2", U2 = "PRMT2", U3 = "CMTM8", U4 = "SERPINB6", U5 = "PRMT2")
d$target <- unname(target[d$panel])
sub <- d[d$p.adj < 0.05 & d$gene != d$target, ]
sub <- sub[order(sub$panel, sub$state, -sub$Z), ]
cat("命中行数:", nrow(sub), "\n")
write.table(sub[, c("panel", "state", "gene", "Z", "FC", "p.value", "p.adj")],
            "E:/宫颈腺癌sceqtl/虚拟扰动/表格/sigDiff_genes_from_long.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
for (p in unique(sub$panel)) {
  for (s in unique(sub$state[sub$panel == p])) {
    x <- sub[sub$panel == p & sub$state == s, ]
    cat(sprintf("%s_%s: %s\n", p, s, paste(sprintf("%s(Z=%.2f)", x$gene, x$Z), collapse = ", ")))
  }
}
