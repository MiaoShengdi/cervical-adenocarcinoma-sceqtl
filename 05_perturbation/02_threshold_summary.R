## --------------------------------------------------------------

## 20.perturbation_threshold.R —— 虚拟扰动阈值诊断 + 富集基因集整理（按 10 个网络分别统计）
f <- "E:/宫颈腺癌sceqtl/虚拟扰动/perturbation_full_long.txt"
d <- read.delim(f, stringsAsFactors = FALSE)
d$net <- paste0(d$panel, "_", d$state)

st <- do.call(rbind, lapply(split(d, d$net), function(x) {
  data.frame(net = x$net[1], panel = x$panel[1], state = x$state[1],
             n_gene = nrow(x),
             n_padj05 = sum(x$p.adj < 0.05),
             n_p05 = sum(x$p.value < 0.05),
             n_top1pct = sum(x$Z >= quantile(x$Z, 0.99)),
             n_top5pct = sum(x$Z >= quantile(x$Z, 0.95)),
             z_max = round(max(x$Z), 2),
             z_p99 = round(quantile(x$Z, 0.99), 2),
             z_p95 = round(quantile(x$Z, 0.95), 2))
}))
st <- st[order(st$panel, st$state), ]
write.table(st, "E:/宫颈腺癌sceqtl/虚拟扰动/perturbation_threshold_summary.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
print(st, row.names = FALSE)

## 每网络 Z 前 N 的并集（N 分别试 100 / 5%）
gather_top <- function(N) {
  tn <- do.call(rbind, lapply(split(d, d$net), function(x) {
    x <- x[order(-x$Z), ]; head(x, N)[, c("net", "panel", "state", "gene", "Z", "FC", "p.adj")]
  }))
  tn$rank <- ave(-tn$Z, tn$net, FUN = rank)
  tn
}
tn100 <- gather_top(100)
write.table(tn100, "E:/宫颈腺癌sceqtl/虚拟扰动/perturbation_top100_by_net.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

u <- do.call(rbind, lapply(split(tn100, tn100$gene), function(x) {
  data.frame(gene = x$gene[1], n_net = length(unique(x$net)),
             best_rank = min(x$rank), mean_rank = round(mean(x$rank), 1),
             mean_Z = round(mean(x$Z), 2), max_Z = round(max(x$Z), 2),
             nets = paste(sort(unique(x$net)), collapse = "|"))
}))
u <- u[order(-u$n_net, u$best_rank), ]
write.table(u, "E:/宫颈腺癌sceqtl/虚拟扰动/perturbation_top100_union.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nunion(top100/网络):", nrow(u), "\n")
for (k in 2:10) cat(sprintf(">=%d 个网络: %d 基因\n", k, sum(u$n_net >= k)))

## 富集输入：出现 >=4 个网络的 core 集 + 全部并集
core <- u[u$n_net >= 4, c("gene","n_net","best_rank","mean_Z","max_Z")]
write.table(core, "E:/宫颈腺癌sceqtl/虚拟扰动/enrich_core_genes.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(core$gene, "E:/宫颈腺癌sceqtl/虚拟扰动/enrich_core_genes.txt.symbol")
writeLines(u$gene, "E:/宫颈腺癌sceqtl/虚拟扰动/enrich_union_genes.txt.symbol")
cat("\ncore(>=4网络):", nrow(core), "genes\n")
cat("=== core ǰ 40 ===\n"); print(head(core, 40), row.names = FALSE)
cat("\nDONE\n")
