## --------------------------------------------------------------

## 09.gene_pseudotime.R —— 候选基因沿拟时序的表达动态量化
## 输入：data/Seurat.Pseudotime.Rdata（cds 4,019 细胞 + pt_out）
## 输出：
##   - tables/09.候选基因_伪时间分箱.txt   基因 × 伪时间分箱（n / 表达率 / 平均表达）
##   - tables/09.候选基因_伪时间相关系数.txt    基因整体与分亚群的 Spearman 相关
##   - figs/09.候选基因表达率_沿伪时间.pdf/png 候选基因沿伪时间的表达曲线（3 行小多图）
## 目的：判断候选基因位于轨迹的早期（记忆样）还是晚期（效应/耗竭）段，
##       为虚拟扰动选群提供方向性证据。

suppressPackageStartupMessages({
  library(monocle); library(Biobase); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Pseudotime.Rdata")
stopifnot(exists("cds"), exists("pt_out"))

genes <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2",
           "IL7R", "LTB", "CCR7", "SELL", "GZMK", "KLRB1",
           "GNLY", "NKG7", "PDCD1", "LAG3", "HAVCR2")
genes <- genes[genes %in% rownames(cds)]
cat("=== genes used:", paste(genes, collapse = ", "), "===\n")

e  <- exprs(cds)[genes, , drop = FALSE]
pt <- pData(cds)
stopifnot(identical(colnames(e), rownames(pt)))
ps <- pt$Pseudotime

## ---------- 1. 等细胞数分箱（20 箱，每箱 ≈ n/20）----------
## 伪时间分布右偏严重（首箱 501 细胞、末箱仅 11），等宽分箱会让尾段出现
## 小样本假尖峰；改用分位点分箱，每箱细胞数近似相等，趋势才可读。
nb <- 20
qs <- as.numeric(quantile(ps, probs = seq(0, 1, length.out = nb + 1)))
qs[1] <- qs[1] - 1e-9
bin <- cut(ps, breaks = qs, include.lowest = TRUE, labels = FALSE)
bin_mid <- tapply(ps, bin, median)          # 用箱内中位伪时间作横坐标

res <- do.call(rbind, lapply(genes, function(g) {
  v <- as.numeric(e[g, ])
  do.call(rbind, lapply(seq_len(nb), function(b) {
    ix <- which(bin == b)
    data.frame(gene = g, bin = b, pt_mid = round(as.numeric(bin_mid[as.character(b)]), 3),
               n = length(ix),
               pct = round(mean(v[ix] > 0) * 100, 2),
               avg = round(mean(v[ix]), 3))
  }))
}))
write.table(res, "tables/09.候选基因_伪时间分箱.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

## ---------- 2. 相关性（整体 + 分亚群）----------
cor_one <- function(v, x) {
  if (length(v) < 30 || sd(v) == 0) return(c(rho = NA, p = NA))
  ct <- suppressWarnings(cor.test(v, x, method = "spearman"))
  c(rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
}

cor_tab <- do.call(rbind, lapply(genes, function(g) {
  v <- as.numeric(e[g, ])
  r <- cor_one(v, ps)
  sub <- do.call(rbind, lapply(sort(unique(pt$Tsub)), function(k) {
    ix <- which(pt$Tsub == k)
    rr <- cor_one(v[ix], ps[ix])
    data.frame(gene = g, Tsub = k, n = length(ix),
               rho = rr["rho"], p = rr["p"])
  }))
  data.frame(gene = g, Tsub = "ALL", n = length(ps), rho = r["rho"], p = r["p"]) |>
    (\(x) rbind(x, sub))()
}))
write.table(cor_tab, "tables/09.候选基因_伪时间相关系数.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

## ---------- 3. 峰值位置（判断早期 / 晚期偏向）----------
peak <- res %>%
  group_by(gene) %>%
  slice_max(order_by = pct, n = 1, with_ties = FALSE) %>%
  transmute(gene, peak_pt = pt_mid, peak_pct = pct,
            mean_pt = round(weighted.mean(pt_mid, n), 2))
cat("\n=== peak pseudotime per gene ===\n"); print(as.data.frame(peak))

## ---------- 4. 曲线图 ----------
W <- 180 / 25.4; H <- 150 / 25.4
theme_nature <- theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        strip.background = element_rect(fill = "grey92", colour = NA),
        legend.position = "none")

res$gene <- factor(res$gene, levels = genes)
p <- ggplot(res, aes(x = pt_mid, y = pct, colour = gene)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 0.9) +
  facet_wrap(~ gene, ncol = 4, scales = "free_y") +
  labs(x = "Pseudotime", y = "Expressing cells (%)") +
  theme_nature
ggsave("figs/09.候选基因表达率_沿伪时间.pdf", p, width = W, height = H)
ggsave("figs/09.候选基因表达率_沿伪时间.png", p, width = W, height = H, dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
