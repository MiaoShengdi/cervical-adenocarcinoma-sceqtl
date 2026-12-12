## --------------------------------------------------------------

## 10.候选基因_伪时间相关_分两组.R —— 逆时序结论是否分组失效（零重算，用现有轨迹的 Type 列）
## 输入：data/Seurat.Pseudotime.Rdata（cds 4,019 细胞 + pt_out）
## 输出：
##   - tables/10.候选基因_伪时间相关_分两组.txt   基因 × Type（± 亚群）与伪时间的 Spearman
##   - tables/10.候选基因_伪时间分箱_分两组.txt  基因 × Type × 分箱表达率
##   - figs/10.候选基因伪时间曲线_分两组.pdf/png     候选基因在 ADC / Control 各自的伪时间曲线
## 目的：做法乙是 ADC / Control 各自独立建网，若某一组的轨迹关联不成立，
##       该组网络里这个节点的"状态依赖"就不能照搬另一组的解释。

suppressPackageStartupMessages({
  library(Seurat); library(monocle); library(Biobase)
  library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Pseudotime.Rdata")
stopifnot(exists("cds"), exists("pt_out"))

cand <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2")
cand <- cand[cand %in% rownames(cds)]
ref  <- c("NKG7", "IL7R")
genes <- c(cand, ref)

## Type 原始取值为 Control / Treat（Treat 即 ADC 组），输出统一映射为 Control / ADC
TYPE_MAP <- c(Control = "Control", Treat = "ADC")
ty_lv <- names(TYPE_MAP)[names(TYPE_MAP) %in% unique(as.character(pt_out$Type))]
cat("=== Type levels:", paste(ty_lv, collapse = ", "), "===\n")

e  <- exprs(cds)[genes, , drop = FALSE]
pt <- pData(cds)
ps <- pt$Pseudotime

cor_one <- function(v, x) {
  if (length(v) < 30 || sd(v) == 0) return(c(rho = NA, p = NA))
  ct <- suppressWarnings(cor.test(v, x, method = "spearman"))
  c(rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
}

## ---------- 1. 相关：基因 × Type，及 基因 × Type × Tsub ----------
rows <- list()
for (g in genes) {
  v <- as.numeric(e[g, ])
  for (ty in ty_lv) {
    ix <- which(pt$Type == ty)
    r <- cor_one(v[ix], ps[ix])
    rows[[length(rows) + 1]] <- data.frame(
      gene = g, Type = TYPE_MAP[ty], Tsub = "ALL", n = length(ix),
      pct = round(mean(v[ix] > 0) * 100, 2),
      rho = r["rho"], p = r["p"])
    for (k in sort(unique(pt$Tsub[ix]))) {
      i2 <- ix[pt$Tsub[ix] == k]
      r2 <- cor_one(v[i2], ps[i2])
      rows[[length(rows) + 1]] <- data.frame(
        gene = g, Type = TYPE_MAP[ty], Tsub = k, n = length(i2),
        pct = round(mean(v[i2] > 0) * 100, 2),
        rho = r2["rho"], p = r2["p"])
    }
  }
}
by_grp <- do.call(rbind, rows)
by_grp$reliable <- ifelse(by_grp$n >= 100, "yes", "n<100")
write.table(by_grp, "tables/10.候选基因_伪时间相关_分两组.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)
cat("\n=== gene x Type (pooled CD8) ===\n")
print(subset(by_grp, Tsub == "ALL"), row.names = FALSE)

## ---------- 2. 分箱曲线：每个 Type 内等细胞数 10 箱 ----------
nb <- 10
res <- do.call(rbind, lapply(cand, function(g) {
  v <- as.numeric(e[g, ])
  do.call(rbind, lapply(ty_lv, function(ty) {
    ix0 <- which(pt$Type == ty); x <- ps[ix0]
    qs <- as.numeric(quantile(x, probs = seq(0, 1, length.out = nb + 1)))
    qs[1] <- qs[1] - 1e-9
    b <- cut(x, breaks = qs, include.lowest = TRUE, labels = FALSE)
    do.call(rbind, lapply(seq_len(nb), function(k) {
      j <- ix0[which(b == k)]
      data.frame(gene = g, Type = TYPE_MAP[ty], bin = k,
                 pt_mid = round(median(ps[j]), 3), n = length(j),
                 pct = round(mean(v[j] > 0) * 100, 2))
    }))
  }))
}))
write.table(res, "tables/10.候选基因_伪时间分箱_分两组.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

## ---------- 3. 曲线图 ----------
W <- 180 / 25.4; H <- 120 / 25.4
theme_nature <- theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        strip.background = element_rect(fill = "grey92", colour = NA),
        legend.position = "bottom")
res$gene <- factor(res$gene, levels = cand)
p <- ggplot(res, aes(x = pt_mid, y = pct, colour = Type, linetype = Type)) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
  facet_wrap(~ gene, ncol = 3, scales = "free_y") +
  labs(x = "Pseudotime", y = "Expressing cells (%)") +
  theme_nature
ggsave("figs/10.候选基因伪时间曲线_分两组.pdf", p, width = W, height = H)
ggsave("figs/10.候选基因伪时间曲线_分两组.png", p, width = W, height = H, dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
