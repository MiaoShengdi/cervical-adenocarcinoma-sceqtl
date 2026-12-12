## --------------------------------------------------------------

## 16.扰动单元_表达量统计.R —— 五个扰动单元的"表达量"核查（区分全细胞均值与阳性细胞内均值）
## 输出：tables/16.扰动单元_表达量统计.txt、figs/16.五个扰动单元_表达量对比.pdf/png

suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(dplyr) })
workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"; setwd(workDir)
load("data/Seurat.Tsub.Rdata")

UNITS <- data.frame(
  unit = c("U1","U2","U3","U4","U5"),
  gene = c("PRMT2","PRMT2","CMTM8","SERPINB6","PRMT2"),
  tsub = c("CD4_M","CD8_ET","CD4_M","CD8_cytotoxic","CD8_cytotoxic"),
  stringsAsFactors = FALSE)

e  <- as.matrix(GetAssayData(t_sub, assay = "RNA", layer = "data"))
e  <- e[unique(UNITS$gene), , drop = FALSE]
md <- t_sub@meta.data

rows <- list()
for (i in seq_len(nrow(UNITS))) {
  g <- UNITS$gene[i]; sc <- UNITS$tsub[i]
  ix <- which(md$Tsub == sc)
  v  <- as.numeric(e[g, ix]); grp <- as.character(md$Type[ix])
  for (tp in c("Treat","Control")) {
    x  <- v[grp == tp]; xp <- x[x > 0]
    rows[[length(rows)+1]] <- data.frame(
      unit = UNITS$unit[i], gene = g, tsub = sc, group = ifelse(tp=="Treat","ADC","Control"),
      n = length(x), pct = round(mean(x > 0)*100, 2),
      mean_all = round(mean(x), 3), sd_all = round(sd(x), 3),
      mean_pos = round(mean(xp), 3), med_pos = round(median(xp), 3),
      max = round(max(x), 2))
  }
}
d <- do.call(rbind, rows)

## 组间检验：全细胞 vs 仅阳性细胞
cmp <- list()
for (i in seq_len(nrow(UNITS))) {
  g <- UNITS$gene[i]; sc <- UNITS$tsub[i]
  ix <- which(md$Tsub == sc); v <- as.numeric(e[g, ix]); grp <- as.character(md$Type[ix])
  a <- v[grp=="Treat"]; c_ <- v[grp=="Control"]
  pa <- a[a>0]; pc <- c_[c_>0]
  cmp[[i]] <- data.frame(unit = UNITS$unit[i], gene = g, tsub = sc,
    mean_all_ADC = round(mean(a),3), mean_all_Control = round(mean(c_),3),
    d_mean_all = round(mean(a)-mean(c_),3),
    p_all = signif(wilcox.test(a, c_, exact=FALSE)$p.value, 3),
    mean_pos_ADC = round(mean(pa),3), mean_pos_Control = round(mean(pc),3),
    d_mean_pos = round(mean(pa)-mean(pc),3),
    p_pos = signif(wilcox.test(pa, pc, exact=FALSE)$p.value, 3))
}
cmp <- do.call(rbind, cmp)
cmp$FDR_all <- signif(p.adjust(cmp$p_all,"BH"),3)
cmp$FDR_pos <- signif(p.adjust(cmp$p_pos,"BH"),3)

out <- merge(cmp, d[, c("unit","group","n","pct","mean_all","mean_pos","med_pos","max")],
             by = "unit", all.x = TRUE)
out <- out[order(out$unit, out$group), ]
write.table(out, "tables/16.扰动单元_表达量统计.txt", sep="\t", quote=FALSE, row.names=FALSE)
cat("=== per group ===\n"); print(d, row.names=FALSE)
cat("\n=== group comparison ===\n"); print(cmp, row.names=FALSE)

## 图：两个面板（全细胞平均表达量 | 阳性细胞内平均表达量），分组柱
suppressPackageStartupMessages(library(patchwork))
pd <- d
pd$unit_lab <- paste0(pd$unit, "\n", pd$gene, " ", pd$tsub)
pd$unit_lab <- factor(pd$unit_lab, levels = unique(pd$unit_lab))
pd$group <- factor(pd$group, levels = c("Control","ADC"))

mk <- function(yvar, ylab) {
  ggplot(pd, aes(unit_lab, .data[[yvar]], fill = group)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.66,
             colour = "black", linewidth = 0.25) +
    scale_fill_manual(values = c(Control = "white", ADC = "grey25"), name = NULL) +
    labs(x = NULL, y = ylab, title = NULL) +
    theme_bw(base_size = 8.5) +
    theme(panel.grid = element_blank(),
          axis.line = element_line(linewidth = 0.3),
          axis.text.x = element_text(angle = 32, hjust = 1, vjust = 1, size = 7.2, lineheight = 0.9),
          legend.position = "top")
}
p <- mk("mean_all", "Mean log expr (all cells)") | mk("mean_pos", "Mean log expr (expressing cells)")
p <- p + plot_layout(guides = "collect") & theme(legend.position = "top")
ggsave("figs/16.五个扰动单元_表达量对比.pdf", p, width = 190/25.4, height = 88/25.4)
ggsave("figs/16.五个扰动单元_表达量对比.png", p, width = 190/25.4, height = 88/25.4, dpi = 300, bg = "white")
cat("\nDONE\n")
