## --------------------------------------------------------------

## ============================================================
## Fig3A-C v2 —— 区域关联图（GRCh37 坐标，y 轴不截断）
## 上：FinnGen R12 ADC GWAS；下：OneK1K sc-eQTL；底部：基因模型轨道
## 基因坐标取自 Ensembl GRCh37 (release 75)，见 GENE_TRACK
## 每个面板标注区域 GWAS 最小 P，避免"截轴造成假信号"的误读
## ============================================================
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

EQ <- "E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/coloc_rerun"

## Ensembl GRCh37 (release-75) 基因坐标
GENE_TRACK <- data.table(
  gene   = c("PRMT2",    "SERPINB6", "SERPINB9", "CMTM8"),
  chr    = c("21",       "6",        "6",        "3"),
  start  = c(48055079,   2948393,    2887500,    32280171),
  end    = c(48085036,   2972090,    2903514,    32411817),
  strand = c(1,          -1,         -1,         1)
)

prep <- function(cell, gene, extra_genes = character(0)) {
  cache <- file.path("01_data", sprintf("locus_%s_%s.csv", gene, cell))
  d <- fread(cache)
  eq <- fread(file.path(EQ, paste0("eqtl_", cell, ".csv.gz")),
              select = c("RSID", "POS", "P_VALUE", "GENE"))
  setnames(eq, c("RSID", "POS", "P_VALUE"), c("SNP", "pos37", "P_eqtl2"))
  e1 <- eq[GENE == gene & !is.na(P_eqtl2) & P_eqtl2 > 0]
  e1 <- e1[!duplicated(SNP)]
  d2 <- unique(d[, .(SNP, P_gwas, r2)])
  d2 <- merge(d2, e1[, .(SNP, pos37, P_eqtl2)], by = "SNP")
  d2 <- d2[!is.na(P_gwas) & P_gwas > 0]
  lead <- d2$SNP[which.min(d2$P_eqtl2)]
  d2[, lead := SNP == lead]
  gsel <- c(gene, extra_genes)
  gt <- GENE_TRACK[gene %in% gsel]
  xr <- range(c(d2$pos37, gt$start, gt$end)) / 1e6
  xr <- xr + c(-0.004, 0.004)
  list(d = d2, gt = gt, xr = xr)
}

plot_locus <- function(obj, gene, cell, chr_lab) {
  d <- obj$d; gt <- obj$gt; xr <- obj$xr
  gw <- data.table(Mb = d$pos37 / 1e6, r2 = d$r2, logp = -log10(d$P_gwas), lead = d$lead)
  eq <- data.table(Mb = d$pos37 / 1e6, r2 = d$r2, logp = -log10(d$P_eqtl2), lead = d$lead)
  ymax1 <- max(gw$logp); ymax2 <- max(eq$logp)

  base_theme <- theme_mdpi_grid(6) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), panel.grid.major.x = element_blank(),
          plot.margin = margin(1.2, 2, 0, 1.2, "mm"))

  p1 <- ggplot(gw, aes(Mb, logp)) +
    geom_point(aes(colour = r2), size = 0.55, stroke = 0) +
    geom_point(data = gw[lead == TRUE], shape = 23, size = 1.5, fill = CLAY_DK,
               colour = "white", stroke = 0.3) +
    annotate("text", x = xr[2], y = ymax1 * 1.07, hjust = 1, vjust = 0,
             label = sprintf("regional min P = %.1e", min(d$P_gwas)),
             size = 1.9, family = FONT, colour = INK_SOFT) +
    scale_colour_gradientn(colours = col_r2, limits = c(0, 1), guide = "none") +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.24))) +
    labs(y = expression(-log[10]~italic(P)), title = "FinnGen R12  cervical ADC GWAS") +
    base_theme +
    theme(plot.title = element_text(size = 5.8, face = "bold", hjust = 0, colour = CLAY_DK),
          plot.title.position = "panel")

  p2 <- ggplot(eq, aes(Mb, logp)) +
    geom_point(aes(colour = r2), size = 0.55, stroke = 0) +
    geom_point(data = eq[lead == TRUE], shape = 23, size = 1.5, fill = TEAL,
               colour = "white", stroke = 0.3) +
    annotate("text", x = xr[2], y = ymax2 * 1.07, hjust = 1, vjust = 0,
             label = sprintf("lead eQTL P = %.1e", min(d$P_eqtl2)),
             size = 1.9, family = FONT, colour = INK_SOFT) +
    scale_colour_gradientn(colours = col_r2, limits = c(0, 1), guide = "none") +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.24))) +
    labs(y = expression(-log[10]~italic(P)),
         title = sprintf("OneK1K sc-eQTL  %s (%s)", gene, cell_disp[cell])) +
    base_theme +
    theme(plot.title = element_text(size = 5.8, face = "bold", hjust = 0, colour = TEAL),
          plot.title.position = "panel",
          axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.major.x = element_line(linewidth = 0.15, colour = GRID))

  ## 基因模型轨道：箭头指向 3' 端
  gt[, `:=`(Mb1 = start / 1e6, Mb2 = end / 1e6, mid = (start + end) / 2e6)]
  gt[, y := if (.N == 1) 0.42 else seq(0.62, 0.22, length.out = .N)]
  seg <- gt[, .(x = if (strand[1] == 1) Mb1 else Mb2,
                xend = if (strand[1] == 1) Mb2 else Mb1,
                y = y[1], gene = gene[1])]
  p3 <- ggplot() +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = y),
                 linewidth = 1.05, colour = TEAL_MID,
                 arrow = arrow(angle = 18, length = unit(0.9, "mm"), type = "closed", ends = "last")) +
    geom_text(data = gt, aes(x = mid, y = y + 0.19, label = gene), size = 2.1,
              family = FONT, fontface = "italic", colour = INK) +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), breaks = NULL) +
    labs(x = sprintf("Position on %s (Mb, GRCh37)", chr_lab), y = NULL) +
    theme_mdpi(5.6) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          axis.title.x = element_text(size = 6),
          axis.text.x = element_text(size = 5.4),
          axis.title.y = element_blank(),
          plot.margin = margin(0.6, 2, 1, 1.2, "mm"))

  p1 / p2 / p3 + plot_layout(heights = c(1, 1.08, 0.26))
}

jobs <- list(
  list(cell = "cd4et", gene = "PRMT2",    chr = "chr21", extra = character(0), out = "Fig3A_locus_PRMT2"),
  list(cell = "cd8nc", gene = "SERPINB6", chr = "chr6",  extra = "SERPINB9",    out = "Fig3B_locus_SERPINB6"),
  list(cell = "cd4et", gene = "CMTM8",    chr = "chr3",  extra = character(0), out = "Fig3C_locus_CMTM8")
)
for (j in jobs) {
  o <- prep(j$cell, j$gene, j$extra)
  cat(j$gene, "SNPs", nrow(o$d), "min GWAS P", min(o$d$P_gwas), "\n")
  p <- plot_locus(o, j$gene, j$cell, j$chr)
  save_panel(p, j$out, 82, 92)
  cat("saved", j$out, "\n")
}
cat("DONE\n")
