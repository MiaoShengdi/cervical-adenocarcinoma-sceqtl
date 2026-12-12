## --------------------------------------------------------------

## ============================================================
## Fig1A —— 研究设计与证据层级流程图（grid 直绘，170 mm 通栏）
## 所有数字与正文一致：19,033 SNP / 11,576 gene-cell / 12,309 estimates /
## 714 nominal (5.8%) / 9 FDR / 28 coloc pairs / PP.H4 max 0.17
## ============================================================
source("00_style/00_style.R")
suppressPackageStartupMessages(library(grid))

W <- 170; H <- 24
cairo_pdf("tmp_flow.pdf", width = W / 25.4, height = H / 25.4, family = FONT)
grid.newpage()

boxes <- list(
  list(t = "Exposure", b = "OneK1K sc-eQTL", c = c("14 immune cell types", "19,033 SNPs", "11,576 gene\u2013cell pairs"), col = "#DCE7EA", border = TEAL),
  list(t = "Outcome", b = "FinnGen R12", c = c("cervical adenocarcinoma", "142 cases / 222,078", "GRCh38, Finnish ancestry"), col = "#E9E2D6", border = CLAY),
  list(t = "MR screen", b = "Wald ratio + IVW", c = c("12,309 gene\u2013cell estimates", "714 nominal (5.8%)", "9 pass FDR (q < 0.05)"), col = "#DCE7EA", border = TEAL),
  list(t = "Colocalization", b = "coloc.abf", c = c("28 gene\u2013cell pairs (22 T)", "PP.H4 \u2264 0.17", "no shared variant"), col = "#E9E2D6", border = CLAY),
  list(t = "Tissue check", b = "scRNA-seq + ST", c = c("10 donors, 2 spatial slides", "donor-level pseudobulk", "3 candidate genes"), col = "#DCE7EA", border = TEAL)
)

bw <- 30; gap <- 5; bh <- 18; by <- 3.4
for (i in seq_along(boxes)) {
  bx <- (i - 1) * (bw + gap)
  b <- boxes[[i]]
  grid.roundrect(x = unit(bx, "mm"), y = unit(by, "mm"), width = unit(bw, "mm"),
                 height = unit(bh, "mm"), r = unit(2.2, "mm"), just = c("left", "bottom"),
                 gp = gpar(fill = b$col, col = b$border, lwd = 0.55))
  grid.text(b$t, x = unit(bx + 1.8, "mm"), y = unit(by + bh - 1.5, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 5.9, fontface = "bold", col = INK))
  grid.text(b$b, x = unit(bx + 1.8, "mm"), y = unit(by + bh - 4.3, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 5.0, col = b$border))
  for (k in seq_along(b$c)) {
    grid.text(b$c[k], x = unit(bx + 1.8, "mm"), y = unit(by + bh - 6.7 - (k - 1) * 2.55, "mm"),
              just = c("left", "top"), gp = gpar(fontsize = 4.6, col = INK_SOFT))
  }
  if (i < length(boxes)) {
    ax <- bx + bw + 0.6
    grid.lines(x = unit(c(ax, ax + gap - 1.2), "mm"), y = unit(by + bh / 2, "mm"),
               gp = gpar(col = "#B7B2A8", lwd = 0.5))
    grid.polygon(x = unit(c(ax + gap - 1.2, ax + gap - 2.4, ax + gap - 2.4), "mm"),
                 y = unit(by + bh / 2 + c(0, 0.85, -0.85), "mm"),
                 gp = gpar(fill = "#B7B2A8", col = NA))
  }
}

## 底部一行：说明三层证据与筛选漏斗
grid.text("11,576 gene\u2013cell pairs \u2192 12,309 estimates \u2192 714 nominal \u2192 9 FDR \u2192 28 colocalization pairs \u2192 3 candidate genes",
          x = unit(W / 2, "mm"), y = unit(1.5, "mm"), just = c("centre", "bottom"),
          gp = gpar(fontsize = 4.6, col = INK_SOFT, fontface = "italic"))

dev.off()
file.rename("tmp_flow.pdf", "02_panels/Fig1A_flow.pdf")

png("02_panels/Fig1A_flow.png", width = W / 25.4, height = H / 25.4, units = "in",
    res = 600, family = FONT, type = "cairo", bg = "white")
grid.newpage()
for (i in seq_along(boxes)) {
  bx <- (i - 1) * (bw + gap)
  b <- boxes[[i]]
  grid.roundrect(x = unit(bx, "mm"), y = unit(by, "mm"), width = unit(bw, "mm"),
                 height = unit(bh, "mm"), r = unit(2.2, "mm"), just = c("left", "bottom"),
                 gp = gpar(fill = b$col, col = b$border, lwd = 0.55))
  grid.text(b$t, x = unit(bx + 1.8, "mm"), y = unit(by + bh - 1.5, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 5.9, fontface = "bold", col = INK))
  grid.text(b$b, x = unit(bx + 1.8, "mm"), y = unit(by + bh - 4.3, "mm"),
            just = c("left", "top"), gp = gpar(fontsize = 5.0, col = b$border))
  for (k in seq_along(b$c)) {
    grid.text(b$c[k], x = unit(bx + 1.8, "mm"), y = unit(by + bh - 6.7 - (k - 1) * 2.55, "mm"),
              just = c("left", "top"), gp = gpar(fontsize = 4.6, col = INK_SOFT))
  }
  if (i < length(boxes)) {
    ax <- bx + bw + 0.6
    grid.lines(x = unit(c(ax, ax + gap - 1.2), "mm"), y = unit(by + bh / 2, "mm"),
               gp = gpar(col = "#B7B2A8", lwd = 0.5))
    grid.polygon(x = unit(c(ax + gap - 1.2, ax + gap - 2.4, ax + gap - 2.4), "mm"),
                 y = unit(by + bh / 2 + c(0, 0.85, -0.85), "mm"),
                 gp = gpar(fill = "#B7B2A8", col = NA))
  }
}
grid.text("11,576 gene\u2013cell pairs \u2192 12,309 estimates \u2192 714 nominal \u2192 9 FDR \u2192 28 colocalization pairs \u2192 3 candidate genes",
          x = unit(W / 2, "mm"), y = unit(1.5, "mm"), just = c("centre", "bottom"),
          gp = gpar(fontsize = 4.6, col = INK_SOFT, fontface = "italic"))
dev.off()
cat("flow done\n")
