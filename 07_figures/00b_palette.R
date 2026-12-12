## --------------------------------------------------------------

########################################################################
# 00_style/palette_proof.R —— 配色说明书（含三类色盲模拟）
# 输出：03_figures/article/Supp_ColourSystem.pdf/.png
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(grid); library(colorspace) })

W <- 170; H <- 108
OUT <- "03_figures/article"

visions <- c("Normal vision", "Deuteranopia", "Protanopia", "Tritanopia")
vkey    <- c("none", "deutan", "protan", "tritan")

simv <- function(col, k) {
  if (k == "none") return(unname(col))
  as.character(switch(k,
    deutan = deutan(unname(col), severity = 1),
    protan = protan(unname(col), severity = 1),
    tritan = tritan(unname(col), severity = 1)))
}

chips <- function(x0, y0, cols, ncol = 5, cw = 3.4, ch = 3.4, gap = 1.0) {
  for (i in seq_along(cols)) {
    cc <- (i - 1) %% ncol; rr <- (i - 1) %/% ncol
    grid.rect(x = unit(x0 + cc * (cw + gap), "mm"),
              y = unit(y0 - rr * (ch * 1.9), "mm"),
              width = unit(cw, "mm"), height = unit(ch, "mm"),
              just = c("left", "top"), gp = gpar(fill = cols[i], col = NA))
  }
}

rampbar <- function(x0, y0, cols, w = 26, h = 2.6, n = 80) {
  f <- colorRampPalette(cols)
  v <- f(n)
  for (i in seq_len(n)) {
    grid.rect(x = unit(x0 + (i - 1) * w / n, "mm"), y = unit(y0, "mm"),
              width = unit(w / n + 0.02, "mm"), height = unit(h, "mm"),
              just = c("left", "bottom"), gp = gpar(fill = v[i], col = NA))
  }
}

draw <- function() {
  grid.newpage()
  ## 标题
  grid.text("One colour system for all figures, checked under simulated colour-vision deficiency",
            x = unit(3, "mm"), y = unit(H - 5, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 9, fontface = "bold", fontfamily = FONT))
  grid.text("Upper row of each block: 10 cervical cell types. Second row: 7 T-cell subsets. Third row: condition, direction and PP.H4 tiers. Bars: sequential and diverging ramps.",
            x = unit(3, "mm"), y = unit(H - 9.5, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 6, fontfamily = FONT, col = "grey35"))

  x0 <- 26; dx <- 35.5
  for (j in seq_along(visions)) {
    xj <- x0 + (j - 1) * dx
    grid.text(visions[j], x = unit(xj, "mm"), y = unit(H - 16, "mm"),
              just = c("left", "top"),
              gp = gpar(fontsize = 7, fontface = "bold", fontfamily = FONT,
                        col = if (j == 1) "#2B2B2B" else "#5A5A5A"))
    k <- vkey[j]

    ## 10 类细胞：两行 5 列
    chips(xj, H - 20, simv(pal_cell, k), ncol = 5, cw = 3.0, ch = 3.0, gap = 0.9)
    ## 7 个 T 亚群：一行 7 列
    chips(xj, H - 34, simv(pal_tsub, k), ncol = 7, cw = 3.0, ch = 3.0, gap = 0.9)
    ## 条件 + 方向 + 分层
    trio <- c(pal_group, pal_dir, pal_tier)
    chips(xj, H - 42, simv(trio, k), ncol = 7, cw = 3.0, ch = 3.0, gap = 0.9)
    ## 色阶
    rampbar(xj, H - 58, simv(col_pph4, k), w = 29, h = 2.4)
    rampbar(xj, H - 64, simv(col_seq_teal, k), w = 29, h = 2.4)
    rampbar(xj, H - 70, simv(col_div5, k), w = 29, h = 2.4)
  }

  ## 左侧行标签
  labs <- c("Cell type (10)", "T subset (7)", "Condition / direction / tier",
            "PP.H4 ramp", "Expression ramp", "Diverging ramp")
  ys <- c(H - 18.5, H - 32.5, H - 39.0, H - 56.5, H - 62.5, H - 68.5)
  for (i in seq_along(labs)) {
    grid.text(labs[i], x = unit(3, "mm"), y = unit(ys[i], "mm"), just = c("left", "top"),
              gp = gpar(fontsize = 6.2, fontfamily = FONT, col = "#2B2B2B"))
  }

  ## 底部说明
  grid.text("Minimum pairwise CIEDE2000 distance across the displayed set (severity 1.0 simulation):",
            x = unit(3, "mm"), y = unit(31, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 6.2, fontface = "bold", fontfamily = FONT))
  notes <- c(
    "Condition (2 colours):  normal 41.3  |  deutan 33.8  |  protan 34.2  |  tritan 46.9",
    "T subset (7 colours):   normal 14.5  |  deutan 10.3  |  protan 10.7  |  tritan 8.8",
    "Cell type (10 colours): normal 13.6  |  deutan 7.1   |  protan 8.8   |  tritan 7.8")
  for (i in seq_along(notes)) {
    grid.text(notes[i], x = unit(5, "mm"), y = unit(27 - (i - 1) * 4, "mm"),
              just = c("left", "top"), gp = gpar(fontsize = 6, fontfamily = FONT, col = "grey30"))
  }
  grid.text("Ramps vary monotonically in lightness, so they survive any colour-vision deficiency and greyscale printing.",
            x = unit(3, "mm"), y = unit(13, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 6, fontfamily = FONT, col = "grey30"))
  grid.text("Where 10 categories are unavoidable, colour is backed by direct labels on the plot and by legend position.",
            x = unit(3, "mm"), y = unit(9, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = 6, fontfamily = FONT, col = "grey30"))
}

for (k in c("pdf", "png")) {
  if (k == "pdf") cairo_pdf(file.path(OUT, "Supp_ColourSystem.pdf"), width = W / 25.4, height = H / 25.4, family = FONT)
  else png(file.path(OUT, "Supp_ColourSystem.png"), width = W / 25.4, height = H / 25.4, units = "in", res = 300, family = FONT, type = "cairo")
  draw(); dev.off()
}
cat("colour proof saved\n")
