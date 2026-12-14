## ============================================================
## 05_article/99_assemble_v4.R —— 第五轮：仅重拼 Fig2 与 Fig3
## ============================================================
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(grid); library(png); library(ggplot2) })

PAN <- "02_panels_v3"
OUT <- "03_figures/article_v4"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

open_dev <- function(kind, w, h, dpi = 600) {
  if (kind == "pdf") cairo_pdf("tmp_v4.pdf", width = w / 25.4, height = h / 25.4, family = FONT)
  if (kind == "tif") tiff("tmp_v4.tif", width = w / 25.4, height = h / 25.4, units = "in",
                          res = dpi, compression = "lzw", family = FONT, type = "cairo")
  if (kind == "png") png("tmp_v4.png", width = w / 25.4, height = h / 25.4, units = "in",
                         res = dpi, family = FONT, type = "cairo")
  grid.newpage()
}

put_png <- function(name, x, y, w, h) {
  f <- file.path(PAN, paste0(name, ".png"))
  if (!file.exists(f)) stop("missing panel: ", f)
  g <- rasterGrob(png::readPNG(f), interpolate = TRUE)
  vp <- viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"),
                 height = unit(h, "mm"), just = c("left", "bottom"))
  pushViewport(vp); grid.draw(g); popViewport()
}

put_tag <- function(lab, x, y, size = 9) {
  grid.text(lab, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "top"),
            gp = gpar(fontsize = size, fontface = "bold", fontfamily = FONT, col = INK))
}

save_all <- function(name, w, h, draw, dpi = 600) {
  for (k in c("pdf", "tif", "png")) {
    open_dev(k, w, h, dpi); draw(); dev.off()
    from <- paste0("tmp_v4.", k); to <- file.path(OUT, paste0(name, ".", k))
    if (file.exists(to)) file.remove(to)
    if (!file.rename(from, to)) warning("rename failed: ", to)
  }
  cat("saved", name, w, "x", h, "mm at", dpi, "dpi\n")
}

draw_fig2 <- function() {
  put_png("Fig2A_forest_dedup", 2, 57, 166, 128)
  put_tag("A", 0.5, 186)
  put_png("Fig2B_qq_dedup", 2, 0.5, 62, 52)
  put_tag("B", 1, 54)
  put_png("Fig2C_nominal_dedup", 68, 0.5, 100, 52)
  put_tag("C", 66.5, 54)
}
save_all("Fig2", 170, 187, draw_fig2)

draw_fig3 <- function() {
  put_png("Fig3A_locus_PRMT2", 2, 104, 82, 92)
  put_tag("A", 0.5, 197)
  put_png("Fig3B_locus_SERPINB6", 86, 104, 82, 92)
  put_tag("B", 84.5, 197)
  put_png("Fig3C_locus_CMTM8", 2, 6, 82, 92)
  put_tag("C", 0.5, 99)
  put_png("Fig3D_pph4_dedup", 86, 4, 82, 94)
  put_tag("D", 84.5, 99)
}
save_all("Fig3", 170, 199, draw_fig3)

cat("\nV4 FIG2/FIG3 DONE\n")