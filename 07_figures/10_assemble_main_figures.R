## --------------------------------------------------------------

## ============================================================
## 05_article/99_assemble_v2.R —— 修订版五张主图拼版（通栏 170 mm）
## 面板均以 600 dpi PNG 按物理尺寸贴入；输出 PDF + 300 dpi TIFF/PNG
## ============================================================
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(grid); library(png); library(ggplot2) })

PAN <- "02_panels"
OUT <- "03_figures/article_v2"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

open_dev <- function(kind, w, h) {
  if (kind == "pdf") cairo_pdf("tmp_v2.pdf", width = w / 25.4, height = h / 25.4, family = FONT)
  if (kind == "tif") tiff("tmp_v2.tif", width = w / 25.4, height = h / 25.4, units = "in",
                          res = 300, compression = "lzw", family = FONT, type = "cairo")
  if (kind == "png") png("tmp_v2.png", width = w / 25.4, height = h / 25.4, units = "in",
                         res = 300, family = FONT, type = "cairo")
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

save_all <- function(name, w, h, draw) {
  for (k in c("pdf", "tif", "png")) {
    open_dev(k, w, h); draw(); dev.off()
    from <- paste0("tmp_v2.", k); to <- file.path(OUT, paste0(name, ".", k))
    if (file.exists(to)) file.remove(to)
    if (!file.rename(from, to)) warning("rename failed: ", to)
  }
  cat("saved", name, w, "x", h, "mm\n")
}

## ---------------- Figure 1 ----------------
put_text <- function(txt, x, y, size = 6.2, face = "plain", col = INK) {
  grid.text(txt, x = unit(x, "mm"), y = unit(y, "mm"), just = c("left", "bottom"),
            gp = gpar(fontsize = size, fontface = face, fontfamily = FONT, col = col))
}

## 6 谱系共享图例（横排，直接 grid 绘制）
draw_leg6 <- function(y = 2.6) {
  pal <- c("T cells" = "#2C4E63", "Malignant" = "#A75B3B", "Epithelium" = "#5F8E78",
           "Stroma" = "#89895C", "Vascular" = "#9CC3D5", "Other immune" = "#8A7A9B")
  xs <- c(24, 48, 74, 101, 126, 146)
  for (i in seq_along(pal)) {
    grid.circle(x = unit(xs[i], "mm"), y = unit(y, "mm"), r = unit(1.5, "mm"),
                gp = gpar(fill = pal[i], col = NA))
    grid.text(names(pal)[i], x = unit(xs[i] + 3.4, "mm"), y = unit(y, "mm"),
              just = c("left", "centre"), gp = gpar(fontsize = 5.6, fontfamily = FONT,
                                                    col = INK_SOFT))
  }
  grid.text("Spatial lineage", x = unit(4, "mm"), y = unit(y, "mm"), just = c("left", "centre"),
            gp = gpar(fontsize = 5.6, fontface = "bold", fontfamily = FONT, col = INK))
}

draw_fig1 <- function() {
  put_png("Fig1A_flow", 0, 143, 170, 24)
  put_tag("A", 0.5, 167.5)
  put_png("Fig1A_atlas_umap", 0, 78, 170, 62)
  put_tag("B", 0.5, 141)
  put_text("HPV+ normal cervix (GSM6360689)", 9.4, 69.3, 5.6, "bold")
  put_text("HPV+ adenocarcinoma (GSM6360692)", 55.9, 69.3, 5.6, "bold")
  put_png("Fig1C_spatial_hae6", 6, 10, 46.3, 58)
  put_tag("C", 5, 68.2)
  put_png("Fig1D_spatial_hae6", 52.5, 10, 51.9, 58)
  put_tag("D", 51.5, 68.2)
  put_png("Fig1D_tsub_umap", 107, 12, 56, 54)
  put_tag("E", 105.6, 66.5)
  draw_leg6(2.8)
}
save_all("Fig1", 170, 168, draw_fig1)

## ---------------- Figure 2 ----------------
draw_fig2 <- function() {
  put_png("Fig2A_forest21", 2, 57, 166, 104)
  put_tag("A", 0.5, 162)
  put_png("Fig2B_qq", 2, 0.5, 62, 52)
  put_tag("B", 1, 54)
  put_png("Fig2C_nominal_by_cell", 68, 0.5, 100, 52)
  put_tag("C", 66.5, 54)
}
save_all("Fig2", 170, 163, draw_fig2)

## ---------------- Figure 3 ----------------
draw_fig3 <- function() {
  put_png("Fig3A_locus_PRMT2", 2, 104, 82, 92)
  put_tag("A", 0.5, 197)
  put_png("Fig3B_locus_SERPINB6", 86, 104, 82, 92)
  put_tag("B", 84.5, 197)
  put_png("Fig3C_locus_CMTM8", 2, 6, 82, 92)
  put_tag("C", 0.5, 99)
  put_png("Fig3D_pph4", 86, 4, 82, 94)
  put_tag("D", 84.5, 99)
}
save_all("Fig3", 170, 199, draw_fig3)

## ---------------- Figure 4 ----------------
draw_fig4 <- function() {
  put_png("Fig4A_composition_donor", 6, 5, 58, 60)
  put_tag("A", 4.5, 66)
  put_png("Fig4B_dotplot", 66, 5, 54, 60)
  put_tag("B", 64.6, 66)
  put_png("Fig4C_heatmap_donor", 122.5, 5, 45, 56)
  put_tag("C", 120.5, 62)
}
save_all("Fig4", 170, 69, draw_fig4)

## ---------------- Figure 5 ----------------
draw_fig5 <- function() {
  put_png("Fig5_perturb_masked", 0, 0, 170, 112)
}
save_all("Fig5", 170, 113, draw_fig5)

cat("\nV2 FIGURES DONE\n")
