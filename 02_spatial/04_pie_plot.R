## --------------------------------------------------------------

## ============================================================
## 03_plot_pie.R
## 空间转录组「大饼图」：每个 spot 画一个细胞类型组成的饼
## 输入：predictions_Control.rds / predictions_Treat.rds + 各样本 ST.Rdata
## 输出：Figures/ 下 白底版、H&E 底图版、两样本并排版，PNG(300dpi)+PDF+TIF
## ============================================================
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject)
  library(ggplot2); library(scatterpie)
  library(dplyr); library(patchwork); library(grid)
})

base_dir <- "E:/宫颈腺癌sceqtl/2..空间转录组学/10.空转Integration"
spatial_root <- "E:/宫颈腺癌sceqtl/2..空间转录组学/09.空转Single"   # 原始 Space Ranger 输出（含高清 H&E）
out_dir  <- file.path(base_dir, "11.大饼图")
fig_dir  <- file.path(out_dir, "Figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------- 1. 细胞类型顺序与配色 ----------------
## 高对比度；T cells 固定最鲜艳的正红（论文核心：T 细胞浸润多），其余避开红系
cts_all <- c("T cells", "ADC-mal", "Normal epi", "SMC", "fibroblasts",
             "endothelial cells", "B or plasma cells", "macrophages", "neutrophils", "mast cells")
pal <- c("T cells"           = "#FF1A1A",   # 正红 —— T 细胞
         "ADC-mal"           = "#111111",   # 近黑 —— 恶性肿瘤细胞
         "Normal epi"        = "#17BECF",   # 青 —— 正常上皮
         "SMC"               = "#8C564B",   # 棕 —— 平滑肌
         "fibroblasts"       = "#2CA02C",   # 绿 —— 成纤维细胞
         "endothelial cells" = "#1F5FBF",   # 深蓝 —— 内皮
         "B or plasma cells" = "#BCBD22",   # 橄榄黄 —— B/浆细胞
         "macrophages"       = "#9467BD",   # 紫 —— 巨噬细胞
         "neutrophils"       = "#7F7F7F",   # 灰 —— 中性粒
         "mast cells"        = "#E377C2")   # 粉 —— 肥大细胞

PROP_CUT <- 0.05   # 小于该比例的成分置 0（课程用 0.1；本数据类型多、单类占比偏低，取 0.05）

## ---------------- 2. 与 SPOTlight::plotSpatialScatterpie 等价的实现 ----------------
plotSpatialScatterpie <- function(x, y, cell_types, scatterpie_alpha = 1, pie_scale = 0.4,
                                  palette = NULL, breaks = NULL, bg = c("none", "hae"),
                                  bg_raster = NULL, legend = TRUE,
                                  border = NA, border_size = 0.08, ...) {
  bg <- match.arg(bg)
  x <- as.data.frame(x)
  if (!all(rownames(x) == rownames(y))) stop("坐标与比例矩阵的行(spot)必须一一对应")
  data <- cbind(x[, 1:2, drop = FALSE], y)
  colnames(data)[1:2] <- c("x", "y")

  if (bg == "hae") {
    h <- dim(bg_raster)[1]; w <- dim(bg_raster)[2]
    data$y <- h - data$y
    p <- ggplot() +
      annotation_custom(grid::rasterGrob(as.raster(bg_raster), interpolate = TRUE),
                        xmin = 0, xmax = w, ymin = 0, ymax = h)
    xlim <- c(0, w); ylim <- c(0, h)
  } else {
    data$y <- -data$y
    p <- ggplot()
    xlim <- range(data$x) + c(-1, 1) * diff(range(data$x)) * 0.02
    ylim <- range(data$y) + c(-1, 1) * diff(range(data$y)) * 0.02
  }

  p <- p +
    geom_scatterpie(data = data, aes(x = x, y = y), cols = cell_types,
                    color = border, linewidth = border_size,
                    alpha = scatterpie_alpha, pie_scale = pie_scale) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE, clip = "off") +
    theme_void(base_size = 11) +
    theme(legend.position = if (legend) "right" else "none",
          legend.key.size = unit(0.45, "cm"),
          legend.title = element_text(face = "bold", size = 11),
          legend.text  = element_text(size = 10),
          plot.title   = element_text(face = "bold", hjust = 0.5, size = 14),
          plot.margin  = margin(6, 6, 6, 6))
  if (!is.null(palette)) {
    p <- p + scale_fill_manual(values = palette, breaks = breaks, name = "Cell type", drop = FALSE)
  }
  p
}

## 统一的图例（合并图用，保证两个样本共用一份、且零类别也有色块）
make_shared_legend <- function(cts, pal) {
  df <- data.frame(x = 1, y = seq_along(cts), type = factor(cts, levels = cts))
  p <- ggplot(df, aes(x = x, y = y, fill = type)) +
    geom_tile() +
    scale_fill_manual(values = pal, breaks = cts, limits = cts, drop = FALSE, name = "Cell type") +
    theme_void() +
    theme(legend.position = "right",
          legend.key.size = unit(0.45, "cm"),
          legend.title = element_text(face = "bold", size = 12),
          legend.text  = element_text(size = 11),
          legend.spacing.y = unit(0.02, "cm"))
  g <- ggplotGrob(p)
  gi <- grep("^guide-box", g$layout$name)
  g$grobs[[gi[1]]]
}

## ---------------- 3. 读取比例矩阵 + 坐标 + 底图 ----------------
## 底图用 Space Ranger 原始 tissue_hires_image.png（2000px，真实 H&E），
## 仅按 spot 范围裁剪 + 轻度对比/饱和调整，不再使用对象里那张过曝的 lowres 图
prep_he_image <- function(raster, xy, margin = 60, lo = 0.02, hi = 0.98,
                          gamma = 1, sat = 1.1, veil = 0) {
  h <- dim(raster)[1]; w <- dim(raster)[2]
  x0 <- max(1, floor(min(xy$x) - margin)); x1 <- min(w, ceiling(max(xy$x) + margin))
  y0 <- max(1, floor(min(xy$y) - margin)); y1 <- min(h, ceiling(max(xy$y) + margin))
  img <- raster[y0:y1, x0:x1, , drop = FALSE]
  xy2 <- data.frame(x = xy$x - x0 + 1, y = xy$y - y0 + 1, row.names = rownames(xy))

  ## ---- (a) 先在原始裁切图上定位片基上的 Visium 阵列圆点（低饱和 + 偏蓝 + 比纯白暗）----
  r0 <- img[, , 1]; g0 <- img[, , 2]; b0 <- img[, , 3]
  mx <- pmax(r0, g0, b0); mn <- pmin(r0, g0, b0)
  satp <- (mx - mn) / pmax(mx, 1e-6)
  bg <- (satp < 0.30) & ((b0 - r0) > -0.005) & (mx < 0.95)

  pad <- function(m, dy, dx) {
    nr <- nrow(m); nc <- ncol(m); out <- matrix(FALSE, nr, nc)
    ys <- seq_len(nr) - dy; xs <- seq_len(nc) - dx
    ky <- ys >= 1 & ys <= nr; kx <- xs >= 1 & xs <= nc
    out[ky, kx] <- m[ys[ky], xs[kx]]
    out
  }

  ## ---- (b) 由 spot 中心膨胀出"组织掩膜"，背景清理只在其外做 ----
  dd <- as.matrix(stats::dist(as.matrix(xy2[, c("x", "y")])))
  diag(dd) <- NA
  sp <- stats::median(apply(dd, 1, function(v) min(v, na.rm = TRUE)), na.rm = TRUE)
  mk <- matrix(FALSE, nrow(img), ncol(img))
  ii <- cbind(pmin(pmax(round(xy2$y), 1), nrow(img)), pmin(pmax(round(xy2$x), 1), ncol(img)))
  mk[ii] <- TRUE
  for (i in seq_len(ceiling(0.62 * sp))) {
    mk <- mk | pad(mk, 1, 0) | pad(mk, -1, 0) | pad(mk, 0, 1) | pad(mk, 0, -1)
  }

  ## ---- (c) 对比拉伸：分位数只统计"组织的暗像素"，否则白背景会把分位拉到接近 1 ----
  lum <- 0.299 * r0 + 0.587 * g0 + 0.114 * b0
  msk <- lum < 0.85
  if (sum(msk) > 500) {
    for (ch in 1:3) {
      v <- img[, , ch][msk]
      q <- stats::quantile(v, c(lo, hi), na.rm = TRUE)
      if (diff(q) > 1e-6) img[, , ch] <- pmin(pmax((img[, , ch] - q[1]) / diff(q), 0), 1)
    }
  }

  ## ---- (d) 组织之外的阵列圆点整体白化（2px 膨胀，只白化中心会剩一圈"月牙"）----
  dil <- bg
  for (dy in -4:4) for (dx in -4:4) if (dy * dy + dx * dx <= 18) dil <- dil | pad(bg, dy, dx)
  kill <- dil & !mk
  for (ch in 1:3) img[, , ch][kill] <- 1

  if (!isTRUE(all.equal(gamma, 1))) img <- img^gamma
  if (!isTRUE(all.equal(sat, 1))) {
    lum2 <- img[, , 1] * 0.299 + img[, , 2] * 0.587 + img[, , 3] * 0.114
    for (ch in 1:3) img[, , ch] <- pmin(pmax(lum2 + sat * (img[, , ch] - lum2), 0), 1)
  }
  if (veil > 0) {                                 # 白色薄纱：弱化 H&E，让饼的颜色更跳
    for (ch in 1:3) img[, , ch] <- img[, , ch] * (1 - veil) + veil
  }
  list(raster = img, xy = xy2)
}

read_sample <- function(type) {
  folder <- ifelse(type == "Control", "Control.GSM6360689", "Treat.GSM6360692")
  sdir   <- file.path(base_dir, folder)
  mat <- readRDS(file.path(out_dir, paste0("predictions_", type, ".rds")))
  e <- new.env(); load(file.path(sdir, "ST.Rdata"), envir = e)
  st <- e$stData
  img_name <- names(st@images)[1]

  xy <- GetTissueCoordinates(st, image = img_name, scale = "lowres")
  rownames(xy) <- xy$cell
  keep <- intersect(rownames(mat), rownames(xy))
  xy   <- xy[keep, c("x", "y"), drop = FALSE]

  ## 高清 H&E + hires 坐标（原始 Space Ranger 输出目录）
  he_png <- file.path(spatial_root, folder, "spatial", "tissue_hires_image.png")
  if (file.exists(he_png)) {
    raster <- png::readPNG(he_png)
    if (dim(raster)[3] == 4) raster <- raster[, , 1:3]
    xy_he <- GetTissueCoordinates(st, image = img_name, scale = "hires")
    rownames(xy_he) <- xy_he$cell
    xy_he <- xy_he[keep, c("x", "y"), drop = FALSE]
    he <- prep_he_image(raster, xy_he, margin = 45, gamma = 1.20, sat = 1.30, veil = 0.05)
    cat("    底图: tissue_hires_image.png", paste(dim(raster)[2:1], collapse = "x"), "\n")
  } else {
    raster <- st@images[[img_name]]@image
    he <- prep_he_image(raster, xy, margin = 18, gamma = 0.9, sat = 1.3)
    cat("    底图: 对象内 lowres（未找到 hires）\n")
  }

  mat <- as.matrix(mat[keep, , drop = FALSE])
  cts <- cts_all[cts_all %in% colnames(mat)]
  mat <- mat[, cts, drop = FALSE]
  cts <- cts[colSums(mat) > 0]          # 该样本中整类为 0 的类型不画（拟合没有就是没有）
  mat <- mat[, cts, drop = FALSE]
  mat[mat < PROP_CUT] <- 0

  list(mat = as.data.frame(mat), xy = xy, xy_he = he$xy, raster = he$raster,
       cts = cts, n = nrow(mat))
}

## ---------------- 4. 饼半径：饼直径 ≈ spot 间距的 0.9 倍 ----------------
## scatterpie 内部 r = diff(range(x))/50 * pie_scale，据此反解
auto_pie_scale <- function(xy, frac = 0.45) {
  d <- as.matrix(stats::dist(as.matrix(xy[, c("x", "y")])))
  diag(d) <- NA
  nn <- apply(d, 1, function(v) min(v, na.rm = TRUE))
  r_target <- frac * stats::median(nn, na.rm = TRUE)
  r_target * 50 / diff(range(xy$x))
}

## ---------------- 5. 出图 ----------------
## 两组命名格式严格对称：HPV+ Normal / HPV+ ADC
samples <- c(Control = "HPV+ Normal (GSM6360689)", Treat = "HPV+ ADC (GSM6360692)")
sample_labels <- c(Control = "HPV+ Normal", Treat = "HPV+ ADC")
plots <- list(); plots_hae <- list(); summ <- list()

for (tp in names(samples)) {
  if (!file.exists(file.path(out_dir, paste0("predictions_", tp, ".rds")))) next
  obj <- read_sample(tp)
  cat("\n>>>", tp, ":", obj$n, "spots |", length(obj$cts), "types |",
      paste(obj$cts, collapse = ", "), "\n")
  ps <- auto_pie_scale(obj$xy)
  cat("    pie_scale =", round(ps, 3), "\n")

  summ[[tp]] <- data.frame(sample = tp, cell_type = colnames(obj$mat),
                           mean_prop = as.numeric(colMeans(obj$mat)), row.names = NULL)

  mk <- function(bg, legend) {
    if (bg == "hae") {
      plotSpatialScatterpie(x = obj$xy_he, y = obj$mat, cell_types = obj$cts,
                            pie_scale = auto_pie_scale(obj$xy_he, frac = 0.34), palette = pal,
                            breaks = obj$cts, scatterpie_alpha = 1,
                            bg = "hae", bg_raster = obj$raster, legend = legend) +
        ggtitle(samples[[tp]])
    } else {
      plotSpatialScatterpie(x = obj$xy, y = obj$mat, cell_types = obj$cts,
                            pie_scale = ps, palette = pal, breaks = obj$cts,
                            scatterpie_alpha = 1, bg = "none", legend = legend) +
        ggtitle(samples[[tp]])
    }
  }

  p_white     <- mk("none", TRUE)
  p_hae       <- mk("hae",  TRUE)
  plots[[tp]]     <- mk("none", FALSE)
  plots_hae[[tp]] <- mk("hae",  FALSE)

  for (kind in c("white", "hae")) {
    p <- if (kind == "white") p_white else p_hae
    stem <- file.path(fig_dir, sprintf("Pie_%s_%s", tp, kind))
    if (kind == "hae") {                       # 按裁切后底图长宽比定画布，避免留白
      asp  <- dim(obj$raster)[1] / dim(obj$raster)[2]
      w_in <- 6.0
      h_in <- min(max(round(w_in * asp, 2), 4.6), 7.8)
    } else { w_in <- 6.4; h_in <- 6.0 }
    ggsave(paste0(stem, ".png"), p, width = w_in, height = h_in, dpi = 300, bg = "white")
    ggsave(paste0(stem, ".pdf"), p, width = w_in, height = h_in, bg = "white", device = cairo_pdf)
    ggsave(paste0(stem, ".tif"), p, width = w_in, height = h_in, dpi = 300, bg = "white",
           device = "tiff", compression = "lzw")
  }
  rm(p_white, p_hae); gc()
}

write.csv(do.call(rbind, summ), file.path(out_dir, "CellType_mean_proportion.csv"), row.names = FALSE)

## 两样本并排 + 统一图例
if (length(plots) == 2) {
  leg <- make_shared_legend(cts_all, pal)
  for (nm in c("white", "hae")) {
    panels <- if (nm == "white") plots else plots_hae
    p <- (panels$Control | panels$Treat | wrap_elements(full = leg)) +
      plot_layout(widths = c(1, 1, 0.26))
    stem <- file.path(fig_dir, sprintf("Pie_Control_vs_Treat_%s", nm))
    ggsave(paste0(stem, ".png"), p, width = 13.0, height = 6.2, dpi = 300, bg = "white")
    ggsave(paste0(stem, ".pdf"), p, width = 13.0, height = 6.2, bg = "white", device = cairo_pdf)
    ggsave(paste0(stem, ".tif"), p, width = 13.0, height = 6.2, dpi = 300, bg = "white",
           device = "tiff", compression = "lzw")
    cat(">>> saved:", stem, "\n")
  }
}

## ---------------- 6. 组成堆叠柱（辅助图）----------------
df_bar <- do.call(rbind, summ)
df_bar$cell_type <- factor(df_bar$cell_type, levels = rev(cts_all))
df_bar$sample <- factor(sample_labels[df_bar$sample], levels = unname(sample_labels))
pbar <- ggplot(df_bar, aes(x = sample, y = mean_prop, fill = cell_type)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal, breaks = rev(cts_all), drop = FALSE, name = "Cell type") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Mean proportion across spots") +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"),
        axis.line = element_line(linewidth = 0.4))
ggsave(file.path(fig_dir, "CellType_composition_bar.png"), pbar,
       width = 6.4, height = 4.2, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "CellType_composition_bar.pdf"), pbar,
       width = 6.4, height = 4.2, bg = "white", device = cairo_pdf)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_plot.txt"))
cat("\n>>> ALL DONE\n")
