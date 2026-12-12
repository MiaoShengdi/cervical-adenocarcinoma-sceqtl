## --------------------------------------------------------------

## 08_stitch_normal_vs_adc.R
## 把两张单样本高清图（HPV+ Normal / HPV+ ADC）拼成一张：左正常、右疾病。
## 关键：两张单图都是按"同宽 6 in"渲染的，所以拼接时必须**等宽**（保持组织放大倍数一致），
## 不能等高——两张裁切纵横比不同，等高会把一组放大、一组缩小。
library(png)
library(grid)

fig_dir <- "E:/宫颈腺癌sceqtl/2..空间转录组学/10.空转Integration/11.大饼图/Figures"

read_rgb <- function(f) {
  im <- readPNG(f)
  if (dim(im)[3] == 4) im <- im[, , 1:3]
  im
}

content_segments <- function(im, gap = 10, thr = 0.985) {
  nw <- (im[, , 1] < thr) | (im[, , 2] < thr) | (im[, , 3] < thr)
  v <- colSums(nw) > 0
  r <- rle(v)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  seg <- data.frame(start = starts, end = ends, val = r$values)
  seg <- seg[seg$val, , drop = FALSE]
  merged <- seg[1, , drop = FALSE]
  if (nrow(seg) > 1) {
    for (i in 2:nrow(seg)) {
      if (seg$start[i] - merged$end[nrow(merged)] <= gap) {
        merged$end[nrow(merged)] <- seg$end[i]
      } else {
        merged <- rbind(merged, seg[i, , drop = FALSE])
      }
    }
  }
  merged$width <- merged$end - merged$start + 1
  merged
}

## 单样本图：面板 = 最宽内容段（自带图例在右侧，直接裁掉）
crop_panel <- function(im) {
  seg <- content_segments(im)
  p <- seg[which.max(seg$width), , drop = FALSE]
  im[, 1:p$end, , drop = FALSE]
}

## 共享图例取自已有的两联图（含全部 10 类，含本样本整类为 0 的类型）
extract_legend <- function(im) {
  seg <- content_segments(im)
  last <- seg[nrow(seg), , drop = FALSE]
  im[, last$start:last$end, , drop = FALSE]
}

cp <- crop_panel(read_rgb(file.path(fig_dir, "Pie_Control_hae.png")))
tp <- crop_panel(read_rgb(file.path(fig_dir, "Pie_Treat_hae.png")))
lg <- extract_legend(read_rgb(file.path(fig_dir, "Pie_Control_vs_Treat_hae.png")))

PW <- 4.45                                  # 每个面板固定宽度：保证两组放大倍数一致
h1 <- PW * dim(cp)[1] / dim(cp)[2]
h2 <- PW * dim(tp)[1] / dim(tp)[2]
H  <- max(h1, h2)
lg_h <- H * 0.50
wl <- dim(lg)[2] / dim(lg)[1] * lg_h
gap <- 0.25
pad <- 0.04
W <- pad * 2 + PW * 2 + gap + 0.10 + wl

cat("panel widths fixed at", PW, "in | heights:", round(h1, 2), round(h2, 2), "\n")
cat("canvas:", round(W, 2), "x", round(H, 2), "in\n")

draw <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, W), yscale = c(0, H), default.units = "in"))
  grid.raster(cp, x = pad, y = H - pad, just = c("left", "top"),
              width = unit(PW, "in"), height = unit(h1, "in"), interpolate = TRUE)
  grid.raster(tp, x = pad + PW + gap, y = H - pad, just = c("left", "top"),
              width = unit(PW, "in"), height = unit(h2, "in"), interpolate = TRUE)
  grid.raster(lg, x = pad + PW * 2 + gap + 0.10, y = H * 0.52, just = c("left", "center"),
              width = unit(wl, "in"), height = unit(lg_h, "in"), interpolate = TRUE)
  popViewport()
}

png(file.path(fig_dir, "Pie_HPVpos_Normal_vs_ADC_hae.png"),
    width = W, height = H, units = "in", res = 300, type = "cairo")
draw(); dev.off()

pdf(file.path(fig_dir, "Pie_HPVpos_Normal_vs_ADC_hae.pdf"), width = W, height = H)
draw(); dev.off()

tiff(file.path(fig_dir, "Pie_HPVpos_Normal_vs_ADC_hae.tif"),
     width = W, height = H, units = "in", res = 300,
     compression = "lzw", type = "cairo")
draw(); dev.off()

cat("saved 3 formats\n")
