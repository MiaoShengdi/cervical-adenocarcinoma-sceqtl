## --------------------------------------------------------------

########################################################################
# 01BC_spatial_pie_hae_v2.R —— H&E 底图 + spot 饼图（6 个谱系汇总版）
#   相对 v1 的改动：把 10 类合并为 6 个谱系（T / 恶性 / 上皮 / 间质 /
#   血管 / 其他免疫），饼图扇区在印刷尺寸下可辨；H&E 保留更强纹理；
#   去掉面板内标题，标题交给拼版处理；图例改为 6 项横排
# 输出：02_panels/Fig1C_spatial_hae6.*、Fig1D_spatial_hae6.*、Fig1_legend6.*
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({
  library(Seurat); library(scatterpie); library(png); library(patchwork)
})

base_dir <- "E:/宫颈腺癌sceqtl/2..空间转录组学/10.空转Integration"
out_dir  <- file.path(base_dir, "11.大饼图")

cts_all <- c("T cells", "ADC-mal", "Normal epi", "SMC", "fibroblasts",
             "endothelial cells", "B or plasma cells", "macrophages",
             "neutrophils", "mast cells")
PROP_CUT <- 0.05

GRP <- c("T cells" = "T cells",
         "ADC-mal" = "Malignant",
         "Normal epi" = "Epithelium",
         "SMC" = "Stroma", "fibroblasts" = "Stroma",
         "endothelial cells" = "Vascular",
         "B or plasma cells" = "Other immune", "macrophages" = "Other immune",
         "neutrophils" = "Other immune", "mast cells" = "Other immune")
GRP_LEVELS <- c("T cells", "Malignant", "Epithelium", "Stroma", "Vascular", "Other immune")
pal_grp <- c("T cells" = "#2C4E63", "Malignant" = "#A75B3B", "Epithelium" = "#5F8E78",
             "Stroma" = "#89895C", "Vascular" = "#9CC3D5", "Other immune" = "#8A7A9B")

read_sample <- function(type) {
  folder <- ifelse(type == "Control", "Control.GSM6360689", "Treat.GSM6360692")
  mat <- readRDS(file.path(out_dir, paste0("predictions_", type, ".rds")))
  e <- new.env(); load(file.path(base_dir, folder, "ST.Rdata"), envir = e)
  st <- e$stData
  img <- st@images[[1]]@image
  img_name <- names(st@images)[1]
  xy <- GetTissueCoordinates(st, image = img_name, scale = "lowres")
  rownames(xy) <- xy$cell
  keep <- intersect(rownames(mat), rownames(xy))
  xy <- xy[keep, c("x", "y"), drop = FALSE]
  mat <- as.matrix(mat[keep, , drop = FALSE])
  cts <- cts_all[cts_all %in% colnames(mat)]
  mat <- mat[, cts, drop = FALSE]
  cts <- cts[colSums(mat) > 0]
  mat <- mat[, cts, drop = FALSE]
  mat[mat < PROP_CUT] <- 0
  ## 合并到 6 个谱系
  grp <- matrix(0, nrow(mat), length(GRP_LEVELS),
                dimnames = list(NULL, GRP_LEVELS))
  for (k in colnames(mat)) grp[, GRP[k]] <- grp[, GRP[k]] + mat[, k]
  grp <- grp[, colSums(grp) > 0, drop = FALSE]
  dd <- as.matrix(stats::dist(as.matrix(xy[, c("x", "y")])))
  diag(dd) <- NA
  nn <- apply(dd, 1, function(v) min(v, na.rm = TRUE))
  keep2 <- nn < 2.5 * stats::median(nn, na.rm = TRUE)
  list(mat = as.data.frame(grp[keep2, , drop = FALSE]),
       xy = xy[keep2, , drop = FALSE], cts = colnames(grp), n = sum(keep2), img = img)
}

auto_pie_scale <- function(xy, frac = 0.40) {
  d <- as.matrix(stats::dist(as.matrix(xy[, c("x", "y")])))
  diag(d) <- NA
  nn <- apply(d, 1, function(v) min(v, na.rm = TRUE))
  (frac * stats::median(nn, na.rm = TRUE)) * 50 / diff(range(xy$x))
}

crop_img <- function(img, xy, frac = 0.07) {
  h <- dim(img)[1]; w <- dim(img)[2]
  dx <- diff(range(xy$x)); dy <- diff(range(xy$y))
  x0 <- max(1, floor(min(xy$x) - frac * dx))
  x1 <- min(w, ceiling(max(xy$x) + frac * dx))
  y0 <- max(1, floor(min(xy$y) - frac * dy))
  y1 <- min(h, ceiling(max(xy$y) + frac * dy))
  list(img = img[y0:y1, x0:x1, , drop = FALSE], x0 = x0, x1 = x1, y0 = y0, y1 = y1)
}

plot_pie_hae <- function(obj, alpha = 0.70) {
  dat <- cbind(obj$xy, obj$mat)
  colnames(dat)[1:2] <- c("x", "y")
  dat$y <- -dat$y
  ci <- crop_img(obj$img, obj$xy)
  lum <- apply(ci$img, c(1, 2), function(v) sum(v * c(0.299, 0.587, 0.114)))
  gray <- array(rep(lum, 3), dim = dim(ci$img))
  ## 保留 65% 原始色彩 + 35% 灰阶，再与白底按 alpha 混合（alpha 越小越淡）
  ci$img <- (0.35 * ci$img + 0.65 * gray) * alpha + (1 - alpha)
  p <- ggplot(dat, aes(x = x, y = y)) +
    annotation_raster(ci$img, xmin = ci$x0, xmax = ci$x1,
                      ymin = -ci$y1, ymax = -ci$y0, interpolate = TRUE) +
    geom_scatterpie(aes(x = x, y = y), cols = obj$cts, data = dat,
                    colour = "white", linewidth = 0.045,
                    pie_scale = auto_pie_scale(obj$xy, frac = 0.40)) +
    coord_fixed(xlim = c(ci$x0, ci$x1), ylim = c(-ci$y1, -ci$y0),
                expand = FALSE, clip = "off") +
    scale_fill_manual(values = pal_grp, breaks = obj$cts, drop = FALSE) +
    theme_void(base_family = FONT) +
    theme(legend.position = "none",
          plot.margin = margin(0.3, 0.3, 0.3, 0.3, "mm"))
  p
}

objC <- read_sample("Control")
objT <- read_sample("Treat")
cat("spots:", objC$n, objT$n, "\n")

pC <- plot_pie_hae(objC)
pD <- plot_pie_hae(objT)

asp <- function(o) {
  ci <- crop_img(o$img, o$xy)
  (ci$x1 - ci$x0 + 1) / (ci$y1 - ci$y0 + 1)
}
wC <- round(58 * asp(objC), 1); wD <- round(58 * asp(objT), 1)
cat(sprintf("panel widths: %.1f %.1f mm\n", wC, wD))
save_panel(pC, "Fig1C_spatial_hae6", w = wC, h = 58)
save_panel(pD, "Fig1D_spatial_hae6", w = wD, h = 58)

## 6 项横排图例
leg <- data.frame(x = seq_along(GRP_LEVELS), y = 1,
                  g = factor(GRP_LEVELS, levels = GRP_LEVELS))
p_leg <- ggplot(leg, aes(x, y, fill = g)) +
  geom_tile(width = 0.9, height = 1) +
  geom_text(aes(label = g), x = leg$x + 0.62, hjust = 0, size = 2.05, family = FONT) +
  scale_fill_manual(values = pal_grp, guide = "none") +
  coord_cartesian(xlim = c(0.5, 12.5), ylim = c(0.4, 1.6), expand = FALSE) +
  theme_void(base_family = FONT)
save_panel(p_leg, "Fig1_legend6", w = 120, h = 6)

## 汇总比例（6 谱系）
mp <- rbind(
  data.frame(sample = "Normal (GSM6360689)", lineage = objC$cts,
             mean_prop = as.numeric(colMeans(objC$mat))),
  data.frame(sample = "HPV+ ADC (GSM6360692)", lineage = objT$cts,
             mean_prop = as.numeric(colMeans(objT$mat))))
write.csv(mp, "01_data/spatial_mean_prop6.csv", row.names = FALSE)
print(mp %>% group_by(sample) %>% mutate(pct = round(100 * mean_prop, 1)) %>% arrange(sample, desc(pct)), n = 20)
cat("done\n")
