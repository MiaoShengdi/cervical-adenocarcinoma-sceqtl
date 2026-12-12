## --------------------------------------------------------------

########################################################################
# 00_style.R —— IJMS Article 统一画风（v2：单色谱系 + 色盲友好）
#
# 设计原则
#   1. 全稿共用一套“墨/青/陶/砂”色系：彩色只留给有信息的对象
#      （T 细胞、恶性上皮、正常上皮、B/浆、巨噬、内皮），
#      间质与粒细胞退到暖灰阶，视觉层级清楚，不像调色板。
#   2. 所有两分类对比固定在“青 vs 陶”：绿-红轴缺失的红绿色盲
#      （deutan/protan，约占男性 8%）仍能区分，且明度不同，
#      黑白打印也分得开。
#   3. 顺序色阶只走明度（单一色相 + 单调 L），发散色阶用
#      “青—暖白—陶”，不依赖红绿对立。
#   4. 文字 Arial，面板字 5–7 pt，拼版后正文字号一致；线宽 0.3。
#
# 色盲核验（CIEDE2000，severity 1.0，全配对方差最小距离）
#   两分类：deutan 33.8 / protan 34.2 / tritan 46.9
#   七类 T 亚群：deutan 10.3 / protan 10.7 / tritan 8.8
#   十类全图谱：deutan 6.0 / protan 8.6 / tritan 9.9
#   （十类图另有直接标注与图例位置提示作为冗余编码）
########################################################################

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

FONT <- "Arial"

## ---------------- 尺寸（mm）：MDPI 单栏 85，通栏 170 ----------------
W1 <- 85
W2 <- 170

## ---------------- 基础色 ----------------
INK      <- "#2B2B2B"   # 文字/轴线
INK_SOFT <- "#5A5A5A"
GRID     <- "#EFEEE9"   # 暖灰网格
TEAL     <- "#2C4E63"   # 深青（主色）
TEAL_MID <- "#3A6485"
TEAL_LT  <- "#7FA3B0"
CLAY     <- "#A75B3B"   # 陶土（强调）
CLAY_DK  <- "#8A3A26"
SAND     <- "#CFC6B4"
PAPER    <- "#F7F4EF"

## ---------------- 离散配色 ----------------
# 10 类细胞（全图谱）：彩色留给主角，间质/粒细胞用暖灰阶
pal_cell <- c(
  "T cells"          = "#2C4E63",
  "ADC-mal"          = "#A75B3B",
  "Normal epi"       = "#5F8E78",
  "B or plasma cells"= "#8A7A9B",
  "macrophages"      = "#C0808F",
  "endothelial cells"= "#9CC3D5",
  "neutrophils"      = "#D8BE86",
  "fibroblasts"      = "#89895C",
  "SMC"              = "#6E6A72",
  "mast cells"       = "#54403C"
)

# 7 个 T 亚群：同一色系内按“功能状态”排明度
pal_tsub <- c(
  "CD4_M"         = "#A9714F",
  "Treg"          = "#C7A76A",
  "CD8_EM"        = "#6E9A78",
  "CD8_ET"        = "#3F8079",
  "CD8_cytotoxic" = "#3A6485",
  "CD8_M"         = "#9298B4",
  "CD8_exhausted" = "#7E4351"
)

# 分组：青 vs 陶（色盲安全的经典对立）
pal_group <- c("Control" = "#7FA3B0", "ADC" = "#A75B3B")

# 风险方向
pal_or <- c("risk" = "#A75B3B", "protective" = "#3A6485")
pal_dir <- c("Risk" = "#A75B3B", "Protective" = "#3A6485")

# PP.H4 分层（图 3D）
pal_tier <- c("> 0.60" = "#8A3A26", "0.50-0.60" = "#C79A78", "< 0.50" = "#B4AFA4")

# 轨迹分支状态（5 个）
pal_state <- c("1" = "#3A6485", "2" = "#A75B3B", "3" = "#5F8E78",
               "4" = "#C7A76A", "5" = "#8A7A9B")

## ---------------- 连续色阶 ----------------
# PP.H4 / 占比：砂 → 陶（单一色相族，明度单调下降）
col_pph4 <- c("#F5F0E8", "#E6CDB4", "#D3A382", "#B96A4B", "#8A3A26")

# 表达量（点图、热图、scaled expression）：单色青，浅 → 深
col_seq_teal <- c("#EAF0F2", "#C3D6DD", "#8FB2BE", "#5C8797", "#2C4E63")

# 发散：青 ↔ 暖白 ↔ 陶（Z-score、Δlog 表达）
col_div <- c(low = "#3A6485", mid = "#F7F4EF", high = "#A75B3B")
col_div5 <- c("#3A6485", "#8FB2BE", "#F7F4EF", "#C79A78", "#8A3A26")

# 拟时序：砂 → 陶（明度单调，色盲下退化为橄榄→深褐仍可读）
col_pt <- c("#F2EDE4", "#DCC7A8", "#C08A6A", "#8A4A2E")

# 位点图 r²：单色青阶
col_r2 <- c("#DCE4E7", "#A9C2CB", "#6E97A7", "#3A6485", "#1B3242")

## ---------------- 主题 ----------------
theme_mdpi <- function(base_size = 7, legend = "right") {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      text              = element_text(family = FONT, colour = INK),
      axis.text         = element_text(size = base_size - 0.3, colour = INK_SOFT),
      axis.title        = element_text(size = base_size, colour = INK),
      axis.line         = element_line(linewidth = 0.3, colour = INK_SOFT),
      axis.ticks        = element_line(linewidth = 0.3, colour = INK_SOFT),
      axis.ticks.length = unit(1.0, "mm"),
      strip.background  = element_blank(),
      strip.text        = element_text(size = base_size, face = "bold", family = FONT,
                                       colour = INK),
      legend.title      = element_text(size = base_size - 0.3, family = FONT, colour = INK),
      legend.text       = element_text(size = base_size - 0.6, family = FONT, colour = INK_SOFT),
      legend.key.size   = unit(2.2, "mm"),
      legend.background = element_blank(),
      legend.position   = legend,
      plot.title        = element_text(size = base_size, face = "bold", family = FONT,
                                       colour = INK),
      plot.tag          = element_text(size = 9, face = "bold", family = FONT, colour = INK),
      plot.margin       = margin(1.5, 1.5, 1.5, 1.5, "mm")
    )
}

# 带浅网格（统计型面板用）
theme_mdpi_grid <- function(base_size = 7) {
  theme_mdpi(base_size) +
    theme(
      panel.grid.major = element_line(linewidth = 0.18, colour = GRID),
      panel.grid.minor = element_blank()
    )
}

## ---------------- 输出 ----------------
save_panel <- function(plot, name, w, h, dir = "02_panels", dpi = 600) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = w, height = h,
         units = "mm", dpi = dpi, bg = "white")
  try(saveRDS(plot, file.path(dir, paste0(name, ".rds"))), silent = TRUE)
  invisible(TRUE)
}

save_figure <- function(plot, name, w, h, dir = "03_figures") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(dir, paste0(name, ".tif")), plot, width = w, height = h,
         units = "mm", dpi = 300, device = "tiff", bg = "white", compression = "lzw")
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = w, height = h,
         units = "mm", dpi = 300, bg = "white")
  invisible(TRUE)
}

## ---------------- 标签规范化 ----------------
fix_label <- function(x) {
  x <- gsub("\u2011", "-", x)
  x <- gsub("\u2013", "-", x)
  x
}

tsub_disp <- c(
  "CD4_M"         = "CD4 memory",
  "Treg"          = "Treg",
  "CD8_EM"        = "CD8 EM",
  "CD8_ET"        = "CD8 ET",
  "CD8_cytotoxic" = "CD8 cytotoxic",
  "CD8_M"         = "CD8 memory",
  "CD8_exhausted" = "CD8 exhausted"
)

cell_disp <- c(
  "bin"      = "Naive/Immature B",
  "bmem"     = "Memory B",
  "cd4et"    = "CD4 Effector memory",
  "cd4nc"    = "CD4 Naive/Central memory",
  "cd8et"    = "CD8 Effector memory",
  "cd8nc"    = "CD8 Naive/Central memory",
  "cd8s100b" = "CD8 S100B",
  "monoc"    = "Classic Monocyte",
  "mononc"   = "Non-classic Monocyte",
  "nk"       = "Natural Killer"
)

## ---------------- 色觉模拟（仅供校核/出检查图，不参与成图） ----------------
cvd_sim <- function(col, type = c("deutan", "protan", "tritan"), severity = 1) {
  type <- match.arg(type)
  if (!requireNamespace("colorspace", quietly = TRUE)) return(col)
  as.character(switch(type,
    deutan = colorspace::deutan(col, severity = severity),
    protan = colorspace::protan(col, severity = severity),
    tritan = colorspace::tritan(col, severity = severity)))
}
