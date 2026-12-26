## Rebuild Figure 3 (tissue-level checks) on the doublet-excluded dataset
## Panels: A donor-level T-cell subset composition (doublet-excluded)
##         B donor-level pseudobulk delta heatmap (doublet-excluded)
rm(list = ls())
setwd("E:/宫颈腺癌sceqtl/图片_MDPI重绘")
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(grid); library(png); library(ggplot2); library(dplyr) })

OUTDIR <- "C:/Users/miaos/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/rev/fig3_panels"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

tb <- read.csv("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/doublet_composition_by_donor.csv",
               stringsAsFactors = FALSE)
tb$Tsub <- factor(tb$Tsub, levels = rev(names(pal_tsub)))
tb$group <- factor(tb$group, levels = c("Normal", "ADC"), labels = c("Control", "ADC"))

pA <- ggplot(tb, aes(x = Tsub, y = pct, colour = group)) +
  geom_boxplot(aes(group = Tsub), width = 0.52, outlier.shape = NA,
               fill = NA, colour = "grey55", linewidth = 0.25, size = 0.2) +
  geom_point(aes(fill = group), shape = 21, size = 1.25, stroke = 0.22,
             position = position_jitter(width = 0.14, height = 0, seed = 1)) +
  scale_fill_manual(values = c(Control = pal_group[["Control"]],
                               ADC = pal_group[["ADC"]]), name = NULL) +
  scale_colour_manual(values = c(Control = pal_group[["Control"]],
                                 ADC = pal_group[["ADC"]]), guide = "none") +
  scale_y_continuous(breaks = c(0, 25, 50, 75),
                     expand = expansion(mult = c(0.02, 0.04))) +
  scale_x_discrete(labels = tsub_disp[levels(tb$Tsub)]) +
  labs(x = NULL, y = "Cells within T compartment (%)") +
  theme_mdpi(6.2, legend = "top") +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 5.4),
        legend.key.size = unit(2.2, "mm"),
        legend.text = element_text(size = 5.0),
        legend.title = element_blank(),
        legend.position = c(0.02, 0.99),
        legend.justification = c(0, 1),
        legend.direction = "horizontal")
save_panel(pA, "Fig3A_composition_doublet_excluded", w = 60, h = 62, dir = OUTDIR, dpi = 600)

hm <- read.csv("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/doublet_sensitivity_expression.csv",
               stringsAsFactors = FALSE)
genes_all <- c("PRMT2", "SERPINB6", "CMTM8", "CFL2", "COL18A1",
               "SLC44A4", "ATP6V1G2", "HLA-G")
subsets <- names(pal_tsub)
hm <- hm[hm$gene %in% genes_all & hm$Tsub %in% subsets, ]
hm$subset <- factor(hm$Tsub, levels = subsets)
hm$gene <- factor(hm$gene, levels = rev(genes_all))
hm$star <- cut(hm$FDR, c(-Inf, 0.001, 0.01, 0.05, Inf), labels = c("***", "**", "*", ""))
hm$star[is.na(hm$p)] <- ""

lim <- max(abs(hm$delta), na.rm = TRUE)

pB <- ggplot(hm, aes(subset, gene)) +
  geom_tile(aes(fill = delta), colour = "grey88", linewidth = 0.3) +
  geom_text(aes(label = star), size = 1.8, family = FONT, vjust = 0.78) +
  scale_fill_gradient2(low = col_div[["low"]], mid = col_div[["mid"]],
                       high = col_div[["high"]], midpoint = 0,
                       limits = c(-lim, lim),
                       name = "\u0394 mean log\nexpression") +
  scale_x_discrete(labels = tsub_disp[subsets]) +
  labs(x = NULL, y = NULL) +
  theme_mdpi(7) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.7),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = unit(2.4, "mm"))
save_panel(pB, "Fig3B_heatmap_doublet_excluded", w = 50, h = 62, dir = OUTDIR, dpi = 600)

## ---- assemble to 170 x 69 mm, 600 dpi ----
open_dev <- function(kind, w, h, dpi = 600) {
  if (kind == "png") png("tmp_fig3.png", width = w / 25.4, height = h / 25.4, units = "in",
                         res = dpi, family = FONT, type = "cairo")
  grid.newpage()
}
put_png <- function(name, x, y, w, h) {
  f <- file.path(OUTDIR, paste0(name, ".png"))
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
W <- 170; H <- 66
open_dev("png", W, H)
put_png("Fig3A_composition_doublet_excluded", 6, 3, 60, 62)
put_tag("A", 4.5, 64.5)
put_png("Fig3B_heatmap_doublet_excluded", 92, 3, 56, 62)
put_tag("B", 90.5, 64.5)
dev.off()
dest <- "C:/Users/miaos/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/rev/fig3_panels/Figure3_doublet_excluded.png"
if (file.exists(dest)) file.remove(dest)
file.rename("tmp_fig3.png", dest)
cat("saved", dest, "\n")