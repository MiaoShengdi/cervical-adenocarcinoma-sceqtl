## --------------------------------------------------------------

source("E:/宫颈腺癌sceqtl/图片_MDPI重绘/00_style/00_style.R")

d <- read.csv("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/coloc_rerun/coloc_rsid.csv")
short <- c(bin = "Naive B", bmem = "Memory B", cd4et = "CD4 EM", cd4nc = "CD4 N/CM",
           cd8et = "CD8 EM", cd8nc = "CD8 N/CM", cd8s100b = "CD8 S100B",
           monoc = "Mono classic", mononc = "Mono non-classic", nk = "NK")
d$lab   <- paste0(short[d$cell], " \u00b7 ", d$gene)
d$focal <- d$gene %in% c("PRMT2", "CMTM8", "SERPINB6")
d <- d[order(-d$PP.H4), ]
d$panel <- ifelse(seq_len(nrow(d)) <= 14, "a", "b")
d$lab <- factor(d$lab, levels = rev(d$lab))
d$fill <- ifelse(d$focal, CLAY, "#9EA8AE")

p <- ggplot(d, aes(x = PP.H4, y = lab)) +
  geom_col(width = 0.60, fill = d$fill) +
  geom_text(aes(label = sprintf("%.3f", PP.H4)), hjust = -0.10, size = 1.55,
            family = FONT, colour = INK_SOFT) +
  geom_vline(xintercept = 0.8, linetype = "22", linewidth = 0.30, colour = CLAY_DK) +
  scale_y_discrete(expand = expansion(add = 0.55)) +
  facet_wrap(~panel, ncol = 2, scales = "free_y") +
  scale_x_continuous(limits = c(0, 1.0), breaks = c(0, 0.4, 0.8),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "PP.H4 (probability of a shared causal variant)", y = NULL,
       caption = "Dashed line: 0.8 colocalization threshold. PP.H1 = 0.79-0.92 in 27 of 28 pairs (no signal in the last).") +
  theme_mdpi(base_size = 6.2) +
  theme(
    axis.text.y     = element_text(size = 4.9, colour = INK),
    axis.text.x     = element_text(size = 4.9, colour = INK_SOFT),
    axis.title.x    = element_text(size = 5.6),
    panel.spacing.x = unit(3.0, "mm"),
    strip.text      = element_blank(),
    plot.caption    = element_text(size = 4.4, colour = INK_SOFT, hjust = 0),
    plot.caption.position = "plot",
    plot.margin     = margin(3.0, 5, 2.0, 1.5, "mm")
  )

save_panel(p, "Fig3D_pph4", 82, 94)
cat("Fig3D done, pairs:", nrow(d), " max H4:", round(max(d$PP.H4), 3), "\n")
print(d[, c("cell", "gene", "PP.H4", "PP.H1")])
