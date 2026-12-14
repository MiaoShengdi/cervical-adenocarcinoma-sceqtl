source("E:/宫颈腺癌sceqtl/图片_MDPI重绘/00_style/00_style.R")

d <- read.csv("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/coloc_fdr/coloc_final.csv")
short <- c(bin = "Naive B", bmem = "Memory B", cd4et = "CD4 EM", cd4nc = "CD4 N/CM",
           cd8et = "CD8 ET", cd8nc = "CD8 N/CM", cd8s100b = "CD8 S100B",
           monoc = "Mono classic", mononc = "Mono non-classic", nk = "NK")
d$lab   <- paste0(short[d$cell], " \u00b7 ", d$gene)
keep <- c("GATM", "CTD-2196E14.4", "C6orf25", "TGM4", "FAM26F", "POU5F1", "NRM", "GTF2H4",
          "PRMT2", "CMTM8", "SERPINB6", "SERPINB9")
d <- d[d$gene %in% keep, ]
d$focal <- d$gene %in% c("PRMT2", "CMTM8", "SERPINB6")
d <- d[order(-d$PP.H4), ]
d$panel <- ifelse(seq_len(nrow(d)) <= ceiling(nrow(d)/2), "a", "b")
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
  labs(x = "PP.H4 (probability of a shared causal variant)", y = NULL) +
  theme_mdpi(base_size = 6.2) +
  theme(
    axis.text.y     = element_text(size = 5.0, colour = INK),
    axis.text.x     = element_text(size = 5.0, colour = INK_SOFT),
    axis.title.x    = element_text(size = 5.8),
    panel.spacing.x = unit(3.0, "mm"),
    strip.text      = element_blank(),
    plot.margin     = margin(1.0, 4, 1.0, 1.5, "mm")
  )

save_panel(p, "Fig3D_pph4_dedup", 82, 94, dir = "02_panels_v3")
cat("Fig3D v4 done, pairs:", nrow(d), " max H4:", round(max(d$PP.H4), 3), "\n")