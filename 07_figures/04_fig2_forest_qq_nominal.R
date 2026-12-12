## --------------------------------------------------------------

########################################################################
# 02A_forest21.R / 02B_qq.R / 02C_nominal_by_cell.R
# 依据重跑后的 MR 结果重绘图 2 三块面板
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({library(patchwork); library(scales); library(tidyr)})

short <- c(
  bin = "Naive/immature B", bmem = "Memory B",
  cd4et = "CD4 effector memory", cd4nc = "CD4 naive/central memory",
  cd8et = "CD8 effector memory", cd8nc = "CD8 naive/central memory",
  cd8s100b = "CD8 S100B", monoc = "Classic monocyte",
  mononc = "Non-classic monocyte", nk = "Natural killer cell"
)
grp_order <- c("cd4et","cd4nc","cd8et","cd8nc","cd8s100b","bin","bmem","nk","monoc","mononc")

## ---------------- A 森林 ----------------
d <- read.csv("01_data/fig2_forest21.csv", stringsAsFactors = FALSE)
d$cid <- factor(d$cell, levels = grp_order)
d <- d[order(d$cid, d$P), ]
d$cid <- as.character(d$cid)
d$gene_face <- ifelse(d$gene %in% c("A2M-AS1"), "plain", "italic")

GAP <- 1.20
d$y <- NA_real_
hdr <- data.frame(cid = unique(d$cid), y = NA_real_, stringsAsFactors = FALSE)
cur <- 0
for (i in seq_len(nrow(hdr))) {
  g <- hdr$cid[i]
  hdr$y[i] <- cur
  idx <- which(d$cid == g)
  d$y[idx] <- cur - seq_along(idx)
  cur <- cur - length(idx) - GAP
}
ymin <- min(d$y) - 0.55; ymax <- 1.52
hdr$lab <- short[hdr$cid]
sep <- hdr$y + 0.30
d$dir <- factor(ifelse(d$P >= 0.05, "ns", ifelse(d$OR > 1, "risk", "protective")), levels = c("risk","protective","ns"))
col_risk <- "#A75B3B"; col_prot <- "#3A6485"
xr <- c(0.055, 60)

left <- ggplot(d) +
  geom_hline(yintercept = sep[-1], colour = "grey90", linewidth = 0.22) +
  geom_text(data = hdr, aes(x = 0, y = y, label = lab), hjust = 0, vjust = 0.35,
            size = 2.35, fontface = "bold", family = FONT, colour = "black") +
  geom_text(aes(x = 0.055, y = y, label = gene, fontface = gene_face),
            hjust = 0, size = 2.3, family = FONT, colour = "grey18") +
  geom_text(aes(x = 1.02, y = y, label = nsnp), hjust = 1, size = 2.25,
            family = FONT, colour = "grey30") +
  geom_text(aes(x = 1.30, y = y, label = sprintf("%.3f", P)), hjust = 1,
            size = 2.25, family = FONT, colour = "grey30") +
  annotate("text", x = 0, y = 1.06, label = "Cell type", size = 2.45,
           fontface = "bold", hjust = 0, vjust = 0.35, family = FONT) +
  annotate("text", x = 1.02, y = 1.06, label = "nSNP", size = 2.45,
           fontface = "bold", hjust = 1, vjust = 0.35, family = FONT) +
  annotate("text", x = 1.30, y = 1.06, label = "P", size = 2.45,
           fontface = "bold", hjust = 1, vjust = 0.35, family = FONT) +
  scale_x_continuous(limits = c(-0.01, 1.34), expand = c(0, 0)) +
  scale_y_continuous(limits = c(ymin, ymax), expand = c(0, 0)) +
  theme_void(base_family = FONT) +
  theme(plot.margin = margin(0.5, 0, 0.5, 0, "mm"))

fp <- ggplot(d) +
  geom_hline(yintercept = sep[-1], colour = "grey90", linewidth = 0.22) +
  geom_vline(xintercept = 1, linetype = "22", linewidth = 0.3, colour = "grey40") +
  geom_errorbar(aes(y = y, xmin = lci, xmax = uci, colour = dir),
                width = 0, linewidth = 0.42, alpha = 0.85, orientation = "y") +
  geom_point(aes(y = y, x = OR, colour = dir), shape = 15, size = 1.1) +
  scale_colour_manual(values = c(risk = col_risk, protective = col_prot, ns = "grey62"), guide = "none") +
  scale_x_log10(limits = xr, breaks = c(0.1, 0.5, 1, 5, 20),
                labels = c("0.1", "0.5", "1", "5", "20")) +
  scale_y_continuous(limits = c(ymin, ymax), expand = c(0, 0)) +
  labs(x = "OR (95% CI, log scale)") +
  theme_mdpi(6.6) +
  theme(axis.line.x = element_line(linewidth = 0.3),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_blank(), axis.title.y = element_blank(),
        axis.title.x = element_text(size = 6.4),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.margin = margin(0.5, 0.5, 0.5, 0, "mm"))

right <- ggplot(d) +
  geom_hline(yintercept = sep[-1], colour = "grey90", linewidth = 0.22) +
  geom_text(aes(x = 0, y = y, label = sprintf("%.2f (%.2f\u2013%.2f)", OR, lci, uci)),
            hjust = 0, size = 2.25, family = FONT, colour = "grey30") +
  annotate("text", x = 0, y = 1.06, label = "OR (95% CI)", hjust = 0, vjust = 0.35,
           size = 2.45, fontface = "bold", family = FONT) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(ymin, ymax), expand = c(0, 0)) +
  theme_void(base_family = FONT) +
  theme(plot.margin = margin(0.5, 0.5, 0.5, 0, "mm"))

p <- left + fp + right + plot_layout(widths = c(72, 54, 38))
save_panel(p, "Fig2A_forest21", w = 166, h = 104)

## ---------------- B QQ ----------------
qq <- read.csv("01_data/fig2_qq.csv")
mx <- max(c(qq$expected, qq$observed))
pB <- ggplot(qq, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.3, linetype = "22") +
  geom_point(size = 0.45, colour = TEAL, alpha = 0.85) +
  annotate("text", x = 0.6, y = mx * 0.96,
           label = sprintf("\u03bbGC = %.2f", 1.084),
           hjust = 0, vjust = 1, size = 2.3, family = FONT, colour = "grey25") +
  annotate("text", x = 0.6, y = mx * 0.86,
           label = "714 nominal (5.8%)", hjust = 0, vjust = 1,
           size = 2.3, family = FONT, colour = "grey25") +
  labs(x = expression("Expected " * -log[10] * "(P)"),
       y = expression("Observed " * -log[10] * "(P)")) +
  theme_mdpi(6.4) +
  theme(panel.grid.major = element_line(colour = GRID, linewidth = 0.2))
save_panel(pB, "Fig2B_qq", w = 62, h = 52)

## ---------------- C 名义命中按细胞类型 ----------------
cc <- read.csv("01_data/fig2_nominal_by_cell.csv", stringsAsFactors = FALSE)
cc$cell <- factor(cc$cell, levels = cc$cell[order(cc$pct)])
cc$sig <- cc$binom_p * 14 < 0.05
pC <- ggplot(cc, aes(x = cell, y = pct)) +
  geom_col(aes(fill = sig), width = 0.62, colour = NA, show.legend = FALSE) +
  scale_fill_manual(values = c("TRUE" = CLAY, "FALSE" = TEAL_LT)) +
  geom_hline(yintercept = 5, linetype = "22", linewidth = 0.3, colour = "grey55") +
  geom_text(aes(label = sprintf("%d/%d%s", n_nominal, n, ifelse(sig, " *", "")),
                hjust = -0.12),
            size = 1.95, family = FONT, colour = "grey30") +
  geom_text(data = subset(cc, sig),
            aes(label = "Bonferroni p = 0.043", x = as.integer(cell), y = 0.45),
            hjust = 0, size = 1.7, family = FONT, colour = "white") +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(0, 10.5), breaks = c(0, 2.5, 5, 7.5, 10),
                     expand = c(0, 0)) +
  labs(x = NULL, y = "Nominal associations (%)") +
  theme_mdpi(6.2) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRID, linewidth = 0.2),
        plot.margin = margin(0.5, 8, 0.5, 0.5, "mm"))
save_panel(pC, "Fig2C_nominal_by_cell", w = 100, h = 52)
cat("done\n")
