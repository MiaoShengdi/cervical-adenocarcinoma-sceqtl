## --------------------------------------------------------------

########################################################################
# Virtual perturbation (scTenifoldKnk) — publication-quality panel figure
# Reproduces the canonical scTenifoldKnk / scTenifoldNet paper style:
#   non-significant points : gray50
#   significant (FDR<0.05)  : dark red #9F0000
#   gene labels             : blue #2A67A3, light-gray repel segments
#   theme_bw(), FDR threshold line
# Inputs : per-condition .RData (full df) + sigDiff.txt (fallback for U1 control)
# Outputs: perturbation_panels.pdf / perturbation_panels.png (300 dpi)
########################################################################
library(ggplot2)
library(ggrepel)
library(dplyr)

base <- "E:/宫颈腺癌sceqtl/虚拟扰动"

# ---- condition registry: panel label, RData dir, sigDiff fallback, KO/OE, cell, state ----
regs <- data.frame(
  panel = c("U1", "U1", "U2", "U2", "U3", "U3", "U4", "U4", "U5", "U5"),
  state = c("Control", "ADC", "Control", "ADC", "Control", "ADC", "Control", "ADC", "Control", "ADC"),
  label = c(
    "U1  PRMT2 KO · CD4_M · Control",
    "U1  PRMT2 KO · CD4_M · ADC",
    "U2  PRMT2 KO · CD8_ET · Control",
    "U2  PRMT2 KO · CD8_ET · ADC",
    "U3  CMTM8 OE×3 · CD4_M · Control",
    "U3  CMTM8 OE×3 · CD4_M · ADC",
    "U4  SERPINB6 KO · CD8_cytotoxic · Control",
    "U4  SERPINB6 KO · CD8_cytotoxic · ADC",
    "U5  PRMT2 KO · CD8_cytotoxic · Control",
    "U5  PRMT2 KO · CD8_cytotoxic · ADC"
  ),
  rdata = c(
    "U1 CD4_M KO CONTROL/Seurat.Rdata",
    "U1 PRMT2 CD4_M KO TREAT/.RData",
    "U2 KO control/.RData",
    "U2 KO TREAT/新建文件夹/.RData",
    "U3 CD4_M OVER3 CONTROL/.RData",
    "U3 CMTM8 CD4_M OVER3 TREAT/.RData",
    "U4 SERPINB6 CD8_cy KO control/.RData",
    "U4 CD8CY KO treat/.RData",
    "U5敲正/.RData",
    "U5敲疾/.RData"
  ),
  sig = c(
    "U1 CD4_M KO CONTROL/sigDiff.txt",
    "U1 PRMT2 CD4_M KO TREAT/sigDiff.txt",
    "U2 KO control/sigDiff.txt",
    "U2 KO TREAT/新建文件夹/sigDiff.txt",
    "U3 CD4_M OVER3 CONTROL/sigDiff.txt",
    "U3 CMTM8 CD4_M OVER3 TREAT/sigDiff.txt",
    "U4 SERPINB6 CD8_cy KO control/sigDiff.txt",
    "U4 CD8CY KO treat/sigDiff.txt",
    "U5敲正/sigDiff.txt",
    "U5敲疾/sigDiff.txt"
  ),
  stringsAsFactors = FALSE
)

load_full_df <- function(rdata_rel, sig_rel) {
  e <- new.env()
  f <- file.path(base, rdata_rel)
  df <- NULL
  if (file.exists(f)) { load(f, envir = e); if ("df" %in% ls(e)) df <- e$df }
  # fallback: only significant genes recorded in sigDiff.txt
  if (is.null(df)) {
    df <- read.delim(file.path(base, sig_rel), stringsAsFactors = FALSE, check.names = FALSE)
  }
  for (cc in c("distance", "Z", "FC", "p.value", "p.adj")) df[[cc]] <- as.numeric(df[[cc]])
  df$significant <- df$p.adj < 0.05 | df$p.adj == 0
  df
}

# ---- assemble long table ----
long <- list()
for (i in seq_len(nrow(regs))) {
  d <- load_full_df(regs$rdata[i], regs$sig[i])
  d$panel <- regs$panel[i]
  d$state <- regs$state[i]
  d$label <- regs$label[i]
  long[[i]] <- d
}
long <- bind_rows(long)

# -log10(p.adj). Non-significant genes carry p.adj = 1 (logP ~ 0, bottom row).
# Extremely small / zero adjusted P values are capped at a shared ceiling so a
# single extreme FDR does not stretch the y-axis; capped points sit on the top line.
Y_CAP <- 10
long$log_p <- -log10(long$p.adj)
long$log_p[!is.finite(long$log_p)] <- Y_CAP
long$log_p <- pmin(long$log_p, Y_CAP)

# export consolidated table
write.table(long, file.path(base, "perturbation_full_long.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- shared theme (canonical paper style) ----
thm <- theme_bw(base_size = 10) +
  theme(
    panel.grid = element_line(color = "gray92", linewidth = 0.3),
    panel.border = element_rect(color = "black", linewidth = 0.6),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.6),
    strip.text = element_text(size = 8.5, face = "bold", hjust = 0),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 8, color = "black"),
    legend.position = "none",
    plot.margin = margin(6, 6, 6, 6)
  )

sig_df <- long %>% filter(significant)

p <- ggplot(long, aes(x = Z, y = log_p)) +
  geom_point(color = "gray50", size = 0.7, alpha = 0.65) +
  geom_point(data = sig_df, color = "#9F0000", size = 1.6, alpha = 0.9) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray40", linewidth = 0.35) +
  geom_text_repel(
    data = sig_df, aes(label = gene),
    color = "#2A67A3", size = 2.7, fontface = "italic",
    max.overlaps = Inf, force = 3, box.padding = 0.45, point.padding = 0.3,
    min.segment.length = 0, segment.size = 0.2, segment.color = "gray80",
    direction = "both", seed = 123
  ) +
  facet_wrap(~ label, ncol = 5, scales = "fixed") +
  coord_cartesian(ylim = c(0, Y_CAP * 1.06)) +
  labs(x = "Z-score (manifold distance)", y = "-log10(adjusted P)") +
  thm

ggsave(file.path(base, "perturbation_panels.pdf"), p, width = 15, height = 6.4)
ggsave(file.path(base, "perturbation_panels.png"), p, width = 15, height = 6.4, dpi = 300)

# ---- console summary ----
cat("Panels:", nrow(regs), "\n")
long %>% group_by(label) %>%
  summarise(n = n(), sig = sum(significant), .groups = "drop") %>%
  print(n = Inf)
cat("Saved perturbation_panels.pdf / .png\n")
