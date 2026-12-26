## --------------------------------------------------------------

## ============================================================
## Fig5 v2 —— 虚拟扰动"技术信号"敏感性分析（探索性）
## A：10 个网络 top-10 位移基因中技术基因（HSP/DNAJ、MT-、核糖体、免疫球蛋白、immediate early）占比
## B：从原始 top-10 中剔除这些技术基因后保留在 5 个 ADC 网络中的位移基因（最多 5 个）
## ============================================================
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

d <- fread("E:/宫颈腺癌sceqtl/依据模拟审稿意见进行修改/perturb_masked_top.csv")
d[, state2 := ifelse(state == "Control", "Ctrl", state)]
levs <- c("U1 Ctrl","U1 ADC","U2 Ctrl","U2 ADC","U3 Ctrl","U3 ADC",
          "U4 Ctrl","U4 ADC","U5 Ctrl","U5 ADC")
d[, colc := factor(paste(unit, state2), levels = levs)]

classify <- function(g) {
  ifelse(grepl("^HSP|^DNAJ", g), "Chaperone",
  ifelse(grepl("^MT-", g), "Mitochondrial",
  ifelse(grepl("^RP[SL]", g), "Ribosomal",
  ifelse(grepl("^IG[HKL]", g), "Immunoglobulin",
  ifelse(grepl("^FOS|^JUN|^IER", g), "Immediate early", "Other")))))
}

## ---- A ----
tech <- d[, {
  g <- trimws(strsplit(top10_all, ";")[[1]])
  g <- sub("\\(.*$", "", g)
  .(n_tech = sum(classify(g) != "Other"), n_all = length(g))
}, by = .(colc)]

pA <- ggplot(tech, aes(x = colc, y = n_all)) +
  geom_col(aes(fill = "Technical"), width = 0.68, colour = NA) +
  geom_col(aes(y = n_all - n_tech, fill = "Non-technical"), width = 0.68, colour = NA) +
  geom_text(aes(y = n_all + 0.5, label = sprintf("%d/%d", n_tech, n_all)), size = 2.05,
            family = FONT, colour = INK_SOFT) +
  scale_fill_manual(values = c("Technical" = SAND, "Non-technical" = TEAL_LT), name = NULL) +
  scale_y_continuous(limits = c(0, 12.2), breaks = c(0, 5, 10), expand = c(0, 0)) +
  labs(x = NULL, y = "Genes in top-10") +
  theme_mdpi(5.8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.0),
        legend.position = c(0.5, 0.95), legend.direction = "horizontal",
        legend.key.size = unit(1.8, "mm"), legend.text = element_text(size = 4.8),
        panel.grid.major.x = element_blank(),
        plot.margin = margin(1, 1.5, 0.5, 1, "mm"))

## ---- B ---- 彻底剔除四类技术基因（伴侣 / 线粒体 / 核糖体 / 免疫球蛋白）后仍保留的位移基因
rows <- rbindlist(lapply(seq_len(nrow(d)), function(i) {
  if (d$state2[i] != "ADC" || is.na(d$top10_all[i])) return(NULL)
  g    <- trimws(strsplit(d$top10_all[i], ";")[[1]])
  gene <- sub("\\(.*$", "", g)
  z    <- as.numeric(sub("^.*\\(([^)]*)\\)$", "\\1", g))
  ok   <- classify(gene) == "Other"
  gene <- gene[ok]; z <- z[ok]
  if (length(gene) > 5) {
    o <- order(-abs(z)); gene <- gene[o][1:5]; z <- z[o][1:5]
  }
  data.table(colc = d$colc[i], gene = gene, z = z)
}))
rows[, cat := classify(gene)]
gord <- rows[, .(mz = max(abs(z))), by = gene][order(mz), gene]
rows[, gorder := factor(gene, levels = gord)]
rows[, colc := factor(colc, levels = levs[c(2, 4, 6, 8, 10)])]

pB <- ggplot(rows, aes(x = colc, y = gorder)) +
  geom_point(aes(size = abs(z), fill = z), shape = 21, colour = "white", stroke = 0.25) +
  scale_fill_gradientn(colours = c("#EAE3D6", "#C98B6B", "#8A3A1D"), limits = c(1.4, 4.2), name = "Z-score",
                       breaks = c(2, 3, 4),
                       guide = guide_colourbar(barwidth = unit(2.0, "mm"),
                                               barheight = unit(14, "mm"))) +
  scale_size_area(max_size = 3.2, name = "|Z|", breaks = c(2, 3, 4),
                  guide = guide_legend(override.aes = list(fill = "grey72"))) +
  scale_x_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_mdpi(5.8) +
  theme(axis.text.x = element_text(size = 5.4),
        axis.text.y = element_text(size = 5.0, face = "italic"),
        panel.grid.major = element_line(linewidth = 0.13, colour = GRID),
        legend.position = "right", legend.box = "vertical",
        legend.title = element_text(size = 5.0),
        legend.text = element_text(size = 4.8),
        plot.margin = margin(1.5, 1, 0.5, 1, "mm"))

p <- pA / pB + plot_layout(heights = c(0.55, 1))
save_panel(p, "Fig5_perturb_masked", 170, 112)
cat("rows:", nrow(rows), "\n")
