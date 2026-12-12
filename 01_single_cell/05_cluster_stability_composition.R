## --------------------------------------------------------------

## 04.resolution_figs.R  —— 聚类分辨率对比 + 样本分布核查图
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr); library(scales)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Tsub.Rdata")

W <- 180 / 25.4; H <- 140 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

## ---- 1. 四种 resolution 并排 UMAP ----
res_cols <- c("RNA_snn_res.0.2", "RNA_snn_res.0.4",
               "RNA_snn_res.0.6", "RNA_snn_res.0.8")
res_lab  <- c("res 0.2 (9 clusters)", "res 0.4 (11 clusters, used)",
              "res 0.6 (14 clusters)", "res 0.8 (17 clusters)")

plist <- lapply(seq_along(res_cols), function(i) {
  DimPlot(t_sub, reduction = "umap", group.by = res_cols[i],
          label = FALSE, pt.size = 0.4) +
    ggtitle(res_lab[i]) + theme_nature +
    theme(legend.text = element_text(size = 6),
          legend.key.size = unit(0.4, "cm"))
})
p_res <- patchwork::wrap_plots(plist, ncol = 2)
ggsave("figs/04.聚类分辨率比较.pdf", p_res, width = W * 1.3, height = H * 1.3)
ggsave("figs/04.聚类分辨率比较.png", p_res, width = W * 1.3, height = H * 1.3,
       dpi = 300, bg = "white")

## ---- 2. 最终亚群 UMAP，按 Sample 分面 ----
p_split <- DimPlot(t_sub, reduction = "umap", group.by = "Tsub",
                   split.by = "Sample", pt.size = 0.5, label = FALSE) +
  theme_nature
ggsave("figs/04.亚群分布_按样本.pdf", p_split, width = W * 1.4, height = H)
ggsave("figs/04.亚群分布_按样本.png", p_split, width = W * 1.4, height = H,
       dpi = 300, bg = "white")

## ---- 3. ADC vs Control 亚群计数堆叠条形图（百分比）----
tsub_levels <- c("CD4_M", "Treg", "CD8_EM", "CD8_ET",
                 "CD8_cytotoxic", "CD8_M", "CD8_exhausted")
pal <- setNames(hue_pal()(length(tsub_levels)), tsub_levels)

cnt <- as.data.frame.matrix(table(t_sub$Tsub, t_sub$Sample))
cnt$Tsub <- factor(rownames(cnt), levels = tsub_levels)
cnt_l <- tidyr::pivot_longer(cnt, cols = c("ADC", "Control"),
                             names_to = "Sample", values_to = "n")
cnt_l$Tsub <- factor(cnt_l$Tsub, levels = tsub_levels)
cnt_l$pct <- ave(cnt_l$n, cnt_l$Sample, FUN = function(x) round(100 * x / sum(x), 1))

p_bar <- ggplot(cnt_l, aes(x = Sample, y = pct, fill = Tsub)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(aes(label = paste0(pct, "%")), position = position_stack(vjust = 0.5),
            size = 2.6, colour = "white") +
  scale_fill_manual(values = pal, breaks = tsub_levels) +
  theme_nature + labs(x = NULL, y = "Percent (%)", fill = "Tsub")
ggsave("figs/04.亚群细胞数_按分组.pdf", p_bar, width = W, height = H)
ggsave("figs/04.亚群细胞数_按分组.png", p_bar, width = W, height = H,
       dpi = 300, bg = "white")

## ---- 4. 样本级亚群组成 ----
cnt_s <- as.data.frame.matrix(table(t_sub$orig.ident, t_sub$Tsub))
cnt_s$sample <- rownames(cnt_s)
cnt_sl <- tidyr::pivot_longer(cnt_s, -sample, names_to = "Tsub", values_to = "n")
cnt_sl$Tsub <- factor(cnt_sl$Tsub, levels = tsub_levels)
cnt_sl$pct <- ave(cnt_sl$n, cnt_sl$sample, FUN = function(x) round(100 * x / sum(x), 1))
cnt_sl$group <- ifelse(grepl("Control", cnt_sl$sample), "Control", "ADC")

p_bar_s <- ggplot(cnt_sl, aes(x = sample, y = pct, fill = Tsub)) +
  geom_col(position = "stack", width = 0.7) +
  facet_wrap(~ group, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = pal, breaks = tsub_levels) +
  theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "Percent (%)", fill = "Tsub")
ggsave("figs/04.亚群细胞数_按样本.pdf", p_bar_s, width = W * 1.3, height = H)
ggsave("figs/04.亚群细胞数_按样本.png", p_bar_s, width = W * 1.3, height = H,
       dpi = 300, bg = "white")

cat("=== DONE ===\n")
