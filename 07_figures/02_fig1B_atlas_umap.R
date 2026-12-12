## --------------------------------------------------------------

########################################################################
# 01A_atlas_UMAP.R —— Figure 1A：62,579 细胞的全细胞注释 UMAP（Control | ADC）
# 输出：02_panels/Fig1A_atlas_umap.pdf/.png；01_data/celltype_counts.csv
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({library(Seurat); library(ggrepel); library(tidyr)})

e <- new.env(); load("E:/宫颈腺癌sceqtl/1.宫颈腺癌单细胞/Seurat.Rdata", envir = e)
o <- e$pbmc
um <- as.data.frame(Embeddings(o, "umap"))
colnames(um)[1:2] <- c("UMAP1", "UMAP2")
um$cellType <- fix_label(as.character(o$cellType))
um$group    <- factor(as.character(o$Type), levels = c("Control", "Treat"),
                      labels = c("Control", "ADC"))

## 细胞数统计（供作图注/结果核对）
tb <- as.data.frame(table(um$cellType, um$group))
colnames(tb) <- c("cellType", "group", "n")
tb <- tb %>% group_by(group) %>% mutate(pct = round(100 * n / sum(n), 2)) %>% ungroup()
write.csv(tb, "01_data/celltype_counts.csv", row.names = FALSE)
print(tb %>% filter(group == "ADC") %>% arrange(desc(n)))

## 标签位置：每组内取各类型中位数
lab <- um %>% group_by(group, cellType) %>%
  summarise(x = median(UMAP1), y = median(UMAP2), n = n(), .groups = "drop")

um$cellType <- factor(um$cellType, levels = names(pal_cell))

p <- ggplot(um, aes(UMAP1, UMAP2, colour = cellType)) +
  geom_point(size = 0.20, stroke = 0, alpha = 0.95) +
  geom_text_repel(data = lab, aes(x = x, y = y, label = cellType),
                  size = 2.1, family = FONT, colour = "black",
                  bg.colour = "white", bg.r = 0.12,
                  min.segment.length = 0, segment.size = 0.2,
                  segment.colour = "grey55", max.overlaps = 20,
                  box.padding = 0.25, point.padding = 0.15, seed = 1) +
  facet_wrap(~ group, nrow = 1) +
  scale_colour_manual(values = pal_cell, name = "Cell type") +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1),
                               ncol = 1)) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_mdpi(7) +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.border = element_rect(fill = NA, linewidth = 0.35),
        strip.text = element_text(size = 8, face = "bold"),
        legend.key.height = unit(2.6, "mm"), legend.position = "none")

save_panel(p, "Fig1A_atlas_umap", w = 170, h = 62)
cat("cells:", nrow(um), "\n")
