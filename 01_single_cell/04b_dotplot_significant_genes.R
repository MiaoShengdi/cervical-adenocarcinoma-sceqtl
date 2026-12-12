## --------------------------------------------------------------

## 03b.点图_T细胞显著基因.R —— 03 按亚群点图换用 T细胞显著基因.csv 的基因名单
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2)
})

base <- "E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析"
csv  <- "E:/宫颈腺癌sceqtl/3.sceqtl/4.共定位fixed/腺癌共定位/T细胞显著基因.csv"
load(file.path(base, "data/Seurat.Tsub.Rdata"))

sig <- read.csv(csv, stringsAsFactors = FALSE)
genes <- unique(sig$Symbol)
genes <- genes[genes %in% rownames(t_sub)]
cat("genes in CSV:", length(unique(sig$Symbol)), "| present in object:", length(genes), "\n")
missing <- setdiff(unique(sig$Symbol), rownames(t_sub))
if (length(missing)) cat("missing:", paste(missing, collapse = ", "), "\n")

W <- 180 / 25.4; H <- 120 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

p_dot <- DotPlot(t_sub, features = genes, group.by = "Tsub") +
  coord_flip() + theme_nature +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL)

ggsave(file.path(base, "figs/03.候选基因点图_按亚群.pdf"),
       p_dot, width = W, height = H)
ggsave(file.path(base, "figs/03.候选基因点图_按亚群.png"),
       p_dot, width = W, height = H, dpi = 300, bg = "white")
cat("DONE\n")
