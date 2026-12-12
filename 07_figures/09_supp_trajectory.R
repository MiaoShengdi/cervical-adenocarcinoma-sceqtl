## --------------------------------------------------------------

########################################################################
# 04S2_traj.R —— Figure S2：CD8 T 细胞 DDRTree 拟时序轨迹（2×2）
# 自行绘制：细胞坐标取 reducedDimS，树骨架取 reducedDimK 的 MST
########################################################################
source("00_style/00_style.R")
suppressPackageStartupMessages({ library(monocle); library(ggplot2); library(patchwork) })

e <- new.env()
load("E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析/data/Seurat.Pseudotime.Rdata", envir = e)
cds <- e$cds
pd <- pData(cds)
cat("cells:", nrow(pd), " nodes:", ncol(reducedDimK(cds)), "\n")

cells <- data.frame(
  x = reducedDimS(cds)[1, ], y = reducedDimS(cds)[2, ],
  Pseudotime = pd$Pseudotime,
  Tsub = factor(pd$Tsub, levels = names(pal_tsub)),
  group = ifelse(grepl("Control", pd$group), "Control", "ADC"),
  State = factor(pd$State)
)

nd <- t(reducedDimK(cds))
d  <- as.matrix(dist(nd))
n  <- nrow(d)
## Prim 最小生成树
in_tree <- c(1); best <- d[1, ]; parent <- rep(1, n)
segs <- data.frame(x = numeric(0), y = numeric(0), xend = numeric(0), yend = numeric(0))
repeat {
  cand <- setdiff(seq_len(n), in_tree)
  if (length(cand) == 0) break
  j <- cand[which.min(best[cand])]
  segs <- rbind(segs, data.frame(x = nd[parent[j], 1], y = nd[parent[j], 2],
                                 xend = nd[j, 1], yend = nd[j, 2]))
  in_tree <- c(in_tree, j)
  upd <- d[j, ] < best
  best[upd] <- d[j, ][upd]; parent[upd] <- j
}
segs <- segs[is.finite(segs$xend), ]

base <- function(ttl) {
  list(geom_segment(data = segs, aes(x = x, y = y, xend = xend, yend = yend),
                    colour = "grey72", linewidth = 0.28, inherit.aes = FALSE),
       labs(x = "Component 1", y = "Component 2"),
       theme_mdpi(6.0),
       theme(legend.position = "right",
             legend.key.height = unit(2.0, "mm"),
             legend.title = element_text(size = 5.4),
             legend.text = element_text(size = 5.0),
             plot.title = element_text(size = 6.4, face = "bold"),
             axis.text = element_blank(), axis.ticks = element_blank(),
             panel.border = element_rect(fill = NA, linewidth = 0.3),
             plot.margin = margin(1, 1, 1, 1, "mm")))
}

mk <- function(col, pal, ttl) {
  p <- ggplot(cells, aes_string(x = "x", y = "y", colour = col)) +
    geom_point(size = 0.28, stroke = 0, alpha = 0.85) + pal +
    base(ttl) + ggtitle(ttl) +
    guides(colour = guide_legend(override.aes = list(size = 1.4, alpha = 1)))
  p
}

pA <- mk("Pseudotime",
         scale_colour_gradientn(colours = col_pt,
                                name = "Pseudotime"), "Pseudotime")
pB <- mk("Tsub",
         scale_colour_manual(values = pal_tsub, labels = tsub_disp[names(pal_tsub)], name = "T subset"),
         "T-cell subset")
pC <- mk("group",
         scale_colour_manual(values = pal_group, name = "Group"),
         "Condition")
pD <- mk("State",
         scale_colour_manual(values = pal_state,
                             name = "State"), "Branch state")

p <- (pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = FONT))

save_panel(p, "FigS2_trajectory", w = 170, h = 140, dir = "04_supplementary")
cat("group:", paste(unique(pd$group), collapse=","), "\n"); cat("done\n")
