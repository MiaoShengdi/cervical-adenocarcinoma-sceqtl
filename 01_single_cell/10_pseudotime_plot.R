## --------------------------------------------------------------

## 08c.plot.R —— 从 checkpoint 续跑：重算排序 + 自绘轨迹图（绕开 monocle 绘图函数的 dplyr 断裂）
## 输入：Seurat.Pseudotime.checkpoint.Rdata（DDRTree 已降维的 4,019 细胞 cds）
## 输出：08.伪时间_细胞级数值.txt、figs/08.*、Seurat.Pseudotime.Rdata

suppressPackageStartupMessages({
  library(Seurat); library(monocle); library(igraph); library(ggplot2)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
dir.create("figs", showWarnings = FALSE)
load("data/Seurat.Pseudotime.checkpoint.Rdata")
stopifnot(exists("cds"))

## 骨架树与骨架坐标（orderCells 会替换 minSpanningTree，先留存）
K_coord <- reducedDimK(cds)
mst_skel <- minSpanningTree(cds)

## ---------- 兼容 patch（monocle2 × igraph 2.x） ----------
extract_ddrtree_ordering_fixed <- function (cds, root_cell, verbose = TRUE) {
  dp <- monocle:::cellPairwiseDistances(cds)
  dp_mst <- monocle:::minSpanningTree(cds)
  states <- rep(1, ncol(dp)); names(states) <- igraph::V(dp_mst)$name
  pseudotimes <- rep(0, ncol(dp)); names(pseudotimes) <- igraph::V(dp_mst)$name
  parents <- rep(NA, ncol(dp)); names(parents) <- igraph::V(dp_mst)$name
  mst_traversal <- igraph::graph.dfs(dp_mst, root = root_cell, mode = "all",
      unreachable = FALSE, father = TRUE)
  mst_traversal$father <- as.numeric(mst_traversal$father)
  curr_state <- 1
  for (i in 1:length(mst_traversal$order)) {
    curr_node <- mst_traversal$order[i]
    curr_node_name <- igraph::V(dp_mst)[curr_node]$name
    if (is.na(mst_traversal$father[curr_node]) == FALSE) {
      parent_node <- mst_traversal$father[curr_node]
      parent_node_name <- igraph::V(dp_mst)[parent_node]$name
      curr_node_pseudotime <- pseudotimes[parent_node_name] +
        dp[curr_node_name, parent_node_name]
      if (igraph::degree(dp_mst, v = parent_node_name) > 2) curr_state <- curr_state + 1
    } else {
      parent_node_name <- NA; curr_node_pseudotime <- 0
    }
    pseudotimes[curr_node_name] <- curr_node_pseudotime
    states[curr_node_name] <- curr_state
    parents[curr_node_name] <- parent_node_name
  }
  ordering_df <- data.frame(sample_name = names(states),
      cell_state = factor(states), pseudo_time = as.vector(pseudotimes), parent = parents)
  row.names(ordering_df) <- ordering_df$sample_name
  ordering_df
}
unlockBinding("extract_ddrtree_ordering", asNamespace("monocle"))
assign("extract_ddrtree_ordering", extract_ddrtree_ordering_fixed, envir = asNamespace("monocle"))

project2MST_fixed <- function (cds, Projection_Method) {
  dp_mst <- monocle:::minSpanningTree(cds)
  Z <- monocle:::reducedDimS(cds); Y <- monocle:::reducedDimK(cds)
  cds <- monocle:::findNearestPointOnMST(cds)
  closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex_names <- colnames(Y)[closest_vertex]
  closest_vertex_df <- as.matrix(closest_vertex)
  row.names(closest_vertex_df) <- row.names(closest_vertex)
  tip_leaves <- names(which(igraph::degree(dp_mst) == 1))
  if (!is.function(Projection_Method)) {
    P <- Y[, closest_vertex]
  } else {
    P <- matrix(rep(0, length(Z)), nrow = nrow(Z))
    for (i in 1:length(closest_vertex)) {
      neighbors <- names(igraph::neighbors(dp_mst, v = closest_vertex_names[i], mode = "all"))
      projection <- NULL; distance <- NULL; Z_i <- Z[, i]
      for (neighbor in neighbors) {
        if (closest_vertex_names[i] %in% tip_leaves) {
          tmp <- monocle:::projPointOnLine(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
        } else {
          tmp <- Projection_Method(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
        }
        projection <- rbind(projection, tmp)
        distance <- c(distance, dist(rbind(Z_i, tmp)))
      }
      if (!is(projection, "matrix")) projection <- as.matrix(projection)
      P[, i] <- projection[which(distance == min(distance))[1], ]
    }
  }
  colnames(P) <- colnames(Z)
  dp <- as.matrix(dist(t(P)))
  min_dist <- min(dp[dp != 0]); dp <- dp + min_dist; diag(dp) <- 0
  monocle:::cellPairwiseDistances(cds) <- dp
  gp <- igraph::graph.adjacency(dp, mode = "undirected", weighted = TRUE)
  dp_mst <- igraph::minimum.spanning.tree(gp)
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_tree <- dp_mst
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_dist <- P
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex <- closest_vertex_df
  cds
}
unlockBinding("project2MST", asNamespace("monocle"))
assign("project2MST", project2MST_fixed, envir = asNamespace("monocle"))
cat("=== patch applied ===\n")

## ---------- 两步定根 ----------
cds <- orderCells(cds)
state_tab <- table(pData(cds)$State, pData(cds)$Tsub)
cat("=== State x Tsub ===\n"); print(state_tab)
root_state <- as.integer(names(which(state_tab[, "CD8_M"] == max(state_tab[, "CD8_M"]))))
cat("=== root_state:", root_state, "===\n")
cds <- orderCells(cds, root_state = root_state)

## ---------- 伪时间表 ----------
pt <- pData(cds)
pt_out <- data.frame(
  cell = rownames(pt), Tsub = pt$Tsub, Type = pt$Type, Sample = pt$Sample,
  State = pt$State, Pseudotime = pt$Pseudotime, row.names = rownames(pt))
write.table(pt_out, "tables/08.伪时间_细胞级数值.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("=== pseudotime summary ===\n")
print(summary(pt_out$Pseudotime))
print(aggregate(Pseudotime ~ Tsub, pt_out, median))

## ---------- 自绘数据 ----------
S <- t(reducedDimS(cds))
df <- data.frame(cell = rownames(S), dim1 = S[, 1], dim2 = S[, 2],
                 Tsub = pt$Tsub, Type = pt$Type, Pseudotime = pt$Pseudotime,
                 row.names = rownames(S))

## 骨架边坐标（Y 节点）
edge_list <- igraph::as_data_frame(mst_skel)
edge_df <- data.frame(
  x = K_coord[1, edge_list$from], y = K_coord[2, edge_list$from],
  xend = K_coord[1, edge_list$to], yend = K_coord[2, edge_list$to])

W <- 180 / 25.4; H <- 140 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        legend.position = "right", aspect.ratio = 1)
skew_layer <- geom_segment(data = edge_df, aes(x = x, y = y, xend = xend, yend = yend),
                            color = "grey70", linewidth = 0.3, na.rm = TRUE)

## 图1 亚群
p1 <- ggplot(df, aes(dim1, dim2)) + skew_layer +
  geom_point(aes(color = Tsub), size = 0.8, na.rm = TRUE) +
  labs(x = "Component 1", y = "Component 2", color = NULL) + theme_nature
ggsave("figs/08.伪时间轨迹_按亚群.pdf", p1, width = W, height = H)
ggsave("figs/08.伪时间轨迹_按亚群.png", p1, width = W, height = H, dpi = 300, bg = "white")

## 图2 伪时间
p2 <- ggplot(df, aes(dim1, dim2)) + skew_layer +
  geom_point(aes(color = Pseudotime), size = 0.8, na.rm = TRUE) +
  scale_color_viridis_c() + labs(x = "Component 1", y = "Component 2", color = "Pseudotime") +
  theme_nature
ggsave("figs/08.伪时间轨迹_按伪时间.pdf", p2, width = W, height = H)
ggsave("figs/08.伪时间轨迹_按伪时间.png", p2, width = W, height = H, dpi = 300, bg = "white")

## 图3 分组
p3 <- ggplot(df, aes(dim1, dim2)) + skew_layer +
  geom_point(aes(color = Type), size = 0.8, na.rm = TRUE) +
  labs(x = "Component 1", y = "Component 2", color = NULL) + theme_nature
ggsave("figs/08.伪时间轨迹_按分组.pdf", p3, width = W, height = H)
ggsave("figs/08.伪时间轨迹_按分组.png", p3, width = W, height = H, dpi = 300, bg = "white")

## 图4 基因沿轨迹表达
gene_list <- c("PRMT2", "CMTM8", "SERPINB6", "IL7R", "LTB", "CCR7", "GZMK", "KLRB1",
               "GNLY", "NKG7", "PDCD1", "LAG3", "HAVCR2")
gene_list <- gene_list[gene_list %in% rownames(cds)]
expr_mat <- as.matrix(exprs(cds)[gene_list, , drop = FALSE])
expr_df <- as.data.frame(t(expr_mat))
expr_df$cell <- rownames(expr_df)
dfg <- merge(df[, c("cell", "dim1", "dim2")], expr_df, by = "cell")
dfg <- reshape2::melt(dfg, id.vars = c("cell", "dim1", "dim2"),
                      variable.name = "gene", value.name = "expr")
p4 <- ggplot(dfg, aes(dim1, dim2)) +
  geom_point(aes(color = expr), size = 0.6, na.rm = TRUE) +
  scale_color_viridis_c() + facet_wrap(~gene, ncol = 4) +
  labs(x = "Component 1", y = "Component 2", color = "log expr") +
  theme_bw(base_size = 9) + theme(panel.grid = element_blank(), aspect.ratio = 1)
ggsave("figs/08.伪时间轨迹_基因表达.pdf", p4, width = W * 1.4, height = H * 1.2)
ggsave("figs/08.伪时间轨迹_基因表达.png", p4, width = W * 1.4, height = H * 1.2, dpi = 300, bg = "white")

## 图5/6 箱线图
ord <- c("CD8_M", "CD8_EM", "CD8_ET", "CD8_cytotoxic", "CD8_exhausted")
pt_out$Tsub <- factor(pt_out$Tsub, levels = ord)
p5 <- ggplot(pt_out, aes(x = Tsub, y = Pseudotime, fill = Tsub)) +
  geom_boxplot(outlier.size = 0.2, width = 0.7) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(x = NULL, y = "Pseudotime") + theme_nature + theme(legend.position = "none")
ggsave("figs/08.伪时间分布_按亚群.pdf", p5, width = W, height = H)
ggsave("figs/08.伪时间分布_按亚群.png", p5, width = W, height = H, dpi = 300, bg = "white")

p6 <- ggplot(pt_out, aes(x = Tsub, y = Pseudotime, fill = Type)) +
  geom_boxplot(outlier.size = 0.2, width = 0.7, position = position_dodge(0.8)) +
  scale_x_discrete(guide = guide_axis(angle = 30)) +
  labs(x = NULL, y = "Pseudotime") + theme_nature
ggsave("figs/08.伪时间分布_按分组.pdf", p6, width = W, height = H)
ggsave("figs/08.伪时间分布_按分组.png", p6, width = W, height = H, dpi = 300, bg = "white")

cd8_groups <- c("CD8_EM", "CD8_ET", "CD8_cytotoxic", "CD8_M", "CD8_exhausted")
save(cds, pt_out, cd8_groups, root_state, file = "data/Seurat.Pseudotime.Rdata")
cat("\n=== DONE ===\n")
