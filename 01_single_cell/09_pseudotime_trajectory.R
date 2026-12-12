## --------------------------------------------------------------

## 08.伪时间_细胞级数值.R —— CD8 谱系拟时序（Monocle 2，分层抽样以控制内存）
## 输入：Seurat.Tsub.Rdata（t_sub，24,473 个 T 细胞）
## 范围：CD8_EM / CD8_ET / CD8_cytotoxic / CD8_M / CD8_exhausted（CD4_M、Treg 不进轨迹）
## 说明：全量 16,302 细胞在 orderCells 投影阶段需构造稠密两两距离矩阵，内存超限；
##       按 Tsub × Type 分层抽样至 ~4,000 细胞跑轨迹（轨迹推断常规抽样），种子 42 可复现。
## 出图：monocle2 原生 plot_cell_trajectory 内部调用 dplyr 1.2 已 defunct 的 select_()，
##       轨迹散点图改由 `08c.plot.R` 基于 checkpoint 续跑并自绘；本脚本负责降维、排序、存表与存对象。
## 输出：
##   - 08.伪时间_细胞级数值.txt                细胞伪时间表
##   - Seurat.Pseudotime.checkpoint.Rdata  降维完成 cds（供 08c 续跑，免重复降维）
##   - Seurat.Pseudotime.Rdata          cds 对象与伪时间表
##   - 轨迹/基因/箱线图件见 `08c.plot.R` 产出的 figs/08.*

suppressPackageStartupMessages({
  library(Seurat); library(monocle); library(igraph); library(ggplot2); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
dir.create("figs", showWarnings = FALSE)
load("data/Seurat.Tsub.Rdata")
stopifnot(exists("t_sub"))

cd8_groups <- c("CD8_EM", "CD8_ET", "CD8_cytotoxic", "CD8_M", "CD8_exhausted")
cells <- colnames(t_sub)[as.character(t_sub$Tsub) %in% cd8_groups]
cd8_all <- subset(t_sub, cells = cells)
cat("=== CD8 lineage cells (full):", ncol(cd8_all), "===\n")
print(table(cd8_all$Tsub, cd8_all$Type))

## ---------- 分层抽样（Tsub × Type） ----------
set.seed(42)
TARGET_N <- 4000
strata <- paste(cd8_all$Tsub, cd8_all$Type, sep = "|")
cells_keep <- unlist(lapply(split(colnames(cd8_all), strata), function(x) {
  frac <- TARGET_N / ncol(cd8_all)
  n_keep <- min(length(x), max(30, round(length(x) * frac)))
  if (length(x) <= n_keep) x else sample(x, size = n_keep, replace = FALSE)
}))
cd8 <- subset(cd8_all, cells = cells_keep)
cat("=== CD8 lineage cells (sampled):", ncol(cd8), "===\n")
print(table(cd8$Tsub, cd8$Type))

## 释放全量对象，压低基线内存
rm(t_sub, cd8_all); gc(verbose = FALSE)

## ---------- 兼容 patch（monocle2 × igraph 2.x） ----------
## 1) extract_ddrtree_ordering：neimode -> mode
extract_ddrtree_ordering_fixed <- function (cds, root_cell, verbose = TRUE) {
  dp <- monocle:::cellPairwiseDistances(cds)
  dp_mst <- monocle:::minSpanningTree(cds)
  curr_state <- 1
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
      parent_node_pseudotime <- pseudotimes[parent_node_name]
      curr_node_pseudotime <- parent_node_pseudotime + dp[curr_node_name, parent_node_name]
      if (igraph::degree(dp_mst, v = parent_node_name) > 2) curr_state <- curr_state + 1
    } else {
      parent_node_name <- NA; curr_node_pseudotime <- 0
    }
    pseudotimes[curr_node_name] <- curr_node_pseudotime
    states[curr_node_name] <- curr_state
    parents[curr_node_name] <- parent_node_name
  }
  ordering_df <- data.frame(sample_name = names(states),
      cell_state = factor(states), pseudo_time = as.vector(pseudotimes),
      parent = parents)
  row.names(ordering_df) <- ordering_df$sample_name
  ordering_df
}
unlockBinding("extract_ddrtree_ordering", asNamespace("monocle"))
assign("extract_ddrtree_ordering", extract_ddrtree_ordering_fixed,
       envir = asNamespace("monocle"))

## 2) project2MST：nei() 已被 igraph 2.1 删除，改用 neighbors()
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
      projection <- NULL; distance <- NULL
      Z_i <- Z[, i]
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
cat("=== igraph compatibility patch applied ===\n")

## ---------- 构造 CellDataSet（log-normalized，高斯族，跳过 NB 离散度拟合） ----------
exprs <- GetAssayData(cd8, assay = "RNA", layer = "data")
exprs <- as(exprs, "dgCMatrix")

pd <- data.frame(
  row.names = colnames(cd8),
  Tsub      = as.character(cd8$Tsub),
  Type      = as.character(cd8$Type),
  Sample    = as.character(cd8$Sample),
  group     = as.character(cd8$group),
  orig.ident = as.character(cd8$orig.ident)
)
fd <- data.frame(row.names = rownames(exprs), gene_short_name = rownames(exprs))
pd <- new("AnnotatedDataFrame", data = pd)
fd <- new("AnnotatedDataFrame", data = fd)

cds <- newCellDataSet(exprs, phenoData = pd, featureData = fd,
                      expressionFamily = uninormal())
cds <- detectGenes(cds, min_expr = 0.1)
cds <- cds[fData(cds)$num_cells_expressed >= 5, ]
cat("=== genes after filter:", nrow(cds), "===\n")
cds <- estimateSizeFactors(cds)

hvg <- VariableFeatures(cd8); hvg <- hvg[hvg %in% rownames(cds)]
cat("=== HVG used:", length(hvg), "===\n")
cds <- setOrderingFilter(cds, hvg)

## ---------- DDRTree 降维 ----------
cds <- reduceDimension(cds, max_components = 2,
                       reduction_method = "DDRTree",
                       norm_method = "none", verbose = TRUE)
gc(verbose = FALSE)
save(cds, file = "data/Seurat.Pseudotime.checkpoint.Rdata")
cat("=== checkpoint saved (principal graph) ===\n")

## ---------- 两步定根：先默认排序，再以 CD8_M 占比最高的 State 为根 ----------
gc(verbose = FALSE)
cds <- orderCells(cds)
state_tab <- table(pData(cds)$State, pData(cds)$Tsub)
cat("=== State x Tsub (first pass) ===\n"); print(state_tab)
root_state <- as.integer(names(which(state_tab[, "CD8_M"] == max(state_tab[, "CD8_M"]))))
cat("=== root_state (CD8_M dominant):", root_state, "===\n")
gc(verbose = FALSE)
cds <- orderCells(cds, root_state = root_state)

## ---------- 导出伪时间表 ----------
pt <- pData(cds)
pt_out <- data.frame(
  cell = rownames(pt), Tsub = pt$Tsub, Type = pt$Type, Sample = pt$Sample,
  State = pt$State, Pseudotime = pt$Pseudotime, row.names = rownames(pt)
)
write.table(pt_out, "tables/08.伪时间_细胞级数值.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("=== pseudotime summary ===\n")
print(summary(pt_out$Pseudotime))
print(aggregate(Pseudotime ~ Tsub, pt_out, median))

## ---------- 箱线图（ggplot 自绘，不依赖 monocle 绘图函数） ----------
W <- 180 / 25.4; H <- 140 / 25.4
theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        legend.position = "right")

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

save(cds, pt_out, cd8_groups, root_state, file = "data/Seurat.Pseudotime.Rdata")
cat("\n=== DONE (trajectory scatter/gene figures: run 08c.plot.R) ===\n")
