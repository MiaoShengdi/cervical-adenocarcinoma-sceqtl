## --------------------------------------------------------------

## 11.cd4_trajectory.R —— CD4_M 并入 + 分组建流形（Monocle 2）
## 三条轨迹顺序跑（避免并行吃内存）：
##   1) merged6 : CD4_M + CD8 五群（Treg 不进，理由见 README）
##   2) Control : 同 6 群，仅 Control 组
##   3) ADC     : 同 6 群，仅 Treat(=ADC) 组
## 口径：三条流形的伪时间数值不可跨组比较；merged6 用于组间分布比较，
##       Control/ADC 两条用于各自组内的状态序。
## 输出：tables/11.伪时间_<tag>.txt、11.基因相关_<tag>.txt、
##       data/Seurat.Pseudotime.<tag>.checkpoint.Rdata / .Rdata、figs/11.箱线图_<tag>.pdf/png

suppressPackageStartupMessages({
  library(Seurat); library(monocle); library(igraph)
  library(ggplot2); library(Biobase); library(dplyr)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)

## ---------- igraph 2.x 兼容 patch（同 08，两处） ----------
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
cat("=== igraph patch applied ===\n")

TRAJ_GROUPS <- c("CD4_M", "CD8_EM", "CD8_ET", "CD8_cytotoxic", "CD8_M", "CD8_exhausted")
GENE_SET   <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2", "NKG7", "IL7R", "CCR7", "LTB")

cor_one <- function(v, x) {
  if (length(v) < 30 || sd(v) == 0) return(c(rho = NA, p = NA))
  ct <- suppressWarnings(cor.test(v, x, method = "spearman"))
  c(rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
}

run_one <- function(tag, type_keep = NULL, target_n, root_group) {
  cat("\n\n########## RUN:", tag, "##########\n"); flush.console()
  load("data/Seurat.Tsub.Rdata")
  ok <- as.character(t_sub$Tsub) %in% TRAJ_GROUPS
  if (!is.null(type_keep)) ok <- ok & as.character(t_sub$Type) %in% type_keep
  cells <- colnames(t_sub)[ok]
  sub_all <- subset(t_sub, cells = cells)
  cat("full cells:", ncol(sub_all), "\n"); print(table(sub_all$Tsub, sub_all$Type)); flush.console()

  set.seed(42)
  strata <- paste(sub_all$Tsub, sub_all$Type, sep = "|")
  frac <- target_n / ncol(sub_all)
  keep <- unlist(lapply(split(colnames(sub_all), strata), function(x) {
    n_keep <- min(length(x), max(30, round(length(x) * frac)))
    if (length(x) <= n_keep) x else sample(x, size = n_keep, replace = FALSE)
  }))
  sub <- subset(sub_all, cells = keep)
  cat("sampled cells:", ncol(sub), "\n"); print(table(sub$Tsub, sub$Type)); flush.console()
  rm(t_sub, sub_all); gc(verbose = FALSE)

  exprs <- as(GetAssayData(sub, assay = "RNA", layer = "data"), "dgCMatrix")
  pd <- data.frame(row.names = colnames(sub),
                   Tsub = as.character(sub$Tsub), Type = as.character(sub$Type),
                   Sample = as.character(sub$Sample), group = as.character(sub$group),
                   orig.ident = as.character(sub$orig.ident))
  fd <- data.frame(row.names = rownames(exprs), gene_short_name = rownames(exprs))
  pd_ad <- new("AnnotatedDataFrame", data = pd)
  fd_ad <- new("AnnotatedDataFrame", data = fd)
  cds <- newCellDataSet(exprs, phenoData = pd_ad, featureData = fd_ad,
                        expressionFamily = uninormal())
  cds <- detectGenes(cds, min_expr = 0.1)
  cds <- cds[fData(cds)$num_cells_expressed >= 5, ]
  cat("genes after filter:", nrow(cds), "\n"); flush.console()
  cds <- estimateSizeFactors(cds)

  hvg <- VariableFeatures(sub); hvg <- hvg[hvg %in% rownames(cds)]
  cat("HVG used:", length(hvg), "\n"); flush.console()
  cds <- setOrderingFilter(cds, hvg)
  rm(exprs, sub); gc(verbose = FALSE)

  t0 <- Sys.time()
  cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree",
                         norm_method = "none", verbose = TRUE)
  cat("DDRTree done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n"); flush.console()
  gc(verbose = FALSE)
  save(cds, file = paste0("data/Seurat.Pseudotime.", tag, ".checkpoint.Rdata"))

  ## 两步定根：以 root_group 占比最高的 State 为根
  cds <- orderCells(cds)
  st <- table(pData(cds)$State, pData(cds)$Tsub)
  cat("=== State x Tsub (first pass) ===\n"); print(st)
  if (root_group %in% colnames(st)) {
    cnt <- as.numeric(st[, root_group])
    root_state <- as.integer(rownames(st)[which.max(cnt)])
  } else {
    root_state <- as.integer(rownames(st)[which.max(rowSums(st))])
  }
  cat("root_state =", root_state, "(max count of", root_group, ")\n"); flush.console()
  gc(verbose = FALSE)
  cds <- orderCells(cds, root_state = root_state)

  pt <- pData(cds)
  pt_out <- data.frame(cell = rownames(pt), Tsub = pt$Tsub, Type = pt$Type,
                       Sample = pt$Sample, State = pt$State, Pseudotime = pt$Pseudotime,
                       row.names = rownames(pt))
  write.table(pt_out, paste0("tables/11.伪时间_", tag, ".txt"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  cat("=== pseudotime summary (", tag, ") ===\n"); print(summary(pt_out$Pseudotime))
  print(aggregate(Pseudotime ~ Tsub + Type, pt_out, median)); flush.console()

  ## 各基因与本轨迹伪时间的 Spearman（用来判断该组内节点是否处在活跃窗口）
  genes <- intersect(GENE_SET, rownames(cds))
  e <- exprs(cds)[genes, , drop = FALSE]
  rows <- list()
  for (g in genes) {
    v <- as.numeric(e[g, ])
    for (sc in c("ALL", sort(unique(as.character(pt_out$Tsub))))) {
      for (ty in unique(as.character(pt_out$Type))) {
        if (sc == "ALL") {
          ix <- which(pt_out$Type == ty)
        } else {
          ix <- which(pt_out$Type == ty & pt_out$Tsub == sc)
        }
        r <- cor_one(v[ix], pt_out$Pseudotime[ix])
        rows[[length(rows) + 1]] <- data.frame(tag = tag, gene = g, Type = ty,
          scope = sc, n = length(ix), pct = round(mean(v[ix] > 0) * 100, 2),
          rho = r["rho"], p = r["p"])
      }
    }
  }
  gc_out <- do.call(rbind, rows)
  write.table(gc_out, paste0("tables/11.基因相关_", tag, ".txt"), sep = "\t",
              quote = FALSE, row.names = FALSE)

  ## 箱线图
  W <- 180 / 25.4; H <- 130 / 25.4
  theme_nature <- theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3))
  ord <- intersect(TRAJ_GROUPS, unique(as.character(pt_out$Tsub)))
  pt_out$Tsub <- factor(pt_out$Tsub, levels = ord)
  p <- ggplot(pt_out, aes(x = Tsub, y = Pseudotime, fill = Tsub)) +
       geom_boxplot(outlier.size = 0.2, width = 0.7) +
       scale_x_discrete(guide = guide_axis(angle = 30)) +
       labs(x = NULL, y = "Pseudotime", title = tag) +
       theme_nature + theme(legend.position = "none")
  ggsave(paste0("figs/11.箱线图_", tag, ".pdf"), p, width = W, height = H)
  ggsave(paste0("figs/11.箱线图_", tag, ".png"), p, width = W, height = H, dpi = 300, bg = "white")

  save(cds, pt_out, tag, root_state, file = paste0("data/Seurat.Pseudotime.", tag, ".Rdata"))
  rm(cds, pt_out, e); gc(verbose = FALSE)
  cat("########## RUN DONE:", tag, "##########\n"); flush.console()
}

run_one("cd4merged", type_keep = NULL,  target_n = 4500, root_group = "CD4_M")
run_one("Control",   type_keep = "Control", target_n = 2700, root_group = "CD4_M")
run_one("ADC",       type_keep = "Treat",   target_n = 1700, root_group = "CD4_M")

cat("\n=== ALL TRAJECTORIES DONE ===\n")
