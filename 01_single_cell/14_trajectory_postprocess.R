## --------------------------------------------------------------

## 12.traj_post.R —— 三条轨迹的方向校准、汇总表与出图
## 校准规则：以 NKG7（效应，应正相关）与 IL7R（记忆，应负相关）共同判定；
##           若 NKG7 rho < 0 则判为方向反转，令 pt' = max(pt) - pt（等价于从另一端定根）。
## 输入：data/Seurat.Pseudotime.<tag>.checkpoint.Rdata（骨架，orderCells 前）
##       data/Seurat.Pseudotime.<tag>.Rdata（伪时间结果）
## 输出：tables/11.伪时间_<tag>.txt（覆盖为校准后）、11.基因相关_<tag>.txt、
##       tables/12.各亚群伪时间中位数.txt、tables/12.两组伪时间位移.txt
##       figs/11.轨迹_<tag>_{Tsub,Type,pseudotime,genes}、figs/11.箱线图_<tag>

suppressPackageStartupMessages({
  library(Seurat); library(monocle); library(igraph)
  library(ggplot2); library(viridis); library(Biobase)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
dir.create("figs", showWarnings = FALSE)

TAGS <- c("cd4merged", "Control", "ADC")
GENE_SET <- c("PRMT2", "CMTM8", "SERPINB6", "COL18A1", "CFL2", "NKG7", "IL7R", "CCR7", "LTB")
ORD <- c("CD4_M", "CD8_M", "CD8_EM", "CD8_ET", "CD8_cytotoxic", "CD8_exhausted")

cor_one <- function(v, x) {
  if (length(v) < 30 || sd(v) == 0) return(c(rho = NA, p = NA))
  ct <- suppressWarnings(cor.test(v, x, method = "spearman"))
  c(rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
}

theme_nature <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
        legend.position = "right", aspect.ratio = 1)

med_rows <- list(); cor_rows <- list(); shift_rows <- list()

for (tag in TAGS) {
  cat("\n########## POST:", tag, "##########\n")
  load(paste0("data/Seurat.Pseudotime.", tag, ".checkpoint.Rdata"))
  K_coord <- reducedDimK(cds); mst_skel <- minSpanningTree(cds)
  rm(cds); gc(verbose = FALSE)
  load(paste0("data/Seurat.Pseudotime.", tag, ".Rdata"))   # cds, pt_out, root_state

  ## 方向校准
  e_ck <- exprs(cds)
  nk <- as.numeric(e_ck["NKG7", ]); il <- as.numeric(e_ck["IL7R", ])
  r_nk <- cor_one(nk, pt_out$Pseudotime); r_il <- cor_one(il, pt_out$Pseudotime)
  flipped <- FALSE
  if (!is.na(r_nk["rho"]) && r_nk["rho"] < 0) {
    pt_max <- max(pt_out$Pseudotime)
    pt_out$Pseudotime <- pt_max - pt_out$Pseudotime
    pData(cds)$Pseudotime <- pt_max - pData(cds)$Pseudotime
    flipped <- TRUE
  }
  cat("NKG7 rho:", r_nk["rho"], " IL7R rho:", r_il["rho"],
      " flipped:", flipped, "\n")

  write.table(pt_out, paste0("tables/11.伪时间_", tag, ".txt"), sep = "\t",
              quote = FALSE, row.names = FALSE)

  ## 基因 × 组/亚群 相关（校准后）
  genes <- intersect(GENE_SET, rownames(e_ck))
  e <- e_ck[genes, , drop = FALSE]
  for (g in genes) {
    v <- as.numeric(e[g, ])
    for (sc in c("ALL", sort(unique(as.character(pt_out$Tsub))))) {
      for (ty in unique(as.character(pt_out$Type))) {
        ix <- if (sc == "ALL") which(pt_out$Type == ty) else which(pt_out$Type == ty & pt_out$Tsub == sc)
        r <- cor_one(v[ix], pt_out$Pseudotime[ix])
        cor_rows[[length(cor_rows) + 1]] <- data.frame(tag = tag, gene = g, Type = ty,
          scope = sc, n = length(ix), pct = round(mean(v[ix] > 0) * 100, 2),
          rho = r["rho"], p = r["p"])
      }
    }
  }

  ## 中位数汇总
  ag <- aggregate(Pseudotime ~ Tsub + Type, pt_out, median)
  ag$tag <- tag; ag$flipped <- flipped
  med_rows[[length(med_rows) + 1]] <- ag
  shift_rows[[length(shift_rows) + 1]] <- data.frame(
    tag = tag, Type = names(tapply(pt_out$Pseudotime, pt_out$Type, median)),
    n = as.numeric(table(pt_out$Type)),
    median_pt = as.numeric(tapply(pt_out$Pseudotime, pt_out$Type, median)),
    flipped = flipped)
  rm(e, e_ck); gc(verbose = FALSE)

  ## ---------- 出图 ----------
  S <- t(reducedDimS(cds))
  df <- data.frame(cell = rownames(S), dim1 = S[, 1], dim2 = S[, 2],
                   Tsub = pt_out$Tsub, Type = pt_out$Type,
                   Pseudotime = pt_out$Pseudotime, row.names = rownames(S))
  edge_list <- igraph::as_data_frame(mst_skel)
  edge_df <- data.frame(x = K_coord[1, edge_list$from], y = K_coord[2, edge_list$from],
                        xend = K_coord[1, edge_list$to], yend = K_coord[2, edge_list$to])
  skel <- geom_segment(data = edge_df, aes(x = x, y = y, xend = xend, yend = yend),
                       colour = "grey65", linewidth = 0.3, na.rm = TRUE)
  W <- 170 / 25.4; H <- 140 / 25.4

  p1 <- ggplot(df, aes(dim1, dim2)) + skel +
    geom_point(aes(colour = factor(Tsub, levels = ORD)), size = 0.7, na.rm = TRUE) +
    scale_colour_viridis_d(na.translate = FALSE, name = NULL) +
    labs(x = "Component 1", y = "Component 2", title = tag) + theme_nature
  ggsave(paste0("figs/11.轨迹_", tag, "_Tsub.pdf"), p1, width = W, height = H)
  ggsave(paste0("figs/11.轨迹_", tag, "_Tsub.png"), p1, width = W, height = H, dpi = 300, bg = "white")

  p2 <- ggplot(df, aes(dim1, dim2)) + skel +
    geom_point(aes(colour = Type), size = 0.7, na.rm = TRUE) +
    scale_colour_viridis_d(begin = 0.25, end = 0.75, name = NULL) +
    labs(x = "Component 1", y = "Component 2", title = tag) + theme_nature
  ggsave(paste0("figs/11.轨迹_", tag, "_Type.pdf"), p2, width = W, height = H)
  ggsave(paste0("figs/11.轨迹_", tag, "_Type.png"), p2, width = W, height = H, dpi = 300, bg = "white")

  p3 <- ggplot(df, aes(dim1, dim2)) + skel +
    geom_point(aes(colour = Pseudotime), size = 0.7, na.rm = TRUE) +
    scale_colour_viridis_c(name = "Pseudotime") +
    labs(x = "Component 1", y = "Component 2", title = tag) + theme_nature
  ggsave(paste0("figs/11.轨迹_", tag, "_pseudotime.pdf"), p3, width = W, height = H)
  ggsave(paste0("figs/11.轨迹_", tag, "_pseudotime.png"), p3, width = W, height = H, dpi = 300, bg = "white")

  ## 基因分面：不表达细胞铺浅灰底，表达细胞按 95 分位封顶着色（保证稀疏基因可见）
  gl <- c("PRMT2", "CMTM8", "SERPINB6", "CD4", "NKG7", "IL7R")
  gl <- gl[gl %in% rownames(exprs(cds))]
  em <- as.matrix(exprs(cds)[gl, , drop = FALSE])
  gdf <- as.data.frame(t(em)); gdf$cell <- rownames(gdf)
  dfg <- merge(df[, c("cell", "dim1", "dim2")], gdf, by = "cell")
  suppressMessages(library(reshape2))
  dfg <- melt(dfg, id.vars = c("cell", "dim1", "dim2"), variable.name = "gene", value.name = "expr")
  emax <- as.numeric(quantile(dfg$expr[dfg$expr > 0], 0.95, na.rm = TRUE))
  p4 <- ggplot() +
    geom_point(data = dfg[dfg$expr == 0, ], aes(dim1, dim2),
               colour = "grey88", size = 0.3, stroke = 0, na.rm = TRUE) +
    geom_point(data = dfg[dfg$expr > 0, ], aes(dim1, dim2, colour = expr),
               size = 0.55, na.rm = TRUE) +
    scale_colour_viridis_c(name = "log expr", limits = c(0, emax), oob = scales::squish) +
    facet_wrap(~gene, ncol = 3) +
    labs(x = "Component 1", y = "Component 2", title = tag,
         caption = "grey = not detected") +
    theme_bw(base_size = 9) + theme(panel.grid = element_blank(), aspect.ratio = 1)
  ggsave(paste0("figs/11.基因表达_", tag, ".pdf"), p4, width = W * 1.15, height = H * 1.1)
  ggsave(paste0("figs/11.基因表达_", tag, ".png"), p4, width = W * 1.15, height = H * 1.1, dpi = 300, bg = "white")

  ## 组别 × 亚群箱线（merged 用于看组间位移）
  ptf <- pt_out; ptf$Tsub <- factor(ptf$Tsub, levels = intersect(ORD, unique(ptf$Tsub)))
  p5 <- ggplot(ptf, aes(Tsub, Pseudotime, fill = Type)) +
    geom_boxplot(outlier.size = 0.15, width = 0.65, position = position_dodge(0.78)) +
    scale_fill_viridis_d(begin = 0.3, end = 0.8, name = NULL) +
    scale_x_discrete(guide = guide_axis(angle = 30)) +
    labs(x = NULL, y = "Pseudotime", title = tag) + theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(), axis.line = element_line(linewidth = 0.3),
          legend.position = "right")
  ggsave(paste0("figs/11.箱线图_", tag, ".pdf"), p5, width = W, height = H)
  ggsave(paste0("figs/11.箱线图_", tag, ".png"), p5, width = W, height = H, dpi = 300, bg = "white")

  rm(cds, pt_out); gc(verbose = FALSE)
}

med <- do.call(rbind, med_rows)
write.table(med, "tables/12.各亚群伪时间中位数.txt", sep = "\t", quote = FALSE, row.names = FALSE)
sh <- do.call(rbind, shift_rows)
write.table(sh, "tables/12.两组伪时间位移.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cor_all <- do.call(rbind, cor_rows)
write.table(cor_all, "tables/11.基因相关_all.txt", sep = "\t", quote = FALSE, row.names = FALSE)
for (tag in TAGS) {
  write.table(cor_all[cor_all$tag == tag, ], paste0("tables/11.基因相关_", tag, ".txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

## merged 上 ADC vs Control 伪时间分布位移检验
load("data/Seurat.Pseudotime.cd4merged.Rdata")
wt <- wilcox.test(Pseudotime ~ Type, data = pt_out)
cat("\n=== merged: ADC vs Control pseudotime Wilcoxon p =", signif(wt$p.value, 3), "===\n")
print(sh)
cat("\n=== DONE ===\n")
