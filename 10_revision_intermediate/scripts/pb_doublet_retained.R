suppressPackageStartupMessages(library(Seurat))
load("E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析/data/Seurat.Tsub.Rdata")
genes <- c("PRMT2","CMTM8","SERPINB6","CFL2","COL18A1","SLC44A4","ATP6V1G2","HLA-G")
md <- t_sub@meta.data
md$donor <- sub("_.*$", "", md$orig.ident)
expr <- as.matrix(LayerData(t_sub, assay="RNA", layer="data")[genes, , drop=FALSE])
res <- list()
for (g in genes) for (s in levels(factor(md$Tsub))) {
  idx <- md$Tsub == s
  d <- md$donor[idx]; x <- expr[g, idx]
  m <- tapply(x, d, mean)
  grp <- ifelse(grepl("Control", names(m)), "Control", "ADC")
  a <- m[grp=="Control"]; b <- m[grp=="ADC"]
  p <- suppressWarnings(wilcox.test(b, a, exact=TRUE)$p.value)
  res[[length(res)+1]] <- data.frame(gene=g, subset=s, delta=mean(b)-mean(a), p=p,
      n_ctrl=length(a), n_adc=length(b), min_cells=min(table(d)), n_cells=sum(idx), stringsAsFactors=FALSE)
}
out <- do.call(rbind, res)
out$FDR <- p.adjust(out$p, method="BH")
out <- out[order(out$gene, out$subset), ]
write.csv(out, "C:/Users/miaos/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/rev/pseudobulk_doublet_retained_recomputed.csv", row.names=FALSE)
print(subset(out, gene=="PRMT2")[,c("subset","delta","p","FDR","min_cells")], digits=4)


