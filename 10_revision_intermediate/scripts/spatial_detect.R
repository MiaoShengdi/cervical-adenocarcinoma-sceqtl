suppressPackageStartupMessages(library(Seurat))
bd <- "E:/宫颈腺癌sceqtl/2..空间转录组学"
x <- readRDS("C:/Users/miaos/AppData/Local/Doubao/user data/Default/.doubao/agent_mode/workspace/rev/spatial_marker_by_label.rds")
for (s in c("Control.GSM6360689","Treat.GSM6360692")) {
  e <- new.env(); load(file.path(bd, "09.空转Single", s, "ST.Rdata"), envir = e); st <- e$stData
  d <- x[[s]]
  cat("\n==", s, "assays", paste(Assays(st), collapse=","), "layers", paste(Layers(st[["Spatial"]]), collapse=","), "\n")
  cnt <- tryCatch(as.matrix(LayerData(st[["Spatial"]], layer="counts")), error=function(e) as.matrix(st[["Spatial"]]@counts))
  g <- intersect(c("CD3D","CD3E","EPCAM","KRT8","VWF","PECAM1","DCN","COL1A1"), rownames(cnt))
  m <- cnt[g, d$spot, drop=FALSE]
  df <- data.frame(top=d$top, t(m)>0)
  a <- aggregate(df[,-1], by=list(top=df$top), FUN=mean); a[,-1] <- lapply(a[,-1], function(z) round(100*z,1))
  print(a)
}
