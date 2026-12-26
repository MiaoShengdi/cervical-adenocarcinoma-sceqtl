x <- readRDS("C:/Users/miaos/AppData/Local/Doubao/user data/Default/.doubao/agent_mode/workspace/rev/spatial_marker_by_label.rds")
for (n in names(x)) {
  d <- x[[n]]
  cat("\n==", n, "n spots", nrow(d), "\n")
  tb <- table(d$top); print(round(100*tb/nrow(d), 1))
  for (v in c("VWF","PECAM1","DCN","COL1A1","KDR","CLDN5","CD3D","CD3E","EPCAM","KRT8","JCHAIN","CD68")) {
    cat(sprintf("%-8s by top label: %s\n", v, paste(names(tapply(d[[v]], d$top, mean)), round(tapply(d[[v]], d$top, mean), 2), sep="=", collapse="; ")))
  }
  cat("top score median by label:\n"); print(round(tapply(d$topv, d$top, median), 2))
}