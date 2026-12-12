## --------------------------------------------------------------

## ============================================================
## sceQTL14.forest_Tcell.R
## 与 sceQTL14.forest.R 同一套设定，只做一件事：
##   只保留 id 属于 T 细胞的暴露（cd4nc / cd4et / cd8nc / cd8et / cd8s100b）
## 输入：sig.MRresult.csv
## 输出：sig.MRresult_Tcell.csv + forest_Tcell.pdf + forest_Tcell.png（自动裁边）
## 说明：NK（nk）按谱系不属 T 细胞，默认剔除；
##       若要一并保留，把 "nk" 加进 keep_ids 即可。
## ============================================================

library(tidyr)
library(dplyr)
library(grid)
library(readr)
library(forestploter)

mrFile <- "sig.MRresult.csv"
setwd("E:/宫颈腺癌sceqtl/3.sceqtl/3.forest")

keep_ids <- c("cd4nc", "cd4et", "cd8nc", "cd8et", "cd8s100b")   # T 细胞各亚群

data <- read.csv(mrFile, header = T, sep = ",", check.names = F)
data <- data %>% separate(col = exposure, into = c("id", "Cell", "Gene"),
                         sep = "__", remove = FALSE)

cat("原始行数:", nrow(data), "\n")
print(table(data$id))

data <- data[data$id %in% keep_ids, ]
cat("只保留 T 细胞后行数:", nrow(data), "\n")

write.csv(data, "sig.MRresult_Tcell.csv", row.names = FALSE)

data$method <- ifelse(data$method == "Inverse variance weighted", "IVW", data$method)
data <- data[order(data$id), ]
lineVec <- cumsum(c(1, table(data[,"exposure"])))

data$' ' <- paste(rep(" ", 10), collapse = " ")
data$'OR(95% CI)' <- ifelse(is.na(data$or), "",
                            sprintf("%.3f (%.3f to %.3f)", data$or, data$or_lci95, data$or_uci95))
data$pval <- ifelse(data$pval < 0.001, "<0.001", sprintf("%.3f", data$pval))
data$PPH4 <- ifelse(is.na(data$PPH4) | data$PPH4 == "", "",
                    sprintf("%.3f", as.numeric(data$PPH4)))
data$exposure <- ifelse(is.na(data$exposure), "", data$exposure)
data$nsnp <- ifelse(is.na(data$nsnp), "", data$nsnp)

tm <- forest_theme(base_size = 18,
                   ci_pch = 16, ci_lty = 1, ci_lwd = 1.5, ci_col = "black", ci_Theight = 0.2,
                   refline_gp = gpar(lty = "dashed", lwd = 1, col = "grey20"),
                   xaxis_gp = gpar(fontsize = 12, lwd = 1, cex = 1),
                   footnote_gp = gpar(fontsize = 16, cex = 0.6, col = "blue"))

plot <- forestploter::forest(data[, c("id","Cell","Gene","nsnp","method","pval","PPH4"," ","OR(95% CI)")],
                             est = data$or,
                             lower = data$or_lci95,
                             upper = data$or_uci95,
                             ci_column = 8,
                             ref_line = 1,
                             xlim = c(0, 2.5),
                             ticks_at = c(0, 0.5, 1, 1.5, 2),
                             theme = tm)

boxcolor <- c("#4DBBD5","#E64B35","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC0000","#7E6148")
risk <- ifelse(data$or > 1, 2, 1)
boxcolor <- boxcolor[risk]
for (i in 1:nrow(data)) {
  plot <- edit_plot(plot, col = 8, row = i, which = "ci",
                    gp = gpar(fill = boxcolor[i], fontsize = 25))
}

pos_bold_pval <- which(as.numeric(gsub('<', "", data$pval)) < 0.05)
if (length(pos_bold_pval) > 0) {
  for (i in pos_bold_pval) {
    plot <- edit_plot(plot, col = 6, row = i, which = "text", gp = gpar(fontface = "bold"))
  }
}

## PP.H4 高亮（与原脚本一致）
pph4_threshold <- 0.6
hl_fill     <- "#E64B35"
hl_lwd      <- 3
hl_fontface <- "bold"

pos_pph4 <- which(as.numeric(data$PPH4) >= pph4_threshold)
cat("PP.H4 >= ", pph4_threshold, " 的高亮候选基因行数:", length(pos_pph4), "\n")

if (length(pos_pph4) > 0) {
  for (i in pos_pph4) {
    plot <- edit_plot(plot, col = 8, row = i, which = "ci",
                      gp = gpar(fill = hl_fill, lwd = hl_lwd, fontsize = 25))
  }
}

plot <- add_border(plot, part = "header", row = 1, where = "top", gp = gpar(lwd = 2))
plot <- add_border(plot, part = "header", row = lineVec, gp = gpar(lwd = 1))
plot <- add_border(plot, part = "body", row = 1:nrow(data),
                   gp = gpar(lwd = 0.4, col = "grey85"))
plot <- edit_plot(plot, col = 1:ncol(data), row = 1:nrow(data), which = "text",
                  gp = gpar(fontsize = 12))
plot <- edit_plot(plot, col = 1:ncol(data), which = "text", hjust = unit(0.5, "npc"),
                  part = "header", x = unit(0.5, "npc"))
plot <- edit_plot(plot, col = 1:ncol(data), which = "text", hjust = unit(0.5, "npc"),
                  x = unit(0.5, "npc"))
if (length(pos_pph4) > 0) {
  for (i in pos_pph4) {
    plot <- edit_plot(plot, col = 1:ncol(data), row = i, which = "text",
                      gp = gpar(fontface = hl_fontface, fontsize = 12),
                      hjust = unit(0.5, "npc"), x = unit(0.5, "npc"))
  }
}

## 画布高度 10 英寸：15 行 + 坐标轴放得下，多出来的空白由下面的裁切去掉
pdf(file = "forest_Tcell.pdf", width = 18, height = 10)
print(plot)
dev.off()
cat(">>> saved: forest_Tcell.pdf\n")

## 同步导出 300dpi PNG，并按墨迹范围裁掉四周空白
png("forest_Tcell_raw.png", width = 18, height = 10, units = "in", res = 300, bg = "white")
print(plot)
dev.off()

img <- png::readPNG("forest_Tcell_raw.png")
if (dim(img)[3] == 4) img <- img[, , 1:3]
lum <- 0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3]
ink <- which(lum < 0.97, arr.ind = TRUE)
rr <- range(ink[, 1]); cc <- range(ink[, 2])
pad <- 45
r0 <- max(1, rr[1] - pad); r1 <- min(dim(img)[1], rr[2] + pad)
c0 <- max(1, cc[1] - pad); c1 <- min(dim(img)[2], cc[2] + pad)
sub <- img[r0:r1, c0:c1, , drop = FALSE]
png::writePNG(sub, "forest_Tcell.png", dpi = 300)
file.remove("forest_Tcell_raw.png")
cat(">>> saved: forest_Tcell.png  (", dim(sub)[2], "x", dim(sub)[1], "px )\n")
