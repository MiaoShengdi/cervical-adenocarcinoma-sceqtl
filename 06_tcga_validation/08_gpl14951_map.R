## --------------------------------------------------------------

## 16.GPL14951_probe_map.R — 从平台 SOFT 提取 ILMN 探针→Symbol 对照，落小表后删大文件
dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
soft <- file.path(dir, "data", "external", "GPL14951.soft.txt")
ln <- readLines(soft, warn = FALSE)
beg <- grep("^!platform_table_begin", ln)
hdr <- strsplit(ln[beg + 1], "\t")[[1]]
id_i <- which(hdr == "ID"); sym_i <- which(hdr == "Symbol")
rows <- ln[(beg + 2):(grep("^!platform_table_end", ln) - 1)]
spl <- strsplit(rows, "\t")
map <- data.frame(
  ID = vapply(spl, `[`, character(1), id_i),
  Symbol = vapply(spl, `[`, character(1), sym_i),
  stringsAsFactors = FALSE
)
map <- map[map$Symbol != "" & !is.na(map$Symbol), ]
write.table(map, file.path(dir, "tables", "16.GPL14951_probe_symbol_map.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("map rows: ", nrow(map))
message("PRMT2 probes: ", paste(map$ID[map$Symbol == "PRMT2"], collapse = ", "))
unlink(soft)
