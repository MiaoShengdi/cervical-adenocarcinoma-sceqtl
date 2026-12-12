## --------------------------------------------------------------

## 06.GSE44001_probe.R — 检查 GSE44001 矩阵结构与 PRMT2 探针
dir <- "E:/宫颈腺癌sceqtl/6.TCGA_PRMT2验证"
f <- file.path(dir, "data", "external", "GSE44001_series_matrix.txt.gz")

ln <- readLines(gzfile(f), n = 200)
begin <- grep("^!series_matrix_table_begin", ln)
hdr <- strsplit(ln[begin + 1], "\t")[[1]]
message("ncol=", length(hdr), " head: ", paste(head(hdr, 3), collapse=","))

## 读表达矩阵
expr <- read.table(gzfile(f), sep = "\t", header = TRUE, row.names = 1,
                   skip = begin, comment.char = "", check.names = FALSE,
                   stringsAsFactors = FALSE)
message("expr dim: ", nrow(expr), " x ", ncol(expr))
message("rownames head: ", paste(head(rownames(expr)), collapse = ", "))
hit <- grep("PRMT2", rownames(expr), ignore.case = TRUE)
message("PRMT2 rows in rownames: ", length(hit))
if (length(hit) > 0) message(rownames(expr)[hit])
