suppressPackageStartupMessages(library(data.table))
csv <- "C:/Users/miaos/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/rev/csv"
s1 <- fread(file.path(csv, "S1_samples_QC.csv"))
s1 <- s1[grepl("^GSM", Sample) & !(`Treg % of T cells` %in% c("", "—")) & !is.na(`Treg % of T cells`)]
s1[, Treg := as.numeric(`Treg % of T cells`)]
s1[, CD8ex := as.numeric(`CD8 exhausted % of T cells`)]
cat("\n=== Wilcoxon exact ===\n")
for (v in c("Treg","CD8ex")) {
  ctrl <- s1[Group == "Control"][[v]]; adc <- s1[Group == "ADC"][[v]]
  wt <- wilcox.test(ctrl, adc, exact = TRUE)
  cat(v, ": ctrl median", median(ctrl), "range", min(ctrl), max(ctrl),
      "| ADC median", median(adc), "range", min(adc), max(adc),
      "| W =", wt$statistic, "P =", signif(wt$p.value, 4), "\n")
  adc2 <- s1[Group == "ADC" & Sample != "GSM6360688"][[v]]
  wt2 <- wilcox.test(ctrl, adc2, exact = TRUE)
  cat("   excl GSM6360688 (4 vs 5): P =", signif(wt2$p.value, 4), "\n")
  adc3 <- s1[Group == "ADC" & Dataset == "GSE197461"][[v]]
  wt3 <- wilcox.test(ctrl, adc3, exact = TRUE)
  cat("   GSE197461 only (4 vs 5): P =", signif(wt3$p.value, 4), "\n")
}

cat("\n=== Power ===\n")
N <- 222220; K <- 142/222220
se <- function(R2) 1/sqrt(N*K*(1-K)*R2)
z805 <- function(alpha) qnorm(1-alpha/2) + qnorm(0.8)
for (R2 in c(0.0400, 0.1397, 0.0376)) {  # main median, main upper decile, first-round median
  cat("R2", R2, "SE", se(R2), " OR80 nominal", exp(z805(0.05)*se(R2)),
      " OR80 BH", exp(z805(0.05/12309)*se(R2)), "\n")
  cat("   power OR=1.8 nominal:", pnorm(log(1.8)/se(R2) - qnorm(0.975)), "\n")
  cat("   power OR=3.3 at BH:", pnorm(log(3.3)/se(R2) - qnorm(1-0.05/12309/2)), "\n")
}
cat("BH threshold:", 0.05/12309, "\n")
cat("expected hits under null:", 12309*0.05, " observed 624; excess", 624-12309*0.05, "\n")

cat("\n=== T/NK subset nominal counts (S7) ===\n")
s7 <- fread(file.path(csv, "S7_MR_all.csv"))
tnk <- c("CD4 naive/central memory","CD4 effector memory","CD4 SOX4","CD8 naive/central memory",
         "CD8 effector (ET)","CD8 S100B","Natural killer cell","NK recruiting")
cat("cell types in S7:\n"); print(unique(s7$`Cell type`))
s7t <- s7[`Cell type` %in% tnk]
cat("T/NK rows:", nrow(s7t), " nominal:", sum(s7t$P < 0.05), " genes nominal>=1:", uniqueN(s7t[P<0.05]$Gene), "\n")
cnt <- s7t[, .(nsub = sum(P < 0.05)), by = Gene]
cat("genes nominal in >=3 subsets:", cnt[nsub >= 3, .N], "\n")
print(cnt[Gene %in% c("PRMT2","CMTM8","SERPINB6")])
cat("top genes by nsub:\n"); print(head(cnt[order(-nsub)], 12))
print(s7t[Gene %in% c("PRMT2","CMTM8","SERPINB6") & P < 0.05, .(Gene, `Cell type`, P, q=`q (BH)`)])

cat("\n=== MHC flags ===\n")
mhc <- c("HLA-DOB","ZBTB9","HCG27","POU5F1","HLA-G","ATP6V1G2","SLC44A4","C6orf25","NRM")
m7 <- s7[Gene %in% mhc]
cat("S7 rows in MHC genes:", nrow(m7), " nominal:", sum(m7$P<0.05), "\n")
print(m7[order(P)][1:15, .(Gene, `Cell type`, P, `q (BH)`)])
cat("non-MHC nominal:", sum(s7[!Gene %in% mhc]$P<0.05), " total:", sum(s7$P<0.05), "\n")

cat("\n=== 3 extra squamous exposures ===\n")
s4 <- fread(file.path(csv, "S4_squamous.csv"))
extra <- fsetdiff(s4[, .(Gene, `Cell type`)], s7[, .(Gene, `Cell type`)])
print(extra)
print(s4[Gene %in% extra$Gene][order(Gene)])
print(fread(file.path(csv, "S8_instruments.csv"))[Gene %in% c("CES1","NDUFA6")][, .(SNP, Gene, `Cell type`, `Used in MR`)])