## --------------------------------------------------------------

## 05.priority.R  —— Layer 3：候选基因优先级评分与分层
## 输入：
##   - 腺癌共定位/T细胞显著基因.csv  MR+coloc 命中表
##   - Seurat.Tsub.Rdata            单细胞表达核查
## 输出：
##   - 05.候选基因_优先级评分表.txt         评分长表（证据 × 分层）
##   - figs/05.候选基因优先级排序.png     评分汇总条形图

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr); library(scales)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Tsub.Rdata")

## ---- 1. 读 coloc 表，按基因汇总命中亚群数 / 最高 PPH4 ----
coloc <- read.table("E:/宫颈腺癌sceqtl/共定位fixed/腺癌共定位/T细胞显著基因.csv",
                    header = TRUE, sep = ",", quote = "\"",
                    stringsAsFactors = FALSE)
coloc_sum <- coloc %>%
  group_by(Symbol) %>%
  summarise(hit_n = n(),
            hits = paste(Cell, collapse = "+"),
            PPH4_max = round(max(PP.H4), 3),
            .groups = "drop")

## ---- 2. 单细胞整体表达率 + 最高表达亚群 ----
cand <- unique(coloc$Symbol)
cand <- cand[cand %in% rownames(t_sub)]
expr <- GetAssayData(t_sub, assay = "RNA", layer = "data")[cand, , drop = FALSE]
tsub <- as.character(t_sub$Tsub)

expr_rows <- lapply(cand, function(g) {
  v <- expr[g, ]
  overall <- round(mean(v > 0) * 100, 2)
  by <- split(seq_along(v), tsub)
  pct <- sapply(by, function(ix) mean(v[ix] > 0) * 100)
  top <- names(which.max(pct))
  data.frame(gene = g, overall_pct = overall,
             top_tsub = top, top_pct = round(max(pct), 2))
})
expr_df <- do.call(rbind, expr_rows)

## ---- 3. 合并 + 分层规则 ----
df <- merge(coloc_sum, expr_df, by.x = "Symbol", by.y = "gene", all.x = TRUE)

## 编码类型（A2M-AS1 / HCG27 为 lncRNA，其余蛋白编码）
df$biotype <- ifelse(grepl("AS1$|^HCG27$", df$Symbol), "lncRNA", "protein_coding")

## 亚群对齐映射（OneK1K → 本数据 Tsub）
align_map <- list(
  cd4et = "CD4_M", cd4nc = "CD4_M",
  cd8nc = "CD8_M", cd8s100b = "CD8_M",
  cd8et = "CD8_ET/CD8_EM"
)
df$aligned_tsub <- sapply(strsplit(df$hits, "\\+"), function(h)
  paste(unique(unname(align_map[h])), collapse = "/"))

## 分层：
##  A：蛋白编码 + 命中≥2 或整体表达率≥10% + PPH4≥0.60 + 对齐成立
##  B：蛋白编码 + 单命中 + 表达率 5–10% + 对齐基本成立（备选）
##  C：蛋白编码 + 表达率偏低（2–5%）或证据面窄，降权不进首轮扰动
##  X：不表达（<2%）/ lncRNA / PPH4<0.55，剔除
df <- df %>%
  mutate(tier = case_when(
    biotype == "lncRNA"                       ~ "X",
    PPH4_max < 0.55                           ~ "X",
    !is.na(overall_pct) & overall_pct < 2     ~ "X",
    (hit_n >= 2 | (!is.na(overall_pct) & overall_pct >= 10)) &
      PPH4_max >= 0.60                        ~ "A",
    !is.na(overall_pct) & overall_pct >= 5 &
      PPH4_max >= 0.60                        ~ "B",
    TRUE                                      ~ "C"
  ))

## 简注
notes <- c(
  PRMT2 = "广谱表达，cytotoxic/CD4_M/CD8_M 主峰；MR 命中 CD4 侧，对齐 CD4_M",
  CMTM8 = "唯一跨 3 亚群重复命中；CD4_M 主峰，其余亚群低表达",
  SERPINB6 = "cytotoxic 主峰；MR 命中 cd8nc，与 CD8_M 对齐偏弱，备选",
  CFL2 = "低水平散在，骨架蛋白，证据面窄",
  COL18A1 = "全群低表达，细胞外基质胶原",
  ATP6V1G2 = "T 细胞内近不表达，网络无节点",
  SLC44A4 = "T 细胞内近不表达",
  `A2M-AS1` = "lncRNA，非蛋白编码",
  HCG27 = "lncRNA，HLA 区非编码",
  `HLA-G` = "PPH4 0.309 共定位弱，且近不表达"
)
df$note <- notes[df$Symbol]

df <- df[order(factor(df$tier, levels = c("A", "B", "C", "X")),
               -df$hit_n, -df$PPH4_max), ]
write.table(df, "tables/05.候选基因_优先级评分表.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)

cat("\n=== priority table ===\n")
print(df, row.names = FALSE)

## ---- 4. 评分汇总条形图（A/B 候选）----
ab <- df[df$tier %in% c("A", "B"), ]
ab$Symbol <- factor(ab$Symbol, levels = ab$Symbol)
p <- ggplot(ab, aes(x = reorder(Symbol, -hit_n), y = overall_pct, fill = tier)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = paste0(overall_pct, "%")), vjust = -0.3, size = 3) +
  scale_fill_manual(values = c(A = "#D7263D", B = "#F46036")) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(linewidth = 0.3)) +
  labs(x = NULL, y = "T-cell expression (%)", fill = "Tier")
ggsave("figs/05.候选基因优先级排序.pdf", p, width = 120 / 25.4, height = 90 / 25.4)
ggsave("figs/05.候选基因优先级排序.png", p, width = 120 / 25.4, height = 90 / 25.4,
       dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
