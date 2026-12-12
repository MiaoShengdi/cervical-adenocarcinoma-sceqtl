## --------------------------------------------------------------

## 06.扰动方案登记_v1.R  —— 虚拟扰动预设登记表（跑扰动前冻结，避免事后挑群）
## 方法：做法乙 —— ADC / Control 在同一亚群内各自独立建 GRN，分别虚拟扰动，比较两组扰动 Z-score
## 输出：
##   - 06.扰动方案登记_v1.txt / .csv   基因 × 扰动亚群预设表
##   - figs/06.扰动方案矩阵.png    方案矩阵图

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr); library(scales)
})

workDir <- "E:/宫颈腺癌sceqtl/腺癌单细胞数据T细胞细化分析"
setwd(workDir)
load("data/Seurat.Tsub.Rdata")

## ---- 1. 亚群 × 分组细胞数 ----
meta <- t_sub@meta.data
sub_count <- as.data.frame.matrix(table(meta$Tsub, meta$Sample))
sub_count$n_total <- rowSums(sub_count)

## ---- 2. 候选基因在各亚群 × 分组的表达率 ----
cand <- c("PRMT2", "CMTM8", "SERPINB6")
cand <- cand[cand %in% rownames(t_sub)]
expr <- GetAssayData(t_sub, assay = "RNA", layer = "data")[cand, , drop = FALSE]
tsub <- as.character(meta$Tsub); samp <- as.character(meta$Sample)

expr_stat <- do.call(rbind, lapply(cand, function(g) {
  v <- expr[g, ]
  do.call(rbind, lapply(unique(tsub), function(ts) {
    ix <- tsub == ts
    data.frame(gene = g, Tsub = ts,
               pct = round(mean(v[ix] > 0) * 100, 2),
               pct_ADC = round(mean(v[ix & samp == "ADC"] > 0) * 100, 2),
               pct_Control = round(mean(v[ix & samp == "Control"] > 0) * 100, 2))
  }))
}))

## ---- 3. 预设扰动方案（role: main / secondary / exclude）----
plan <- data.frame(
  gene = c("PRMT2", "PRMT2", "PRMT2", "PRMT2",
           "CMTM8", "CMTM8", "CMTM8", "CMTM8", "CMTM8",
           "SERPINB6"),
  role = c("main", "secondary", "secondary", "exclude",
           "main", "secondary", "exclude", "exclude", "exclude",
           "backup"),
  Tsub = c("CD4_M", "CD8_cytotoxic", "CD8_ET", "CD8_exhausted",
           "CD4_M", "CD8_M", "CD8_cytotoxic", "CD8_ET", "CD8_exhausted",
           "CD8_cytotoxic"),
  stringsAsFactors = FALSE
)

plan <- plan %>%
  left_join(sub_count %>% mutate(Tsub = rownames(.)), by = "Tsub") %>%
  left_join(expr_stat, by = c("gene", "Tsub")) %>%
  mutate(
    mr_hit = c("cd4et+cd4nc", "cd4et+cd4nc", "cd4et+cd4nc", "cd4et+cd4nc",
               "cd4nc+cd8nc+cd4et", "cd4nc+cd8nc+cd4et",
               "cd4nc+cd8nc+cd4et", "cd4nc+cd8nc+cd4et",
               "cd4nc+cd8nc+cd4et", "cd8nc"),
    network_note = case_when(
      role == "main"       ~ "main network: MR-aligned subset + expression peak",
      role == "secondary" & gene == "CMTM8" ~
        "secondary: small subset (ADC n=364); lower network stability",
      role == "secondary"  ~ "secondary network: feasible expression, control contrast",
      role == "backup"     ~ "backup: run after A; MR-to-subset mapping inconsistent",
      role == "exclude" & Tsub == "CD8_exhausted" ~
        "Control n=38, network not viable per group",
      role == "exclude" & gene == "CMTM8" ~
        "pct <2% or zero; near-isolated node",
      TRUE ~ "not selected"
    )
  ) %>%
  arrange(gene, factor(role, levels = c("main", "secondary", "backup", "exclude")))

write.table(plan, "tables/06.扰动方案登记_v1.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)
write.csv(plan, "tables/06.扰动方案登记_v1.csv", row.names = FALSE)

cat("\n=== perturbation plan ===\n")
print(plan[, c("gene", "role", "Tsub", "ADC", "Control", "n_total",
               "pct", "pct_ADC", "pct_Control")], row.names = FALSE)

## ---- 4. 方案矩阵图：基因 × 亚群，颜色表角色，格内写细胞数/表达率 ----
tsub_levels <- c("CD4_M", "Treg", "CD8_EM", "CD8_ET",
                 "CD8_cytotoxic", "CD8_M", "CD8_exhausted")
plot_df <- plan %>%
  mutate(Tsub = factor(Tsub, levels = tsub_levels),
         label = paste0("n=", n_total, "\n", pct, "%"),
         role = factor(role, levels = c("main", "secondary", "backup", "exclude")))

pal <- c(main = "#D7263D", secondary = "#F46036",
         backup = "#E9C46A", exclude = "#B8B8B8")

p <- ggplot(plot_df, aes(x = Tsub, y = gene, fill = role)) +
  geom_tile(colour = "white", linewidth = 1.2) +
  geom_text(aes(label = label), size = 2.8, colour = "white") +
  scale_fill_manual(values = pal, breaks = c("main", "secondary", "backup", "exclude"),
                    labels = c("main", "secondary", "backup", "exclude")) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, fill = NULL)

ggsave("figs/06.扰动方案矩阵.pdf", p, width = 170 / 25.4, height = 90 / 25.4)
ggsave("figs/06.扰动方案矩阵.png", p, width = 170 / 25.4, height = 90 / 25.4,
       dpi = 300, bg = "white")

cat("\n=== DONE ===\n")
