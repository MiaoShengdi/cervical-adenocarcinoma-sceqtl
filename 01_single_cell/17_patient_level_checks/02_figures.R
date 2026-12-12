## --------------------------------------------------------------

## 02.figures.R —— 读取 01 脚本输出表，出患者级图（PDF 矢量 + 300dpi PNG）
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
workDir <- "E:/宫颈腺癌sceqtl/4.腺癌单细胞数据T细胞细化分析"
setwd(workDir)
OUT <- "18.患者级PRMT2核查"

pat  <- read.table(file.path(OUT,"tables","01.患者×亚群_PRMT2与程序评分.txt"),
                   header=TRUE, sep="\t", stringsAsFactors=FALSE)
comp <- read.table(file.path(OUT,"tables","02.患者_Treg与耗竭CD8构成.txt"),
                   header=TRUE, sep="\t", stringsAsFactors=FALSE)
eff  <- read.table(file.path(OUT,"tables","03.亚群_ADC_vs_Control_效应量CI.txt"),
                   header=TRUE, sep="\t", stringsAsFactors=FALSE)
assoc<- read.table(file.path(OUT,"tables","04.亚群内_PRMT2与程序评分_患者级关联.txt"),
                   header=TRUE, sep="\t", stringsAsFactors=FALSE)

tsub_levels <- c("CD4_M","Treg","CD8_EM","CD8_ET",
                 "CD8_cytotoxic","CD8_M","CD8_exhausted")
pat$Tsub <- factor(pat$Tsub, levels=tsub_levels)
eff$scope <- factor(eff$scope, levels=c("ALL",tsub_levels))
assoc$Tsub <- factor(assoc$Tsub, levels=tsub_levels)

pat$short <- sub("^(Treat|Control)\\.", "", pat$patient)
comp$short <- sub("^(Treat|Control)\\.", "", comp$patient)
pat$short <- factor(pat$short, levels=unique(pat[order(pat$group,pat$patient),"short"]))
comp$short<- factor(comp$short, levels=unique(comp[order(comp$group,comp$patient),"short"]))

col_grp <- c(ADC="#B23A48", Control="#3D5A80")
th <- theme_bw(base_size=9) + theme(panel.grid=element_blank(),
        axis.line=element_line(linewidth=0.3), legend.position="right")

## ---------- Fig0 患者×亚群 细胞数（计数热图） ----------
p0 <- ggplot(pat, aes(short, Tsub, fill=n_cells)) +
  geom_tile(colour="white", linewidth=0.4) +
  geom_text(aes(label=n_cells), size=2.2, colour="grey15") +
  scale_fill_gradient(low="grey96", high="#7A9CC6", name="n cells") +
  labs(x=NULL, y=NULL) + th +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7))
ggsave(file.path(OUT,"figs","00.患者×亚群_细胞数.pdf"), p0, width=190/25.4, height=110/25.4)
ggsave(file.path(OUT,"figs","00.患者×亚群_细胞数.png"), p0, width=190/25.4, height=110/25.4, dpi=300, bg="white")

## ---------- Fig1 表达水平（患者×亚群） ----------
p1 <- ggplot(pat, aes(short, mean_log_expr, colour=group, size=n_cells)) +
  geom_point(alpha=0.85) +
  facet_wrap(~Tsub, ncol=4, scales="free_x") +
  scale_colour_manual(values=col_grp, name=NULL) +
  scale_size_continuous(name="n cells", range=c(1.5,4.5)) +
  labs(x=NULL, y="PRMT2 mean log-normalized expression") + th +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7))
ggsave(file.path(OUT,"figs","01.PRMT2_患者×亚群_表达水平.pdf"), p1, width=200/25.4, height=110/25.4)
ggsave(file.path(OUT,"figs","01.PRMT2_患者×亚群_表达水平.png"), p1, width=200/25.4, height=110/25.4, dpi=300, bg="white")

## ---------- Fig2 检出比例（患者×亚群） ----------
p2 <- ggplot(pat, aes(short, pct_detected, colour=group, size=n_cells)) +
  geom_point(alpha=0.85) +
  facet_wrap(~Tsub, ncol=4, scales="free_x") +
  scale_colour_manual(values=col_grp, name=NULL) +
  scale_size_continuous(name="n cells", range=c(1.5,4.5)) +
  labs(x=NULL, y="PRMT2 detection rate (%)") + th +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7))
ggsave(file.path(OUT,"figs","02.PRMT2_患者×亚群_检出比例.pdf"), p2, width=200/25.4, height=110/25.4)
ggsave(file.path(OUT,"figs","02.PRMT2_患者×亚群_检出比例.png"), p2, width=200/25.4, height=110/25.4, dpi=300, bg="white")

## ---------- Fig3 效应量森林图 ----------
e_expr <- eff[!is.na(eff$expr_diff), ]
e_pct  <- eff[!is.na(eff$pct_diff_pp), ]
e_expr$panel <- "Expression difference (ADC − Control, log expr)"
e_pct$panel   <- "Detection-rate difference (pp, ADC − Control)"
e_expr$val <- e_expr$expr_diff; e_expr$lo <- e_expr$expr_ci_lo; e_expr$hi <- e_expr$expr_ci_hi
e_pct$val  <- e_pct$pct_diff_pp; e_pct$lo <- e_pct$pct_ci_lo; e_pct$hi <- e_pct$pct_ci_hi
e_both <- rbind(e_expr[,c("scope","panel","val","lo","hi")],
                 e_pct[,c("scope","panel","val","lo","hi")])
p3 <- ggplot(e_both, aes(val, scope)) +
  geom_vline(xintercept=0, colour="grey60", linewidth=0.3) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.2, colour="grey30", linewidth=0.3) +
  geom_point(colour="grey20", size=1.8) +
  facet_wrap(~panel, ncol=2, scales="free_x") +
  labs(x=NULL, y=NULL) + th
ggsave(file.path(OUT,"figs","03.ADC_vs_Control_效应量森林图.pdf"), p3, width=180/25.4, height=120/25.4)
ggsave(file.path(OUT,"figs","03.ADC_vs_Control_效应量森林图.png"), p3, width=180/25.4, height=120/25.4, dpi=300, bg="white")

## ---------- Fig4 Treg / 耗竭 CD8 患者构成（标注分母） ----------
comp_l <- rbind(
  data.frame(short=comp$short, group=comp$group, n=comp$n_Treg,
             pct=comp$pct_Treg_allT, denom=comp$n_T_total,
             measure="Treg / all T cells"),
  data.frame(short=comp$short, group=comp$group, n=comp$n_exhausted,
             pct=comp$pct_exh_allT, denom=comp$n_T_total,
             measure="CD8_exhausted / all T cells"))
## 组内合并比例（分母 = 该组全部 T 细胞）
pool <- comp %>% group_by(group) %>%
  summarise(treg=100*sum(n_Treg)/sum(n_T_total),
            exh=100*sum(n_exhausted)/sum(n_T_total),
            n_T=sum(n_T_total), .groups="drop")
lab_treg <- pool %>% filter(group=="ADC") %>%
  mutate(txt=sprintf("ADC pooled %.1f%% (n=%d T)", treg, n_T)) %>% pull(txt)
lab_exh  <- pool %>% filter(group=="ADC") %>%
  mutate(txt=sprintf("ADC pooled %.1f%% (n=%d T)", exh, n_T)) %>% pull(txt)
lab_treg_c <- pool %>% filter(group=="Control") %>%
  mutate(txt=sprintf("Control pooled %.1f%% (n=%d T)", treg, n_T)) %>% pull(txt)
lab_exh_c  <- pool %>% filter(group=="Control") %>%
  mutate(txt=sprintf("Control pooled %.1f%% (n=%d T)", exh, n_T)) %>% pull(txt)

p4 <- ggplot(comp_l, aes(short, pct, fill=group)) +
  geom_col(width=0.7) +
  geom_text(aes(label=paste0(n,"/",denom)), vjust=-0.3, size=2.2) +
  facet_wrap(~measure, ncol=2, scales="free_y") +
  scale_fill_manual(values=col_grp, name=NULL) +
  labs(x=NULL, y="Proportion of all T cells (%)") + th +
  theme(axis.text.x=element_text(angle=45,hjust=1,size=7))
ggsave(file.path(OUT,"figs","04.Treg与耗竭CD8_患者构成.pdf"), p4, width=190/25.4, height=100/25.4)
ggsave(file.path(OUT,"figs","04.Treg与耗竭CD8_患者构成.png"), p4, width=190/25.4, height=100/25.4, dpi=300, bg="white")

## ---------- Fig5 亚群内 PRMT2 ↔ 程序评分（连续关联，不切高低） ----------
prog_map <- c(score_cytotoxic="Cytotoxic", score_activation="Activation",
              score_chronic="Chronic stimulation", score_proliferation="Proliferation")
pat$prog_cytotoxic <- pat$score_cytotoxic
assoc$program <- factor(prog_map[assoc$program],
                         levels=c("Cytotoxic","Activation","Chronic stimulation","Proliferation"))
pat_l <- tidyr::pivot_longer(pat, cols=c(score_cytotoxic,score_activation,
                              score_chronic,score_proliferation),
                             names_to="program", values_to="score")
pat_l$program <- factor(prog_map[pat_l$program],
                        levels=c("Cytotoxic","Activation","Chronic stimulation","Proliferation"))
assoc_lab <- assoc; assoc_lab$lab <- sprintf("rho=%.2f, p=%.3f",
  assoc_lab$spearman_rho, assoc_lab$spearman_p)

p5 <- ggplot(pat_l, aes(mean_log_expr, score, colour=group, size=n_cells)) +
  geom_point(alpha=0.85) +
  geom_smooth(method="lm", se=FALSE, colour="grey40", linewidth=0.4, formula=y~x) +
  geom_label(data=assoc_lab, aes(x=-Inf, y=Inf, label=lab, hjust=-0.05, vjust=1.2),
            inherit.aes=FALSE, size=2.3, colour="black", fill="white",
            label.size=0.1, label.padding=unit(0.12,"cm")) +
  facet_grid(Tsub~program, scales="free") +
  scale_colour_manual(values=col_grp, name=NULL) +
  scale_size_continuous(name="n cells", range=c(1.2,3.5)) +
  labs(x="PRMT2 mean log expression (patient × subset)", y="Program score (mean log expr)") + th
ggsave(file.path(OUT,"figs","05.PRMT2与程序评分_亚群内关联.pdf"), p5, width=220/25.4, height=250/25.4)
ggsave(file.path(OUT,"figs","05.PRMT2与程序评分_亚群内关联.png"), p5, width=220/25.4, height=250/25.4, dpi=300, bg="white")

cat("=== figures done ===\n")
