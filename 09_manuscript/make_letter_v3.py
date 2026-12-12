# --------------------------------------------------------------

# -*- coding: utf-8 -*-
"""生成中文逐条答复信（对照模拟审稿意见）。"""
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

OUT = r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\答复_逐条修改说明_v3.docx"

ITEMS = [
 ("P0-1 孟德尔随机化脚本存在结局侧 P 值过滤，导致单变异 Wald 比在构造上不可能显著",
  "已核对并确认：原脚本 drugGene07.MR.R 中 dat=dat[dat$pval.outcome>0.05,] 一行把结局 P 值大于 0.05 的记录保留下来，"
  "而单变异 Wald 比的 Z 值正是结局 GWAS 的 Z，等于人为剔除了全部可显著者。该行已删除，改为按 rsID 手工对齐等位基因并加 "
  "Steiger 方向性检验。重跑后得到 12,309 个基因–细胞估计，名义显著 714 个（5.8%，期望 615.5），λGC = 1.084，"
  "FDR 显著 9 个。全部估计列于表 S2，敏感性分析（1,053 个工具变量≥3 的估计，含 MR-Egger 与 Cochran Q）列于表 S3。",
  "方法 2.4；结果 3.2–3.3；表 1、表 S2、表 S3"),

 ("P0-2 共定位数值存疑，PP.H4 0.6 以上不可信",
  "复核后确认原计算有两处错误：一是 coloc.abf 未显式传入病例比例 s（默认 0.5），二是区间按基因组位置而非 rsID 定义，"
  "使 GRCh37/GRCh38 混用。现按 rsID 匹配、显式给出 eQTL N=982、GWAS N=222,220、s=142/222,220、MAF 取自 OneK1K，"
  "对 28 个基因–细胞对重算：PP.H4 介于 0.001 与 0.165，PP.H1（仅 eQTL 有信号）在 27/28 对中为 0.79–0.92。"
  "同一区间的 GWAS 最小 P 为 0.010–0.059，最大 |z| 2.6，即疾病侧本无信号。新旧两版结果并列于表 S4，正文只使用校正值。"
  "此前“三层证据一致”的表述已全部撤除。",
  "方法 2.5；结果 3.4；图 3；表 S4"),

 ("P0-3 所谓“应激模块”实为解离与核糖体等技术信号",
  "接受。屏蔽热休克/DNAJ、线粒体、核糖体（RP[SL]）与免疫球蛋白（IG[HKL]）四类基因后重排：U1、U3 的前十位靶标 9/10 为技术基因，"
  "U4、U5 为 6/10，U2 为 2/10；屏蔽后仅 U2（CD8 效应记忆中的 PRMT2 网络）保留可解释靶标 GPR183（Z=4.08）与 EOMES（Z=3.95）。"
  "标题、摘要与结论中的“应激模块”已删除，扰动部分降级为探索性分析并报告屏蔽后结果。同时，方法 2.9 现分别说明"
  "虚拟敲除（目标基因出边置零）与虚拟过表达（出边×3，用于 CMTM8 这类低检出率节点）两种模式的实现，并给出建网参数。",
  "方法 2.9；结果 3.6；图 5；讨论第五段"),

 ("P0-4 研究空白描述失实，未引用同资源同终点的既有工作",
  "已改正。引言现明确引用：Li 等 2024（Int J Cancer，同一 OneK1K 资源、宫颈癌整体终点、26 个 FDR 基因、10 个共定位位点）、"
  "Peng 等 2024（eLife，11 例 ADC 与 4 例 SCC 单细胞）、Wei 等 2025（Commun Biol，ADC 与 SCC 的空间差异）、"
  "Guo 等 2023（Clin Transl Med，GSE208653/GSE208654 原始研究）。本研究定位改为“ADC 亚型特异的延伸 + 组织层面核查”，"
  "并在讨论中解释为何我们只有 9 个 FDR、0 个共定位（终点病例数、分析单元、共定位设置三方面差异）。",
  "引言第 2、4 段；讨论第二段"),

 ("P1-5 摘要不符合期刊模板，且结论口气过满",
  "按审稿给出的 193 词模板重写：背景一句、方法两句、结果四句（含 12,309/714/5.8%/λGC/9 个 FDR、PP.H4≤0.17、P≥0.067）、"
  "结论一句明确为 hypothesis-generating。摘要不再出现“causal”“validated target”等表述。",
  "摘要；结论"),

 ("P1-6 主表信息不足，缺 F、Q、Egger，q 列占位",
  "表 1 只保留 9 个通过 FDR 的基因–细胞对，列改为 Gene / Cell type / nSNP / OR (95% CI) / P / q / F；"
  "Egger 截距、Cochran Q 与 I² 全部移入表 S3；表 3 改为三个候选基因在三层证据（MR、伪聚合、共定位）的横向对照。",
  "表 1、表 3、表 S3"),

 ("P1-7 全文数字前后不一致（约 18 处）",
  "已建立唯一口径并全文替换：19,033 个变异 / 11,576 个基因–细胞暴露 / 17,561 个保留配对 / 12,309 个估计 / "
  "714 个名义（5.8%）/ 9 个 FDR / 28 个共定位对 / 62,579 个细胞 / 24,473 个 T 细胞 / PP.H4 ≤ 0.165 / "
  "最小表达 P = 0.067。所有旧数字（10,212、3,993 词版、0.67 等）已从正文、图注与表中清除。",
  "全文；图 1A、图 3D 的文字同步更新"),

 ("P1-8 SERPINB6 与 SERPINB9 混用",
  "已更正。SERPINB6（chr6:2,948,393–2,972,090）与 SERPINB9（chr6:2,887,500–2,903,514）在文中分开表述："
  "候选基因为 SERPINB6；SERPINB9 作为同族旁证单独列出其共定位值（0.059–0.109），不再与 SERPINB6 合并叙述。",
  "结果 3.3–3.4；图 3B 基因轨道已同时标注 SERPINB9 与 SERPINB6"),

 ("P1-9 “跨 ancestry”表述不成立",
  "已删除。暴露为欧洲裔（OneK1K，982 人），结局为芬兰裔（FinnGen R12），二者不构成跨人群推断；"
  "文中仅说明两样本无重叠、无需重叠校正，并在局限中说明结果不可外推到其他 ancestry。",
  "方法 2.2–2.3；讨论局限段"),

 ("P1-10 标题与结论需与证据强度匹配",
  "标题改为“Genetically Predicted T-Cell Gene Expression and Cervical Adenocarcinoma: A Hypothesis-Generating "
  "Multi-Omics Screen”；结论改为“产出假设清单而非靶点集合”，并新增三条方法学建议。",
  "标题；结论"),

 ("P1-11 伦理、知情同意、数据可得性、AI 使用与 STROBE-MR 缺失",
  "已补：伦理审查声明与知情同意声明（仅用公开去标识数据）、数据可得性（FinnGen R12、OneK1K、GSE208653/GSE208654/GSE197461、"
  "GitHub 代码）、生成式 AI 使用声明（豆包 2.1 润色、Kimi K3.1 Pro 起草与调试脚本，作者核验）、"
  "STROBE-MR 清单（表 S1），并在方法 2.1 说明确认性与探索性分析的界线。",
  "文末声明；表 S1"),

 ("P1-12 未引用三个数据集的原始研究",
  "已补引：GSE208653/GSE208654 → Guo 等 2023 Clin Transl Med 13:e1219；GSE197461 在数据可得性中给出编号并在方法说明来源；"
  "OneK1K → Yazar 等 2022 Science；FinnGen R12 → Kurki 等 2023 Nature。",
  "引言；方法 2.6；数据可得性"),

 ("P1-13 空间转录组图不符合“组织学底图 + 位点组成”的要求",
  "已按附件 Pie_Control_vs_Treat_hae.png 的画法重绘：H&E 底图（预混白以保留灰度）、每个 Visium 位点绘六谱系饼图、"
  "两切片共用一套图例，置于图 1C/D；谱系由 10 类合并为 T / 恶性上皮 / 上皮 / 间质 / 血管 / 其他免疫。"
  "因每组仅 1 张切片，正文明确说明不作组间推断。",
  "图 1C/D；方法 2.8；结果 3.1"),

 ("P1-14 方法占比过少、复现信息不足",
  "方法扩至约 1,480 词（全文 4,415 词），逐项给出：工具变量筛选参数（P<5×10⁻⁶、±1 Mb、r²<0.01、F>10、F 与 R² 分布）、"
  "等位基因对齐计数与歧义剔除、Steiger 与敏感性分析口径、coloc 先验与 N/s/MAF、单细胞 QC 与整合、伪聚合设计及其功效上限、"
  "空间反卷积来源、虚拟扰动的敲除与过表达两种模式及其网络参数（每网 500 个细胞、10 个网络、K=3、"
  "出边置零与出边×3 的区别）、屏蔽规则、软件版本与代码地址。",
  "第 2 章全章；表 S1、S6、S7"),

 ("P1-15 讨论重复描述结果、顺序不当、表述过满",
  "讨论重写为七段：主要发现与设计空间、与既有工作的对照、共定位失败的统计学解释、三个基因的功能注释与限度、"
  "组织数据的稳健与微弱之处、网络方法的一般性问题、局限与所需数据。结果数字只在必要处出现一次，不再整段复述。",
  "第 4 章"),
]

NOTES = [
 ("未采纳：SuSiE-coloc 多因果变异扩展",
  "每个检验区间至多含一个可信 eQTL 信号，且 142 例结局不支持精细定位；已在方法 2.5 说明理由，并在讨论指出其前提是疾病侧先有信号。"),
 ("未采纳：加做鳞癌对照终点",
  "可作为下一步（C3_CERVIX_SQUAM_EXALLC，232 例），但会改变本文“ADC 特异”的定位与篇幅，需与编辑沟通后再定。"),
 ("待定：代码公开方式",
  "现表述为：同源鳞癌项目脚本（含同一补丁版扰动程序）存于 GitHub（yyyyyyyyLLLL），腺癌脚本可向通讯作者索取并在发表前"
  "存入同一仓库。建议投稿前把腺癌脚本推入该仓库，或将两者一起打包为匿名 Zenodo 镜像，接收后转正式仓库。"),
]

def para(doc, text, size=10.5, bold=False, after=6, indent=0.0, cn=True):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.font.size = Pt(size)
    r.bold = bold
    r.font.name = "Times New Roman"
    r._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), "宋体")
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.line_spacing = 1.25
    if indent:
        p.paragraph_format.first_line_indent = Cm(indent)

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
sec.top_margin = sec.bottom_margin = Cm(2.2)
sec.left_margin = sec.right_margin = Cm(2.2)

para(doc, "答复与修改说明", 16, True, after=4)
para(doc, "稿件：Genetically Predicted T-Cell Gene Expression and Cervical Adenocarcinoma: "
          "A Hypothesis-Generating Multi-Omics Screen（IJMS 投稿，Article）", 9.5, False, after=2)
para(doc, "说明：以下按模拟审稿意见的 15 项逐一回复。凡涉及数值的条目，均以重算结果为准；"
          "与旧稿不一致处已在文中统一，并在表 S2–S4 中保留原始与校正结果，便于核对。", 10, False, after=14)

for i, (title, reply, where) in enumerate(ITEMS, 1):
    para(doc, "%d. %s" % (i, title), 10.5, True, after=3)
    para(doc, "回复：" + reply, 10, False, after=2, indent=0.0)
    para(doc, "修改位置：" + where, 9, False, after=12)

para(doc, "附：未采纳与待定事项", 11, True, after=4)
for t, r in NOTES:
    para(doc, t, 10, True, after=2)
    para(doc, r, 9.5, False, after=10)

doc.save(OUT)
print("saved", OUT)
