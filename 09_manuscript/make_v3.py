# --------------------------------------------------------------

# -*- coding: utf-8 -*-
"""构建 IJMS v3 稿件（EN/CN），自动编号参考文献。"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

from make_article import para, rich, add_figure, add_booktabs, add_table, set_ea
import data_v3 as D

OUT = r"E:\宫颈腺癌sceqtl\论文撰写"
TOKEN = re.compile(r"\{R:([A-Za-z0-9_,]+)\}")

def merge_tokens(text):
    """把相邻的 {R:a};{R:b} 合并成 {R:a,b}。"""
    pat = re.compile(r"\{R:([A-Za-z0-9_]+)\}(\s*[;,]\s*)\{R:([A-Za-z0-9_,]+)\}")
    while True:
        new = pat.sub(lambda m: "{R:%s,%s}" % (m.group(1), m.group(3)), text)
        if new == text:
            return text
        text = new

def number_refs(art):
    order, cache = [], {}

    def repl(m):
        keys = [k.strip() for k in m.group(1).split(",") if k.strip()]
        nums = []
        for k in keys:
            if k not in D.REFS:
                raise KeyError("unknown reference key: " + k)
            if k not in cache:
                order.append(k)
                cache[k] = len(order)
            nums.append(cache[k])
        return "[" + ",".join(str(n) for n in sorted(set(nums))) + "]"

    out = []
    for kind, text in art:
        out.append((kind, TOKEN.sub(repl, merge_tokens(text)) if isinstance(text, str) else text))
    return out, order

def count_words(art, cn=False):
    n, sec, cur = 0, {}, "front"
    for kind, key in art:
        if kind == "H1":
            cur = key
        if kind == "P":
            n += len(key) if cn else len(key.split())
            sec[cur] = sec.get(cur, 0) + (len(key) if cn else len(key.split()))
    print(("ZH chars" if cn else "EN words") + " body(1-5):", n)
    for k, v in sec.items():
        print("   %-40s %d" % (k, v))
    return n

def build(fname, cn=False):
    art_src = __import__("text_v3_zh" if cn else "text_v3_en").ART
    art, order = number_refs(art_src)
    figs = D.FIGS_ZH if cn else D.FIGS_EN
    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.top_margin = sec.bottom_margin = Cm(2.0)
    sec.left_margin = sec.right_margin = Cm(2.0)
    st = doc.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(10)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "宋体" if cn else "Times New Roman")
    st.paragraph_format.space_before = Pt(0)
    st.paragraph_format.space_after = Pt(4)
    st.paragraph_format.line_spacing = 1.15
    st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

    para(doc, "Article" if not cn else "研究论文", 9, False, WD_ALIGN_PARAGRAPH.LEFT, 0, 2, cn=cn)
    para(doc, D.TITLE_ZH if cn else D.TITLE_EN, 15, True, WD_ALIGN_PARAGRAPH.LEFT, 0, 8, cn=cn, spacing=1.1)
    para(doc, D.AUTHORS_ZH if cn else D.AUTHORS_EN, 10, False, WD_ALIGN_PARAGRAPH.LEFT, 0, 2, cn=cn)
    para(doc, D.AFFIL_ZH if cn else D.AFFIL_EN, 8.5, False, WD_ALIGN_PARAGRAPH.LEFT, 0, 2, cn=cn)
    para(doc, D.EQUAL_ZH if cn else D.EQUAL_EN, 8.5, False, WD_ALIGN_PARAGRAPH.LEFT, 0, 10, cn=cn)
    rich(doc, [("摘要：" if cn else "Abstract: ", True, False),
               (D.ABSTRACT_ZH if cn else D.ABSTRACT_EN, False, False)], 8.5, cn, after=4)
    rich(doc, [("关键词：" if cn else "Keywords: ", True, False),
               (D.KEYWORDS_ZH if cn else D.KEYWORDS_EN, False, False)], 8.5, cn, after=10)

    for kind, key in art:
        if kind == "H1":
            para(doc, key, 11.5, True, WD_ALIGN_PARAGRAPH.LEFT, 12, 4, cn=cn)
        elif kind == "H2":
            para(doc, key, 10.5, True, WD_ALIGN_PARAGRAPH.LEFT, 8, 3, cn=cn)
        elif kind == "P":
            para(doc, key, 10, False, WD_ALIGN_PARAGRAPH.JUSTIFY, 0, 4, cn=cn)
        elif kind == "FIG":
            path, cap = figs[key]
            add_figure(doc, path, cap, cn)
        elif kind == "TAB":
            if key == "tab1":
                add_booktabs(doc, D.TAB1_CAP_ZH if cn else D.TAB1_CAP,
                             D.TAB1_ZH if cn else D.TAB1, cn,
                             widths=[2.3, 3.4, 1.2, 3.0, 2.2, 1.9, 1.4])
            elif key == "tab2":
                add_table(doc, D.TAB2_CAP_ZH if cn else D.TAB2_CAP,
                          D.TAB2_ZH if cn else D.TAB2, cn,
                          widths=[2.6, 2.4, 3.4, 2.2, 1.8, 1.9])
            elif key == "tab3":
                add_table(doc, D.TAB3_CAP_ZH if cn else D.TAB3_CAP,
                          D.TAB3_ZH if cn else D.TAB3, cn,
                          widths=[1.7, 1.9, 4.1, 4.4, 1.7, 2.3])
            elif key == "mr":
                add_booktabs(doc, D.TAB3_CAP_ZH if cn else D.TAB3_CAP,
                             D.TAB3_ZH if cn else D.TAB3, cn,
                             widths=[1.7, 1.9, 4.1, 4.4, 1.7, 2.3])
        else:
            para(doc, key, 10, False, WD_ALIGN_PARAGRAPH.JUSTIFY, 0, 4, cn=cn)

    para(doc, "参考文献" if cn else "References", 11.5, True, WD_ALIGN_PARAGRAPH.LEFT, 14, 4, cn=cn)
    for i, k in enumerate(order, 1):
        p = doc.add_paragraph()
        r = p.add_run("%d. %s" % (i, D.REFS[k]))
        r.font.size = Pt(8.5)
        r.font.name = "Times New Roman"
        set_ea(r, cn)
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.left_indent = Pt(14)
        p.paragraph_format.first_line_indent = Pt(-14)

    for title, txt in (D.BACK_ZH if cn else D.BACK_EN):
        para(doc, title, 10, True, WD_ALIGN_PARAGRAPH.LEFT, 10, 2, cn=cn)
        para(doc, txt, 9, False, WD_ALIGN_PARAGRAPH.JUSTIFY, 0, 4, cn=cn)

    path = os.path.join(OUT, fname)
    doc.save(path)
    print("saved", path, "| refs:", len(order))

if __name__ == "__main__":
    from text_v3_en import ART as AE
    n = count_words(AE)
    if len(sys.argv) > 1 and sys.argv[1] == "count":
        sys.exit(0)
    build("IJMS_Article_v3_EN.docx", cn=False)
    try:
        from text_v3_zh import ART as AZ
        count_words(AZ, cn=True)
        build("IJMS_Article_v3_CN.docx", cn=True)
    except ImportError:
        print("ZH text not ready")
