# --------------------------------------------------------------

import pandas as pd, re
p = r"E:\宫颈腺癌sceqtl\图片_MDPI重绘\01_data\perturbation_long.csv"
d = pd.read_csv(p)
print(d.shape)
print(d.groupby(["unit","state","mode"]).size())

tech = re.compile(r"^(HSPA1A|HSPA1B|HSPA1L|MT-|IGKC|IGLC|IGHG|IGHA|IGHM|IGKV|IGLV|S100A9|S100A8|IGFBP7|DNAJB1)$")
def is_tech(g):
    return bool(tech.match(str(g)))

rows = []
for (u,s,m), g in d.groupby(["unit","state","mode"]):
    top = g.sort_values("Z", ascending=False).head(10)
    top_all = "; ".join(f"{r.gene}({r.Z:.2f})" for r in top.itertuples())
    g2 = g[~g.gene.apply(is_tech)]
    top2 = g2.sort_values("Z", ascending=False).head(5)
    top_msk = "; ".join(f"{r.gene}({r.Z:.2f})" for r in top2.itertuples())
    rows.append(dict(unit=u, state=s, mode=m,
                     top10_all=top_all, top5_masked=top_msk,
                     n_sig=int(g.significant.sum())))
out = pd.DataFrame(rows)
out.to_csv(r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\perturb_masked_top.csv", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 200)
print(out.to_string(index=False))
