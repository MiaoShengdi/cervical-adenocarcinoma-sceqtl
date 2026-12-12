# --------------------------------------------------------------

import pandas as pd, numpy as np, os
d = pd.read_csv(r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\MR_rerun\mr_primary_steiger.csv")
d["gene"] = d.exposure.str.split("__").str[-1]
out = r"E:\宫颈腺癌sceqtl\图片_MDPI重绘\01_data"
os.makedirs(out, exist_ok=True)

# 21 个进入共定位的基因-细胞对
records = [
 ("cd4et","PRMT2"),("cd4et","CMTM8"),("cd4nc","PRMT2"),("cd4nc","CMTM8"),
 ("cd4nc","COL18A1"),("cd4nc","A2M-AS1"),("cd4nc","CFL2"),
 ("cd8nc","SERPINB6"),("cd8nc","CMTM8"),("cd8et","SLC44A4"),
 ("cd8s100b","ATP6V1G2"),("cd8s100b","HCG27"),("cd8s100b","HLA-G"),
 ("bin","TSTD1"),("bin","HSPA1B"),("bmem","TSTD1"),("bmem","ZBTB9"),
 ("nk","CHI3L2"),("nk","FAH"),("monoc","VSTM1"),("mononc","HLA-DOB"),
]
rows = []
for c, g in records:
    s = d[(d.CELL_ID == c) & (d.gene == g)]
    if s.empty:
        print("missing", c, g); continue
    r = s.iloc[0]
    rows.append(dict(cell=c, gene=g, nsnp=int(r.nsnp),
                     OR=r['or'], lci=r['or_lci'], uci=r['or_uci'],
                     P=r.pval, q=r.qval))
f = pd.DataFrame(rows)
f.to_csv(os.path.join(out, "fig2_forest21.csv"), index=False)
print(f.to_string(index=False))

# QQ
p = d.pval.values
p = p[(p > 0) & (p <= 1)]
n = len(p)
exp = -np.log10(np.arange(n, 0, -1) / (n + 1))
obs = np.sort(-np.log10(p))
lam = np.median(np.sort(p)) / 0.4549  # chi2 median / qchisq(0.5,1)
print("n:", n, "lambdaGC:", round(lam, 3), "nominal:", int((p < 0.05).sum()),
      "expected:", round(0.05 * n, 1))
pd.DataFrame({"expected": exp, "observed": obs}).to_csv(
    os.path.join(out, "fig2_qq.csv"), index=False)
