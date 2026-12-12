# --------------------------------------------------------------

import pandas as pd, numpy as np
from scipy.stats import binomtest
d = pd.read_csv(r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\MR_rerun\mr_primary_steiger.csv")
rows = []
for c, g in d.groupby("CELL_TYPE"):
    n = len(g); k = int((g.pval < 0.05).sum())
    bt = binomtest(k, n, 0.05, alternative="greater")
    rows.append(dict(cell=c, n=n, n_nominal=k, pct=100*k/n,
                     binom_p=bt.pvalue,
                     med_or=np.exp(np.median(np.log(g['or']))) if 'or' in g else np.nan))
out = pd.DataFrame(rows).sort_values("pct", ascending=False)
out.to_csv(r"E:\宫颈腺癌sceqtl\图片_MDPI重绘\01_data\fig2_nominal_by_cell.csv", index=False)
pd.set_option("display.width", 200)
print(out.to_string(index=False))
print("total", out.n.sum(), out.n_nominal.sum())
