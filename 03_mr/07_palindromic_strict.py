# -*- coding: utf-8 -*-
"""严格敏感性：剔除全部回文变异后重算 MR 汇总"""
import csv, math
from pathlib import Path
from collections import defaultdict

MR = Path(r"E:\宫颈腺癌sceqtl\论文撰写\_build\section_restructure_work\final_mr")
rows = list(csv.DictReader(open(MR / "S8_harmonised_new.csv", encoding="utf-8-sig")))
print("total rows", len(rows))

def f(x):
    return float(x) if x not in ("", None, "NA") else None

grp = defaultdict(list)
for r in rows:
    if r["used"].upper() != "TRUE":
        continue
    if r["palindromic"].upper() == "TRUE":
        continue
    grp[r["id.exposure"]].append(r)

ests = []
for k, v in grp.items():
    bx = [f(r["beta.exposure"]) for r in v]
    by = [f(r["beta.outcome"]) for r in v]
    sx = [f(r["se.exposure"]) for r in v]
    sy = [f(r["se.outcome"]) for r in v]
    if any(x is None or y is None for x, y in zip(bx, by)):
        continue
    ok = [(a, b, c, d) for a, b, c, d in zip(bx, by, sx, sy) if a and b and c and d]
    if not ok:
        continue
    if len(ok) == 1:
        a, b, c, d = ok[0]
        beta = b / a
        se = math.sqrt((d ** 2) / (a ** 2) + (b ** 2 * c ** 2) / (a ** 4))
        nsnp = 1
    else:
        wx = [a ** 2 / (d ** 2) for a, b, c, d in ok]
        beta = sum(wi * b for wi, (a, b, c, d) in zip(wx, ok)) / sum(wx)
        se = math.sqrt(1.0 / sum(wx))
        nsnp = len(ok)
    z = beta / se
    p = 2 * (1 - 0.5 * (1 + math.erf(abs(z) / math.sqrt(2))))
    ests.append((k, nsnp, beta, se, p))

ests.sort(key=lambda x: x[4])
m = len(ests)
qs = []
prev = 1.0
for i in range(m - 1, -1, -1):
    q = min(prev, ests[i][4] * m / (i + 1))
    qs.append(q)
    prev = q
qs = qs[::-1]
nominal = sum(1 for e in ests if e[4] < 0.05)
minq = min(qs)
zmed = sorted(e[4] for e in ests)[m // 2]
print("estimates", m)
print("nominal", nominal, round(100 * nominal / m, 1))
print("min q", round(minq, 3), "FDR<0.05:", sum(1 for q in qs if q < 0.05))
print("median P", round(zmed, 4))
print("top:", [(e[0].split('__')[-1], e[0].split('__')[0], e[1], round(e[4], 5)) for e in ests[:5]])

with open(MR / "S11_palindromic_strict.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.writer(fh)
    w.writerow(["id.exposure", "Gene", "Cell ID", "nSNP (non-palindromic)", "b", "se", "P", "q (BH)"])
    for (k, nsnp, beta, se, p), q in zip(ests, qs):
        parts = k.split("__")
        w.writerow([k, parts[-1], parts[0], nsnp, round(beta, 4), round(se, 4),
                    f"{p:.4e}", round(q, 3)])
print("written S11")