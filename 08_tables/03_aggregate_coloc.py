# --------------------------------------------------------------

import os, glob, csv
root = r"E:\宫颈腺癌sceqtl\3.sceqtl\4.共定位fixed\腺癌共定位"
rows = []
for d in sorted(os.listdir(root)):
    p = os.path.join(root, d, "colocResult_fixed.csv")
    if not os.path.exists(p):
        continue
    with open(p, newline='', encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            r["dir"] = d
            rows.append(r)
print("records:", len(rows))
hdr = list(rows[0].keys())
out = os.path.join(root, "..", "coloc_all_records.csv")
with open(out, "w", newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=hdr)
    w.writeheader(); w.writerows(rows)
print("->", out)
import collections
c = collections.Counter(r["dir"] for r in rows)
print(c)
for r in sorted(rows, key=lambda x: float(x["PP.H4"]), reverse=True)[:25]:
    print(r["dir"], r["Symbol"], "H4=%.3f H3=%.3f H1=%.3f" % (float(r["PP.H4"]), float(r["PP.H3"]), float(r["PP.H1"])))
