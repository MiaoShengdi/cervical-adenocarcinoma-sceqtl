# Technical-gene masking for the ten scTenifoldKnk networks (Figure 4).
# Technical families follow Methods 2.9: HSP|DNAJ, MT-, RP[SL], IG[HKL], FOS|JUN|IER.
# top5_masked is the top five non-technical genes retained from the original
# top-ten list, which is the panel B display rule used in Figure 4.
import csv
import re
from collections import defaultdict

SRC = r"E:\宫颈腺癌sceqtl\图片_MDPI重绘\01_data\perturbation_long.csv"
OUT = r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\perturb_masked_top.csv"

TECH = re.compile(r"^(?:HSP|DNAJ|MT-|RP[SL]|IG[HKL]|FOS|JUN|IER)")


def fmt(rows):
    return "; ".join(f"{r['gene']}({float(r['Z']):.2f})" for r in rows)


def main():
    groups = defaultdict(list)
    with open(SRC, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            row["Z"] = float(row["Z"])
            groups[(row["unit"], row["state"], row["mode"])].append(row)

    out = []
    for unit, state, mode in sorted(groups):
        rows = sorted(groups[(unit, state, mode)], key=lambda r: r["Z"], reverse=True)
        top10 = rows[:10]
        retained = [r for r in top10 if not TECH.match(r["gene"])][:5]
        n_sig = sum(str(r["significant"]).strip().upper() in {"TRUE", "1", "1.0"} for r in rows)
        out.append({
            "unit": unit,
            "state": state,
            "mode": mode,
            "top10_all": fmt(top10),
            "top5_masked": fmt(retained),
            "n_sig": n_sig,
        })

    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["unit", "state", "mode", "top10_all", "top5_masked", "n_sig"])
        writer.writeheader()
        writer.writerows(out)

    for row in out:
        print(f"{row['unit']} {row['state']:<7} n_sig={row['n_sig']:<2} "
              f"top10_all=[{row['top10_all']}] top5_masked=[{row['top5_masked']}]")


if __name__ == "__main__":
    main()