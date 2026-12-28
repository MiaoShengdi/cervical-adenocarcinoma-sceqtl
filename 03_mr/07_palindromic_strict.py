# -*- coding: utf-8 -*-
"""Strict palindromic sensitivity analysis (Table S11).

Removes every palindromic variant, collapses repeated gene-cell-SNP records
by the smallest exposure P value (tie-break: larger |beta|), and recomputes
each gene-cell estimate with the same estimators as the primary analysis:
the first-order Wald standard error for single-instrument exposures and
fixed-effect inverse-variance weighting for multi-instrument exposures.

Inputs are rounded to four decimals before calculation, matching the
precision of the distributed supplementary Tables S8 and S11.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

S8 = Path(r"E:\宫颈腺癌sceqtl\论文撰写\_build\section_restructure_work\final_mr\S8_harmonised_new.csv")
OUT = Path(__file__).resolve().parents[1] / "10_revision_intermediate" / "S11_palindromic_strict.csv"


def bh_q(pvals: list[float]) -> list[float]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    q = [0.0] * m
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        prev = min(prev, pvals[i] * m / (rank + 1))
        q[i] = prev
    return q


def main() -> None:
    rows = list(csv.DictReader(S8.open(encoding="utf-8-sig")))
    rows = [r for r in rows if r["palindromic"].upper() == "FALSE" and r["alignable"].upper() == "TRUE"]

    best: dict[tuple[str, str, str], tuple[tuple[float, float], dict]] = {}
    for r in rows:
        gene = r["exposure"].split("__")[-1]
        key = (gene, r["CELL_ID"], r["SNP"])
        score = (float(r["pval.exposure"]), -abs(float(r["beta.exposure"])))
        if key not in best or score < best[key][0]:
            best[key] = (score, r)

    groups: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for _, r in best.values():
        groups[(r["exposure"].split("__")[-1], r["CELL_ID"])].append(r)

    estimates = []
    for (gene, cid), v in groups.items():
        ctype = v[0]["CELL_TYPE"]
        ratios, weights = [], []
        for r in v:
            bx = round(float(r["beta.exposure"]), 4)
            by = round(float(r["beta.outcome"]), 4)
            sy = round(float(r["se.outcome"]), 4)
            if r["alignment"].endswith("swap"):
                by = -by
            ratio = by / bx
            se = sy / abs(bx)
            ratios.append(ratio)
            weights.append(1.0 / se**2)
        beta = sum(x * w for x, w in zip(ratios, weights)) / sum(weights)
        se = math.sqrt(1.0 / sum(weights))
        p = math.erfc(abs(beta / se) / math.sqrt(2.0))
        estimates.append((gene, ctype, cid, len(v), beta, se, p))

    estimates.sort(key=lambda x: x[6])
    qs = bh_q([e[6] for e in estimates])

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["Gene", "Cell type", "Cell ID", "nSNP (non-palindromic)", "b", "SE", "P", "q (BH)"])
        for (gene, ctype, cid, nsnp, beta, se, p), q in zip(estimates, qs):
            w.writerow([gene, ctype, cid, nsnp, f"{beta:.4f}", f"{se:.4f}", f"{p:.8g}", f"{q:.4f}"])

    print("estimates", len(estimates))
    print("nominal", sum(1 for e in estimates if e[6] < 0.05))
    print("min q", round(min(qs), 3))
    print("written", OUT)


if __name__ == "__main__":
    main()