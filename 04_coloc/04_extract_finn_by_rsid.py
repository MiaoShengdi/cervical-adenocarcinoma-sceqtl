# --------------------------------------------------------------

import os, gzip, csv, time, glob

out = r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\coloc_rerun"
fin = r"E:\宫颈腺癌sceqtl\3.sceqtl\4.共定位fixed\腺癌共定位\cd4et\finngen_R12_C3_CERVIX_ADENO_EXALLC.gz"

# ---- build rsid -> [(cell, gene)] map, window = lead eQTL +-50kb (within the extracted gene table) ----
rs2key = {}
windows = {}
for f in glob.glob(os.path.join(out, "eqtl_*.csv.gz")):
    cell = os.path.basename(f)[5:-6]
    by_gene = {}
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh):
            by_gene.setdefault(r["GENE"], []).append(r)
    for gene, rows in by_gene.items():
        lead = min(rows, key=lambda x: float(x["P_VALUE"]))
        lp = int(float(lead["POS"]))
        keep = [r for r in rows if abs(int(float(r["POS"])) - lp) <= 50000]
        key = cell + "|" + gene
        windows[key] = (int(float(lead["POS"])), len(keep))
        for r in keep:
            rs2key.setdefault(r["RSID"].strip(), []).append(key)
    print("window", cell, gene, windows.get(cell + "|" + gene), flush=True)

print("total rsids", len(rs2key), "windows", len(windows), flush=True)

# ---- single pass over FinnGen, match on rsids ----
dst = os.path.join(out, "finn_rsid_all.csv")
cols = ["key", "cell", "gene", "rsid", "ref", "alt", "af_alt", "beta", "sebeta", "pval", "chrom", "pos"]
t0 = time.time()
n_in = n_out = 0
seen = set()
try:
    with gzip.open(fin, "rt", encoding="utf-8", errors="replace") as fh, open(dst, "w", newline="", encoding="utf-8") as fo:
        rd = csv.DictReader(fh, delimiter="\t")
        wr = csv.writer(fo)
        wr.writerow(cols)
        for r in rd:
            n_in += 1
            ids = r["rsids"].split(",")
            for rid in ids:
                rid = rid.strip()
                for key in rs2key.get(rid, ()):
                    cell, gene = key.split("|")
                    wr.writerow([key, cell, gene, rid, r["ref"], r["alt"], r["af_alt"],
                                 r["beta"], r["sebeta"], r["pval"], r["#chrom"], r["pos"]])
                    n_out += 1
                    seen.add(key)
            if n_in % 2000000 == 0:
                print(n_in, "rows", n_out, "kept", round(time.time() - t0), "s", flush=True)
except EOFError:
    print("EOF marker missing, kept what we read", flush=True)
print("DONE", n_in, "rows", n_out, "kept", round(time.time() - t0), "s", flush=True)
print("keys_with_snps", len(seen), flush=True)
missing = [k for k in windows if k not in seen]
print("keys_without_snps", missing, flush=True)
