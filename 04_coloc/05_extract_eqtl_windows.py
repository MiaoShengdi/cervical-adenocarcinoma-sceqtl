# --------------------------------------------------------------

import os, gzip, csv, time
root = r"E:\宫颈腺癌sceqtl\3.sceqtl\4.共定位fixed\腺癌共定位"
out = r"E:\宫颈腺癌sceqtl\依据模拟审稿意见进行修改\coloc_rerun"
os.makedirs(out, exist_ok=True)

genes = {
 "cd4et": ["PRMT2","CMTM8","SERPINB9"],
 "cd4nc": ["PRMT2","CMTM8","COL18A1","A2M-AS1","CFL2","SERPINB9"],
 "cd8nc": ["SERPINB6","CMTM8","SERPINB9","PRMT2"],
 "cd8et": ["SLC44A4","PRMT2","SERPINB9"],
 "cd8s100b": ["ATP6V1G2","HCG27","HLA-G","SERPINB9"],
 "bin": ["TSTD1","HSPA1B"],
 "bmem": ["TSTD1","ZBTB9"],
 "nk": ["CHI3L2","FAH"],
 "monoc": ["VSTM1"],
 "mononc": ["HLA-DOB"],
}
keep_cols = ["CELL_ID","CELL_TYPE","RSID","GENE","CHR","POS","A1","A2",
             "A2_FREQ_ONEK1K","P_VALUE","beta","se","S_STATISTICS","RSQUARE"]

for cell, glist in genes.items():
    f = os.path.join(root, cell, cell + "_eqtl_table.tsv.gz")
    if not os.path.exists(f):
        print("MISSING", f, flush=True); continue
    t0 = time.time()
    n_in = n_out = 0
    dst = os.path.join(out, "eqtl_" + cell + ".csv.gz")
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh, gzip.open(dst, "wt", newline="", encoding="utf-8") as fo:
        rd = csv.DictReader(fh, delimiter="\t")
        wr = csv.DictWriter(fo, fieldnames=keep_cols, extrasaction="ignore")
        wr.writeheader()
        for r in rd:
            n_in += 1
            if r["GENE"] in glist:
                wr.writerow(r); n_out += 1
    print(cell, n_in, "rows scanned,", n_out, "kept,", round(time.time()-t0), "s", flush=True)
print("ALL DONE")
