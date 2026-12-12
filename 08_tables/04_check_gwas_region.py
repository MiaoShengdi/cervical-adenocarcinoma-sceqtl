# --------------------------------------------------------------

import gzip, csv, os
finn = r"E:\宫颈腺癌sceqtl\3.sceqtl\1.MR\finngen_R12_C3_CERVIX_ADENO_EXALLC.gz"
genes = {  # gene: (chr, approx start, end) GRCh38 Mb; fill from refer.genePos if available
}
# read refer.genePos from cd4nc folder
pos_file = r"E:\宫颈腺癌sceqtl\3.sceqtl\4.共定位fixed\腺癌共定位\cd4nc\refer.genePos.txt"
with open(pos_file, encoding='utf-8-sig') as f:
    rd = csv.DictReader(f, delimiter='\t')
    print("pos cols:", rd.fieldnames)
    pos = {r[rd.fieldnames[0]]: r for r in rd}
print("n genes in pos file:", len(pos))
targets = ["PRMT2","CMTM8","SERPINB6","SERPINB9","ATP6V1G2","COL18A1","A2M-AS1","CFL2","SLC44A4","HCG27","HLA-G","TSTD1","HSPA1B","VSTM1","CHI3L2","FAH","HLA-DOB","ZBTB9"]
print({t: (pos.get(t)["Chr"], pos.get(t)["Start"], pos.get(t)["End"]) if t in pos else None for t in targets})

# stream FinnGen once, collect per gene window
wins = {}
for t in targets:
    if t not in pos: continue
    c = str(pos[t]["Chr"]); s = int(pos[t]["Start"]); e = int(pos[t]["End"])
    wins[t] = (c, s-100000, e+100000)
print(wins)
res = {t: {"minP": 1.0, "minSNP": None, "n": 0} for t in wins}
with gzip.open(finn, 'rt', encoding='utf-8') as f:
    hdr = f.readline().rstrip("\n").split("\t")
    i_chr, i_pos, i_rs, i_p = hdr.index("#chrom"), hdr.index("pos"), hdr.index("rsids"), hdr.index("pval")
    for line in f:
        sp = line.rstrip("\n").split("\t")
        try:
            c = sp[i_chr]; p = int(sp[i_pos]); pv = float(sp[i_p])
        except: continue
        for t,(gc, gs, ge) in wins.items():
            if c == gc and gs <= p <= ge:
                res[t]["n"] += 1
                if pv < res[t]["minP"]:
                    res[t] = {"minP": pv, "minSNP": sp[i_rs], "n": res[t]["n"], "pos": p}
for t, v in res.items():
    print(t, v)
