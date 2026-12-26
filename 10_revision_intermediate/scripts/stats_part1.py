import openpyxl, math, itertools, statistics

p=r'E:\宫颈腺癌sceqtl\审稿人意见\ijms-4810196-supplementary (1).xlsx'
wb=openpyxl.load_workbook(p, read_only=True, data_only=True)

def rows(name):
    ws=wb[name]; it=ws.iter_rows(values_only=True); h=list(next(it)); return h,[dict(zip(h,r)) for r in it]

# ---------- 1. per-donor composition exact permutation tests ----------
h,s1=rows('S1_samples_QC')
s1=[r for r in s1 if r['Sample'] and str(r['Sample']).startswith('GSM') and r['Treg % of T cells'] not in (None,'—','')]
ctrl=[r for r in s1 if r['Group']=='Control']; adc=[r for r in s1 if r['Group']=='ADC']
def perm_test(a,b):
    # a = control values, b = adc values; statistic = mean(b)-mean(a); two-sided exact permutation
    vals=list(a)+list(b); n=len(a); k=len(b)
    obs=sum(b)/k - sum(a)/n
    cnt=0; tot=0
    for combo in itertools.combinations(range(len(vals)), n):
        g=[vals[i] for i in combo]; o=[vals[i] for i in range(len(vals)) if i not in combo]
        d=sum(o)/k - sum(g)/n
        tot+=1
        if abs(d)>=abs(obs)-1e-12: cnt+=1
    return obs, cnt/tot
for var in ['Treg % of T cells','CD8 exhausted % of T cells']:
    a=[float(r[var]) for r in ctrl]; b=[float(r[var]) for r in adc]
    obs,pv=perm_test(a,b)
    print(var,'ctrl',a,'adc',b)
    print('  median ctrl %.2f (range %.2f-%.2f) ADC %.2f (%.2f-%.2f) diff %.2f perm p=%.4f'%(
        statistics.median(a),min(a),max(a),statistics.median(b),min(b),max(b),obs,pv))
    # exclude GSM6360688
    b2=[float(r[var]) for r in adc if r['Sample']!='GSM6360688']
    obs,pv=perm_test(a,b2); print('  excl GSM6360688: ctrl 4 vs ADC 5 diff %.2f p=%.4f'%(obs,pv))
    # GSE197461 only ADC
    b3=[float(r[var]) for r in adc if r['Dataset']=='GSE197461']
    obs,pv=perm_test(a,b3); print('  GSE197461 ADC only (5): diff %.2f p=%.4f'%(obs,pv))
    # including GSM6360688 in control side? no.
print('GSM6360688 row:', [r for r in s1 if r['Sample']=='GSM6360688'])

# ---------- 2. squamous vs ADC ----------
h7,s7=rows('S7_MR_all'); h4,s4=rows('S4_squamous')
print(h7); print(h4)
key=lambda r:(r['Gene'],r['Cell type'])
d7={key(r):r for r in s7}; d4={key(r):r for r in s4}
print('S7',len(d7),'S4',len(d4),'only in S4:',len(set(d4)-set(d7)),'only in S7:',len(set(d7)-set(d4)))
for k in list(set(d4)-set(d7))[:10]: print('  onlyS4',k,d4[k].get('P'),d4[k].get('nSNP'))
for k in list(set(d7)-set(d4))[:10]: print('  onlyS7',k,d7[k].get('P'),d7[k].get('nSNP'))

def zdiff(r7,r4):
    b1=float(r7['b']); se1=float(r7['SE']); b2=float(r4['b']); se2=float(r4['SE'])
    d=b1-b2; se=math.sqrt(se1**2+se2**2); z=d/se
    from math import erf, sqrt
    pv=2*(1-0.5*(1+erf(abs(z)/sqrt(2))))
    return d,se,z,pv

print('\nCandidate rows in S7/S4:')
for g in ['PRMT2','CMTM8','SERPINB6']:
    for k in sorted(d7, key=lambda x:(x[0],x[1])):
        if k[0]==g:
            r7=d7[k]; r4=d4.get(k)
            if r4:
                d,se,z,pv=zdiff(r7,r4)
                print('%s | %s | ADC b=%.3f se=%.3f P=%.4g | SQ b=%.3f se=%.3f P=%.4g | zdiff=%.2f P=%.3f'%(g,k[1],float(r7['b']),float(r7['SE']),float(r7['P']),float(r4['b']),float(r4['SE']),float(r4['P']),z,pv))
            else:
                print(g,k[1],'no S4')

# all nominal ADC estimates: heterogeneity z distribution
zs=[]
for k,r7 in d7.items():
    if k in d4 and float(r7['P'])<0.05:
        r4=d4[k]; d,se,z,pv=zdiff(r7,r4); zs.append((abs(z),k,float(r7['P']),float(r4['P']),z,pv))
zs.sort(reverse=True)
print('\nnominal ADC estimates with matched S4:',len(zs))
print('  |z|>1.96 count:',sum(1 for x in zs if x[0]>1.96),'|z|>2.58:',sum(1 for x in zs if x[0]>2.58))
for x in zs[:15]: print('  top',x)

# formal difference tests for every shared pair, with BH correction
allz=[]
for k,r7 in d7.items():
    if k in d4:
        r4=d4[k]; d,se,z,pv=zdiff(r7,r4); allz.append((pv,k,z))
allz.sort(key=lambda x:x[0])
n=len(allz); qmap={}; run=1.0
for i in range(n-1,-1,-1):
    run=min(run, allz[i][0]*n/(i+1)); qmap[allz[i][1]]=run
print('\nall shared difference tests:',n,'nominal P<0.05:',sum(1 for x in allz if x[0]<0.05),
      'expected:',0.05*n,'min q:',min(qmap.values()),'q<0.05:',sum(1 for v in qmap.values() if v<0.05))

# POU5F1, BRK1 rows
for g in ['POU5F1','BRK1','SERPINB9','TSTD1','C6orf25']:
    print('\n',g)
    for k in sorted(d7, key=lambda x:(x[1])):
        if k[0]==g:
            r7=d7[k]; r4=d4.get(k)
            print('  ',k[1],'ADC P=%.4g b=%.2f se=%.2f'%(float(r7['P']),float(r7['b']),float(r7['SE'])), ('SQ P=%.4g b=%.2f se=%.2f'%(float(r4['P']),float(r4['b']),float(r4['SE'])) if r4 else 'noSQ'))