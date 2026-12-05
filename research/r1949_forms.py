# -*- coding: utf-8 -*-
import json,math,sys
sys.stdout.reconfigure(encoding='utf-8')
recs=[]
for f in ['logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1945_prof.json']:
    try: recs+=json.load(open(f,encoding='utf-8'))
    except Exception: pass
seen={}
for r in recs:
    if 'M' in r and 'w' in r: seen[(r['n'],r['d'])]=r
def lsq(A,b):
    m=len(A); nn=len(A[0])
    M=[[sum(A[k][i]*A[k][j] for k in range(m)) for j in range(nn)] for i in range(nn)]
    v=[sum(A[k][i]*b[k] for k in range(m)) for i in range(nn)]
    for i in range(nn):
        p=max(range(i,nn),key=lambda r:abs(M[r][i])); M[i],M[p]=M[p],M[i]; v[i],v[p]=v[p],v[i]
        d=M[i][i]
        for j in range(i,nn): M[i][j]/=d
        v[i]/=d
        for k in range(nn):
            if k!=i and M[k][i]!=0:
                f=M[k][i]
                for j in range(i,nn): M[k][j]-=f*M[i][j]
                v[k]-=f*v[i]
    return v
print('=== alternative finite-size forms for ln EX_pf ===')
for d,ns in ((4,[12,15,18,21,24,30,36]),(3,[12,16,20,24])):
    pts=sorted([r for r in recs if r['d']==d and r['n'] in ns],key=lambda r:r['n'])
    b=[math.log(r['EX']) for r in pts]
    forms={
     'h n + c':[[r['n'],1.0] for r in pts],
     'h n + c + b n^-1/2':[[r['n'],1.0,1/math.sqrt(r['n'])] for r in pts],
     'h n + a ln n + c':[[r['n'],math.log(r['n']),1.0] for r in pts],
     'h n + c + b/n':[[r['n'],1.0,1.0/r['n']] for r in pts],
    }
    print('d=%d'%d)
    for name,A in forms.items():
        v=lsq(A,b); res=[b[i]-sum(v[j]*A[i][j] for j in range(len(v))) for i in range(len(pts))]
        rms=math.sqrt(sum(x*x for x in res)/len(res))
        print('   %-22s coef=%s rms=%.4f maxres=%.4f'%(name,' '.join('%.4f'%x for x in v),rms,max(abs(x) for x in res)))
    # C=(ratio-1)sqrt(n) trend
    print('   C table: '+' '.join('%d:%.3f'%(r['n'],(r['ratio']-1)*math.sqrt(r['n'])) for r in pts))
