# -*- coding: utf-8 -*-
import json,math,glob,sys
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception as e: print('skip',f,e)
    return out
recs=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
seen={}
for r in recs:
    if 'M' not in r or 'w' not in r: continue
    seen[(r['n'],r['d'])]=r   # later files override (r1945 n=36 has full enum)
recs=sorted(seen.values(),key=lambda r:(r['d'],r['n']))
print('n records:',len(recs))
recs4=[r for r in recs if r['d']==4]
recs3=[r for r in recs if r['d']==3]

def stats(r):
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}; w={int(s):v for s,v in r['w'].items()}
    ss=sorted(set(M)|set(w))
    mu=sum(s*w[s] for s in w); sd=math.sqrt(sum((s-mu)**2*w[s] for s in w))
    return n,d,k,M,w,ss,mu,sd

print('\n=== profile p_s vs t=(s-mu)/sd, d=4 ===')
tab={}
for r in recs4:
    n,d,k,M,w,ss,mu,sd=stats(r)
    row={}
    for s in ss:
        ww=w.get(s,0.0); mm=M.get(s,0.0)
        if ww<=0: continue
        t=(s-mu)/sd
        row[round(t,2)]=(mm/ww, mm-ww, ww, s)
    tab[n]=row
    print('n=%2d mu=%.2f sd=%.2f ratio=%.4f'%(n,mu,sd,r['ratio']))
    out=[]
    for t in sorted(row):
        p,delta,ww,s=row[t]
        if abs(t)<=4.0: out.append('t=%+.1f(s=%d) p=%.3f d=%+.4f'%(t,s,p,delta))
    print('   '+' | '.join(out))
