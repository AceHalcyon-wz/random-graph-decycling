# -*- coding: utf-8 -*-
# r1946_profile_law.py : asymptotic law of E X_pf, and overhead-class rates / boundary layer
import json,math,sys,glob
sys.stdout.reconfigure(encoding='utf-8')
def load(pat):
    out=[]
    for f in glob.glob(pat):
        try: out+=json.load(open(f,encoding='utf-8'))
        except Exception: pass
    return out
recs=load('D:/Users/15272/Desktop/AI4MATH/logs/r1934_olap_hq.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1936_kernel.json')+load('D:/Users/15272/Desktop/AI4MATH/logs/r1945_prof.json')
# dedupe by (n,d,seed)
seen={}
for r in recs:
    if 'M' not in r or 'w' not in r: continue
    seen[(r['n'],r['d'],r.get('seed'))]=r
recs=list(seen.values())
print('records with profile:',len(recs))
def H2(x): return 0.0 if x<=0 else -x*math.log(x)
def hyper_rate(n,k,s):
    # rate I such that w_s ~ exp(-n I); w_s = C(k,s)C(n-k,k-s)/C(n,k)
    a=k/n; b=(n-k)/n
    x=s/n
    # KL of hypergeometric: I(x) = a D(u||y1) ... use exact: rate = -log w_s / n computed instead
    return None
rows=[]
for r in sorted(recs,key=lambda r:(r['d'],r['n'])):
    n,d,k=r['n'],r['d'],r['k']
    M={int(s):v for s,v in r['M'].items()}
    w={int(s):v for s,v in r['w'].items()}
    EX=r['EX']; ratio=r['ratio']
    sset=sorted(set(M)|set(w))
    mu=sum(s*w[s] for s in w); sd=math.sqrt(sum((s-mu)**2*w[s] for s in w))
    exc=sum(M.get(s,0)-w.get(s,0) for s in sset)
    rows.append(dict(n=n,d=d,k=k,EX=EX,ratio=ratio,mu=mu,sd=sd,exc=exc,M=M,w=w,sset=sset,G=r.get('G')))
# ---- (1) E X_pf asymptotic law: log EX = h*n - alpha*log n + c
print('\n=== (1) E X_pf growth ===')
for d in (3,4):
    pts=[r for r in rows if r['d']==d and r['n']>=12]
    pts=sorted(pts,key=lambda r:r['n'])
    print('d=%d'%d)
    for r in pts:
        n=r['n']; le=math.log(r['EX'])
        print('  n=%2d G=%5s EX=%10.3f  lnEX/n=%.5f  lnEX-%.5f*n=%.4f'%(n,str(r.get('G')),r['EX'],le/n,le,le-0.0))
