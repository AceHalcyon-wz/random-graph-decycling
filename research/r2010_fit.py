# -*- coding: utf-8 -*-
import json, math
pts={}
for f in ['logs/r1934_olap_hq.json','logs/r1936_kernel.json','logs/r1945_prof.json','logs/r1974_cycobj_big.json','logs/r1983_carriers.json']:
    try: d=json.load(open(f))
    except Exception as e: print('skip',f,e); continue
    for rec in d:
        if 'EX' in rec and rec['EX']>0:
            key=(rec['n'],rec['d']); pts.setdefault(key,[]).append((rec['EX'],f))
for key in sorted(pts): print(key, ['%.2f'%v[0] for v in pts[key]], [v[1].split('/')[-1] for v in pts[key]])
def fit(rows,withLN):
    m=len(rows)
    if withLN:
        xs=[[r[0],-math.log(r[0]),1.0] for r in rows]; p=3
    else:
        xs=[[r[0],1.0] for r in rows]; p=2
    ys=[math.log(r[1]) for r in rows]
    A=[[sum(xs[i][a]*xs[i][b] for i in range(m)) for b in range(p)] for a in range(p)]
    bb=[sum(xs[i][a]*ys[i] for i in range(m)) for a in range(p)]
    M=[row[:]+[bb[i]] for i,row in enumerate(A)]
    for c in range(p):
        q=max(range(c,p),key=lambda r:abs(M[r][c])); M[c],M[q]=M[q],M[c]
        for r in range(p):
            if r!=c:
                f=M[r][c]/M[c][c]
                for cc in range(c,p+1): M[r][cc]-=f*M[c][cc]
    sol=[M[i][p]/M[i][i] for i in range(p)]
    res=[ys[i]-sum(sol[a]*xs[i][a] for a in range(p)) for i in range(m)]
    return sol, (sum(x*x for x in res)/m)**0.5
for dd in (4,3):
    for mode in (False,True):
        rows=[]
        for (n,d),v in pts.items():
            if d!=dd: continue
            ex=sorted(v)[len(v)//2][0]
            rows.append((n,ex))
        rows=sorted(rows)
        if len(rows)<4: continue
        sol,rms=fit(rows,mode)
        print('d=%d withLN=%s  h=%.5f %s  rms=%.5f'%(dd,mode,sol[0],('alpha=%.4f c=%.3f'%(sol[1],sol[2])) if mode else ('c=%.3f'%sol[1]),rms))
