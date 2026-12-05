"""R2195: is PF_{k_max} (with the single-swap metric) an isometric subgraph of
a hypercube?  Tests  d_swap(A,A') == |A xor A'|/2  for all pairs, and reports
the resulting "dimension" m = log2 N_K  vs the theta-class count.
BIT CONVENTION: vertex v <-> flat bit (n-1-v).
"""
import sys, os, json
sys.path.insert(0, os.getcwd())
import numpy as np
from collections import deque
src = open(os.path.join('research','finiten','r2200_teprofile.py'),encoding='utf-8').read().split('def main()')[0]
g={}; exec(src,g)
er=g['er_edges']; profile=g['profile']

def run(n, c, seed):
    ed=er(n,c,seed)
    h,pf,pc,ex = profile(n,ed)
    N=h.sum(axis=1); K=int(np.nonzero(N>0)[0].max())
    sel=[int(a) for a in np.flatnonzero(pf & (pc==K))]
    idx={a:i for i,a in enumerate(sel)}; m=len(sel)
    adj=[set() for _ in range(m)]
    bp=[1<<(n-1-v) for v in range(n)]
    for i,A in enumerate(sel):
        for v in range(n):
            if A & bp[v]:
                B0=A^bp[v]
                for u in range(n):
                    if not (A & bp[u]):
                        t=idx.get(B0|bp[u])
                        if t is not None: adj[i].add(t)
    # all pairs
    D=[[-1]*m for _ in range(m)]
    for s0 in range(m):
        D[s0][s0]=0; q=deque([s0])
        while q:
            x=q.popleft()
            for y in adj[x]:
                if D[s0][y]<0: D[s0][y]=D[s0][x]+1; q.append(y)
    ok=0; bad=0; worst=0; unreach=0
    for i in range(m):
        for k in range(i+1,m):
            dd=D[i][k]
            if dd<0: unreach+=1; continue
            x=bin(sel[i]^sel[k]).count("1")//2
            if dd==x: ok+=1
            else:
                bad+=1; worst=max(worst,abs(dd-x))
    return {"n":n,"c":c,"seed":int(seed),"K":K,"NK":m,
            "pairs_ok":ok,"pairs_bad":bad,"worst_gap":worst,"unreach":unreach,
            "log2NK":float(np.log2(m)) if m>1 else 0.0,
            "diam":max(max(r) for r in D) if m else 0}

rows=[]
for c in (3,4):
    for n in (22,24,26):
        for sd in (61,62):
            r=run(n,c,770000+71*sd+n); rows.append(r)
            print(json.dumps(r,ensure_ascii=False),flush=True)
json.dump(rows,open(os.path.join('decycling_results','finiten','r2197_partialcube.json'),'w',encoding='utf-8'),ensure_ascii=False,indent=1)
