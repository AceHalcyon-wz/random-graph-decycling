"""R2194: exact 1-sum transfer for k_max with the 2-state interface
(v in A / v not in A), plus subadditivity of the swap diameter.
"""
import sys, os, json
sys.path.insert(0, os.getcwd())
import numpy as np
src = open(os.path.join('research','finiten','r2200_teprofile.py'),encoding='utf-8').read().split('def main()')[0]
g={}; exec(src,g)
er=g['er_edges']; profile=g['profile']

def prof(n, ed):
    h, pf, pc, ex = profile(n, ed)
    N=h.sum(axis=1); K=int(np.nonzero(N>0)[0].max())
    sel=[int(a) for a in np.flatnonzero(pf & (pc==K))]
    return K, len(sel), set(sel), pf, pc

def kmax_avoid(n, ed, v):
    K,N,sel,pf,pc = prof(n,ed)
    best=0
    for a in sel:
        if not ((a>>v)&1): best=max(best,K)
    # also smaller sizes may avoid v even if all max ones contain v
    for k in range(K,0,-1):
        ms=np.flatnonzero(pf & (pc==k))
        ok=False
        for a in ms:
            if not ((int(a)>>v)&1): ok=True; break
        if ok: return k
    return 0

def swapdiam(n, sel):
    idx={a:i for i,a in enumerate(sel)}; m=len(sel); adj=[set() for _ in range(m)]
    for i,A in enumerate(sel):
        for v in range(n):
            if (A>>v)&1:
                B0=A^(1<<v)
                for u in range(n):
                    if not ((A>>u)&1):
                        t=idx.get(B0|(1<<u))
                        if t is not None: adj[i].add(t)
    from collections import deque
    seen=[False]*m; dmax=0
    for s0 in range(m):
        if seen[s0]: continue
        dist={s0:0}; q=deque([s0]); seen[s0]=True
        while q:
            x=q.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y]=dist[x]+1; q.append(y); seen[y]=True
        dmax=max(dmax,max(dist.values()))
    return dmax

rows=[]
for (n1,n2,c1,c2,sd) in [(9,9,3,3,1),(9,9,4,3,2),(10,8,4,4,3),(8,8,3,5,4),
                         (10,10,3,4,5),(9,8,5,4,6)]:
    e1=er(n1,c1,100+sd); e2=er(n2,c2,200+sd); off=n1-1
    E2=np.array([[a+off,b+off] for a,b in e2],dtype=int)
    E=np.vstack([e1,E2]); n=n1+n2-1
    K,N,sel,pf,pc = prof(n,E)
    K1,N1,sel1,_,_ = prof(n1,e1); K2,N2,sel2,_,_ = prof(n2,e2)
    k1=kmax_avoid(n1,e1,n1-1); k2=kmax_avoid(n2,e2,0)
    pred=max(K1+K2-1, k1+k2)
    dG=swapdiam(n,sorted(sel)); d1=swapdiam(n1,sorted(sel1)); d2=swapdiam(n2,sorted(sel2))
    r={"n":n,"c":(c1,c2),"K":K,"K1":K1,"K2":K2,"k1_vout":k1,"k2_vout":k2,
       "pred":pred,"formula_ok":(K==pred),"N":N,"N1":N1,"N2":N2,
       "N_mult":(N==N1*N2),"dG":dG,"d1":d1,"d2":d2,"subadd":(dG<=d1+d2)}
    rows.append(r); print(json.dumps(r,ensure_ascii=False),flush=True)
json.dump(rows,open(os.path.join('decycling_results','finiten','r2196_onesum.json'),'w',encoding='utf-8'),ensure_ascii=False,indent=1)
