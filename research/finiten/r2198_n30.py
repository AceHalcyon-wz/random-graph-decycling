"""R2195: n=30 exact check of t_max and the XOR/swap diameter (memory lean)."""
import sys, os, json
sys.path.insert(0, os.getcwd())
import numpy as np
from collections import deque

def er_edges(n, c, seed):
    rng = np.random.default_rng(seed); p = c/n
    iu, ju = np.triu_indices(n, 1); k = rng.random(iu.size) < p
    return np.stack([iu[k], ju[k]], axis=1)

def run(n,c,seed):
    ed=er_edges(n,c,seed)
    N=1<<n
    pc=np.bitwise_count(np.arange(N,dtype=np.int64)).astype(np.int8)
    ex=np.zeros((2,)*n, dtype=np.int8)
    for a,b in ed:
        ii=[slice(None)]*n; ii[a]=slice(1,2); ii[b]=slice(1,2); ex[tuple(ii)]+=1
    ex=ex.reshape(-1); ex-=pc
    for i in range(n):
        i1=[slice(None)]*n; i1[i]=slice(1,2)
        i0=[slice(None)]*n; i0[i]=slice(0,1)
        v1=ex.reshape((2,)*n)
        np.maximum(v1[tuple(i1)], v1[tuple(i0)], out=v1[tuple(i1)])
        ex=v1.reshape(-1)
        break
    # full SOS on the same array (in place max over subsets)
    Z=ex.reshape((2,)*n)
    for i in range(n):
        i1=[slice(None)]*n; i1[i]=slice(1,2)
        i0=[slice(None)]*n; i0[i]=slice(0,1)
        np.maximum(Z[tuple(i1)], Z[tuple(i0)], out=Z[tuple(i1)])
    Z=Z.reshape(-1)
    pf=np.less_equal(Z,0); del Z
    K=int(pc[pf].max())
    sel=np.flatnonzero(pf & (pc==K)).astype(np.int64)
    m=int(sel.size); del pf
    bp=[1<<(n-1-v) for v in range(n)]
    idx={int(a):i for i,a in enumerate(sel)}
    xmax=0; xsum=0; npr=0
    for i in range(m):
        ai=int(sel[i])
        for j in range(i+1,m):
            d=bin(ai^int(sel[j])).count("1"); xmax=max(xmax,d); xsum+=d; npr+=1
    return {"n":n,"c":c,"seed":int(seed),"m_edges":int(ed.shape[0]),"K":K,
            "NK":m,"xdist_max":int(xmax),"xdist_mean":(xsum/npr if npr else None),
            "log2NK":float(np.log2(m)) if m>1 else 0.0}
rows=[]
for (n,c,sd) in [(30,3,7001),(30,3,7002),(30,4,7003)]:
    r=run(n,c,sd); rows.append(r); print(json.dumps(r),flush=True)
json.dump(rows,open(os.path.join('decycling_results','finiten','r2198_n30.json'),'w'),indent=1)
