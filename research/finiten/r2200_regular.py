"""R2195: exact (k,e) profile and t_max on random d-regular graphs (M2 side),
to test whether t_max = O(1) is ER-specific.
"""
import sys, os, json
sys.path.insert(0, os.getcwd())
import numpy as np
import networkx as nx
from mpmath import mp, mpf, log as mlog
src = open(os.path.join('research','finiten','r2200_teprofile.py'),encoding='utf-8').read().split('def main()')[0]
g={}; exec(src,g)
profile=g['profile']

def reg_edges(n,d,seed):
    G=nx.random_regular_graph(d,n,seed=seed)
    return np.array(sorted(tuple(sorted(e)) for e in G.edges()), dtype=int)

rows=[]
for d in (3,4,5):
    for n in (20,22,24):
        for sd in (1,2):
            ed=reg_edges(n,d,880000+13*sd+n+d)
            h,pf,pc,ex = profile(n,ed)
            N=h.sum(axis=1); K=int(np.nonzero(N>0)[0].max())
            row=h[K]
            ct={int(K-j):int(row[j]) for j in np.nonzero(row)[0]}
            tmax=max(ct); NK=sum(ct.values())
            ts=sorted(ct); cs=[ct[t] for t in ts]
            lam="1"
            w=[mpf(cs[i])*mpf(1)**(-ts[i]) for i in range(len(ts))]
            tot=sum(w); Et=sum(w[i]*ts[i] for i in range(len(ts)))/tot
            Delta=float((mpf(K)-Et)-(K-tmax))
            R=float(mlog(mpf(NK)/mpf(ct[tmax])))
            r={"n":n,"d":d,"seed":int(sd),"m":int(ed.shape[0]),"K":K,"NK":int(NK),
               "t_max":int(tmax),"c_top":int(ct[tmax]),"profile":{int(k):int(v) for k,v in ct.items()},
               "K_over_n":K/n,"Delta1":Delta,"log_NK_over_ctop":R}
            rows.append(r); print(json.dumps(r,ensure_ascii=False),flush=True)
json.dump(rows,open(os.path.join('decycling_results','finiten','r2200_regular.json'),'w',encoding='utf-8'),ensure_ascii=False,indent=1)
