
import sys,math,time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
rng=np.random.default_rng(20260824)
def U_sample(n,d,batch,b):
    """Conditional model E_CM[X_pf] = C(n,m)p_CM(indep)*U_n, d=4, m=bn.
    Returns batch indicators U (all comps unicyclic in G[A])."""
    m=int(round(b*n)); k=n-m; dk=d*k; dm=d*m
    # A vertices: indices m..n-1 ; stub layout: vertex v owns stubs [d*v, d*v+d)
    out=np.zeros(batch,dtype=bool)
    for s in range(batch):
        perm=rng.permutation(dk)   # which A-stub gets each B-stub partner order
        used=np.zeros(dk,dtype=bool); used[perm[:dm]]=True
        # leftover A-stubs (local index within A-stub array = d*(v-m)+i)
        left=np.nonzero(~used)[0]
        L=len(left)
        assert L%2==0
        rng.shuffle(left)
        # pair
        par=left.reshape(-1,2)
        # union-find over k A-vertices
        parent=list(range(k))
        def find(x):
            while parent[x]!=x:
                parent[x]=parent[parent[x]]; x=parent[x]
            return x
        ecount=[0]*k
        for a,c in par:
            va=a//d; vc=c//d
            ra,rc=find(va),find(vc)
            if ra!=rc: parent[ra]=rc
            ecount[va]+=1; ecount[vc]+=1
        # component stats: vertices count and edge count (each edge counted once)
        comps={}
        for v in range(k):
            r=find(v); comps.setdefault(r,[0,0]); comps[r][0]+=1
        for a,c in par:
            r=find(a//d); comps[r][1]+=1
        ok=all(ec==vc for (vc,ec) in comps.values())
        out[s]=ok
    return out
d=4; bb=1/3
print(' n     U_n(MC)      lnU/n      samples  (expected u0^CM: n=12 ~0.447)')
for n,batch,tot in ((12,400,20000),(15,400,20000),(18,400,16000)):
    t0=time.time(); hits=0; done=0
    while done<tot:
        u=U_sample(n,d,batch,bb); hits+=int(u.sum()); done+=batch
    U=hits/done
    print('%3d   %.6f    %+.5f    %d   (%.1fs)'%(n,U,math.log(U)/n,done,time.time()-t0))
