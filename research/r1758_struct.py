
import sys, math, random
sys.stdout.reconfigure(encoding='utf-8')
def comps(edges, verts, n):
    par=list(range(n))
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            b=v
            while par[b]!=b: par[b]=par[par[b]]; b=par[b]
            if a!=b: par[a]=b
    vc={}; ec={}
    for v in range(n):
        if verts[v]:
            a=v
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            vc[a]=vc.get(a,0)+1
    for u,v in edges:
        if verts[u] and verts[v]:
            a=u
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            ec[a]=ec.get(a,0)+1
    res=[]
    for r,c in vc.items(): res.append((c,ec.get(r,0)))
    return res
def sample_single_struct(n,d,rng):
    k=2*n//3
    A=list(range(k))*d; B=list(range(k,n))*d
    rng.shuffle(A)
    edges=list(zip(B,A[:len(B)]))
    left=A[len(B):]; rng.shuffle(left)
    for i in range(0,len(left),2): edges.append((left[i],left[i+1]))
    mask=[v<k for v in range(n)]
    return comps(edges,mask,n)
t0=0
for n in (18,24,30,42,60):
    rng=random.Random(3300+n); G=6000 if n<=30 else 3000
    sumtree=0; sumexc=0; pffail=0; hist={}
    for _ in range(G):
        cc=sample_single_struct(n,4,rng)
        nt=0; exc=0
        for (v,e) in cc:
            if e==v-1: nt+=1
            exc+= e-v
        sumtree+=nt; sumexc+=exc
        if nt>0: pffail+=1
        hist[nt]=hist.get(nt,0)+1
    k=2*n//3
    print('n=%d k=%d G=%d  E[#tree]/k=%.4f  E[#tree]/n=%.4f  E[excess]=%.3f  P(any tree)=%.4f'
          %(n,k,G,sumtree/G/k,sumtree/G/n,sumexc/G,pffail/G))
    print('   P(no tree)=%.5f   exp(-E[#tree])=%.5f   hist0..6=%s'%(1-pffail/G, math.exp(-sumtree/G), [hist.get(i,0)/G for i in range(0,7)]))
