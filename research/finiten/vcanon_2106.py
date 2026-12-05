"""R2106: canonical v-arm injection test (domain triples), small graphs."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, tmed, arm_edges, pathv, GOOD

def comps(n,E,mk):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(a,b) in enumerate(E):
        if (mk>>i)&1:
            ra,rb=find(a),find(b)
            if ra!=rb: par[ra]=rb
    return [find(x) for x in range(n)]

def canon(n,E,F,G,u,v,w):
    m=tmed(n,E,F,u,v,w)
    if m is None: return None
    vs=pathv(n,E,F,v,m)          # order from v
    cg=comps(n,E,G)
    for i in range(len(vs)-1):
        a,b=vs[i],vs[i+1]
        if cg[a]!=cg[b]:
            # locate edge index
            for j,(p,q) in enumerate(E):
                if {p,q}=={a,b} and ((F>>j)&1):
                    Fp=F&~(1<<j); Gp=G|(1<<j)
                    c1,c2=cls(n,E,Fp,u,v,w),cls(n,E,Gp,u,v,w)
                    if (c1,c2) in GOOD: return (Fp,Gp)
                    return ('BADIMAGE',c1,c2)
    return None

def run(name,n,E,u,v,w):
    FS=forests(n,E)
    c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    mono=lambda mk: tuple(i for i in range(len(E)) if (mk>>i)&1)
    neg=defaultdict(list)
    for F in by.get('1',[]):
        for G in by.get('5',[]): neg[tuple(sorted(mono(F)+mono(G)))].append((F,G))
    tot=resid=badimg=coll=0; noimage=0
    for k,bs in neg.items():
        img={}
        for (F,G) in bs:
            tot+=1
            im=canon(n,E,F,G,u,v,w)
            if im is None: resid+=1; continue
            if im[0]=='BADIMAGE': badimg+=1; continue
            if im in img: coll+=1
            img[im]=1
    return tot,resid,badimg,coll

if __name__=='__main__':
    named = {
      'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
      'C6':(6,[(i,(i+1)%6) for i in range(6)]),
      'C7':(7,[(i,(i+1)%7) for i in range(7)]),
      'K33':(6,[(a,3+b) for a in range(3) for b in range(3)]),
    }
    for name,(n,E) in named.items():
        Es={frozenset(x) for x in E}
        tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
        T=R=BI=C=0
        for (u,v,w) in tr:
            t,r,bi,co=run(name,n,E,u,v,w)
            T+=t; R+=r; BI+=bi; C+=co
        print(f'{name}: domain triples={len(tr)} pairs={T} residual_no_cross={R} badimage={BI} collisions={C}',flush=True)
