# -*- coding: utf-8 -*-
"""Test the top-shell bijection: (3-component terminal-separated F, spanning tree T)
   <-> pairs of 2-component forests with class pairs {a,b},{a,c},{b,c}."""
import sys, itertools
from collections import Counter, defaultdict
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo

HOST = {
 'K4': ([(i,j) for i in range(4) for j in range(i+1,4)],4),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
 'Q3': ([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)],8),
 'W4': ([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
 'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
}
def comps(mask,H,nv):
    p=list(range(nv))
    def f(x):
        while p[x]!=x:
            p[x]=p[p[x]]; x=p[x]
        return x
    for k,(i,j) in enumerate(H):
        if (mask>>k)&1:
            ri,rj=f(i),f(j)
            if ri!=rj: p[ri]=rj
    g=defaultdict(list)
    for v in range(nv): g[f(v)].append(v)
    return tuple(sorted(tuple(sorted(s)) for s in g.values()))

for name,(H,nv) in HOST.items():
    m=len(H)
    forests=[]
    for mask in range(1<<m):
        r=finfo(mask,H,nv)
        if r is not None: forests.append((mask,r[0],r[1]))
    forests=[(mask,cl,comp) for mask,cl,comp in forests if cl is not None]
    F=[(mask,cl) for mask,cl,comp in forests]
    n3=[mask for mask,cl in F if cl=='n' and mask.bit_count()==nv-3]
    tau=[mask for mask,cl in F if cl=='e' and mask.bit_count()==nv-1]
    cls=dict(F)
    # forward map
    fwd=defaultdict(list)
    bad=0
    for f in n3:
        cf=comps(f,H,nv)
        for T in tau:
            cross=[k for k,(i,j) in enumerate(H) if (T>>k)&1 and
                   next(s for s in cf if i in s) is not next(s for s in cf if j in s)]
            # simpler: component id
            cid={v:ci for ci,s in enumerate(cf) for v in s}
            cross=[k for k,(i,j) in enumerate(H) if (T>>k)&1 and cid[i]!=cid[j]]
            if len(cross)!=2:
                bad+=1; continue
            F1=f|(1<<cross[0]); F2=f|(1<<cross[1])
            fwd[(min(F1,F2),max(F1,F2))].append((f,T))
    inj=all(len(v)==1 for v in fwd.values())
    # backward: pairs with class pairs {a,b},{a,c},{b,c}
    pairs=0; good=0; bad2=0
    for i,m1 in enumerate([x for x,_ in F]):
        pass
    for m1,c1 in F:
        for m2,c2 in F:
            if m1>=m2: continue
            if c1=='n' or c2=='n' or c1=='e' or c2=='e': continue
            if {c1,c2} not in ({'a','b'},{'a','c'},{'b','c'}): continue
            if m1.bit_count()!=nv-2 or m2.bit_count()!=nv-2: continue
            pairs+=1
            f=m1&m2; e1=m1&~f; e2=m2&~f
            ok = (e1 and (e1&(e1-1))==0 and e2 and (e2&(e2-1))==0 and
                  f in cls and cls[f]=='n' and f.bit_count()==nv-3)
            if ok:
                T=f|e1|e2
                ok = T in cls and cls[T]=='e' and T.bit_count()==nv-1
            if ok: good+=1
            else: bad2+=1
    print(name,'n3',len(n3),'tau',len(tau),'prod',len(n3)*len(tau),'cross!=2',bad,
          'fwd_keys',len(fwd),'injective',inj,'pairs',pairs,'good',good,'bad',bad2,flush=True)
