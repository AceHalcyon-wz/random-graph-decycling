"""R2106: v-arm crossing-edge coverage on MTP-domain triples."""
import sys, itertools
from collections import defaultdict
sys.path.insert(0,'.')
from hall_correct_2106 import forests, cls, tmed, arm_edges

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

def stats(name,n,E,u,v,w):
    FS=forests(n,E)
    c={mk:cls(n,E,mk,u,v,w) for mk in FS}
    by={}
    for mk in FS: by.setdefault(c[mk],[]).append(mk)
    on1=by.get('1',[]); on5=by.get('5',[])
    tot=0; cov_v=0; cov_any=0; resid=[]
    for F in on1:
        m=tmed(n,E,F,u,v,w)
        if m is None: continue
        Av=arm_edges(n,E,F,m,v)
        for G in on5:
            tot+=1
            cg=comps(n,E,G)
            okv=False
            for i in range(len(E)):
                if (Av>>i)&1:
                    a,b=E[i]
                    if cg[a]!=cg[b]: okv=True; break
            if okv: cov_v+=1; cov_any+=1
            else:
                # u/w arm crossing edges
                oku=okw=False
                raw=lambda A: [E[i] for i in range(len(E)) if (A>>i)&1]
                for arm in (arm_edges(n,E,F,m,u), arm_edges(n,E,F,m,w)):
                    for (a,b) in raw(arm):
                        if cg[a]!=cg[b]: oku=True; break
                    if oku: break
                if oku: cov_any+=1
                else: resid.append((F,G))
    return tot,cov_v,cov_any,len(resid)

if __name__=='__main__':
    named = {
      'C5':(5,[(0,1),(1,2),(2,3),(3,4),(4,0)]),
      'C6':(6,[(i,(i+1)%6) for i in range(6)]),
      'C7':(7,[(i,(i+1)%7) for i in range(7)]),
      'K33':(6,[(a,3+b) for a in range(3) for b in range(3)]),
      'Q3':(8,[(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]),
      'Petersen':(10,[(i,(i+1)%5) for i in range(5)]+[(i,i+5) for i in range(5)]+[(i+5,((i+2)%5)+5) for i in range(5)]),
      'K4':(4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]),
      'W4':(5,[(0,1),(1,2),(2,3),(3,0),(0,4),(1,4),(2,4),(3,4)]),
    }
    for name,(n,E) in named.items():
        Es={frozenset(x) for x in E}
        tr=[(u,v,w) for (u,v,w) in itertools.combinations(range(n),3) if frozenset((u,v)) not in Es and frozenset((v,w)) not in Es]
        T=TV=TA=R=0; worst=None
        for (u,v,w) in tr:
            t,cv,ca,r=stats(name,n,E,u,v,w)
            T+=t; TV+=cv; TA+=ca; R+=r
            if r and (worst is None or r>worst[0]): worst=(r,(u,v,w),t,cv,ca)
        print(f'{name}: triples={len(tr)} bad={T} varm_cov={TV} anyarm_cov={TA} residual={R} worst={worst}')
