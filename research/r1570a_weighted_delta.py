import sympy as sp, itertools, sys
sys.setrecursionlimit(100000)

def comps(n, edges, mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if not (mask>>i)&1: continue
        ru,rv=find(u),find(v)
        if ru==rv: return None
        par[ru]=rv
    return [find(v) for v in range(n)]

def typ(lab,T):
    g,a,b=T; lg,la,lb=lab[g],lab[a],lab[b]
    if lg==la==lb: return 'I'
    if lg==la: return 'T1'
    if lg==lb: return 'T2'
    if la==lb: return 'P'
    return 'S'

SIGN={('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1}

def delta_weighted(n,edges,T=(0,1,2)):
    m=len(edges); full=(1<<m)-1
    U=sp.symbols('u0:%d'%m); V=sp.symbols('v0:%d'%m)
    tot=sp.Integer(0)
    for mask in range(1<<m):
        A=comps(n,edges,mask)
        if A is None: continue
        B=comps(n,edges,full^mask)
        if B is None: continue
        t=(typ(A,T),typ(B,T)); s=SIGN.get(t,0)
        if s==0: continue
        mono=s
        for i in range(m):
            mono*= U[i] if (mask>>i)&1 else V[i]
        tot+=mono
    return sp.expand(tot)

# test graphs: n=5, m=6, various shapes
tests=[
 [(0,3),(0,4),(1,3),(1,4),(2,3),(2,4)],
 [(0,1),(0,3),(1,4),(2,3),(2,4),(3,4)],
 [(0,3),(1,3),(2,3),(3,4),(0,1),(1,2)],
 [(0,1),(0,2),(0,3),(1,2),(1,4),(2,4)],
]
for E in tests:
    d=delta_weighted(5,E)
    print(E,'-> weighted delta =',d)

# also specializations: u=v=1 gives plain delta; u=1,v=t gives t-polynomial version
for E in tests:
    m=len(E)
    t=sp.symbols('t')
    d=delta_weighted(5,E)
    subs={}
    for i in range(m):
        subs[sp.Symbol('u%d'%i)]=1; subs[sp.Symbol('v%d'%i)]=t
    print(E,'-> t-form:',sp.factor(d.subs(subs)))