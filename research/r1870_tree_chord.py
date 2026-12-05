# R1870: (BL) on the minimal family: H a tree, g a chord with <=1 terminal endpoint.
# Look for closed forms / factorisation of Phi.
import itertools
from sympy import Integer, Poly, symbols, expand, factor
t = symbols('t')
def types5(n, edges, u, v, w):
    m=len(edges); c=[Integer(0)]*5
    for mask in range(1<<m):
        par=list(range(n))
        def find(x):
            while par[x]!=x:
                par[x]=par[par[x]]; x=par[x]
            return x
        k=0; ok=True
        for i,(p,q) in enumerate(edges):
            if (mask>>i)&1:
                rp,rq=find(p),find(q)
                if rp==rq: ok=False; break
                par[rp]=rq; k+=1
        if not ok: continue
        wgt=t**k
        uv=find(u)==find(v); vw=find(v)==find(w); uw=find(u)==find(w)
        if uv and vw: c[4]+=wgt
        elif uv: c[1]+=wgt
        elif vw: c[2]+=wgt
        elif uw: c[3]+=wgt
        else: c[0]+=wgt
    return c
def contract(n, edges, g, u,v,w):
    x,y=g; keep,drop=min(x,y),max(x,y)
    def m(a): return keep if a==drop else a
    ne=[]
    for (p,q) in edges:
        p2,q2=m(p),m(q)
        if p2!=q2: ne.append((p2,q2))
    verts=sorted(i for i in range(n) if i!=drop); idx={a:i for i,a in enumerate(verts)}
    ne=[(idx[p],idx[q]) for (p,q) in ne]
    return n-1,ne,idx[m(u)],idx[m(v)],idx[m(w)]
def Phi(Hn, He, g, u,v,w):
    A,B,Bp,E,Dd = types5(Hn, He, u,v,w)
    n2,e2,u2,v2,w2 = contract(Hn, He+[g], g, u,v,w)
    a,b,bp,ee,d = types5(n2,e2,u2,v2,w2)
    return expand(ee*(A+B+Bp+E+Dd)+(B+E)*bp+(Bp+E)*b-(Dd-E)*(ee+a)-A*d)
print('--- path P_n, terminals (0,1,2), g=(i,j) ---')
for n in [5,6]:
    H=[(i,i+1) for i in range(n-1)]
    for g in itertools.combinations(range(n),2):
        if tuple(sorted(g)) in [tuple(sorted(e)) for e in H]: continue
        u,v,w=0,1,2
        if len(set(g)&{u,v,w})==2: continue
        P=Phi(n,H,g,u,v,w)
        print('n=%d g=%s dist=%d  Phi=%s' % (n,g,g[1]-g[0],factor(P)))
print()
print('--- star K1,n-1 (center n-1), terminals (0,1,2), g=(i,j) ---')
for n in [5,6]:
    H=[(i,n-1) for i in range(n-1)]
    for g in itertools.combinations(range(n),2):
        if tuple(sorted(g)) in [tuple(sorted(e)) for e in H]: continue
        u,v,w=0,1,2
        if len(set(g)&{u,v,w})==2: continue
        P=Phi(n,H,g,u,v,w)
        print('n=%d g=%s  Phi=%s' % (n,g,factor(P)))
print()
print('--- path P_6, terminals (0,1,5) ---')
n=6; H=[(i,i+1) for i in range(n-1)]; u,v,w=0,1,5
for g in itertools.combinations(range(n),2):
    if tuple(sorted(g)) in [tuple(sorted(e)) for e in H]: continue
    if len(set(g)&{u,v,w})==2: continue
    print('g=%s  Phi=%s' % (g, factor(Phi(n,H,g,u,v,w))))
