# R1869: wide gate at n<=10 for Delta>=0, (M1)>=, (BL)>= (coefficientwise)
import json, random
from sympy import Integer, Poly, symbols, expand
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
def D_of(n, edges, u, v, w):
    A,B,Bp,E,Dd = types5(n, edges, u, v, w); Z=A+B+Bp+E+Dd
    return expand((B+Dd)*(Bp+Dd)-Z*(Dd-E))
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
def vec(p,deg):
    P=Poly(expand(p),t); return [int(P.coeff_monomial(t**k)) for k in range(deg+1)]
rng=random.Random(1869); deg=24
s1=s1f=0; s2=s2f=0; s3=s3f=0
ex=[]
for _ in range(300):
    n=rng.choice([4,5,6,7,8,9,10])
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    if len(allE)<2: continue
    m=rng.randint(n-1, min(len(allE), n+4, 14))
    e=rng.sample(allE,m)
    u,v,w=rng.sample(range(n),3)
    D0=D_of(n,e,u,v,w)
    s1+=1
    if min(vec(D0,deg))<0:
        s1f+=1
        if len(ex)<3: ex.append(('Delta',n,e,(u,v,w),str(D0)))
    rest=[x for x in allE if x not in e]
    if rest:
        g=rng.choice(rest)
        D1=D_of(n,e+[g],u,v,w)
        s2+=1
        if min(vec(expand(D1-D0),deg))<0:
            s2f+=1
            if len(ex)<6: ex.append(('M1',n,e,g,(u,v,w)))
        if len(set(g)&{u,v,w})<=1:
            n2,e2,u2,v2,w2=contract(n,e+[g],g,u,v,w)
            A,B,Bp,E,Dd=types5(n,e,u,v,w)
            a,b,bp,ee,d=types5(n2,e2,u2,v2,w2)
            Phi=expand(ee*(A+B+Bp+E+Dd)+(B+E)*bp+(Bp+E)*b-(Dd-E)*(ee+a)-A*d)
            s3+=1
            if min(vec(Phi,deg))<0:
                s3f+=1
                if len(ex)<9: ex.append(('BL',n,e,g,(u,v,w),str(Phi)))
print('Delta>=0 coeffwise: fails %d / %d' % (s1f, s1))
print('(M1)>= coeffwise:   fails %d / %d' % (s2f, s2))
print('(BL)>= coeffwise:   fails %d / %d' % (s3f, s3))
for x in ex: print('EX:', x)
