# R1877: if c(H/g) = lambda * c(H) then Phi = 2*lambda*Delta(H).
# Test the frequency of the proportional case and the identity.
import random
from sympy import Integer, symbols, expand, simplify, cancel, Poly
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
def D_of(n,e,u,v,w):
    A,B,Bp,E,Dd=types5(n,e,u,v,w); Z=A+B+Bp+E+Dd
    return expand((B+Dd)*(Bp+Dd)-Z*(Dd-E))
def Phi(c, cp):
    A,B,Bp,E,Dd=c; a,b,bp,ee,d=cp
    return expand(ee*(A+B+Bp+E+Dd)+(B+E)*bp+(Bp+E)*b-(Dd-E)*(ee+a)-A*d)
def proportional(c, cp):
    """return lambda if cp = lam*c (componentwise), else None"""
    lam=None; idx=None
    for i in range(5):
        if c[i]!=0:
            cand=cancel(cp[i]/c[i])
            if lam is None: lam=cand; idx=i
            elif simplify(lam-cand)!=0: return None
    if lam is None: return None
    if all(expand(cp[i]-lam*c[i])==0 for i in range(5)): return lam
    return None
rng=random.Random(1877); prop=0; cases=0; okid=0; lamneg=0; ex=[]
for _ in range(200):
    n=rng.choice([4,5,6,7])
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    m=rng.randint(n-1, min(len(allE)-1,n+3))
    e=rng.sample(allE,m); rest=[x for x in allE if x not in e]
    if not rest: continue
    g=rng.choice(rest); u,v,w=rng.sample(range(n),3)
    if len(set(g)&{u,v,w})==2: continue
    c=types5(n,e,u,v,w); n2,e2,u2,v2,w2=contract(n,e+[g],g,u,v,w); cp=types5(n2,e2,u2,v2,w2)
    cases+=1
    lam=proportional(c,cp)
    if lam is not None:
        prop+=1
        phi=Phi(c,cp); pred=expand(2*lam*D_of(n,e,u,v,w))
        if expand(phi-pred)==0: okid+=1
        else: ex.append(('ID',n,e,g,(u,v,w),str(lam),str(phi),str(pred)))
        if Poly(expand(lam),t).as_expr()!=0 and min(int(x) for x in Poly(expand(lam),t).all_coeffs())<0: lamneg+=1
print('cases %d, proportional %d, identity Phi=2*lam*Delta holds %d' % (cases, prop, okid))
print('lambda with a negative coefficient: %d' % lamneg)
for x in ex[:4]: print('  FAIL', x)
# the (0,1,2) path family with i>=3: proportionality should hold and Delta(H)=0
print('\n--- (0,1,2) path family, i>=3 ---')
cnt=0; propp=0
for n in range(6,10):
    H=[(i,i+1) for i in range(n-1)]
    for i in range(3,n-1):
        for j in range(i+1,n):
            n2,e2,u2,v2,w2=contract(n,H+[(i,j)],(i,j),0,1,2)
            c=types5(n,H,0,1,2); cp=types5(n2,e2,u2,v2,w2)
            cnt+=1
            if proportional(c,cp) is not None: propp+=1
print('proportional in %d / %d ; Delta(P_n,(0,1,2)) = %s' % (propp, cnt, D_of(6,[(i,i+1) for i in range(5)],0,1,2)))
