# R1878: exhaustive census at n=5: all graphs, terminals (0,1,2), all non-edges g.
import itertools
from sympy import Integer, symbols, expand, Poly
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
def Phi(c, cp):
    A,B,Bp,E,Dd=c; a,b,bp,ee,d=cp
    return expand(ee*(A+B+Bp+E+Dd)+(B+E)*bp+(Bp+E)*b-(Dd-E)*(ee+a)-A*d)
n=5; u,v,w=0,1,2
allE=[(i,j) for i in range(n) for j in range(i+1,n)]
m_all=len(allE)
bad=0; zeros=0; pos=0; cases=0; mins=[]; ex=[]
tpset={(u,v),(v,w),(u,w)}
for mask in range(1<<m_all):
    e=[allE[i] for i in range(m_all) if (mask>>i)&1]
    if len(e)>11: continue
    c=types5(n,e,u,v,w)
    for g in allE:
        if g in e: continue
        if set(g) in [set(x) for x in tpset]: continue
        n2,e2,u2,v2,w2=contract(n,e+[g],g,u,v,w)
        cp=types5(n2,e2,u2,v2,w2)
        P=Phi(c,cp); cases+=1
        ok = P==0 or min(int(x) for x in Poly(P,t).all_coeffs())>=0
        if not ok:
            bad+=1
            if len(ex)<3: ex.append((e,g,str(P)))
        if P==0: zeros+=1
        else:
            pos+=1
            mins.append((int(Poly(P,t).all_coeffs()[-1]) if P!=0 else 0, str(P), str(e), str(g)))
print('n=5 exhaustive census, terminals (0,1,2), all non-terminal-pair non-edges g:')
print('  cases %d ; Phi<0 coefficientwise: %d ; Phi==0: %d ; Phi>0: %d' % (cases, bad, zeros, pos))
mins.sort()
print('  smallest positive examples (by constant term):')
for m in mins[:4]: print('   const=%d  Phi=%s  H=%s  g=%s' % m)
for x in ex: print('  FAIL', x)
