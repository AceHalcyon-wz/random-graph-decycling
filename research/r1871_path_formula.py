# R1871: closed form for (BL) on paths: P_n, terminals (0,1,n-1), chord (0,j)
#   conjecture: Phi = [t(1+t)]^(n-1-j) * Z(C_{j-1})^2,  Z(C_k) = (1+t)^k - t^k
import itertools
from sympy import Integer, symbols, expand, simplify, factor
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
def Phi(Hn,He,g,u,v,w):
    A,B,Bp,E,Dd=types5(Hn,He,u,v,w)
    n2,e2,u2,v2,w2=contract(Hn,He+[g],g,u,v,w)
    a,b,bp,ee,d=types5(n2,e2,u2,v2,w2)
    return expand(ee*(A+B+Bp+E+Dd)+(B+E)*bp+(Bp+E)*b-(Dd-E)*(ee+a)-A*d)
def ZC(k):
    return expand((1+t)**k - t**k)
ok=0; tot=0; bad=[]
for n in range(4,11):
    H=[(i,i+1) for i in range(n-1)]
    u,v,w=0,1,n-1
    for j in range(2,n):
        P=Phi(n,H,(0,j),u,v,w)
        pred=expand(t**(n-1-j)*(1+t)**(n-1-j)*ZC(j-1)**2)
        tot+=1
        if expand(P-pred)==0: ok+=1
        else: bad.append((n,j,str(P),str(pred)))
print('closed form Phi = [t(1+t)]^(n-1-j) * Z(C_{j-1})^2 :  %d / %d' % (ok,tot))
for b in bad[:5]: print('  FAIL', b)
# same family, other terminal choices, to see the scope
print('\n--- sanity: other terminals on P_n (n<=7), do they give squares? ---')
for n in [6,7]:
    H=[(i,i+1) for i in range(n-1)]
    for (u,v,w) in [(0,1,n-1),(0,1,2),(0,2,n-1),(1,2,n-1)]:
        row=[]
        for j in range(2,n):
            if len(set((0,j))&{u,v,w})==2: continue
            P=Phi(n,H,(0,j),u,v,w)
            row.append('j%d:%s' % (j, factor(P)))
        print('  P_%d uvw=%s  %s' % (n,(u,v,w),' | '.join(row)))
