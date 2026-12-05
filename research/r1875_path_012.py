# R1875: path family with terminals (0,1,2): claimed
#   chord (0,j), j>=3 :  Phi = t^(j-2) (1+t)^(2n-4-j)
#   all other chords  :  Phi = 0
import itertools
from sympy import Integer, symbols, expand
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
ok=0; tot=0; zeros=0; ztot=0; bad=[]
for n in range(4,13):
    H=[(i,i+1) for i in range(n-1)]
    u,v,w=0,1,2
    for g in itertools.combinations(range(n),2):
        g=tuple(sorted(g))
        if g in [tuple(sorted(e)) for e in H]: continue
        if len(set(g)&{u,v,w})==2: continue
        P=Phi(n,H,g,u,v,w); tot+=1
        if g[0]==0 and g[1]>=3:
            pred=expand(t**(g[1]-2)*(1+t)**(2*n-4-g[1]))
            if expand(P-pred)==0: ok+=1
            else: bad.append((n,g,str(P),str(pred)))
        else:
            ztot+=1
            if P==0: zeros+=1
            else: bad.append((n,g,str(P),'0'))
print('chords (0,j), j>=3: closed form matches %d / %d' % (ok, tot-ztot))
print('other chords: Phi == 0 in %d / %d' % (zeros, ztot))
for b in bad[:6]: print('  FAIL', b)
