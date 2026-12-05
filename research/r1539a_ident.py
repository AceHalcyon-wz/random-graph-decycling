# -*- coding: utf-8 -*-
"""R1539: identity N=(C+D)(Z-gamma)+xi*zeta-delta*gamma, R=4CD+xi*zeta+(C+D)(xi+zeta)+delta(C+D-gamma);
and test convexity of R as function of a single edge weight w_e: R = A + B*w + C*w^2, is C>=0?"""
import itertools, random, sympy as sp

TERMS=(0,1,2,3)
def canon(comp, terms):
    mp={}; out=[]
    for t in terms:
        c=comp[t]
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)

def Zpolys(n,E,W,terms=TERMS):
    m=len(E); Zpi={}
    for mask in range(1<<m):
        p=list(range(n))
        def find(x):
            while p[x]!=x: p[x]=p[p[x]]; x=p[x]
            return x
        ok=True; w=sp.Integer(1)
        for i in range(m):
            if mask>>i&1:
                a,b=E[i]
                ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                p[ra]=rb; w*=W[i]
        if not ok: continue
        comp=[find(x) for x in range(n)]
        part=canon(comp,terms)
        Zpi[part]=Zpi.get(part,0)+w
    return Zpi

def quantities(Zpi):
    Z=sp.expand(sum(Zpi.values()))
    def S(f): return sp.expand(sum(v for k,v in Zpi.items() if f(k)))
    Cq=S(lambda k: k[0]==k[2] and k[1]==k[3] and k[0]!=k[1])
    Dq=S(lambda k: k[0]==k[3] and k[1]==k[2] and k[0]!=k[1])
    xi=S(lambda k: k[0]==k[1] and k[2]!=k[3])
    zeta=S(lambda k: k[0]!=k[1] and k[2]==k[3])
    gam=S(lambda k: k[0]==k[1] and k[2]==k[3])
    delta=S(lambda k: k[0]!=k[1] and k[2]!=k[3] and not(k[0]==k[2] and k[1]==k[3]) and not(k[0]==k[3] and k[1]==k[2]))
    return Z,Cq,Dq,xi,zeta,gam,delta

def check_identities(Zpi):
    Z,C,D,xi,zeta,gam,delta=quantities(Zpi)
    ZnotX=sp.expand(Z-gam-xi); ZnotY=sp.expand(Z-gam-zeta)
    N=sp.expand(ZnotX*ZnotY-Z*delta)
    X=sp.expand(C-D); R=sp.expand(N-X*X)
    Nid=sp.expand((C+D)*(Z-gam)+xi*zeta-delta*gam)
    Rid=sp.expand(4*C*D+xi*zeta+(C+D)*(xi+zeta)+delta*(C+D-gam))
    return sp.expand(N-Nid), sp.expand(R-Rid), R, X, N

rng=random.Random(2026)
print('=== identity check on random graphs, random integer weights ===')
bad=0; tested=0; rneg=0
for trial in range(30):
    n=rng.choice([4,5,6,7])
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp)
    m=rng.randint(1,min(len(allp),10))
    E=[tuple(sorted(e)) for e in allp[:m]]
    W=[sp.Integer(rng.choice([1,2,3])) for _ in E]
    Zpi=Zpolys(n,E,W)
    dN,dR,R,X,N=check_identities(Zpi)
    tested+=1
    if dN!=0 or dR!=0:
        bad+=1; print(' MISMATCH n=%d E=%s dN=%s dR=%s'%(n,E,dN,dR))
    # check R>=0 as function: R is polynomial in t; check coeffs >=0? 
    t=sp.Symbol('t')
    if R!=0:
        pp=sp.Poly(sp.expand(R),t)
        # N and R computed above are polynomials in t with integer coeffs
        if any(c<0 for c in pp.all_coeffs()):
            pass
print('identity tested',tested,'mismatches',bad)

print('=== base family general weights: check identity reproduces R=be(1+b+e)+cd(1+c+d) ===')
b,e,c,d,s0,s5=sp.symbols('b e c d s0 s5', positive=True)
# edges: ua (b), vb (e), ub (c), va (d), uv (s0), ab (s5)
E=[(0,2),(1,3),(0,3),(1,2),(0,1),(2,3)]
W=[b,e,c,d,s0,s5]
Zpi=Zpolys(4,E,W)
dN,dR,R,X,N=check_identities(Zpi)
print('identity mismatches:', sp.simplify(dN), sp.simplify(dR))
print('R == be(1+b+e)+cd(1+c+d) ?', sp.simplify(R-(b*e*(1+b+e)+c*d*(1+c+d)))==0)
print('R =', sp.factor(R))
print('N =', sp.factor(N))
