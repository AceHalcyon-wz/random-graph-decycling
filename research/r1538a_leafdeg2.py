# -*- coding: utf-8 -*-
"""R1538-A: (1) base formula nv=4 only (distinct terminals) verification;
(2) Z_D1 = W_ua W_vb, Z_D2 = W_ub W_va for base family;
(3) leaf lemma: nonterminal leaf z (edge zx, weight w): R(H) = (1+w)^2 R(H-z), M_R = 2R(H-z);
(4) degree-2 nonterminal z (neighbors x,y, weights a,b): Q := (R(H) - (1+a+b)^2 R(H0))/(a b), test Q>=0."""
import itertools, random, sympy as sp

def canon(comp, terms):
    mp={}; out=[]
    for t in terms:
        c=comp[t]
        if c not in mp: mp[c]=len(mp)
        out.append(mp[c])
    return tuple(out)

def Zpolys(n, E, W, terms):
    m=len(E); Zpi={}
    for mask in range(1<<m):
        p=list(range(n))
        def find(x):
            while p[x]!=x:
                p[x]=p[p[x]]; x=p[x]
            return x
        ok=True; w=sp.Integer(1)
        for i in range(m):
            if mask>>i&1:
                a,b=E[i]
                if a==b: ok=False; break
                ra,rb=find(a),find(b)
                if ra==rb: ok=False; break
                p[ra]=rb; w*=W[i]
        if not ok: continue
        comp=[find(x) for x in range(n)]
        part=canon(comp,terms)
        Zpi[part]=Zpi.get(part,0)+w
    return Zpi

def Rfun(Zpi):
    def S(pred): return sp.expand(sum(v for k,v in Zpi.items() if pred(k)))
    Z=S(lambda k: True)
    ZnotX=S(lambda k: k[0]!=k[1]); ZnotY=S(lambda k: k[2]!=k[3])
    ZBAD=S(lambda k: k[0]!=k[1] and k[2]!=k[3] and not(k[0]==k[2] and k[1]==k[3]) and not(k[0]==k[3] and k[1]==k[2]))
    ZD1=S(lambda k: k[0]==k[2] and k[1]==k[3] and k[0]!=k[1])
    ZD2=S(lambda k: k[0]==k[3] and k[1]==k[2] and k[0]!=k[1])
    X=sp.expand(ZD1-ZD2); N=sp.expand(ZnotX*ZnotY-Z*ZBAD)
    return Z, X, sp.expand(N-X*X), ZD1, ZD2

TERMS=(0,1,2,3)
rng=random.Random(4321)

# ---------- (1)+(2) base family, nv=4 distinct terminals ----------
print('--- (1)(2) base family nv=4 ---')
mism=0; tested=0; xmis=0
for trial in range(40):
    E=[]; W=[]
    for pr in itertools.combinations(TERMS,2):
        for _ in range(rng.choice([0,0,1,1,2,3])):
            E.append(pr); W.append(sp.Integer(rng.choice([1,2,3])))
    if not E: continue
    Z,X,R,ZD1,ZD2 = Rfun(Zpolys(4,E,W,TERMS))
    def Wc(x,y): return sum(w for (u,v),w in zip(E,W) if {u,v}=={x,y})
    u,v,a,b = TERMS
    form = Wc(u,a)*Wc(v,b)*(1+Wc(u,a)+Wc(v,b)) + Wc(u,b)*Wc(v,a)*(1+Wc(u,b)+Wc(v,a))
    tested+=1
    if sp.expand(R-form)!=0: mism+=1
    if sp.expand(X-(Wc(u,a)*Wc(v,b)-Wc(u,b)*Wc(v,a)))!=0: xmis+=1
    if sp.expand(ZD1-Wc(u,a)*Wc(v,b))!=0 or sp.expand(ZD2-Wc(u,b)*Wc(v,a))!=0: xmis+=1
print('base nv=4 tested',tested,'R-formula mismatches',mism,'X/ZD mismatches',xmis)

# ---------- (3) leaf lemma ----------
print('--- (3) leaf lemma ---')
bad=0; ncase=0
for trial in range(12):
    n0=rng.choice([5,6]); m0=rng.randint(n0-1,min(n0+2,n0*(n0-1)//2))
    allp=[(i,j) for i in range(n0) for j in range(i+1,n0)]
    rng.shuffle(allp)
    E0=[tuple(sorted(e)) for e in allp[:m0]]
    W0=[sp.Integer(rng.choice([1,2])) for _ in E0]
    z=n0; x=rng.choice([0,1,2,3, rng.randrange(n0)])
    w=sp.Integer(rng.choice([1,2,3]))
    E=E0+[(min(x,z),max(x,z))]; W=W0+[w]
    Z0,X0,R0,_,_ = Rfun(Zpolys(n0,E0,W0,TERMS))
    Z,X,R,_,_ = Rfun(Zpolys(n0+1,E,W,TERMS))
    ncase+=1
    if sp.expand(R-(1+w)**2*R0)!=0:
        bad+=1
        print(' LEAF MISMATCH x=%s w=%s Rdiff=%s' % (x,w,sp.expand(R-(1+w)**2*R0)))
print('leaf cases',ncase,'mismatches',bad)

# ---------- (4) degree-2 nonterminal vertex ----------
print('--- (4) degree-2 z ---')
negQ=0; ncase=0; Qs=[]
for trial in range(10):
    n0=rng.choice([5,6]); m0=rng.randint(3,min(6,n0*(n0-1)//2))
    allp=[(i,j) for i in range(n0) for j in range(i+1,n0)]
    rng.shuffle(allp)
    E0=[tuple(sorted(e)) for e in allp[:m0]]
    W0=[sp.Integer(1) for _ in E0]
    z=n0
    xs=rng.sample(range(n0),2); x,y=sorted(xs)
    a=sp.Integer(rng.choice([1,2])); b=sp.Integer(rng.choice([1,2]))
    E=E0+[(x,z),(y,z)]; W=W0+[a,b]
    Z0,X0,R0,_,_ = Rfun(Zpolys(n0,E0,W0,TERMS))
    Z,X,R,_,_ = Rfun(Zpolys(n0+1,E,W,TERMS))
    ncase+=1
    num=sp.expand(R-(1+a+b)**2*R0)
    Q=sp.expand(num/(a*b))
    # substitute numeric t: use R0 numeric? R0 symbolic in t. evaluate at t=2
    tv=2
    def ev(p): 
        res=0
        for i,c in enumerate(sp.Poly(p,sp.Symbol('t')).all_coeffs()[::-1] if p!=0 else [0]): res+=c*tv**i
        return res
    # polynomials in t
    t=sp.Symbol('t')
    def evp(p):
        if p==0: return 0
        pp=sp.Poly(sp.expand(p),t)
        return sum(c*tv**int(m[0]) for m,c in pp.terms())
    Qv=sp.nsimplify(evp(Q)) if Q!=0 else 0
    Qs.append(Qv)
    if Qv<0:
        negQ+=1
        print('  NEG Q: n0=%d E0=%s x=%d y=%d a=%s b=%s Q=%s Qv=%s' % (n0,E0,x,y,a,b,Q,Qv))
print('deg2 cases',ncase,'Q<0 count',negQ)
print('Q values sample', Qs[:10])
