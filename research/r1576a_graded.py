
# -*- coding: utf-8 -*-
import sympy as sp
import random
x,y=sp.symbols('x y')
def partitions_of(n):
    res=[]
    def rec(i,cur,mx):
        if i==n: res.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return res
def nblocks(pi): return len(set(pi))
def mobius(pi,tau):
    for i in range(len(pi)):
        for j in range(len(pi)):
            if pi[i]==pi[j] and tau[i]!=tau[j]: return 0
    bs={}
    for i,b in enumerate(tau): bs.setdefault(b,[]).append(i)
    val=1
    for b,vs in bs.items():
        k=len({pi[v] for v in vs}); f=1
        for t in range(2,k): f*=t
        val*=((-1)**(k-1))*f
    return val
def finer(a,b):
    for i in range(len(a)):
        for j in range(len(a)):
            if a[i]==a[j] and b[i]!=b[j]: return False
    return True
def tcoarser(rho,tau,terms):
    for i in range(len(rho)):
        for j in range(len(rho)):
            if rho[i]==rho[j] and tau[terms[i]]!=tau[terms[j]]: return False
    return True
def term_of(lab,terms):
    t=[lab[q] for q in terms]
    if t[0]==t[1]==t[2]: return 0
    if t[0]==t[1]: return 1
    if t[0]==t[2]: return 2
    if t[1]==t[2]: return 3
    return 4
def lab_of(n,edges,mask):
    p=list(range(n))
    def f(a):
        while p[a]!=a: p[a]=p[p[a]]; a=p[a]
        return a
    for k,(u,v) in enumerate(edges):
        if mask>>k&1:
            a,b=f(u),f(v)
            if a!=b: p[a]=b
    roots={}; out=[]
    for v in range(n):
        r=f(v)
        if r not in roots: roots[r]=len(roots)
        out.append(roots[r])
    return out,nblocks(out)
TP=[(0,0,0),(0,0,1),(0,1,0),(0,1,1),(0,1,2)]
SGN={(4,0):1,(3,1):-1,(3,2):-1,(1,2):-1}   # (alpha,beta) in TP index: S=4,I=0,T1=1,T2=2,P=3
def run(n,edges,terms):
    m=len(edges); P=partitions_of(n); np_=len(P)
    # gx[ri][pi] poly in x ; gy similarly in y
    gx=[[None]*np_ for _ in TP]; gy=[[None]*np_ for _ in TP]
    for ri,rho in enumerate(TP):
        for i,pi in enumerate(P):
            sx=sp.Integer(0); sy=sp.Integer(0)
            for j,tau in enumerate(P):
                mu=mobius(pi,tau)
                if mu==0: continue
                if not tcoarser(rho,tau,terms): continue
                sx+=mu*x**nblocks(tau); sy+=mu*y**nblocks(tau)
            gx[ri][i]=sx; gy[ri][i]=sy
    overlap=[[0]*np_ for _ in range(np_)]
    feas=[[True]*np_ for _ in range(np_)]
    for i,pi in enumerate(P):
        for j,sg in enumerate(P):
            f=1; ok=True
            for (u,v) in edges:
                a=(pi[u]==pi[v]); b=(sg[u]==sg[v])
                if a and b: f*=2
                elif a or b: pass
                else: ok=False; break
            feas[i][j]=ok; overlap[i][j]=f
    W=[[sp.Integer(0)]*5 for _ in range(5)]
    for ri in range(5):
        for si in range(5):
            tot=sp.Integer(0)
            for i in range(np_):
                g1=gx[ri][i]
                if g1==0: continue
                for j in range(np_):
                    if not feas[i][j]: continue
                    g2=gy[si][j]
                    if g2==0: continue
                    tot+=g1*g2*overlap[i][j]
            W[ri][si]=sp.expand(tot)
    V=[[sp.Integer(0)]*5 for _ in range(5)]
    for ia in range(5):
        pa=TP[ia]
        for ib in range(5):
            pb=TP[ib]; tot=sp.Integer(0)
            for ri,rho in enumerate(TP):
                if not finer(pa,rho): continue
                ma=mobius(pa,rho)
                if ma==0: continue
                for si,sg in enumerate(TP):
                    if not finer(pb,sg): continue
                    mb=mobius(pb,sg)
                    if mb==0: continue
                    tot+= ma*mb*W[ri][si]
            V[ia][ib]=sp.expand(tot)
    S=sp.Integer(0)
    for (a,b),s in SGN.items(): S+=s*V[a][b]
    S=sp.expand(S)
    # direct
    D={}
    for mask in range(1<<m):
        la,cA=lab_of(n,edges,mask); lb,cB=lab_of(n,edges,(1<<m)-1^mask)
        t=(term_of(la,terms),term_of(lb,terms))
        key=(cA,cB)
        D.setdefault(t,{}).setdefault(key,0)
        D[t][key]+=1
    Dd=sp.Integer(0)
    for (a,b),s in SGN.items():
        for (dA,dB),c in D.get((a,b),{}).items():
            Dd+=s*c*x**dA*y**dB
    Dd=sp.expand(Dd)
    return S,Dd,V,D
random.seed(11)
graph=[(0,4),(2,4),(0,3),(2,3),(1,2),(3,4)]
n=5; terms=(0,1,2)
S,Dd,V,D=run(n,graph,terms)
print('GRAPH',graph)
print('S(formula)  =',sp.factor(S))
print('S(direct)   =',sp.factor(Dd))
print('diff zero?  ',sp.expand(S-Dd)==0)
print('S expanded  =',S)
pol=sp.Poly(S,x,y)
print('terms:',sorted([(m_,c_) for m_,c_ in pol.terms()],key=lambda z:sum(z[0])))
# lowest total degree part
terms_=pol.terms()
mind=min(sum(m_) for m_,c_ in terms_)
low=sp.expand(sum(c_*x**m_[0]*y**m_[1] for m_,c_ in terms_ if sum(m_)==mind))
print('D =',2*n-len(graph),' lowest degree',mind,' low part =',low)
