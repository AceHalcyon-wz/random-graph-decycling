
# -*- coding: utf-8 -*-
# r1577f_universal.py : test S(x,y) = 2^{n-3} x^2 y (x-y) at m=2n-4, and count N(sep,join)
import itertools, random
import sympy as sp

def labels(n,edges,mask):
    par=list(range(n))
    def find(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if mask>>i&1:
            ru,rv=find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; nxt=0; lab=[0]*n
    for v in range(n):
        r=find(v)
        if r not in mp: mp[r]=nxt; nxt+=1
        lab[v]=mp[r]
    return lab

TOP=(0,0,0); T1=(0,0,1); T2=(0,1,0); PA=(0,1,1); BOT=(0,1,2)
def tpart(lab):
    a,b,c=lab[0],lab[1],lab[2]
    if a==b==c: return TOP
    if a==b: return T1
    if a==c: return T2
    if b==c: return PA
    return BOT
SGN={(BOT,TOP):1,(PA,T1):-1,(PA,T2):-1,(T1,T2):-1}

def analyse(n,edges):
    m=len(edges); terms={}; cnt={'SI':0,'neg':0,'neg_all':0}; extra={}
    for mask in range(1<<m):
        la=labels(n,edges,mask)
        if la is None: continue
        lb=labels(n,edges,(1<<m)-1-mask)
        if lb is None: continue
        ta=tpart(la); tb=tpart(lb)
        s=SGN.get((ta,tb),0)
        if s==0: continue
        cA=len(set(la)); cB=len(set(lb))
        terms[(cA,cB)]=terms.get((cA,cB),0)+s
        if (ta,tb)==(BOT,TOP): cnt['SI']+=1
        else: cnt['neg']+=1
    return terms, cnt

n=5
E=[(0,4),(2,4),(0,3),(2,3),(1,2),(3,4)]
print('specific graph from r1576b:', E)
terms,cnt=analyse(n,E)
print('  terms',{k:v for k,v in terms.items() if v}, 'counts',cnt)
x,y=sp.symbols('x y')
expr=0
for (a,b),c in terms.items():
    if c: expr+=c*x**a*y**b
print('  S =',sp.factor(sp.expand(expr)))

print()
print('=== universality test: compare S to 2^{n-3} x^2 y (x-y) ===')
for n in [4,5,6,7]:
    m=2*n-4
    allE=[(i,j) for i in range(n) for j in range(i+1,n)]
    if m>len(allE):
        print('n=%d m=%d exceeds K_n edges'%(n,m)); continue
    rng=random.Random(100+n)
    target=sp.expand((2**(n-3))*x**2*y*(x-y))
    ok=0; bad=0; bad_ex=[]
    trials = 40 if n<=6 else 20
    for _ in range(trials):
        E=sorted(rng.sample(allE,m))
        terms,cnt=analyse(n,E)
        expr=sp.expand(sum(c*x**a*y**b for (a,b),c in terms.items() if c))
        if sp.simplify(expr-target)==0: ok+=1
        else:
            bad+=1
            if len(bad_ex)<2: bad_ex.append((E,sp.expand(expr),cnt))
    print('n=%d m=%d : matches 2^{n-3}x^2y(x-y): %d/%d'%(n,m,ok,ok+bad))
    for E,ex,cnt in bad_ex:
        print('    BAD', E, '->', ex, 'cnt',cnt)
