# -*- coding: utf-8 -*-
"""R1546：检验 v(H+xy)=v(H)+t v(H^{x~y}) 与 sigma_H(x,y)=beta(v(H),v(H^{x~y})) >=coeff 0。"""
import importlib.util, os, sys, itertools, random, json, collections
sys.stdout.reconfigure(encoding='utf-8')
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
PARTS=[(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1),(0,0,1,2),(0,1,0,0),(0,1,0,1),(0,1,0,2),(0,1,1,0),(0,1,1,1),(0,1,1,2),(0,1,2,0),(0,1,2,1),(0,1,2,2),(0,1,2,3)]
def same(p,i,j): return p[i]==p[j]
D1=(0,1,0,1); D2=(0,1,1,0)
NOTX=[p for p in PARTS if not same(p,0,1)]
NOTY=[p for p in PARTS if not same(p,2,3)]
S5=[p for p in PARTS if (not same(p,0,1)) and (not same(p,2,3)) and p not in (D1,D2)]
IDX={p:i for i,p in enumerate(PARTS)}
CACHE={}
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def addp(x,y,s=1):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+s*(y[i] if i<len(y) else 0) for i in range(n)])
def pmul(a,b):
    if not a or not b: return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y: out[i+j]+=x*y
    return trim(out)
def vadd(x,y): return [addp(x[i],y[i]) for i in range(15)]
def Q(v):
    sx=[0]; sy=[0]; sa=[0]; sb=[0]
    for i,p in enumerate(PARTS):
        if p in NOTX: sx=addp(sx,v[i])
        if p in NOTY: sy=addp(sy,v[i])
        sa=addp(sa,v[i])
        if p in S5: sb=addp(sb,v[i])
    q=addp(pmul(sx,sy), pmul(sa,sb), -1)
    x=addp(v[IDX[D1]],v[IDX[D2]],-1)
    return addp(q,pmul(x,x),-1)
def beta(x,y): return addp(addp(Q(vadd(x,y)),Q(x),-1),Q(y),-1)
def nonneg(p): return all(c>=0 for c in p)
def mk(n,E):
    k=(n,tuple(sorted(tuple(sorted(e)) for e in E)))
    if k in CACHE: return CACHE[k]
    d=rr.partition_polys(n,list(k[1]),TERMS)
    v=[trim(d.get(p,[0])) for p in PARTS]
    CACHE[k]=v; return v
def Rof(n,E): return trim(rr.N_X_R(n,list(E),TERMS)[2])
def identify(n,E,x,y):
    assert y>3
    mp={}
    for v in range(n):
        if v==y: continue
        mp[v]=v if v<y else v-1
    mp[y]=mp[x]
    out=[]
    for a,b in E:
        na,nb=mp[a],mp[b]
        if na==nb: continue
        out.append((min(na,nb),max(na,nb)))
    return n-1,out
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
def test_identity():
    random.seed(11); stat=collections.Counter()
    for _ in range(60):
        n=random.choice([5,6,6,7])
        Vn=list(itertools.combinations(range(n),2))
        m=random.randint(n-1,min(9,len(Vn))); E=sorted(random.sample(Vn,m))
        c=comps(n,E)
        if len({c[t] for t in TERMS})>1: continue
        non=[v for v in range(n) if v>3]
        if len(non)<2: continue
        for x,y in itertools.combinations(non,2):
            E2=sorted(set(E)|{(x,y)})
            if (x,y) in E: continue
            try:
                n1,E1=identify(n,E,x,y)
                vH=mk(n,E); vI=mk(n1,E1); vHp=mk(n,E2)
            except Exception as ex:
                stat['skip']+=1; continue
            stat['pairs']+=1
            if [addp(vH[i],[0]+vI[i]) for i in range(15)]==vHp: stat['identity_ok']+=1
            s=beta(vH,vI)
            if nonneg(s): stat['sigma_nonneg']+=1
            else:
                stat['sigma_neg']+=1
                if stat['sigma_neg']<4: print("SIGMA NEG n",n,"E",E,"x,y",x,y,"sigma",s)
            if nonneg(Rof(n1,E1)): stat['Rid_nonneg']+=1
    print("identity test:",dict(stat))
test_identity()
