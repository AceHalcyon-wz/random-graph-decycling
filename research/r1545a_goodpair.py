# -*- coding: utf-8 -*-
"""R1545-A：M_R(e)=Bt(v(H-e),v(H/e)) 验证 + 好边对普查（修正极性化系数）。"""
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
def vadd(x,y,s=1): return [addp(x[i],y[i],s) for i in range(15)]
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
def beta(x,y):   # 整数极性化 Q(x+y)-Q(x)-Q(y)
    return addp(addp(Q(vadd(x,y)),Q(x),-1),Q(y),-1)
def Bt(x,y):     # M_R 形式：beta(x, t*y)/t
    yt=[trim([0]+list(c)) for c in y]
    d=beta(x,yt)
    if not d: return []
    assert d[0]==0, ("not divisible by t",d)
    return trim(d[1:])
def nonneg(p): return all(c>=0 for c in p)
def comps(n,E):
    par=list(range(n))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for a,b in E:
        ra,rb=f(a),f(b)
        if ra!=rb: par[ra]=rb
    return [f(i) for i in range(n)]
def vec(n,E,terms=TERMS):
    k=(n,tuple(sorted(tuple(sorted(e)) for e in E)),tuple(terms))
    if k in CACHE: return CACHE[k]
    d=rr.partition_polys(n,list(k[1]),k[2])
    v=[trim(d.get(p,[0])) for p in PARTS]
    CACHE[k]=v; return v
def Rof(n,E,terms=TERMS): return trim(rr.N_X_R(n,list(E),terms)[2])
def main():
    random.seed(2026)
    ok=bad=0
    for n,E in [(4,[(0,1),(1,2),(2,3),(3,0)]),(5,[(0,1),(0,3),(1,2)]),
                (6,[(0,4),(3,5),(2,5),(2,3),(2,4),(4,5),(1,4),(0,1),(0,3),(1,3)]),
                (5,[(0,1),(0,4),(1,2),(2,3),(3,4),(0,2),(1,3)])]:
        assert Q(vec(n,E))==Rof(n,E), ("Q!=R",n,E)
        for e in E:
            if e[0] in TERMS and e[1] in TERMS: continue
            n1,E1,_=rr.remove(n,list(E),e)
            n2,E2,t2=rr.contract(n,list(E),e,TERMS)
            R=trim(rr.N_X_R(n,list(E),TERMS)[2]); R1=trim(rr.N_X_R(n1,E1,TERMS)[2]); R2=trim(rr.N_X_R(n2,E2,t2)[2])
            num=addp(addp(R,R1,-1),[0,0]+R2,-1)
            if not num or num[0]!=0: continue
            M=trim(num[1:]); B2=Bt(vec(n1,E1),vec(n2,E2,t2))
            if M==B2: ok+=1
            else:
                bad+=1
                if bad<4: print("MISMATCH",e,"M",M,"Bt",B2)
    print("(1) M_R=Bt(v(H-e),v(H/e)):",ok,"ok,",bad,"mismatch")
    stat=collections.Counter(); ex=[]
    for n,reps in ((5,60),(6,70),(7,50)):
        Vn=list(itertools.combinations(range(n),2))
        for _ in range(reps):
            m=random.randint(n-1,min(10,len(Vn)))
            E=sorted(random.sample(Vn,m))
            c=comps(n,E)
            if len({c[t] for t in TERMS})>1: continue
            use=[e for e in E if not (e[0] in TERMS and e[1] in TERMS)]
            if not use: continue
            stat['total']+=1
            R=Rof(n,E)
            if not nonneg(R): stat['Rneg']+=1
            good1=0
            for e in use:
                n1,E1,_=rr.remove(n,list(E),e)
                n2,E2,t2=rr.contract(n,list(E),e,TERMS)
                if nonneg(Bt(vec(n1,E1),vec(n2,E2,t2))): good1+=1
            if good1>0: stat['has_good_edge']+=1
            found=None
            for i,e in enumerate(use):
                for f in use[i+1:]:
                    try:
                        n0,E0,_=rr.remove(n,list(E),e); n0b,E0b,_=rr.remove(n0,E0,f)
                        n1,E1,_=rr.remove(n,list(E),e); n1b,E1b,t1b=rr.contract(n1,E1,f,TERMS)
                        n2,E2,t2=rr.contract(n,list(E),e,TERMS)
                        n2b,E2b,_=rr.remove(n2,E2,f)
                        n3,E3,t3=rr.contract(n2,E2,f,TERMS)
                        gs=[(n0b,E0b,TERMS),(n1b,E1b,t1b),(n2b,E2b,t2),(n3,E3,t3)]
                        vs=[vec(*g) for g in gs]
                    except Exception:
                        continue
                    if all(nonneg(Q(v)) for v in vs) and all(nonneg(Bt(vs[a],vs[b])) for a in range(4) for b in range(a+1,4)):
                        found=(e,f); break
                if found: break
            if found: stat['has_good_pair']+=1
            elif len(ex)<3: ex.append({'n':n,'E':[list(x) for x in E],'use':[list(x) for x in use]})
    print("(2) stat:",dict(stat))
    for x in ex: print("   nopair:",json.dumps(x)[:300])
main()