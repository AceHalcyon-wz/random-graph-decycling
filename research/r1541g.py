# -*- coding: utf-8 -*-
"""R1541-G: final verification suite for the new lemmas (A additivity, B leaf/isolated, C series-extension)
plus stall-family closed forms."""
import importlib.util, os, random, itertools, json, collections
import sympy as sp
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
def parts4():
    out=[]
    def rec(i,cur,mx):
        if i==4: out.append(tuple(cur)); return
        for b in range(mx+2):
            cur.append(b); rec(i+1,cur,max(mx,b)); cur.pop()
    rec(0,[],-1); return out
PARTS=parts4()
def vvec(n,E,terms=TERMS):
    d=rr.partition_polys(n,E,terms); return {p:rr.trim(d.get(p,[0])) for p in PARTS}
def sh(p,k): return [0]*k+list(p)
def padd(*ps):
    r=[0]
    for p in ps: r=rr.padd(r,p)
    return rr.trim(r)
def ident(n,E,x,y):
    mp=list(range(n)); mp[y]=x; E2=[]
    for (a,b) in E:
        a2,b2=mp[a],mp[b]
        if a2==b2: continue
        E2.append(tuple(sorted((a2,b2))))
    used=sorted(set([v for e in E2 for v in e])|set(range(4)))
    rl={v:i for i,v in enumerate(used)}
    return len(used),[tuple(sorted((rl[a],rl[b]))) for (a,b) in E2]
def rand_graph(rng,nlo=5,nhi=8,mmax=12):
    n=rng.choice(list(range(nlo,nhi+1)))
    m=rng.randint(n,min(mmax,n*(n-1)//2))
    allp=[(i,j) for i in range(n) for j in range(i+1,n)]
    rng.shuffle(allp); return n,[tuple(sorted(x)) for x in allp[:m]]
def t_additivity(rng,ntr=40):
    tested=0; fail=0
    for _ in range(ntr):
        n,E=rand_graph(rng)
        nonterm=[(x,y) for (x,y) in E if x not in TERMS and y not in TERMS]
        for e in nonterm[:2]:
            n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,TERMS)
            v0=vvec(n,E); v1=vvec(n1,E1); v2=vvec(n2,E2,t2)
            tested+=1
            for p in PARTS:
                if rr.trim(rr.psub(v0[p],padd(v1[p],sh(v2[p],1))))!=[0]: fail+=1; break
    return tested,fail
def t_lemmaD(rng,ntr=60):
    tested=0; fail=0; ex=[]
    for _ in range(ntr):
        n0,E0=rand_graph(rng,5,7,11)
        cand=[v for v in range(n0) if v not in TERMS]
        if len(cand)<2: continue
        x,y=rng.sample(cand,2)
        z=n0; E=list(E0)+[tuple(sorted((z,x))),tuple(sorted((z,y)))]
        vH=vvec(n0+1,E); v0=vvec(n0,E0); ni,Ei=ident(n0,E0,x,y); vi=vvec(ni,Ei)
        tested+=1
        for p in PARTS:
            rhs=padd(v0[p],sh([2*c for c in v0[p]],1),sh(vi[p],2))
            if rr.trim(rr.psub(vH[p],rhs))!=[0]:
                fail+=1; ex.append({'E0':[list(e) for e in E0],'x':x,'y':y,'part':list(p)}); break
    return tested,fail,ex
def t_leaf_iso(rng,ntr=40):
    tl=0; fl=0; ti=0; fi=0
    for _ in range(ntr):
        n0,E0=rand_graph(rng,4,7,10)
        n=n0+1; z=n0; x=rng.randrange(n0)
        E2=E0+[tuple(sorted((z,x)))]; E=E0
        vH=vvec(n,E2); v0=vvec(n,E)
        tl+=1
        for p in PARTS:
            if rr.trim(rr.psub(vH[p],padd(v0[p],sh(v0[p],1))))!=[0]: fl+=1; break
        # isolated 分量（加入一个孤立非终端顶点）
        vI=vvec(n0+1,E0); v0b=vvec(n0,E0)
        ti+=1
        for p in PARTS:
            if rr.trim(rr.psub(vI[p],v0b[p]))!=[0]: fi+=1; break
    return tl,fl,ti,fi
def R_of(n,E,terms=TERMS):
    return rr.N_X_R(n,E,terms)[2]
def M_of(n,E,e):
    n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,TERMS)
    R=R_of(n,E); R1=R_of(n1,E1); R2=R_of(n2,E2,t2)
    num=rr.psub(rr.psub(R,R1),[0,0]+R2)
    if len(num)==0 or num[0]!=0: return None
    return rr.trim(num[1:])
def fac(poly):
    x=sp.symbols('t')
    e=sum(c*x**i for i,c in enumerate(poly))
    return sp.factor(sp.expand(e))
BAD_PATTERNS={
 'P1':[(0,1),(0,2),(4,1),(4,2),(4,5),(5,0),(5,3)],
 'P2':[(0,1),(0,2),(4,0),(4,1),(4,2),(4,5),(5,0),(5,3)],
 'P3':[(0,1),(0,2),(4,0),(4,3),(4,5),(5,1),(5,2)],
 'P4':[(0,1),(0,2),(4,0),(4,3),(4,5),(5,0),(5,1),(5,2)],
}
def stall_family_report():
    out={}
    for name,E0 in BAD_PATTERNS.items():
        E0=[tuple(e) for e in E0]
        out[name]={}
        for C in range(1<<4):
            n=7; E=E0+[(6,v) for v in range(4) if C>>v&1]
            R=R_of(n,E); M=M_of(n,E,(4,5))
            out[name][bin(C)]={'R':R,'Rfac':str(fac(R)),'good':rr.nonneg(M) if M else False,
                               'nonneg':rr.nonneg(R),'fan':[v for v in range(4) if C>>v&1]}
    return out
def main():
    rng=random.Random(20261024)
    t=f=t_additivity(rng); print('A additivity tested',t,'fail',f)
    t,f,ex=t_lemmaD(rng); print('C lemmaD tested',t,'fail',f)
    for x in ex[:2]: print('   ',x)
    tl,fl,ti,fi=t_leaf_iso(rng); print('B leaf tested',tl,'fail',fl,' isolated tested',ti,'fail',fi)
    sf=stall_family_report()
    for name,d in sf.items():
        print('== pattern',name,'E0=',BAD_PATTERNS[name])
        for k,v in d.items():
            print('   fan=%-10s good=%-5s Rfac=%s'%(str(v['fan']),v['good'],v['Rfac']))
    json.dump(sf,open(os.path.join(HERE,'r1541g_stalls.json'),'w'))
main()