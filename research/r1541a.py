# -*- coding: utf-8 -*-
"""R1541-A: (1) fix additivity test (proper partition list) + proof of Z-vector additivity;
(2) Lemma D: series extension  v(H0 + z(x,y)) = (1+a+b)v(H0) + ab v(H0^{x~y});  uniform a=b=t;
(3) stall-graph census (3 nonterminal-free? no: all graphs) random + exhaustive small n."""
import importlib.util, os, random, itertools, json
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
    d=rr.partition_polys(n,E,terms)
    return {p:rr.trim(d.get(p,[0])) for p in PARTS}
def sh(p,k): return [0]*k+list(p)
def ident_map(n,E,x,y):
    """identify y -> x (no new edge); returns (n2,E2)"""
    mp=list(range(n)); mp[y]=x
    E2=[]
    for (a,b) in E:
        a2,b2=mp[a],mp[b]
        if a2==b2: continue
        E2.append(tuple(sorted((a2,b2))))
    # relabel compactly
    used=sorted(set([v for e in E2 for v in e])|set(range(4)))
    rl={v:i for i,v in enumerate(used)}
    E3=[tuple(sorted((rl[a],rl[b]))) for (a,b) in E2]
    return len(used),E3
def test_additivity(ntrials=60):
    rng=random.Random(7); tested=0; fail=[]
    for _ in range(ntrials):
        n=rng.choice([5,6,7,8])
        m=rng.randint(n,min(12,n*(n-1)//2))
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allp); E=[tuple(sorted(x)) for x in allp[:m]]
        nonterm=[(x,y) for (x,y) in E if x not in TERMS and y not in TERMS]
        for e in nonterm[:3]:
            n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,TERMS)
            v0=vvec(n,E); v1=vvec(n1,E1); v2=vvec(n2,E2,t2)
            tested+=1
            for p in PARTS:
                rhs=rr.padd(v1[p],sh(v2[p],1))
                if rr.trim(rr.psub(v0[p],rhs))!=[0]:
                    fail.append({'n':n,'e':list(e),'part':list(p),'lhs':v0[p],'rhs':rhs}); break
    return tested,fail
def test_lemmaD(ntrials=60):
    rng=random.Random(11); tested=0; fail=[]
    for _ in range(ntrials):
        n0=rng.choice([5,6,7])
        m0=rng.randint(n0-1,min(10,n0*(n0-1)//2))
        allp=[(i,j) for i in range(n0) for j in range(i+1,n0)]
        rng.shuffle(allp); E0=[tuple(sorted(x)) for x in allp[:m0]]
        # 需要 x,y 非终端（新顶点 z 为非终端）
        cand=[v for v in range(n0) if v not in TERMS]
        if len(cand)<2: continue
        x,y=rng.sample(cand,2)
        n=n0+1; z=n0
        E=list(E0)+[tuple(sorted((z,x))),tuple(sorted((z,y)))]
        vH=vvec(n,E); v0=vvec(n0,E0)
        ni,Ei=ident_map(n0,E0,x,y); vi=vvec(ni,Ei)
        tested+=1
        for p in PARTS:
            # v(H) = (1+2t)v0 + t^2 vi
            rhs=rr.padd(rr.padd(v0[p],[0]+v0[p]),sh(vi[p],2))
            if rr.trim(rr.psub(vH[p],rhs))!=[0]:
                fail.append({'n0':n0,'E0':[list(e) for e in E0],'x':x,'y':y,'part':list(p),'lhs':vH[p],'rhs':rhs}); break
    return tested,fail
def stall_scan(n,E):
    N,X,R=rr.N_X_R(n,E)
    nonterm=[(x,y) for (x,y) in E if x not in TERMS and y not in TERMS]
    if not nonterm: return None
    good=0; recs=[]
    for e in nonterm:
        n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,TERMS)
        N1,X1,R1=rr.N_X_R(n1,E1); N2,X2,R2=rr.N_X_R(n2,E2,t2)
        num=rr.psub(rr.psub(R,R1),[0,0]+R2)
        if len(num)==0 or num[0]!=0: continue
        M=rr.trim(num[1:])
        ok=rr.nonneg(M)
        good+=int(ok); recs.append({'e':list(e),'M':M,'ok':ok})
    return {'n':n,'m':len(E),'E':[list(e) for e in E],'R':R,'Nnonneg':rr.nonneg(N),
            'Rnonneg':rr.nonneg(R),'nedges':len(nonterm),'good':good,'recs':recs}
def census_random(ntrials=1500,seed=99):
    rng=random.Random(seed); stalls=[]; g=0
    for _ in range(ntrials):
        n=rng.choice([5,6,7,8,9])
        m=rng.randint(n,min(13,n*(n-1)//2))
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allp); E=[tuple(sorted(x)) for x in allp[:m]]
        s=stall_scan(n,E)
        if s is None: continue
        g+=1
        if s['good']==0: stalls.append(s)
    return g,stalls
def census_exhaustive(nmax=6,mmax=9):
    stalls=[]; tot=0
    for n in [5,6]:
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        for m in range(n,min(mmax,len(allp))+1):
            for E in itertools.combinations(allp,m):
                tot+=1
                s=stall_scan(n,list(E))
                if s is None: continue
                if s['good']==0: stalls.append(s)
    return tot,stalls
def summarize(stalls,tag):
    print('== %s: stalls %d'%(tag,len(stalls)))
    keys={}
    for s in stalls:
        k=(s['n'],s['m'],s['nedges'])
        keys[k]=keys.get(k,0)+1
    print('   (n,m,#nonterm_edges) histogram:',dict(sorted(keys.items())))
    for s in stalls[:10]:
        print('   n=%d m=%d nedges=%d E=%s R=%s Rnonneg=%s'%(s['n'],s['m'],s['nedges'],s['E'],s['R'],s['Rnonneg']))
def main():
    t,f=test_additivity(); print('ADDITIVITY tested',t,'fail',len(f))
    for x in f[:3]: print('  AF',x)
    t,f=test_lemmaD(); print('LEMMA-D tested',t,'fail',len(f))
    for x in f[:3]: print('  DF',x)
    g,st=census_random(); print('RANDOM graphs-with-nonterm',g,'stalls',len(st))
    summarize(st,'random')
    tot,st2=census_exhaustive(); print('EXHAUSTIVE graphs',tot,'stalls',len(st2))
    summarize(st2,'exhaustive n<=6 m<=9')
    json.dump({'random':st,'exhaustive':st2},open(os.path.join(HERE,'r1541a_stalls.json'),'w'))
main()
