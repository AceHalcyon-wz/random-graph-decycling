# -*- coding: utf-8 -*-
"""R1541-E: fixed Lemma D test + fan-vertex stall test + 'stall => unique nonterminal edge' sampling."""
import importlib.util, os, random, itertools, json, collections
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
def ident(n,E,x,y):
    mp=list(range(n)); mp[y]=x; E2=[]
    for (a,b) in E:
        a2,b2=mp[a],mp[b]
        if a2==b2: continue
        E2.append(tuple(sorted((a2,b2))))
    used=sorted(set([v for e in E2 for v in e])|set(range(4)))
    rl={v:i for i,v in enumerate(used)}
    return len(used),[tuple(sorted((rl[a],rl[b]))) for (a,b) in E2]
def test_lemmaD(ntrials=80):
    rng=random.Random(2027); tested=0; fail=[]
    for _ in range(ntrials):
        n0=rng.choice([5,6,7])
        m0=rng.randint(n0-1,min(11,n0*(n0-1)//2))
        allp=[(i,j) for i in range(n0) for j in range(i+1,n0)]
        rng.shuffle(allp); E0=[tuple(sorted(x)) for x in allp[:m0]]
        cand=[v for v in range(n0) if v not in TERMS]
        if len(cand)<2: continue
        x,y=rng.sample(cand,2)
        n=n0+1; z=n0
        E=list(E0)+[tuple(sorted((z,x))),tuple(sorted((z,y)))]
        vH=vvec(n,E); v0=vvec(n0,E0)
        ni,Ei=ident(n0,E0,x,y); vi=vvec(ni,Ei)
        tested+=1
        for p in PARTS:
            rhs=rr.padd(rr.padd(v0[p],[2*c for c in v0[p]]),sh(vi[p],2))
            if rr.trim(rr.psub(vH[p],rhs))!=[0]:
                fail.append({'n0':n0,'E0':[list(e) for e in E0],'x':x,'y':y,'part':list(p),'lhs':vH[p],'rhs':rhs}); break
    return tested,fail
def leaf_test(ntrials=60):
    rng=random.Random(555); tested=0; fail=[]
    for _ in range(ntrials):
        n=rng.choice([5,6,7])
        m=rng.randint(n-1,min(11,n*(n-1)//2))
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allp); E=[tuple(sorted(x)) for x in allp[:m]]
        cand=[v for v in range(n) if v not in TERMS]
        rng.shuffle(cand)
        for z in cand:
            if any(z in e for e in E): continue
            # 加叶子
            x=rng.randrange(n)
            if x==z: continue
            E2=E+[tuple(sorted((z,x)))]
            n2=n
            vH=vvec(n2,E2); v0=vvec(n2,E)
            tested+=1
            for p in PARTS:
                rhs=rr.padd(v0[p],[0]+v0[p])
                if rr.trim(rr.psub(vH[p],rhs))!=[0]: fail.append({'n':n,'E':[list(e) for e in E],'z':z,'x':x,'part':list(p)}); break
            break
    return tested,fail
def stall_scan(n,E,terms=TERMS):
    N,X,R=rr.N_X_R(n,E,terms)
    nonterm=[(x,y) for (x,y) in E if x not in terms and y not in terms]
    if not nonterm: return None
    good=0; recs=[]
    for e in nonterm:
        n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,terms)
        R1=rr.N_X_R(n1,E1,terms)[2]; R2=rr.N_X_R(n2,E2,t2)[2]
        num=rr.psub(rr.psub(R,R1),[0,0]+R2)
        if len(num)==0 or num[0]!=0: continue
        M=rr.trim(num[1:]); ok=rr.nonneg(M); good+=int(ok); recs.append({'e':list(e),'ok':ok,'M':M})
    return {'n':n,'E':[list(e) for e in E],'R':R,'nonterm_edges':len(nonterm),'good':good,'recs':recs}
BAD_PATTERNS=[
 [[(0,1),(0,2),(4,1),(4,2),(4,5),(5,0),(5,3)]],
 [[(0,1),(0,2),(4,0),(4,1),(4,2),(4,5),(5,0),(5,3)]],
 [[(0,1),(0,2),(4,0),(4,3),(4,5),(5,1),(5,2)]],
 [[(0,1),(0,2),(4,0),(4,3),(4,5),(5,0),(5,1),(5,2)]],
]
def fan_test():
    out=[]
    for pat in BAD_PATTERNS:
        E0=[tuple(e) for e in pat[0]]
        for C in range(1<<4):
            n=7; E=E0+[(6,v) for v in range(4) if C>>v&1]
            s=stall_scan(n,E)
            out.append({'pat':pat[0],'fan':[v for v in range(4) if C>>v&1],
                        'R':s['R'],'nonterm_edges':s['nonterm_edges'],'good':s['good']})
    return out
def samplenonterm(ntrials=400,seed=31):
    rng=random.Random(seed); hist=collections.Counter(); stalls=[]
    for _ in range(ntrials):
        n=rng.choice([7,8,9])
        m=rng.randint(n,min(14,n*(n-1)//2))
        allp=[(i,j) for i in range(n) for j in range(i+1,n)]
        rng.shuffle(allp); E=[tuple(sorted(x)) for x in allp[:m]]
        s=stall_scan(n,E)
        if s is None: continue
        if s['good']==0:
            stalls.append(s); hist[s['nonterm_edges']]+=1
    return stalls,hist
def main():
    t,f=test_lemmaD(); print('LEMMA-D(fixed) tested',t,'fail',len(f))
    for x in f[:2]: print('  DF',x)
    t,f=leaf_test(); print('LEAF tested',t,'fail',len(f))
    for x in f[:2]: print('  LF',x)
    ft=fan_test()
    print('FAN test: stalls',sum(1 for r in ft if r['good']==0),'/',len(ft))
    for r in ft[:8]: print('   ',r)
    st,hist=samplenonterm()
    print('SAMPLE n=7..9 stalls',len(st),'nonterm-edge histogram',dict(hist))
    for s in st[:6]: print('   ST n=%d nedges=%d E=%s R=%s'%(s['n'],s['nonterm_edges'],s['E'],s['R']))
    json.dump({'fan':ft,'stalls':st},open(os.path.join(HERE,'r1541e.json'),'w'))
main()
