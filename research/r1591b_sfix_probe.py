# -*- coding: utf-8 -*-
# r1591b_sfix_probe.py : GAP-61 probe with the CORRECT six-term S-functional
# (S = Delta - c_PS - c_PP; sgn = +[(S,I)] - [(T1,T2)] - [(P,T1),(P,T2),(P,S),(P,P)]).
#  (a) anchor/cross-check vs project solver research/r1490e2_big_probe.solve
#  (b) sign histograms of Delta (4-term) and S (6-term) on level 5..7 simple+multi
#  (c) climb-edge analysis (good = S(U+e) >= S(U)) with structural rules
# Deterministic xorshift PRNG; JSON on stdout.
import itertools, json, importlib.util, io, contextlib

class Rng:
    def __init__(self, seed): self.s = (seed & 0xFFFFFFFF) or 1
    def next(self):
        x = self.s
        x ^= (x << 13) & 0xFFFFFFFF; x ^= x >> 17; x ^= (x << 5) & 0xFFFFFFFF
        self.s = x; return x
    def below(self, k): return self.next() % k
    def choice(self, seq): return seq[self.below(len(seq))]

SGN4 = {('S','I'):1,('P','T1'):-1,('P','T2'):-1,('T1','T2'):-1}
SGN6 = dict(SGN4); SGN6[('P','S')]=-1; SGN6[('P','P')]=-1

def labels_of(n, edges, mask):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]; a = par[a]
        return a
    for i,(u,v) in enumerate(edges):
        if (mask>>i)&1:
            ru,rv = find(u),find(v)
            if ru==rv: return None
            par[ru]=rv
    mp={}; out=[0]*n
    for x in range(n):
        r=find(x)
        if r not in mp: mp[r]=len(mp)
        out[x]=mp[r]
    return out

def t3(la):
    a,b,c = la[0],la[1],la[2]
    if a==b==c: return 'I'
    if a==b: return 'T1'
    if a==c: return 'T2'
    if b==c: return 'P'
    return 'S'

def buckets(n, edges):
    """returns dict (tA,tB)->count over double-forest colourings."""
    m=len(edges); full=(1<<m)-1; out={}
    for mask in range(1<<m):
        la=labels_of(n,edges,mask)
        if la is None: continue
        lb=labels_of(n,edges,full^mask)
        if lb is None: continue
        k=(t3(la),t3(lb))
        out[k]=out.get(k,0)+1
    return out

def SV(n, edges, SGN):
    b=buckets(n,edges)
    return sum(SGN.get(k,0)*v for k,v in b.items())

def degrees(n, edges):
    d=[0]*n
    for a,b in edges: d[a]+=1; d[b]+=1
    return d

def main():
    spec=importlib.util.spec_from_file_location('r1490e2','r1490e2_big_probe.py')
    mod=importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(mod)

    rng=Rng(20261024)
    log={}
    # (a) cross-check six-term S vs project solver
    a=dict(tests=0,fail=0)
    for rep in range(120):
        n=rng.choice([4,5,6,7])
        m=rng.below(2*n-2)+1
        pool=[(i,j) for i in range(n) for j in range(i+1,n)]
        E=[rng.choice(pool) for _ in range(m)]
        mine=SV(n,E,SGN6)
        theirs=mod.solve(n,[tuple(e) for e in E],0,1,2)
        S_ref = theirs[0] if isinstance(theirs,tuple) else theirs
        a['tests']+=1
        if mine!=S_ref:
            a['fail']+=1
            if a['fail']<=3: print('XCHECK FAIL',n,E,mine,S_ref)
    log['xcheck_vs_r1490e2']=a
    print('xcheck:',a)

    # (b) sign histograms
    hist={'Delta':dict(neg=0,zero=0,pos=0),'S':dict(neg=0,zero=0,pos=0)}
    worst={'Delta':0,'S':0}
    climb=dict(graphs=0,nogood=0,allgood=0,rules={k:dict(g=0,f=0) for k in
           ('R_minterm','R_NN','R_TN','R_maxdegsum','R_common','R_nocommon')})
    Smax=-10**9; Smin=10**9
    for n in (5,6,7,8):
        for D in (5,6,7):
            m=2*n-D
            if m<=0 or m>n*(n-1)//2: continue
            for rep in range(25):
                pool=[(i,j) for i in range(n) for j in range(i+1,n)]
                E=[rng.choice(pool) for _ in range(m)]
                if any(a==b for (a,b) in E): continue
                dlt=SV(n,E,SGN4); S=SV(n,E,SGN6)
                hist['Delta']['neg' if dlt<0 else ('pos' if dlt>0 else 'zero')]+=1
                hist['S']['neg' if S<0 else ('pos' if S>0 else 'zero')]+=1
                worst['Delta']=max(worst['Delta'],-min(dlt,0)); worst['S']=max(worst['S'],S if S>0 else 0)
                Smax=max(Smax,S); Smin=min(Smin,S)
                # climb with correct S
                eset=set(E)
                ne=[(i,j) for i in range(n) for j in range(i+1,n) if (i,j) not in eset]
                if not ne: continue
                climb['graphs']+=1
                good=[e for e in ne if SV(n,E+[e],SGN6)>=S]
                if not good: climb['nogood']+=1
                if len(good)==len(ne): climb['allgood']+=1
                d=degrees(n,E)
                mt=[t for t in (0,1,2) if d[t]==min(d[0],d[1],d[2])]
                sels={'R_minterm':[e for e in ne if e[0] in mt or e[1] in mt],
                      'R_NN':[e for e in ne if e[0]>=3 and e[1]>=3],
                      'R_TN':[e for e in ne if (e[0]<3)!=(e[1]<3)]}
                mx=max(d[i]+d[j] for (i,j) in ne)
                sels['R_maxdegsum']=[e for e in ne if d[e[0]]+d[e[1]]==mx]
                nbr=[set() for _ in range(n)]
                for (x,y) in E: nbr[x].add(y); nbr[y].add(x)
                sels['R_common']=[e for e in ne if nbr[e[0]]&nbr[e[1]]]
                sels['R_nocommon']=[e for e in ne if not (nbr[e[0]]&nbr[e[1]])]
                for k,sel in sels.items():
                    if sel:
                        climb['rules'][k]['g']+=1
                        if not any(e in good for e in sel): climb['rules'][k]['f']+=1
    log['hist']=hist; log['worst_pos']=worst; log['Smax']=Smax; log['Smin']=Smin
    log['climb']=climb
    print('hist',hist); print('worst',worst,'Smax',Smax,'Smin',Smin)
    print('climb',climb)
    print('JSON_BEGIN')
    print(json.dumps(log,ensure_ascii=False))
    print('JSON_END')

if __name__=='__main__':
    main()
