# -*- coding: utf-8 -*-
"""R1560-A: m=2n-4 上 (S,I) 与 {T1T2,PT1,PT2} 的单边翻转结构普查。
独立枚举合法二染（A,B 均森林、A∪B=E、不相交），按 §9.4 类型少了重算，检验:
  (i) S=0, delta=0, cPP=0 (m=2n-4 已知事实的独立复核)
  (ii) 每条 (S,I) 染色的 B->A 单边翻转（保持 A' 森林）产生的类型对谱
  (iii) 目标染色的入射次数（单射性/满射性证据）
"""
import itertools, sys
from collections import defaultdict, Counter

TYPES = ("S","T1","T2","P","I")

def canon_part(n, par):
    lab={}; out=[]
    for v in range(n):
        r=par[v]
        while par[r]!=r: r=par[r]
        if r not in lab: lab[r]=len(lab)
        out.append(lab[r])
    return tuple(out)

def forest_ok(n, edges, subset):
    par=list(range(n))
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if subset>>i & 1:
            ru,rv=f(u),f(v)
            if ru==rv: return False
            par[ru]=rv
    return True

def enumerate_colorings(n, edges):
    m=len(edges); out=[]
    for mask in range(1<<m):
        # A = bits set; B = complement
        if not forest_ok(n, edges, mask): continue
        if not forest_ok(n, edges, ((1<<m)-1)^mask): continue
        out.append(mask)
    return out

def part_of(n, edges, subset):
    par=list(range(n))
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    for i,(u,v) in enumerate(edges):
        if subset>>i & 1:
            ru,rv=f(u),f(v)
            if ru!=rv: par[ru]=rv
    return canon_part(n,par)

def typeof(P,g,a,b):
    pg,pa,pb=P[g],P[a],P[b]
    x=(pg==pa); y=(pg==pb); z=(pa==pb)
    if x and y: return "I"
    if x: return "T1"
    if y: return "T2"
    if z: return "P"
    return "S"

def eta(ta,tb):
    return ((1 if ta=="S" else 0)*(1 if tb=="I" else 0)
            -(1 if ta=="T1" else 0)*(1 if tb=="T2" else 0)
            -(1 if ta=="P" else 0)*(1-(1 if tb=="I" else 0)))

def analyze(name, n, E):
    E=[(u,v) for (u,v) in E if u!=v]
    m=len(E)
    cols=enumerate_colorings(n,E)
    # cache partitions
    partners=[]
    for mask in cols:
        partners.append((mask, part_of(n,E,mask), part_of(n,E,((1<<m)-1)^mask)))
    stats=Counter(); flip_spectrum=Counter(); inj=Counter()
    triples=[(g,a,b) for g in range(n) for a in range(n) for b in range(n) if len({g,a,b})==3]
    totSI=0; totTarget=0; target_hits=Counter(); si_cand=Counter()
    for (g,a,b) in triples:
        C=defaultdict(int)
        for (mask,P,Q) in partners:
            C[(typeof(P,g,a,b),typeof(Q,g,a,b))]+=1
        S=sum(w*eta(t[0],t[1]) for t,w in C.items())
        delta=C[("S","I")]-C[("P","T1")]-C[("P","T2")]-C[("T1","T2")]
        stats['S_eq_0'] += (S==0); stats['delta_eq_0'] += (delta==0)
        stats['cPP_zero'] += (C[("P","P")]==0); stats['cPS_zero'] += (C[("P","S")]==0)
        stats['triples']+=1
        totSI += C[("S","I")]
        totTarget += C[("P","T1")]+C[("P","T2")]+C[("T1","T2")]
        # flips from each (S,I) coloring
        for (mask,P,Q) in partners:
            if typeof(P,g,a,b)=="S" and typeof(Q,g,a,b)=="I":
                Bmask=((1<<m)-1)^mask
                cands=Counter()
                for i,(u,v) in enumerate(E):
                    if Bmask>>i & 1:
                        A2=mask|(1<<i)
                        if not forest_ok(n,E,A2): continue   # cycle => skip
                        B2=Bmask & ~(1<<i)
                        P2=part_of(n,E,A2); Q2=part_of(n,E,B2)
                        t2=(typeof(P2,g,a,b), typeof(Q2,g,a,b))
                        cands[t2]+=1
                        if t2 in (("P","T1"),("P","T2"),("T1","T2")):
                            target_hits[t2]+=1
                si_cand[sum(cands.values())]+=1
                flip_spectrum[tuple(sorted(cands.items()))]+=1
    print("=== %s n=%d m=%d colorings=%d triples=%d"%(name,n,m,len(cols),stats['triples']))
    print("   S==0 %d/%d  delta==0 %d  cPP==0 %d  cPS==0 %d"%(stats['S_eq_0'],stats['triples'],stats['delta_eq_0'],stats['cPP_zero'],stats['cPS_zero']))
    print("   cSI total %d ; target total %d ; equality %s"%(totSI,totTarget,totSI==totTarget))
    print("   target hit types:", dict(target_hits), " total hits", sum(target_hits.values()))
    print("   #candidate-flips distribution:", dict(sorted(si_cand.items())))
    top=Counter(flip_spectrum).most_common(6)
    for spec,cnt in top:
        print("   spectrum x%d:"%cnt, spec)
    return dict(totSI=totSI, totTarget=totTarget, target_hits=dict(target_hits))

if __name__=="__main__":
    K4=[(i,j) for i in range(4) for j in range(i+1,4)]
    cases=[]
    cases.append(("C4",4,[(0,1),(1,2),(2,3),(3,0)]))
    cases.append(("K4-e",4,K4[:5]))
    cases.append(("K4",4,K4))
    # n=5,m=6
    cases.append(("C5+chord",5,[(0,1),(1,2),(2,3),(3,4),(4,0),(0,2)]))
    cases.append(("K23+1",5,[(0,2),(0,3),(1,2),(1,3),(2,4),(3,4)]))
    res={}
    for name,n,E in cases:
        res[name]=analyze(name,n,E)
    print("done")

