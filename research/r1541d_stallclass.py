# -*- coding: utf-8 -*-
"""R1541-D: characterize the 'single nonterminal edge' family (stall candidates).
Family: terminals 0..3, nonterminals x=4,y=5, edge (4,5) mandatory,
edges among terminals T subset of 6 pairs, x~A, y~B (A,B subset of terminals).
Enumerate S4-orbits, compute R and M for edge (4,5).  Then add fan vertices."""
import importlib.util, os, itertools, json, collections
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('rr',os.path.join(HERE,'r1531a_Rrec.py'))
rr=importlib.util.module_from_spec(spec); spec.loader.exec_module(rr)
TERMS=(0,1,2,3)
PAIRS=[(i,j) for i in range(4) for j in range(i+1,4)]
def canon(n,E,terms=TERMS):
    best=None
    for perm in itertools.permutations(range(4)):
        mp={i:i for i in range(4)}
        for i,v in enumerate(range(4)): mp[v]=perm[i]
        # 保持非终端标签 4,5,6..., 只重排终端
        E2=[]
        for (a,b) in E:
            a2=mp.get(a,a); b2=mp.get(b,b)
            E2.append(tuple(sorted((a2,b2))))
        E2=tuple(sorted(E2))
        if best is None or E2<best: best=E2
    return best
def R_of(n,E):
    N,X,R=rr.N_X_R(n,E,TERMS); return R
def M_of_edge(n,E,e):
    n1,E1,_=rr.remove(n,E,e); n2,E2,t2=rr.contract(n,E,e,TERMS)
    R=rr.N_X_R(n,E,TERMS)[2]; R1=rr.N_X_R(n1,E1,TERMS)[2]; R2=rr.N_X_R(n2,E2,t2)[2]
    num=rr.psub(rr.psub(R,R1),[0,0]+R2)
    if len(num)==0 or num[0]!=0: return None
    return rr.trim(num[1:])
orbits={}
for T in range(1<<6):
    Tset=[PAIRS[i] for i in range(6) if T>>i&1]
    for A in range(1<<4):
        Aset=[v for v in range(4) if A>>v&1]
        for B in range(1<<4):
            Bset=[v for v in range(4) if B>>v&1]
            E=[(4,5)]+Tset+[(4,v) for v in Aset]+[(5,v) for v in Bset]
            E=tuple(sorted(E))
            c=canon(6,E)
            if c not in orbits: orbits[c]=(T,A,B,E)
print('orbits',len(orbits))
stats=collections.Counter(); bad_ex=[]
Rmap=collections.defaultdict(list)
for c,(T,A,B,E) in orbits.items():
    R=R_of(6,list(E)); M=M_of_edge(6,list(E),(4,5))
    bad = (M is None) or (not rr.nonneg(M))
    stats[(bad, bin(A).count('1'), bin(B).count('1'), bin(T).count('1'))]+=1
    Rmap[tuple(R)].append((E[0] if False else E, A,B,T,bad))
print('distinct R:',len(Rmap))
for R,vals in sorted(Rmap.items(), key=lambda kv:-len(kv[1]))[:12]:
    nb=sum(1 for v in vals if v[4])
    print('  R=%s count=%d bad_in_class=%d'%(list(R),len(vals),nb))
# 坏例结构统计
badlist=[(E,A,B,T) for c,(T,A,B,E) in orbits.items() if (lambda M:(M is None) or (not rr.nonneg(M)))(M_of_edge(6,list(E),(4,5)))]
print('bad orbits',len(badlist))
cnt=collections.Counter()
for E,A,B,T in badlist:
    cnt[(bin(A).count('1'),bin(B).count('1'),bin(T).count('1'))]+=1
print('bad histogram (|A|,|B|,|T|):',dict(sorted(cnt.items())))
for E,A,B,T in badlist[:10]:
    print('  BAD E=%s |A|=%d |B|=%d T=%s'%(E,bin(A).count('1'),bin(B).count('1'),[PAIRS[i] for i in range(6) if T>>i&1]))
