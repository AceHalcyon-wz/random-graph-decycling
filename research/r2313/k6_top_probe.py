# -*- coding: utf-8 -*-
"""Inspect the K6 degree-8 depth-1 obstruction (120 points) and its depth-2 repair."""
import sys, itertools, time
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo, moves
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

H=[(i,j) for i in range(6) for j in range(i+1,6)]; nv=6; m=15
info={mask:finfo(mask,H,nv) for mask in range(1<<m)}
info={k:v for k,v in info.items() if v}
F=sorted(info)
key=lambda R,B: int(R)*(1<<m)+int(B)
ACLS={'n','b','c'}; BCLS={'n','a','c'}
posk=np.array(sorted(key(R,B) for R in F for B in F if info[R][0] in ACLS and info[B][0] in BCLS),dtype=np.int64)
posidx={int(k):i for i,k in enumerate(posk.tolist())}
bl=[(R,B) for R in F if info[R][0]=='n' for B in F if R.bit_count()+B.bit_count()==8]
print('bad deg8',len(bl),flush=True)
rows=[]; cols=[]; imgs=[]
for bi,(R,B) in enumerate(bl):
    s=set()
    for (R2,B2) in moves(R,B,info,H,nv):
        j=posidx.get(key(R2,B2))
        if j is not None: s.add(j); rows.append(bi); cols.append(j)
    imgs.append(s)
M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(posk)))
mt=maximum_bipartite_matching(M,perm_type='column')
um=[i for i,x in enumerate(mt) if x<0]
print('unmatched',len(um),flush=True)

def desc(R,B):
    comp=info[R][1]
    groups={}
    for v in range(nv): groups.setdefault(comp[v],[]).append(v)
    return 'R comps '+str(sorted(map(tuple,groups.values())))+' B-cls '+info[B][0]

print('--- sample unmatched ---')
for i in um[:8]:
    R,B=bl[i]; print(i,desc(R,B),'|R|',R.bit_count(),'|B|',B.bit_count(),'moves',len(imgs[i]),flush=True)

# depth-2 paths for the first unmatched point
i=um[0]; R0,B0=bl[i]
print('--- depth2 from',i,desc(R0,B0),'---',flush=True)
pos1=list(moves(R0,B0,info,H,nv))
print('depth1 forest images',len(pos1),flush=True)
found=[]
for (R1,B1) in pos1:
    for (R2,B2) in moves(R1,B1,info,H,nv):
        j=posidx.get(key(R2,B2))
        if j is not None:
            found.append(((R1,B1),(R2,B2),j))
    if found: break
if found:
    (R1,B1),(R2,B2),j=found[0]
    print('step1',desc(R1,B1),'cls',info[R1][0],info[B1][0],flush=True)
    print('step2',desc(R2,B2),'cls',info[R2][0],info[B2][0],'target idx',j,flush=True)

# how many of the unmatched are pairwise isomorphic as (partition of R, B as tree)? census of R component sizes
from collections import Counter
c=Counter()
for i in um:
    R,B=bl[i]; comp=info[R][1]
    sizes=tuple(sorted(Counter(comp).values()))
    c[sizes]+=1
print('R component size census',dict(c),flush=True)
