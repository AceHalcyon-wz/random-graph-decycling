# -*- coding: utf-8 -*-
"""Dulmage-Mendelsohn witness for the K6 top-degree depth-1 deficiency (120)."""
import sys, itertools
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo, moves
import numpy as np
from collections import Counter, defaultdict, deque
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
rows=[]; cols=[]; adj=[[] for _ in bl]; radj=defaultdict(list)
for bi,(R,B) in enumerate(bl):
    for (R2,B2) in moves(R,B,info,H,nv):
        j=posidx.get(key(R2,B2))
        if j is not None:
            rows.append(bi); cols.append(j); adj[bi].append(j); radj[j].append(bi)
M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(posk)))
mt=maximum_bipartite_matching(M,perm_type='column')
um=[i for i,x in enumerate(mt) if x<0]
matchR={}  # right -> left
for li,rj in enumerate(mt):
    if rj>=0: matchR[rj]=li
print('unmatched',len(um),flush=True)
# alternating BFS from unmatched left: left->right via non-matching edges, right->left via matching
visL=set(um); visR=set(); q=deque(um)
while q:
    li=q.popleft()
    for rj in adj[li]:
        if rj in visR: continue
        visR.add(rj)
        lj=matchR.get(rj)
        if lj is not None and lj not in visL:
            visL.add(lj); q.append(lj)
print('DM left set',len(visL),'right nbrs',len(visR),flush=True)

def canon(R,B):
    comp=info[R][1]
    groups=defaultdict(list)
    for v in range(nv): groups[comp[v]].append(v)
    gs=tuple(sorted(tuple(sorted(g)) for g in groups.values()))
    # B as tree: its degree sequence and whether each R-component contracted graph is a tree etc.
    degb=tuple(sorted(sum(1 for k,(i,j) in enumerate(H) if (B>>k)&1 and x in (i,j)) for x in range(nv)))
    return gs, degb

c=Counter(canon(*bl[i]) for i in visL)
print('--- orbit census of DM left set (R comps, B degree seq) ---',flush=True)
for k,v in c.most_common(12): print(v,k,flush=True)

# how many moves do DM-set points have, and are their neighbors fewer?
sizes=Counter(len(adj[i]) for i in visL)
print('move-count distribution in DM set',dict(sizes),flush=True)
nr=len(set(r for i in visL for r in adj[i]))
print('neighborhood size',nr,'left size',len(visL),'defect',len(visL)-nr,flush=True)
# structure: contracted multigraph of R components vs B edges
print('--- one witness in detail ---',flush=True)
i0=next(iter(visL)); R,B=bl[i0]
print('R edges',[H[k] for k in range(m) if (R>>k)&1],'B edges',[H[k] for k in range(m) if (B>>k)&1],flush=True)
comp=info[R][1]
print('comp',comp,flush=True)
print('B connects comp-pairs',Counter(tuple(sorted((comp[i],comp[j]))) for k,(i,j) in enumerate(H) if (B>>k)&1),flush=True)
