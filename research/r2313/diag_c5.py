import sys, itertools
sys.path.insert(0,'research/r2313')
from matching_cert import finfo, moves, certify
from collections import defaultdict

H=[(0,1),(1,2),(2,3),(3,4),(4,0)]; nv=5
r=certify(H,nv,verbose=False)
m=len(H); F=[]; info={}
for mask in range(1<<m):
    f=finfo(mask,H,nv)
    if f is not None: F.append(mask); info[mask]=f
A={'n','b','c'}; Bs={'n','a','c'}
bad=[(R,B) for R in F for B in F if info[R][0]=='n']
pos={(R,B) for R in F for B in F if info[R][0] in A and info[B][0] in Bs}
# recompute per-degree matching and find unmatched
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
pos_idx={p:i for i,p in enumerate(sorted(pos))}
for d in [5]:
    bl=[(R,B) for (R,B) in bad if R.bit_count()+B.bit_count()==d]
    rows=[];cols=[];edgelist=defaultdict(list)
    for bi,(R,B) in enumerate(bl):
        for im in moves(R,B,info,H,nv):
            if im in pos_idx:
                rows.append(bi);cols.append(pos_idx[im]);edgelist[bi].append(im)
    M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(pos)))
    mt=maximum_bipartite_matching(M,perm_type='column')
    unm=[i for i,x in enumerate(mt) if x<0]
    print('degree',d,'bad',len(bl),'unmatched',len(unm))
    def dec(mask): return [H[k] for k in range(m) if (mask>>k)&1]
    for i in unm[:6]:
        R,B=bl[i]
        print(' bad R',dec(R),'B',dec(B),'classes',info[R][0],info[B][0])
        # all single-edge transfers B->R that are forests
        cand=[]
        for k in range(m):
            if (B>>k)&1:
                R2=R|(1<<k);B2=B&~(1<<k)
                if finfo(R2,H,nv) and finfo(B2,H,nv):
                    if finfo(R2,H,nv)[0] in A and finfo(B2,H,nv)[0] in Bs:
                        cand.append(('1edge',H[k],dec(R2),dec(B2)))
        # two-edge transfers
        two=[]
        Bl=[k for k in range(m) if (B>>k)&1]
        for k1,k2 in itertools.combinations(Bl,2):
            R2=R|(1<<k1)|(1<<k2); B2=B&~(1<<k1)&~(1<<k2)
            if finfo(R2,H,nv) and finfo(B2,H,nv):
                if finfo(R2,H,nv)[0] in A and finfo(B2,H,nv)[0] in Bs:
                    two.append((H[k1],H[k2],dec(R2),dec(B2)))
        print('  1-edge positive images:',cand[:4])
        print('  2-edge positive images:',two[:6],'count',len(two))
