import sys
sys.path.insert(0,'research/r2313')
from matching_cert import finfo, moves
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

H=[(i,j) for i in range(5) for j in range(i+1,5)]; nv=5; m=len(H)
F=[]; info={}
for mask in range(1<<m):
    f=finfo(mask,H,nv)
    if f is not None: F.append(mask); info[mask]=f
A={'n','b','c'}; Bs={'n','a','c'}
bad=[(R,B) for R in F for B in F if info[R][0]=='n']
pos=sorted({(R,B) for R in F for B in F if info[R][0] in A and info[B][0] in Bs})
pos_idx={p:i for i,p in enumerate(pos)}
def dec(mask): return [H[k] for k in range(m) if (mask>>k)&1]
d=6
bl=[(R,B) for (R,B) in bad if R.bit_count()+B.bit_count()==d]
rows=[];cols=[]
for bi,(R,B) in enumerate(bl):
    for im in moves(R,B,info,H,nv):
        if im in pos_idx: rows.append(bi);cols.append(pos_idx[im])
M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(pos)))
mt=maximum_bipartite_matching(M,perm_type='column')
unm=[i for i,x in enumerate(mt) if x<0]
print('degree',d,'bad',len(bl),'unmatched',len(unm))
used=set(x for x in mt if x>=0)
for i in unm[:6]:
    R,B=bl[i]
    print(' bad R',dec(R),'B',dec(B),'classes',info[R][0],info[B][0])
    best=[]
    for (R2,B2) in pos:
        if R2.bit_count()+B2.bit_count()!=d: continue
        dist=(R^R2).bit_count()+(B^B2).bit_count()
        if dist<=4: best.append((dist,R2,B2,pos_idx[(R2,B2)] in used))
    best.sort(key=lambda x:x[0])
    print('   near positive (dist<=4):',len(best))
    for dist,R2,B2,isused in best[:6]:
        print('    dist',dist,'used',isused,'R2',dec(R2),'B2',dec(B2))
