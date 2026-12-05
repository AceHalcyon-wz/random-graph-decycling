import sys, json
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
d=6
bl=[(R,B) for (R,B) in bad if R.bit_count()+B.bit_count()==d]
rows=[];cols=[]
for bi,(R,B) in enumerate(bl):
    for im in moves(R,B,info,H,nv):
        if im in pos_idx: rows.append(bi);cols.append(pos_idx[im])
M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(pos)))
mt=maximum_bipartite_matching(M,perm_type='column')
unm=[i for i,x in enumerate(mt) if x<0]
out={'bad_degree6':len(bl),'depth1_unmatched':len(unm),'nodes':[],'new_edges':0,'after_unmatched':None}
for bi in unm:
    R,B=bl[bi]; seen={(R,B)}; frontier=[(R,B)]
    for depth in range(2):
        nxt=[]
        for (R1,B1) in frontier:
            for im in moves(R1,B1,info,H,nv):
                if im in seen: continue
                seen.add(im); nxt.append(im)
                if im in pos_idx:
                    rows.append(bi); cols.append(pos_idx[im]); out['new_edges']+=1
        frontier=nxt
    out['nodes'].append({'id':bi,'reachable_depth2':len(seen)})
M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(pos)))
mt=maximum_bipartite_matching(M,perm_type='column')
out['after_unmatched']=sum(1 for x in mt if x<0)
json.dump(out,open('research/r2313/k5_depth2_cert.json','w'),ensure_ascii=False,indent=1)
print(out)
