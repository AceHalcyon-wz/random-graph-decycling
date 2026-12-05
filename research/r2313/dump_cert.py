import sys, json
sys.path.insert(0,'research/r2313')
from matching_cert import certify, finfo, moves
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from collections import defaultdict

named={
 'K4': ([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],4),
 'C5': ([(0,1),(1,2),(2,3),(3,4),(4,0)],5),
 'C6': ([(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],6),
 'W4': ([(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(4,1)],5),
 'K33': ([(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)],6),
 'prism': ([(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)],6),
 'P4': ([(0,1),(0,3),(2,3)],4),
 'theta222': ([(0,3),(3,1),(0,4),(4,1),(0,5),(5,1)],6),
 'K5': ([(i,j) for i in range(5) for j in range(i+1,5)],5),
}
summary={}
for name,(H,nv) in named.items():
    r=certify(H,nv)
    summary[name]={'n':nv,'m':len(H),'ok':r['ok'],'global':r['global'],'per_degree':{str(k):v for k,v in r['per_degree'].items()}}

# K5 degree-6 unmatched pairs
H,nv=named['K5']; m=len(H)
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
def dec(mask): return [H[k] for k in range(m) if (mask>>k)&1]
summary['K5']['degree6']={'bad':len(bl),'unmatched_count':len(unm),
  'unmatched':[{'R':dec(bl[i][0]),'B':dec(bl[i][1]),'clR':info[bl[i][0]][0],'clB':info[bl[i][1]][0]} for i in unm]}
json.dump(summary,open('research/r2313/matching_cert_summary.json','w'),ensure_ascii=False,indent=1)
print('K5 unm',len(unm))
for i in unm: print(dec(bl[i][0]),dec(bl[i][1]))
print('wrote json')
