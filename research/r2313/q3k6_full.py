# -*- coding: utf-8 -*-
"""Full depth-1 elementary certificate for Q3 / K6, with depth-2 repair of leftovers.

Every bad pair gets the complete elementary move family of matching_cert.py.
Degree-resolved maximum matching; leftovers get depth<=2 composite images.
"""
import sys, io, json, time
from collections import defaultdict
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2313')
from matching_cert import finfo, moves

HOST = {
 'Q3': ([(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)], 8),
 'K6': ([(i,j) for i in range(6) for j in range(i+1,6)], 6),
}
ACLS={'n','b','c'}; BCLS={'n','a','c'}

def run(name, depth2=True):
    H,nv=HOST[name]; m=len(H); t0=time.time()
    info={}
    for mask in range(1<<m):
        f=finfo(mask,H,nv)
        if f is not None: info[mask]=f
    F=sorted(info)
    key=lambda R,B: int(R)*(1<<m)+int(B)
    posk=np.array(sorted(key(R,B) for R in F for B in F
                         if info[R][0] in ACLS and info[B][0] in BCLS),dtype=np.int64)
    posidx={int(k):i for i,k in enumerate(posk.tolist())}
    print(name,'forests',len(F),'pos',len(posk),'%.1fs'%(time.time()-t0),flush=True)
    bad_by_deg=defaultdict(list)
    for R in F:
        if info[R][0]!='n': continue
        for B in F:
            bad_by_deg[R.bit_count()+B.bit_count()].append((R,B))
    out={'graph':name,'forests':len(F),'bad':int(sum(len(v) for v in bad_by_deg.values())),
         'pos':int(len(posk)),'per_degree':{},'depth2':{},'ok':False}
    for d in sorted(bad_by_deg):
        bl=bad_by_deg[d]; rows=[]; cols=[]
        for bi,(R,B) in enumerate(bl):
            for (R2,B2) in moves(R,B,info,H,nv):
                j=posidx.get(key(R2,B2))
                if j is not None: rows.append(bi); cols.append(j)
        M=csr_matrix((np.ones(len(rows),dtype=np.int8),(rows,cols)),shape=(len(bl),len(posk)))
        mt=maximum_bipartite_matching(M,perm_type='column')
        um=[i for i,x in enumerate(mt) if x<0]
        out['per_degree'][str(d)]=[len(bl),len(um)]
        print(name,'d',d,'bad',len(bl),'edges',len(rows),'unmatched',len(um),'%.1fs'%(time.time()-t0),flush=True)
        if um and depth2:
            rows2=list(rows); cols2=list(cols)
            for bi in um:
                R,B=bl[bi]
                seen=set()
                for (R1,B1) in moves(R,B,info,H,nv):
                    for (R2,B2) in moves(R1,B1,info,H,nv):
                        j=posidx.get(key(R2,B2))
                        if j is not None: seen.add(j)
                for j in seen:
                    rows2.append(bi); cols2.append(j)
            M2=csr_matrix((np.ones(len(rows2),dtype=np.int8),(rows2,cols2)),shape=(len(bl),len(posk)))
            mt2=maximum_bipartite_matching(M2,perm_type='column')
            um2=[i for i,x in enumerate(mt2) if x<0]
            out['depth2'][str(d)]=[len(um),len(um2)]
            print(name,'d',d,'DEPTH2 total edges',len(rows2),'unmatched',len(um2),'%.1fs'%(time.time()-t0),flush=True)
            out['per_degree'][str(d)]=[len(bl),len(um2)]
    out['ok']=all(v[1]==0 for v in out['per_degree'].values())
    with io.open(r'D:\Users\15272\Desktop\AI4MATH\research\r2313\q3k6_full_%s.json'%name.lower(),'w',encoding='utf-8',newline='\n') as f:
        json.dump(out,f,indent=1)
    print(name,'RESULT','OK' if out['ok'] else 'FAIL',out['per_degree'],flush=True)
    return out

if __name__=='__main__':
    for nm in (sys.argv[1:] or ['Q3','K6']):
        run(nm)
