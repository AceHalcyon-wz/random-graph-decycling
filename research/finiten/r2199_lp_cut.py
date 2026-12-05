"""R2195: does the R2193-A(iii) row  sum_B (deg-1) - e(B) >= r + i(G)
tighten the ownership LP?  Compares LP* with / without the cut, against the
exact n - E_0.  BIT CONVENTION: vertex v <-> flat bit (n-1-v).
"""
import sys, os, json
sys.path.insert(0, os.getcwd())
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
src = open(os.path.join('research','finiten','r2200_teprofile.py'),encoding='utf-8').read().split('def main()')[0]
g={}; exec(src,g)
er=g['er_edges']; profile=g['profile']

def exact_K(n, ed):
    h,pf,pc,ex = profile(n,ed)
    return int(np.nonzero(h.sum(axis=1)>0)[0].max())

def lp(n, ed, cut):
    m = ed.shape[0]
    deg = np.zeros(n)
    for a,b in ed: deg[a]+=1; deg[b]+=1
    # vars: x (n), y (2m, index 2i+v-side), [z (m)]
    nv = n + 2*m + (m if cut else 0)
    A=[]; b=[]; bounds=[(0,1)]*n + [(0,None)]*(2*m) + ([(0,None)]*m if cut else [])
    for i,(u,v) in enumerate(ed):
        row=np.zeros(nv); row[u]=1; row[v]=1
        row[n+2*i]= -1; row[n+2*i+1]= -1
        A.append(row); b.append(1.0)
        row=np.zeros(nv); row[n+2*i]=1; row[v]=-1; A.append(row); b.append(0.0)
        row=np.zeros(nv); row[n+2*i+1]=1; row[u]=-1; A.append(row); b.append(0.0)
    for v in range(n):
        row=np.zeros(nv); row[v]=-1
        for i,(a,bb) in enumerate(ed):
            if a==v: row[n+2*i]+=1
            if bb==v: row[n+2*i+1]+=1
        A.append(row); b.append(0.0)
    r = m-n
    iso = int(np.sum(deg==0))
    if cut:
        row=np.zeros(nv)
        for v in range(n): row[v]=deg[v]-1
        for i in range(m): row[n+2*m+i]=1
        A.append(row); b.append(float(np.sum(deg-1))-r-iso)
        for i,(u,v) in enumerate(ed):
            row=np.zeros(nv); row[u]=-1; row[v]=-1; row[n+2*m+i]=-1
            A.append(row); b.append(-1.0)
    c=np.zeros(nv); c[:n]=-1
    res=linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=bounds, method='highs')
    if not res.success: return None
    return -res.fun

rows=[]
for c in (3,4):
    for n in (16,18,20):
        for sd in (1,2):
            ed=er(n,c,770000+29*sd+n)
            K=exact_K(n,ed); E0=n-K
            l0=lp(n,ed,False); l1=lp(n,ed,True)
            rows.append({"n":n,"c":c,"seed":sd,"K":K,"E0":E0,"lp0":l0,"lp1":l1,
                         "gain":(l0-l1) if (l0 is not None and l1 is not None) else None,
                         "both_ge_K":(l0>=K-1e-9 and l1>=K-1e-9) if l0 is not None else None})
            print(json.dumps(rows[-1]),flush=True)
json.dump(rows,open(os.path.join('decycling_results','finiten','r2199_lp_cut.json'),'w'),indent=1)
