"""R1215-B: measure the MARGIN of the correct inductive invariant
      Psi >= -2*sqrt(Delta_0*Delta_1)          (needed only where Psi<0)
for the deletion-contraction quadratic Delta(G)=D0+wg*Psi+wg^2*D1.
Reports: fraction of random positive-weight points with Psi<0, and
min over those of the ratio  Psi / (2 sqrt(D0 D1))  (must be >= -1).
"""
import itertools, sys, json
import numpy as np, sympy as sp, networkx as nx
sys.setrecursionlimit(100000)
src=open('research/na_rayleigh_disc.py',encoding='utf-8').read().split('def main()')[0]
exec(src)

def margin(nv,edges,ie,iff,ig,npts=400,seed=0):
    w,D=delta_poly(nv,edges,ie,iff)
    d0,psi,d1=split_wg(D,w[ig])
    e0,ep,e1=make_ev(d0,w),make_ev(psi,w),make_ev(d1,w)
    n=len(w)
    zero=lambda th: 0.0
    if e0 is None: e0=zero
    if e1 is None: e1=zero
    if ep is None: ep=zero
    rng=np.random.default_rng(seed); nneg=0; worst=1e18; ntot=0
    for _ in range(npts):
        th=rng.uniform(-3.5,3.5,len(w))
        v0,vp,v1=e0(th),ep(th),e1(th)
        if not(np.isfinite(v0) and np.isfinite(vp) and np.isfinite(v1)): continue
        ntot+=1
        if vp<0:
            nneg+=1
            den=2*np.sqrt(max(v0*v1,0.0))
            if den<=0: worst=min(worst,-1e9)
            else: worst=min(worst, vp/den)
    return ntot,nneg,worst

def unl(nv):
    E=list(itertools.combinations(range(nv),2)); reps=[];gxs=[]
    for mask in range(1<<len(E)):
        edges=[E[i] for i in range(len(E)) if (mask>>i)&1]
        if len(edges)<nv-1: continue
        G=nx.Graph();G.add_nodes_from(range(nv));G.add_edges_from(edges)
        if not nx.is_connected(G): continue
        if any(nx.is_isomorphic(G,H) for H in gxs): continue
        gxs.append(G);reps.append(edges)
    return reps

print("="*94,flush=True)
print("R1215-B  invariant Psi >= -2 sqrt(D0*D1) : margin = min Psi/(2 sqrt(D0 D1)) over {Psi<0}",flush=True)
print("="*94,flush=True)
named=[("triangle",3,[(0,1),(1,2),(2,0)],0,1,2),
       ("C4",4,[(0,1),(1,2),(2,3),(3,0)],0,2,1),
       ("K4 opp g=a",4,[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],0,5,1),
       ("C5",5,[(0,1),(1,2),(2,3),(3,4),(4,0)],0,2,3),
       ("C6",6,[(0,1),(1,2),(2,3),(3,4),(4,5),(5,0)],0,3,1),
       ("K5",5,[(i,j) for i in range(5) for j in range(i+1,5)],0,9,3),
       ("K2,3",5,[(0,2),(0,3),(0,4),(1,2),(1,3),(1,4)],0,5,2),
       ("W4",4,[(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)],0,3,4)]
out={}
for lab,nv,edges,ie,iff,ig in named:
    r=margin(nv,edges,ie,iff,ig,npts=400,seed=abs(hash(lab))%9999)
    if r: out[lab]=list(map(float,r)) if r[2]>-1e8 else [r[0],r[1],float(r[2])]
    print("  %-12s pts=%d  Psi<0 at %3d  min Psi/(2 sqrt(D0 D1)) = %+.5f"%((lab,)+r),flush=True)

tot=nneg=0; gw=1e18; gl=None
for nv in (4,5):
    for gi,edges in enumerate(unl(nv)):
        m=len(edges)
        if m<3: continue
        for ie,iff in itertools.combinations(range(m),2):
            for ig in range(m):
                if ig in (ie,iff): continue
                r=margin(nv,edges,ie,iff,ig,npts=70,seed=tot%9999)
                if r is None: continue
                tot+=r[0]; nneg+=r[1]
                if r[2]<gw: gw=r[2]; gl="nv%d g%d (%d,%d,%d)"%(nv,gi,ie,iff,ig)
    print("  nv=%d cumulative: pts=%d Psi<0 at %d (%.1f%%) worst ratio=%+.5f (%s)"
          %(nv,tot,nneg,100.0*nneg/max(tot,1),gw,gl),flush=True)
print("\nVERDICT: invariant violated (ratio < -1) anywhere? ",gw< -1.0,flush=True)
json.dump({'named':out,'total_pts':tot,'psi_negative_pts':nneg,'worst_ratio':float(gw),'worst_label':gl},
          open('research/r1215b_margin.json','w'),indent=1,default=str)
print("wrote research/r1215b_margin.json",flush=True)
