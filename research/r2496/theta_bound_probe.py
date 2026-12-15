# -*- coding: utf-8 -*-
"""Verify the weighted fractional edge-constraint bound on ownership LP."""
import json, sys
from pathlib import Path
import numpy as np
import networkx as nx
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er


def solve(n,c=3.0,seed=1):
    u,v=sample_er(n,c,seed); G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
    C=nx.k_core(G,2); nodes=list(C.nodes()); idx={v:i for i,v in enumerate(nodes)}; N=len(nodes)
    edges=[(idx[a],idx[b]) for a,b in C.edges()]
    deg=np.array([C.degree(v) for v in nodes],dtype=float)
    a=deg/(deg-1); b=(deg-1)/deg
    rows=[]; cols=[]; vals=[]; rhs=[]
    for k,(i,j) in enumerate(edges):
        rows += [k,k]; cols += [i,j]; vals += [1.0,1.0]; rhs.append(1.0)
    A=coo_matrix((vals,(rows,cols)),shape=(len(edges),N)).tocsr()
    res=linprog(-a,A_ub=A,b_ub=np.array(rhs),bounds=list(zip(np.zeros(N),b)),method="highs")
    if not res.success: raise RuntimeError(res.message)
    theta=res.x; opt=float(np.dot(a,theta))
    half=float(np.sum(deg/(2*(deg-1))))
    inv=float(np.sum(np.where(deg>=3,deg/(deg-1)**2,1.0)))
    rho=0.9404797907073595; lam=3*rho; nu2=1-np.exp(-lam)*(1+lam)
    kappa=0.865201; target=(kappa-(1-nu2))/nu2
    return {"n":n,"core_n":N,"core_m":len(edges),"core_density":N/n,
            "theta_opt_core":opt/N,"theta_opt_total":(n-N+opt)/n,
            "half_core":half/N,"inv_core":inv/N,"target_core":target,
            "theta_min":float(theta.min()),"theta_max":float(theta.max()),
            "active_edges":int(np.sum(np.abs(theta[[i for i,j in edges]]+theta[[j for i,j in edges]]-1)<1e-7))}


if __name__=="__main__":
    ns=[int(x) for x in sys.argv[1:]] or [2000,10000]
    out=[solve(n,3.0,3000+n) for n in ns]
    p=ROOT/"decycling_results/finiten/r2496_theta_bound_probe.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
