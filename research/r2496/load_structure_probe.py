# -*- coding: utf-8 -*-
"""One R2496 probe: structure of optimal ownership-LP dual loads on ER c=3."""
import json, sys
from pathlib import Path
import numpy as np
import networkx as nx

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.finiten.lp_load_field import sample_er, load_form_lp, cost_and_g


def probe(n,c=3.0,seed=1):
    u,v=sample_er(n,c,seed); m=len(u)
    val,s=load_form_lp(n,u,v)
    G=nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(zip(u.tolist(),v.tolist()))
    deg=np.array([G.degree(i) for i in range(n)])
    nz=s>1e-8
    H=nx.Graph(); H.add_nodes_from(range(n)); H.add_edges_from((int(u[e]),int(v[e])) for e in np.flatnonzero(nz))
    core=nx.k_core(H,2)
    vals=np.round(s[nz],8)
    uniq,counts=np.unique(vals,return_counts=True)
    order=np.argsort(-counts)[:20]
    rows=[]
    for e in np.flatnonzero(nz)[:2000]:
        rows.append([float(s[e]),int(deg[u[e]]),int(deg[v[e]])])
    arr=np.array(rows)
    corr=np.corrcoef(arr.T) if len(arr)>2 else np.zeros((3,3))
    return {"n":n,"m":m,"LP":val,"cost":cost_and_g(n,u,v,s)[0],"nonzero":int(nz.sum()),
            "zero":int((~nz).sum()),"support_edges":H.number_of_edges(),
            "support_core_vertices":len(core),"support_core_edges":core.number_of_edges(),
            "support_components":nx.number_connected_components(H),
            "load_min":float(s[nz].min()) if nz.any() else 0.0,
            "load_max":float(s[nz].max()) if nz.any() else 0.0,
            "load_mean":float(s[nz].mean()) if nz.any() else 0.0,
            "top_values":[[float(uniq[i]),int(counts[i])] for i in order],
            "corr_load_deg_u":float(corr[0,1]),"corr_load_deg_v":float(corr[0,2]),
            "deg_load3_mean":float(s[(deg[u]==3)|(deg[v]==3)].mean()) if np.any((deg[u]==3)|(deg[v]==3)) else 0.0,
            "deg_load4plus_mean":float(s[(deg[u]>=4)|(deg[v]>=4)].mean()) if np.any((deg[u]>=4)|(deg[v]>=4)) else 0.0}


if __name__=="__main__":
    ns=[int(x) for x in sys.argv[1:]] or [200,500]
    out=[probe(n,3.0,1000+n) for n in ns]
    p=ROOT/"decycling_results/finiten/r2496_load_structure_probe.json"
    p.write_text(json.dumps(out,ensure_ascii=False,indent=1),encoding="utf-8")
    print(json.dumps(out,ensure_ascii=False),flush=True)
