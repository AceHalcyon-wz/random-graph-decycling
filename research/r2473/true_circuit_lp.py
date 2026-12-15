# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_subset_cuts import pf_and_alpha
from research.r2473.verify_cg_packing_barrier import circuits


def circuit_lp(n, edges):
    cs = circuits(n, edges)
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for c in cs:
        vs=[i for i in range(n) if c>>i&1]
        rows += [r]*len(vs); cols += vs; vals += [1.0]*len(vs); b.append(float(len(vs)-1)); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,n)).tocsr()
    res=linprog(-np.ones(n),A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*n,method="highs")
    assert res.success
    return -res.fun,res.x,cs


def main():
    rng=np.random.default_rng(24737)
    out=[]
    for n in (8,10,12,14):
        edges=sample_er(n,3.0,rng); u,v=edges[:,0],edges[:,1]
        pf,alpha=pf_and_alpha(n,edges)
        lp,x,cs=circuit_lp(n,edges)
        row={"n":n,"m":int(len(edges)),"circuits":len(cs),"lp":lp,"K":int(alpha[-1]),"gap":lp-int(alpha[-1]),"x":x.tolist()}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2473_true_circuit_lp.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
