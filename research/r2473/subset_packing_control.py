# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2473.verify_cg_packing_barrier import circuits


def main():
    rng=np.random.default_rng(24737)
    for n in (8,10,12): sample_er(n,3.0,rng)
    n=14; edges=sample_er(n,3.0,rng)
    mask=1962
    vs=[i for i in range(n) if mask>>i&1]
    idx={v:i for i,v in enumerate(vs)}
    sub=[(idx[int(a)],idx[int(b)]) for a,b in edges if int(a) in idx and int(b) in idx]
    cs=circuits(len(vs),sub)
    A=np.zeros((len(vs),len(cs)))
    for j,c in enumerate(cs):
        for v in range(len(vs)):
            if c>>v&1: A[v,j]=1
    res=linprog(-np.ones(len(cs)),A_ub=A,b_ub=np.ones(len(vs)),bounds=[(0,None)]*len(cs),method="highs")
    assert res.success
    out={"vertices":vs,"edges":sub,"circuits":cs,"packing_value":float(-res.fun),"lambda":res.x.tolist()}
    p=ROOT/"decycling_results/finiten/r2473_subset_packing_control.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__":
    main()
