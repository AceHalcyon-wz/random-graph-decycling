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


def solve(n, edges, cuts):
    cs=circuits(n,edges)
    rows=[]; cols=[]; vals=[]; b=[]; r=0
    for c in cs:
        vs=[i for i in range(n) if c>>i&1]
        rows += [r]*len(vs); cols += vs; vals += [1.0]*len(vs); b.append(float(len(vs)-1)); r+=1
    for mask,rhs in cuts:
        vs=[i for i in range(n) if mask>>i&1]
        rows += [r]*len(vs); cols += vs; vals += [1.0]*len(vs); b.append(float(rhs)); r+=1
    A=coo_matrix((vals,(rows,cols)),shape=(r,n)).tocsr()
    res=linprog(-np.ones(n),A_ub=A,b_ub=np.array(b),bounds=[(0,1)]*n,method="highs")
    assert res.success
    return -res.fun,res.x


def main():
    rng=np.random.default_rng(24737)
    for n in (8,10,12): sample_er(n,3.0,rng)
    n=14; edges=sample_er(n,3.0,rng)
    pf,alpha=pf_and_alpha(n,edges)
    cuts=[]; rounds=[]
    for it in range(10):
        lp,x=solve(n,edges,cuts)
        sums=np.zeros(1<<n)
        for i in range(n): sums += x[i]*((np.arange(1<<n,dtype=np.uint32)>>i)&1)
        viol=sums-alpha
        idx=np.flatnonzero(viol>1e-7)
        if not len(idx):
            rounds.append({"round":it,"lp":lp,"new_cuts":0}); break
        order=idx[np.argsort(-viol[idx])]
        minimal=[]
        for m in order:
            m=int(m)
            if m.bit_count()<=1: continue
            if any((m&q)==q for q in minimal): continue
            minimal.append(m)
        for m in minimal: cuts.append((m,int(alpha[m])))
        rounds.append({"round":it,"lp":lp,"new_cuts":len(minimal),
                       "min_sizes":sorted(set(m.bit_count() for m in minimal)),
                       "max_violation":float(viol[order[0]])})
    out={"n":n,"K":int(alpha[-1]),"final_lp":lp,"cuts":len(cuts),"rounds":rounds,
         "cut_list":[{"mask":m,"rhs":rhs,"size":m.bit_count()} for m,rhs in cuts]}
    p=ROOT/"decycling_results/finiten/r2473_rank2_closure_control.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__":
    main()
