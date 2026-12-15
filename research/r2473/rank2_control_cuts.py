# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_subset_cuts import pf_and_alpha
from research.r2473.true_circuit_lp import circuit_lp


def main():
    rng=np.random.default_rng(24737)
    for n in (8,10,12): sample_er(n,3.0,rng)
    n=14; edges=sample_er(n,3.0,rng)
    pf,alpha=pf_and_alpha(n,edges)
    lp,x,cs=circuit_lp(n,edges)
    sums=np.zeros(1<<n)
    for i in range(n): sums += x[i]*((np.arange(1<<n,dtype=np.uint32)>>i)&1)
    viol=sums-alpha
    idx=np.flatnonzero(viol>1e-7)
    order=idx[np.argsort(-viol[idx])]
    out={"n":n,"lp":lp,"K":int(alpha[-1]),"violated":int(len(idx)),
         "top":[{"mask":int(m),"size":int(m).bit_count(),"vertices":[i for i in range(n) if int(m)>>i&1],
                 "alpha":int(alpha[m]),"sum_x":float(sums[m]),"violation":float(viol[m])} for m in order[:20]]}
    p=ROOT/"decycling_results/finiten/r2473_rank2_control_cuts.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__":
    main()
