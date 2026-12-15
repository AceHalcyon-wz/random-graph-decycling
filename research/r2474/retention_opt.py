# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution
from scipy.stats import poisson

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2474.retention_rank_bound import core_stats


def main():
    c=3.0; K=60
    def obj(z):
        q=np.zeros(K+1); q[:len(z)]=z
        return core_stats(c,q,K)["bound"]
    res=differential_evolution(obj,[(0,1)]*13,popsize=10,maxiter=80,tol=1e-7,seed=24744,polish=True,workers=1)
    q=np.zeros(K+1); q[:13]=res.x
    out={"c":c,"fun":float(res.fun),"q":res.x.tolist(),"stats":core_stats(c,q,K)}
    p=ROOT/"decycling_results/finiten/r2474_retention_opt.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__=="__main__":
    main()
