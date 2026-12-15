# -*- coding: utf-8 -*-
"""Search for the first excess-potential retention gap."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2471.test_avgdeg_bound import e0_fast
from research.r2476.check_psi_submodularity import psi


def min_psi_bound(n,edges):
    best=10**9; bestmask=None
    for mask in range(1<<n):
        val=n-mask.bit_count()+psi(n,edges,mask)
        if val<best: best=val; bestmask=mask
    return best,bestmask


def main():
    rng=np.random.default_rng(24767)
    out=[]; found=None; t0=time.time()
    for n in (8,9,10,11,12,13,14):
        for rep in range(300):
            c=float(rng.uniform(1.5,5.0))
            edges=sample_er(n,c,rng)
            E0=e0_fast(n,edges)
            best,mask=min_psi_bound(n,edges)
            gap=best-E0
            if gap>0:
                found={"n":n,"rep":rep,"c":c,"edges":edges.tolist(),"E0":E0,"best":best,"mask":mask,"gap":gap}
                break
        out.append({"n":n,"found":found is not None,"sec":time.time()-t0})
        print(json.dumps(out[-1]),flush=True)
        if found: break
    p=ROOT/"decycling_results/finiten/r2476_psi_gap_search.json"
    p.write_text(json.dumps({"rows":out,"found":found},indent=2),encoding="utf-8")
    print(json.dumps(found),flush=True)


if __name__=="__main__": main()
