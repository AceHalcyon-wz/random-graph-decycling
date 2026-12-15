# -*- coding: utf-8 -*-
"""Search for the first non-submodularity of excess-cycle potential."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2476.check_psi_submodularity import psi


def main():
    rng=np.random.default_rng(24768)
    rows=[]; found=None; t0=time.time()
    for n in (8,9,10,11,12,14,16):
        for rep in range(500):
            c=float(rng.uniform(1.5,6.0))
            edges=sample_er(n,c,rng)
            vals=[psi(n,edges,m) for m in range(1<<n)]
            bad=None
            if n<=10:
                for a in range(1<<n):
                    for b in range(a+1,1<<n):
                        d=vals[a]+vals[b]-vals[a|b]-vals[a&b]
                        if d>0: bad=(a,b,d); break
                    if bad: break
            else:
                for _ in range(200000):
                    a=int(rng.integers(1<<n)); b=int(rng.integers(1<<n))
                    d=vals[a]+vals[b]-vals[a|b]-vals[a&b]
                    if d>0: bad=(a,b,d); break
            if bad:
                found={"n":n,"rep":rep,"c":c,"edges":edges.tolist(),"a":bad[0],"b":bad[1],"difference":bad[2],
                       "values":[vals[bad[0]],vals[bad[1]],vals[bad[0]|bad[1]],vals[bad[0]&bad[1]]]}
                break
        rows.append({"n":n,"found":found is not None,"sec":time.time()-t0})
        print(json.dumps(rows[-1]),flush=True)
        if found: break
    p=ROOT/"decycling_results/finiten/r2476_psi_nonsubmodular_search.json"
    p.write_text(json.dumps({"rows":rows,"found":found},indent=2),encoding="utf-8")
    print(json.dumps(found),flush=True)


if __name__=="__main__": main()
