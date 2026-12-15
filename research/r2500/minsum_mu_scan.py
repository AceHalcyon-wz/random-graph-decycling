# -*- coding: utf-8 -*-
import json, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; sys.path.insert(0,str(ROOT))
from research.r2500.minsum_decycler import probe

def main():
    rows=[]
    for mu in (0.001,0.01,0.05,0.1,0.2):
        for seed in (1200,1201,1202):
            rows.append({"mu":mu,**probe(200,3.0,seed,maxit=300,mu=mu)})
    p=ROOT/"decycling_results/finiten/r2500_minsum_mu_scan.json"; p.write_text(json.dumps(rows,indent=1),encoding="utf-8")
    print(json.dumps(rows),flush=True)
if __name__=="__main__": main()
