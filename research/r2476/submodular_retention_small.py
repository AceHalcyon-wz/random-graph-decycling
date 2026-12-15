# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2471.test_avgdeg_bound import e0_fast


def stats(n,edges,mask):
    parent=list(range(n)); size=[1]*n; vc=[0]*n; ec=[0]*n
    def find(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]; a=parent[a]
        return a
    for v in range(n):
        if mask>>v&1: vc[v]=1
    m=0
    for a,b in edges:
        a=int(a); b=int(b)
        if not (mask>>a&1 and mask>>b&1): continue
        m+=1; ra,rb=find(a),find(b)
        if ra==rb: ec[ra]+=1
        else:
            if size[ra]<size[rb]: ra,rb=rb,ra
            parent[rb]=ra; size[ra]+=size[rb]; vc[ra]+=vc[rb]; ec[ra]+=ec[rb]+1
    r=0; rho=0
    for i in range(n):
        if parent[i]==i and vc[i]:
            ri=ec[i]-vc[i]+1; r+=ri; rho+=ri//2
    F=n-mask.bit_count()+r/2
    return F,n-mask.bit_count()+rho


def main():
    rng=np.random.default_rng(24764)
    out=[]
    for n in (8,10,12,14,16,18):
        for rep in range(3):
            edges=sample_er(n,3.0,rng)
            E0=e0_fast(n,edges)
            bestF=(10**9,None); bestR=(10**9,None)
            for mask in range(1<<n):
                F,R=stats(n,edges,mask)
                if F<bestF[0]: bestF=(F,mask)
                if R<bestR[0]: bestR=(R,mask)
            out.append({"n":n,"rep":rep,"m":len(edges),"E0":E0,"minF":bestF[0],"minR":bestR[0]})
            print(json.dumps(out[-1]),flush=True)
    p=ROOT/"decycling_results/finiten/r2476_submodular_retention_small.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__": main()
