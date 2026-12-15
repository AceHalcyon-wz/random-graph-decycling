# -*- coding: utf-8 -*-
"""Bounded-size exact subset cuts for the ownership LP."""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_subset_cuts import pf_and_alpha
from research.r2472.lp_cut_small import solve_with_cuts


def candidate_masks(n, edges, frac, R):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        a = int(a); b = int(b); adj[a].add(b); adj[b].add(a)
    seen = set(); out = []
    for root in frac:
        root = int(root)
        stack = [(root, 1 << root)]
        while stack:
            v, mask = stack.pop()
            if mask in seen: continue
            seen.add(mask)
            if mask.bit_count() >= 2:
                out.append(mask)
            if mask.bit_count() >= R: continue
            for w in adj[v]:
                if not (mask >> w & 1):
                    stack.append((w, mask | (1 << w)))
    return out


def alpha_mask(n, edges, mask):
    vs = [i for i in range(n) if mask >> i & 1]
    idx = {v:i for i,v in enumerate(vs)}
    sub = [(idx[int(a)], idx[int(b)]) for a,b in edges if int(a) in idx and int(b) in idx]
    _, alpha = pf_and_alpha(len(vs), sub)
    return int(alpha[-1])


def main():
    rng = np.random.default_rng(24730)
    out = []
    for n in (200, 400):
        edges = sample_er(n, 3.0, rng); u, v = edges[:,0], edges[:,1]
        cuts = []; rounds = []; t0 = time.time()
        for it in range(6):
            lp, x = solve_with_cuts(n, u, v, cuts)
            frac = np.flatnonzero((x>1e-7)&(x<1-1e-7)).tolist()
            cand = candidate_masks(n, edges, frac, 9)
            violated = []
            for mask in cand:
                s = mask.bit_count()
                sx = sum(x[i] for i in range(n) if mask>>i&1)
                if sx <= s-1+1e-7: continue
                am = alpha_mask(n, edges, mask)
                if sx > am + 1e-7:
                    violated.append((sx-am, mask, am))
            violated.sort(reverse=True)
            minimal=[]
            for excess,mask,am in violated:
                if any((mask & m)==m for _,m,_ in minimal): continue
                minimal.append((excess,mask,am))
            if not minimal:
                rounds.append({"round":it,"lp":lp,"candidates":len(cand),"new_cuts":0}); break
            for _,mask,am in minimal:
                cuts.append((mask,am))
            rounds.append({"round":it,"lp":lp,"candidates":len(cand),"new_cuts":len(minimal),
                           "max_violation":minimal[0][0]})
        row={"n":n,"final_lp":lp,"lp_n":lp/n,"cuts":len(cuts),"rounds":rounds,"sec":time.time()-t0}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2472_lp_cut_large.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
