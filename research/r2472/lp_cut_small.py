# -*- coding: utf-8 -*-
"""Iterate exact subset cuts on small ownership LPs."""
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


def solve_with_cuts(n, u, v, cuts):
    m = len(u); nv = n + 2 * m
    c = np.zeros(nv); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []; r = 0
    for ei in range(m):
        a = int(u[ei]); bb = int(v[ei])
        rows += [r, r, r, r]; cols += [a, bb, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, bb]; vals += [1.0, -1.0]; b.append(0.0); r += 1
    for vv in range(n):
        idx = np.flatnonzero((u == vv) | (v == vv))
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx); b.append(0.0); r += 1
    for mask, rhs in cuts:
        vs = [i for i in range(n) if mask >> i & 1]
        rows += [r] * len(vs); cols += vs; vals += [1.0] * len(vs); b.append(rhs); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    res = linprog(c, A_ub=A, b_ub=np.array(b), bounds=[(0,1)]*n+[(0,None)]*(2*m), method="highs")
    assert res.success
    return -res.fun, res.x[:n]


def main():
    rng = np.random.default_rng(24729)
    out = []
    for n in (10, 12, 14, 16):
        edges = sample_er(n, 3.0, rng); u, v = edges[:,0], edges[:,1]
        pf, alpha = pf_and_alpha(n, edges)
        cuts = []
        rounds = []
        for it in range(20):
            lp, x = solve_with_cuts(n, u, v, cuts)
            sums = np.zeros(1<<n)
            for i in range(n): sums += x[i]*((np.arange(1<<n,dtype=np.uint32)>>i)&1)
            viol = sums-alpha
            idx = np.flatnonzero(viol>1e-7)
            if not len(idx):
                rounds.append({"round":it,"lp":lp,"new_cuts":0}); break
            order = idx[np.argsort(-viol[idx])]
            minimal=[]
            for mask in order:
                mask=int(mask)
                if mask.bit_count()<=1: continue
                if any((mask & m)==m for m in minimal): continue
                minimal.append(mask)
            for mask in minimal:
                cuts.append((mask,int(alpha[mask])))
            rounds.append({"round":it,"lp":lp,"new_cuts":len(minimal),"max_violation":float(viol[order[0]])})
        row={"n":n,"K":int(alpha[-1]),"final_lp":lp,"gap":lp-int(alpha[-1]),"cuts":len(cuts),"rounds":rounds}
        out.append(row); print(json.dumps(row),flush=True)
    p=ROOT/"decycling_results/finiten/r2472_lp_cut_small.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
