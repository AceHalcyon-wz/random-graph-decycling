# -*- coding: utf-8 -*-
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_subset_cuts import pf_and_alpha


def main():
    edges = [(0,1),(0,2),(0,3),(1,2),(1,3),(1,4),(1,5),(2,3),(2,4)]
    n = 6
    pf, alpha = pf_and_alpha(n, edges)
    x = np.array([.5,1,1,.5,.5,0])
    candidates = []
    for a in itertools.product(range(-2,3), repeat=n):
        if not any(a): continue
        vals = [sum(a[i] for i in range(n) if mask>>i&1) for mask in range(1<<n) if pf[mask]]
        b = max(vals)
        lhs = float(np.dot(a,x))
        if lhs > b + 1e-9:
            candidates.append((lhs-b, sum(abs(v) for v in a), a, b, lhs))
    candidates.sort(key=lambda z:(z[1],-z[0]))
    out = {"graph": edges, "x": x.tolist(), "cuts": [
        {"a": list(a), "b": b, "lhs": lhs, "violation": viol, "l1": l1}
        for viol,l1,a,b,lhs in candidates[:30]
    ]}
    p = ROOT / "decycling_results/finetmp.json"
    p = ROOT / "decycling_results/finiten/r2472_blossom_cut.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
