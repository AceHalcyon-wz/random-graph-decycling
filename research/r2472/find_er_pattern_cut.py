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
    verts = [0,1,3,7,9,11]
    edges = [(0,1),(0,3),(0,7),(1,9),(1,11),(3,7),(3,9),(7,9),(7,11),(9,11)]
    idx = {v:i for i,v in enumerate(verts)}
    sub = [(idx[a],idx[b]) for a,b in edges]
    pf, alpha = pf_and_alpha(6, sub)
    x = np.array([1,5/6,1/2,1/2,1/2,1])
    masks = np.flatnonzero(pf)
    Y = ((masks[:,None] >> np.arange(6)) & 1).astype(float)
    best = None
    for a in itertools.product(range(-1,3), repeat=6):
        if not any(a): continue
        b = int((Y @ np.array(a)).max())
        lhs = float(np.dot(a,x))
        if lhs > b + 1e-9:
            cand = (lhs-b, sum(abs(v) for v in a), a, b, lhs)
            if best is None or cand[1] < best[1] or (cand[1]==best[1] and cand[0]>best[0]):
                best = cand
    out = {"verts":verts,"edges":edges,"x":x.tolist(),"K":int(alpha[-1]),"best":best}
    p = ROOT / "decycling_results/finiten/r2472_er_pattern_cut.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
