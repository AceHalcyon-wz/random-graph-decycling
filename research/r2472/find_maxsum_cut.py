# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_subset_cuts import pf_and_alpha


def main():
    rng = np.random.default_rng(24728)
    sample_er(10, 3.0, rng)
    n = 12
    edges = sample_er(n, 3.0, rng)
    u, v = edges[:,0], edges[:,1]
    lp, x = ownership_x(n, u, v)
    pf, alpha = pf_and_alpha(n, edges)
    masks = np.flatnonzero(pf)
    Y = ((masks[:,None] >> np.arange(n)) & 1).astype(float)
    best = None
    for batch in range(200):
        A = rng.integers(-1, 3, size=(256,n)).astype(float)
        vals = Y @ A.T
        b = vals.max(axis=0)
        lhs = A @ x
        viol = lhs-b
        j = int(viol.argmax())
        if best is None or viol[j] > best[0]:
            best = (float(viol[j]), A[j].astype(int).tolist(), float(b[j]), float(lhs[j]))
    out = {"n":n,"edges":edges.tolist(),"lp":lp,"x":x.tolist(),"K":int(alpha[-1]),"best":best}
    p = ROOT / "decycling_results/finiten/r2472_maxsum_nonrank_cut.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
