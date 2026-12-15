# -*- coding: utf-8 -*-
"""Find exact subset cuts violated by the ownership LP on small graphs."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er


def pf_and_alpha(n, edges):
    N = 1 << n
    g = np.zeros(N, dtype=np.int16)
    for a, b in edges:
        g[(1 << int(a)) | (1 << int(b))] += 1
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    pc = np.bitwise_count(np.arange(N, dtype=np.uint32))
    g -= pc.astype(np.int16)
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    pf = g <= 0
    alpha = np.where(pf, pc, 0).astype(np.int16)
    for i in range(n):
        av = alpha.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(av[:, 1, :], av[:, 0, :], out=av[:, 1, :])
    return pf, alpha


def main():
    rng = np.random.default_rng(24728)
    out = []
    for n in (10, 12, 14, 16):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        lp, x = ownership_x(n, u, v)
        pf, alpha = pf_and_alpha(n, edges)
        sums = np.zeros(1 << n)
        for i in range(n):
            sums += x[i] * ((np.arange(1 << n, dtype=np.uint32) >> i) & 1)
        viol = sums - alpha
        idx = np.flatnonzero(viol > 1e-7)
        order = idx[np.argsort(-viol[idx])]
        minimal = []
        for mask in order:
            size = int(mask).bit_count()
            if size <= 1: continue
            # Keep only inclusion-minimal violated masks.
            if any((mask & int(m)) == int(m) for m in minimal):
                continue
            minimal.append(int(mask))
            if len(minimal) >= 20:
                break
        row = {"n": n, "m": int(len(edges)), "lp": lp, "K": int(alpha[-1]),
               "gap": lp - int(alpha[-1]), "violated": int(len(idx)),
               "max_violation": float(viol[order[0]]) if len(order) else 0.0,
               "minimal": [{"mask": m, "size": int(m).bit_count(),
                            "vertices": [i for i in range(n) if m >> i & 1],
                            "alpha": int(alpha[m]), "sum_x": float(sums[m]),
                            "violation": float(viol[m])} for m in minimal[:10]]}
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_subset_cuts.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
