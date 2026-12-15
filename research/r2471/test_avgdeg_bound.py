# -*- coding: utf-8 -*-
"""Random exact test of E0(B) <= ceil(r(B)/(mu(B)-1)) on biconnected graphs."""
import json
import math
import sys
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def e0_fast(n, edges):
    N = 1 << n
    g = np.zeros(N, dtype=np.int16)
    for a, b in edges:
        g[(1 << a) | (1 << b)] += 1
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        gv[:, 1, :] += gv[:, 0, :]
    pc = np.bitwise_count(np.arange(N, dtype=np.uint32))
    g -= pc.astype(np.int16)
    for i in range(n):
        gv = g.reshape(1 << (n - 1 - i), 2, 1 << i)
        np.maximum(gv[:, 1, :], gv[:, 0, :], out=gv[:, 1, :])
    return n - int(pc[g <= 0].max())


def main():
    rng = np.random.default_rng(24712)
    rows = []
    bad = []
    for n in (7, 8, 9, 10, 12):
        for rep in range(300):
            p = rng.uniform(0.25, 0.85)
            G = nx.gnp_random_graph(n, p, seed=int(rng.integers(1 << 30)))
            if not nx.is_biconnected(G):
                continue
            edges = list(G.edges())
            e = len(edges); r = e - n + 1; mu = 2 * e / n
            bd = math.ceil(r / (mu - 1))
            e0 = e0_fast(n, edges)
            rows.append((n, e0, bd))
            if e0 > bd:
                bad.append({"n": n, "edges": edges, "e0": e0, "bound": bd, "r": r, "mu": mu})
                break
        if bad:
            break
    out = {"checked": len(rows), "bad": bad,
           "max_e0_minus_bound": max((e - b for _, e, b in rows), default=None)}
    p = ROOT / "decycling_results/finiten/r2471_avgdeg_bound_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)
    assert not bad


if __name__ == "__main__":
    main()
