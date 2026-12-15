# -*- coding: utf-8 -*-
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er


def extend_retry(n, edges, x):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(int(b)); adj[b].append(int(a))
    parent = list(range(n)); size = [1] * n; excess = [-1] * n; kept = np.zeros(n, dtype=bool)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for vv in np.flatnonzero(x >= 1 - 1e-7):
        vv = int(vv); kept[vv] = True; roots = [find(w) for w in adj[vv] if kept[w]]
        for q in set(roots):
            a, b = find(vv), q
            if a == b: continue
            if size[a] < size[b]: a, b = b, a
            parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
        excess[find(vv)] += len(roots)
    pending = sorted(np.flatnonzero((x > 1e-7) & (x < 1 - 1e-7)).tolist(), key=lambda z: -x[z])
    passes = []
    while pending:
        nxt = []; added = 0
        for vv in pending:
            vv = int(vv); roots = [find(w) for w in adj[vv] if kept[w]]
            r = len(roots); uniq = set(roots); z = sum(excess[q] == 0 for q in uniq)
            if r - len(uniq) + z <= 1:
                kept[vv] = True; added += 1
                for q in uniq:
                    a, b = find(vv), q
                    if a == b: continue
                    if size[a] < size[b]: a, b = b, a
                    parent[b] = a; size[a] += size[b]; excess[a] += excess[b]
                excess[find(vv)] += r
            else:
                nxt.append(vv)
        passes.append({"pending_before": len(pending), "added": added, "pending_after": len(nxt)})
        if added == 0:
            break
        pending = nxt
    return int(kept.sum()), len(pending), passes


def main():
    rng = np.random.default_rng(24724)
    out = []
    for n in (800, 1600, 3200):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        t0 = time.time(); lp, x = ownership_x(n, u, v)
        k, rej, passes = extend_retry(n, edges, x)
        row = {"n": n, "lp": lp, "lp_n": lp / n, "K": k, "K_n": k / n,
               "E0_n": 1 - k / n, "rejected": rej, "loss": lp - k,
               "gap_to_kappa": 0.865201 - k / n, "passes": passes, "sec": time.time() - t0}
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_floor_extend_retry.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
