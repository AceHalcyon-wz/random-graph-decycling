# -*- coding: utf-8 -*-
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_floor_milp import floor_milp


def independent_pf(n, edges, mask):
    parent = list(range(n)); size = [1] * n; vc = [0] * n; ec = [0] * n
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for v in range(n):
        if mask >> v & 1: vc[v] = 1
    for a, b in edges:
        a = int(a); b = int(b)
        if not (mask >> a & 1 and mask >> b & 1): continue
        ra, rb = find(a), find(b)
        if ra == rb:
            ec[ra] += 1
        else:
            if size[ra] < size[rb]: ra, rb = rb, ra
            parent[rb] = ra; size[ra] += size[rb]; vc[ra] += vc[rb]; ec[ra] += ec[rb] + 1
    bad = [(v, e) for v, e in zip(vc, ec) if v and e > v]
    return not bad, bad


def main():
    rng = np.random.default_rng(24727)
    for n in (400, 400, 400, 400, 400, 800):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
    lp, x = ownership_x(n, u, v)
    res = floor_milp(n, u, v, x, time_limit=30)
    mask = 0
    for i in range(n):
        if res.x[i] > .5: mask |= 1 << i
    ok, bad = independent_pf(n, edges, mask)
    out = {"n": n, "success": bool(res.success), "K": mask.bit_count(),
           "lp": lp, "independent_pf": ok, "bad_components": bad[:10]}
    p = ROOT / "decycling_results/finiten/r2472_floor_milp_validity.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
