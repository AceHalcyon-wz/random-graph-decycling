# -*- coding: utf-8 -*-
"""R1719-G: per-type-pair decomposition of S(U)-S(U-e) for e incident to a."""
from __future__ import annotations

import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, eta_of  # noqa: E402
from r1717_sigma import S_of, part_of, typ, S_, T1_, T2_, P_, I_  # noqa: E402
from r1717_delcon import typ_after  # noqa: E402
from r1719d_near_top import sample_min3, triples_of  # noqa: E402
import random  # noqa: E402

rng = random.Random(777)
n, m = 10, 15
edges = sample_min3(n, m, rng)
tri = (0, 1, 2)
S0 = S_of(n, edges, tri)
print("S(U) =", S0)
for k, e0 in enumerate(edges):
    if tri[1] not in e0:
        continue
    ed = [f for j, f in enumerate(edges) if j != k]
    Sdel = S_of(n, ed, tri)
    res = enumerate_valid(n, ed, want_masks=False, dedupe=True)
    agg = defaultdict(int)
    for (ka, kb), w in res['dist'].items():
        pa, pb = part_of(ka, n), part_of(kb, n)
        ta, tb = typ(pa, tri), typ(pb, tri)
        eta = eta_of(ta, tb)
        aa = 1 if pa[e0[0]] != pa[e0[1]] else 0
        bb = 1 if pb[e0[0]] != pb[e0[1]] else 0
        dA = dB = 0
        if aa:
            dA = eta_of(typ_after(pa, e0[0], e0[1], tri), tb) - eta
        if bb:
            dB = eta_of(ta, typ_after(pb, e0[0], e0[1], tri)) - eta
        agg[(ta, tb)] += w * (aa * dA + bb * dB + (aa + bb - 1) * eta)
    print("\ne=%s  S(U-e)=%d  diff=%d" % (e0, Sdel, S0 - Sdel))
    for kk in sorted(agg):
        print("   types(%d,%d) contrib=%6d" % (kk[0], kk[1], agg[kk]))
