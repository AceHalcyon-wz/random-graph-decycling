# -*- coding: utf-8 -*-
"""R1311: leading-layer classification of the (DISC) asymptote (equal-x scaling).

For every (graph, e, f, g) with nv in {4,5} and Psi != 0, substitute all weights
except e,f by x and study P0(x), Pp(x), P1(x):

  class A (degree mismatch):  2 deg Pp != deg P0 + deg P1  -> ratio -> 0 or oo
  class B (saturated):        Lp^2 == 4 L0 L1  (exact, leading coeffs)
                              -> |ratio| -> 1  (sign = sign Lp)
  class C (interior):         degrees match but Lp^2 - 4 L0 L1 != 0
                              -> ratio -> Lp/(2 sqrt(L0 L1)), strictly inside (-1,1)

Also reports the asymptotic limit value for class C instances.

ASCII only.  Run:  python research/r1311_leadlayer.py
"""
import itertools
import json
import sys
from pathlib import Path

import sympy as sp
import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402

src = open(ROOT / "research" / "na_rayleigh_disc.py", encoding="utf-8").read().split("def main()")[0]
exec(src)  # noqa: F821


def unl(nv):
    E = list(itertools.combinations(range(nv), 2))
    reps = []
    gxs = []
    for mask in range(1 << len(E)):
        edges = [E[i] for i in range(len(E)) if (mask >> i) & 1]
        if len(edges) < nv - 1:
            continue
        G = nx.Graph()
        G.add_nodes_from(range(nv))
        G.add_edges_from(edges)
        if not nx.is_connected(G):
            continue
        if any(nx.is_isomorphic(G, H) for H in gxs):
            continue
        gxs.append(G)
        reps.append(edges)
    return reps


def main():
    x = sp.Symbol("x", positive=True)
    stats = {"A_deg_mismatch": 0, "B_saturated": 0, "C_interior": 0}
    clsC = []
    total = 0
    for nv in (4, 5):
        for gi, edges in enumerate(unl(nv)):
            m = len(edges)
            if m < 3:
                continue
            for ie, iff in itertools.combinations(range(m), 2):
                for ig in range(m):
                    if ig in (ie, iff):
                        continue
                    w, D = delta_poly(nv, edges, ie, iff)
                    d0, psi, d1 = split_wg(D, w[ig])
                    subs = {w[i]: x for i in range(m) if i not in (ie, iff)}
                    P0 = sp.Poly(sp.expand(d0.subs(subs)), x)
                    Pp = sp.Poly(sp.expand(psi.subs(subs)), x)
                    P1 = sp.Poly(sp.expand(d1.subs(subs)), x)
                    if Pp.is_zero:
                        continue
                    total += 1
                    d0d, d1d, dpd = P0.degree(), P1.degree(), Pp.degree()
                    if 2 * dpd != d0d + d1d:
                        stats["A_deg_mismatch"] += 1
                        continue
                    L0, Lp, L1 = P0.LC(), Pp.LC(), P1.LC()
                    diff = sp.simplify(Lp ** 2 - 4 * L0 * L1)
                    if diff == 0:
                        stats["B_saturated"] += 1
                    else:
                        stats["C_interior"] += 1
                        lim = sp.nsimplify(Lp / (2 * sp.sqrt(L0 * L1)))
                        clsC.append({"nv": nv, "g": gi, "e": ie, "f": iff, "gE": ig,
                                     "Lp2_minus_4L0L1": int(diff) if diff.is_Integer else str(diff),
                                     "limit": str(lim),
                                     "limit_float": float(Lp / (2 * sp.sqrt(L0 * L1)))})
    print("[R1311] total nonzero-Psi configs =", total, flush=True)
    print("        class A (deg mismatch) =", stats["A_deg_mismatch"], flush=True)
    print("        class B (saturated)    =", stats["B_saturated"], flush=True)
    print("        class C (interior)     =", stats["C_interior"], flush=True)
    for r in clsC[:12]:
        print("   C: nv=%d g%d (%d,%d,%d)  Lp2-4L0L1=%s  limit=%s (%.6f)"
              % (r["nv"], r["g"], r["e"], r["f"], r["gE"], r["Lp2_minus_4L0L1"],
                 r["limit"], r["limit_float"]), flush=True)
    res = {"round": "R1311", "total": total, "stats": stats, "class_C": clsC}
    p = out("finiten", "r1311_leadlayer.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
