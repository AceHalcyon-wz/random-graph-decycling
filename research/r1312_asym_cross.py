# -*- coding: utf-8 -*-
"""R1312 (v2): exact large-x slack analysis -- no sqrt, no series.

For every (graph,e,f,g), nv in {4,5}, substitute all weights except e,f by x.
Let S(x) = 4 D0(x) D1(x) - Psi(x)^2  (exact polynomial) and let Lp = LC(Psi).

The (DISC) constraint matters only where Psi < 0; at large x this is Lp < 0.
Then the ratio -> -1 and (DISC) is governed by S(x) > 0, i.e. by the sign of
LC(S) and the "gap"  deg(4 D0 D1) - deg(S)  (relative slack ~ x^-gap).

Classes reported:
  * Lp > 0 or Lp == 0: no large-x constraint;
  * Lp < 0 and LC(S) > 0: safe approach-from-above (report gap stats);
  * Lp < 0 and LC(S) <= 0: FLAG (large-x (DISC) violation candidate).

ASCII only.  Run:  python research/r1312_asym_cross.py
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
    stats = {"no_constraint": 0, "safe_above": 0, "flagged": 0, "exact_zero": 0}
    gaps = {}
    flags = []
    total = 0
    Lp_neg = 0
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
                    P0 = sp.expand(d0.subs(subs))
                    Pp = sp.expand(psi.subs(subs))
                    P1 = sp.expand(d1.subs(subs))
                    if Pp == 0:
                        continue
                    total += 1
                    Lp = sp.LC(sp.Poly(Pp, x))
                    if Lp >= 0:
                        stats["no_constraint"] += 1
                        continue
                    Lp_neg += 1
                    S = sp.expand(4 * P0 * P1 - Pp * Pp)
                    if S == 0:
                        stats["exact_zero"] += 1
                        flags.append([nv, gi, ie, iff, ig, "S == 0"])
                        continue
                    PS = sp.Poly(S, x)
                    LCS = PS.LC()
                    deg_den = sp.Poly(4 * P0 * P1, x).degree()
                    gap = deg_den - PS.degree()
                    if LCS > 0:
                        stats["safe_above"] += 1
                        gaps[gap] = gaps.get(gap, 0) + 1
                    else:
                        stats["flagged"] += 1
                        flags.append([nv, gi, ie, iff, ig, "Lp<0, LCS=%s, gap=%s" % (LCS, gap)])
    print("[R1312v2] total configs =", total, " (Lp<0: %d)" % Lp_neg, flush=True)
    print("         ", stats, flush=True)
    print("          gap distribution (relslack ~ x^-gap):", dict(sorted(gaps.items())), flush=True)
    for f in flags[:20]:
        print("   FLAG:", f, flush=True)
    res = {"round": "R1312v2", "total": total, "Lp_neg": Lp_neg, "stats": stats,
           "gap_distribution": {str(k): v for k, v in sorted(gaps.items())}, "flags": flags}
    p = out("finiten", "r1312_asym_cross.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
