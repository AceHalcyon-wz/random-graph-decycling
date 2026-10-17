# -*- coding: utf-8 -*-
"""R1310b: high-precision check of the (DISC) ratio near -1 (D-121 discipline).

At the carrier config (nv5 g19, ie=0, iff=7, ig=2) the float refinement hit
ratio = -1.000000 at extreme log-weights (clipped at +-20).  We must decide:
   (A) inf of Psi/(2 sqrt(D0 D1)) equals -1 exactly (approach from above), or
   (B) it goes strictly below -1  ==> (DISC) FALSE ==> Kahn counterexample.

Method: extract the monomials of D0, Psi, D1 exactly (sympy, integer coeffs),
evaluate with mpmath at dps=60 along scaled extreme directions, and report
  ratio, slack = 4 D0 D1 - Psi^2, and relative slack.

ASCII only.  Run:  python research/r1310b_disc_precision.py
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402

MP = 60
mp.mp.dps = MP

src = open(ROOT / "research" / "na_rayleigh_disc.py", encoding="utf-8").read().split("def main()")[0]
exec(src)  # noqa: F821


def mono_dict(P, w):
    P = sp.Poly(sp.expand(P), *w)
    dd = P.as_dict()
    return [(np.array(k, dtype=int), int(v)) for k, v in dd.items()]


def eval_mp(monos, theta):
    """theta: list of log-weights (mpf). value = sum coef * prod exp(a_i theta_i)."""
    tot = mp.mpf(0)
    th = [mp.mpf(x) for x in theta]
    for a, c in monos:
        ex = mp.mpf(0)
        for i, ai in enumerate(a):
            if ai:
                ex += ai * th[i]
        tot += c * mp.exp(ex)
    return tot


def main():
    reps = None
    # rebuild g19
    import networkx as nx
    E = list(itertools.combinations(range(5), 2))
    gxs = []
    for mask in range(1 << len(E)):
        edges = [E[i] for i in range(len(E)) if (mask >> i) & 1]
        if len(edges) < 4:
            continue
        G = nx.Graph(); G.add_nodes_from(range(5)); G.add_edges_from(edges)
        if not nx.is_connected(G):
            continue
        if any(nx.is_isomorphic(G, H) for H in gxs):
            continue
        gxs.append(G)
        if len(gxs) == 20:
            reps = edges
            break
    edges = reps
    print("[carrier] g19 edges:", edges, flush=True)
    w, D = delta_poly(5, edges, 0, 7)
    d0, psi, d1 = split_wg(D, w[2])
    m0 = mono_dict(d0, w)
    mp_ = mono_dict(psi, w)
    m1 = mono_dict(d1, w)
    print("[mono counts] d0=%d psi=%d d1=%d" % (len(m0), len(mp_), len(m1)), flush=True)
    # the float argmin (clipped at +-20), and scaled probes
    base = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.967, 0.60, 1.0]
    rows = []
    for tau in (2, 5, 10, 20, 30, 45, 60, 90, 120):
        th = [tau * b for b in base]
        v0 = eval_mp(m0, th); vp = eval_mp(mp_, th); v1 = eval_mp(m1, th)
        den = 2 * mp.sqrt(v0 * v1)
        ratio = vp / den
        slack = 4 * v0 * v1 - vp * vp
        relslack = slack / (4 * v0 * v1)
        rows.append({"tau": tau, "ratio": mp.nstr(ratio, 20),
                     "relslack": mp.nstr(relslack, 12),
                     "sign_slack": (1 if slack > 0 else (-1 if slack < 0 else 0))})
        print("tau=%6.1f  ratio=%s  relslack=%s  sign=%d"
              % (tau, mp.nstr(ratio, 20), mp.nstr(relslack, 12),
                 1 if slack > 0 else (-1 if slack < 0 else 0)), flush=True)
    res = {"carrier_edges": [list(x) for x in edges], "dps": MP, "rows": rows}
    p = out("finiten", "r1310b_disc_precision.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
