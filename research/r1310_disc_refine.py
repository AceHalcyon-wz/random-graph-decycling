# -*- coding: utf-8 -*-
"""R1310: locate and refine the worst-case carrier of the (DISC) margin.

R1215-B recorded min Psi/(2*sqrt(D0 D1)) = -0.9374898 at label "nv5 g19 (0,7,2)"
with 70 random weight points per triple.  This script:
  1. rebuilds the same enumeration (unl(5)) and prints the carrier config;
  2. refines the ratio at that config: 20000 random points + Nelder-Mead restarts;
  3. reports the refined minimum and the argmin weights (in log-space);
  4. optional broad sweep (npts=150) over all nv=5 configs.

ASCII only.  Run:  python research/r1310_disc_refine.py [sweep|no]
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402

src = open(ROOT / "research" / "na_rayleigh_disc.py", encoding="utf-8").read().split("def main()")[0]
exec(src)  # noqa: F821  (delta_poly, split_wg, make_ev, forests_on, test_disc)


def unl(nv):
    import networkx as nx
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


def ratio_eval(nv, edges, ie, iff, ig):
    w, D = delta_poly(nv, edges, ie, iff)
    d0, psi, d1 = split_wg(D, w[ig])
    e0, ep, e1 = make_ev(d0, w), make_ev(psi, w), make_ev(d1, w)

    def ratio(th):
        v0, vp, v1 = e0(th), ep(th), e1(th)
        if not (np.isfinite(v0) and np.isfinite(vp) and np.isfinite(v1)):
            return 1.0
        if vp >= 0:
            return 1.0
        den = 2.0 * np.sqrt(max(v0 * v1, 0.0))
        if den <= 0:
            return -1e9
        return vp / den
    return ratio, len(w)


def refine(nv, edges, ie, iff, ig, nrand=20000, nstart=60, seed=3):
    ratio, m = ratio_eval(nv, edges, ie, iff, ig)
    rng = np.random.default_rng(seed)
    th = rng.uniform(-3.5, 3.5, size=(nrand, m))
    vals = np.array([ratio(t) for t in th])
    order = np.argsort(vals)
    cand = [(-vals[i], th[i]) for i in order[:nstart]]
    from scipy.optimize import minimize
    best = None
    for v0, t0 in cand:
        r = minimize(lambda t: ratio(np.clip(t, -20, 20)), t0, method="Nelder-Mead",
                     options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-14})
        rr = ratio(np.clip(r.x, -20, 20))
        if best is None or rr < best[0]:
            best = (float(rr), r.x.copy())
    return float(vals.min()), best


def main():
    sweep = (len(sys.argv) > 1 and sys.argv[1] == "sweep")
    reps = unl(5)
    print("[enum] nv=5 connected unlabeled graphs:", len(reps), flush=True)
    for gi, e in enumerate(reps):
        print("   g%-2d m=%d  %s" % (gi, len(e), e), flush=True)
    gi = 19
    edges = reps[gi]
    (ie, iff, ig) = (0, 7, 2)
    print("[carrier] g19 edges:", edges, " m=", len(edges), flush=True)
    coarse, best = refine(5, edges, ie, iff, ig)
    print("[refine] coarse random min = %+.6f ; NM refined = %+.6f" % (coarse, best[0]), flush=True)
    print("[refine] argmin log-weights:", np.round(best[1], 4).tolist(), flush=True)
    res = {"carrier": {"gi": gi, "edges": [list(x) for x in edges], "ie": ie, "iff": iff, "ig": ig},
           "coarse_min": coarse, "refined_min": best[0],
           "argmin_logw": [float(x) for x in best[1]]}
    if sweep:
        worst = (0.0, None)
        for gi2, e2 in enumerate(reps):
            m2 = len(e2)
            if m2 < 6:
                continue
            for ie2, iff2 in itertools.combinations(range(m2), 2):
                for ig2 in range(m2):
                    if ig2 in (ie2, iff2):
                        continue
                    ratio, m = ratio_eval(5, e2, ie2, iff2, ig2)
                    rng = np.random.default_rng(gi2 * 977 + ie2 * 31 + iff2 * 7 + ig2)
                    th = rng.uniform(-3.5, 3.5, size=(150, m))
                    v = min(ratio(t) for t in th)
                    if v < worst[0]:
                        worst = (v, (gi2, ie2, iff2, ig2))
        res["sweep_worst"] = {"ratio": worst[0], "label": worst[1]}
        print("[sweep] worst ratio %+.6f at %s" % (worst[0], worst[1]), flush=True)
    p = out("finiten", "r1310_disc_refine.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
