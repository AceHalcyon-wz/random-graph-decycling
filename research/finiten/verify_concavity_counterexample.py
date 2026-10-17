# -*- coding: utf-8 -*-
"""R1074: independent verification of the log-concavity counterexample found by
verify_hqconcave_exhaustive.py at n=8 (weak form  N_k^2 >= N_{k-1}N_{k+1}).

Two INDEPENDENT routes (no zeta transform, no batching):
  (A) union-find per subset  (cycle count <= 1)
  (B) direct max over subsets of (e(B)-|B|) <= 0      [definition, def. of pf]
plus the tangent diagnostic sec_n vs beta* and the (U) direct test.

usage: python research/finiten/verify_concavity_counterexample.py <n> <mask_hex_or_dec>
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                       # noqa: E402

BETA_STAR = {3.0: 44.0, 4.0: 23.14}


def npf_unionfind(n, edges, adj):
    """route A: union-find, PER-COMPONENT criterion  e_i <= v_i  (correct pf test).

    NOTE: the naive 'total cyclomatic number <= 1' test is WRONG (two disjoint
    triangles give cyclomatic 2 but are a pseudoforest) -- see D-81.
    """
    N = np.zeros(n + 1, dtype=np.int64)
    for mask in range(1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        par = {v: v for v in verts}

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ec = {}
        vc = {}
        for v in verts:
            vc[v] = 1
        for (a, b) in edges:
            if ((mask >> a) & 1) and ((mask >> b) & 1):
                ra, rb = f(a), f(b)
                ec[ra] = ec.get(ra, 0) + 1
                if ra != rb:
                    par[ra] = rb
                    ec[rb] = ec.get(rb, 0) + ec.pop(ra, 0)
                    vc[rb] = vc.get(rb, 0) + vc.pop(ra, 0)
        ok = True
        for r in list(vc.keys()):
            if ec.get(r, 0) > vc[r]:
                ok = False
                break
        if ok:
            N[len(verts)] += 1
    return N


def npf_maxexcess(n, edges):
    """route B: pf <=> max_{B subset A}(e(B)-|B|) <= 0  (definition-level)."""
    N = np.zeros(n + 1, dtype=np.int64)
    eB = np.zeros(1 << n, dtype=np.int32)
    for B in range(1 << n):
        eB[B] = sum(1 for (a, b) in edges if ((B >> a) & 1) and ((B >> b) & 1))
    ok = np.zeros(1 << n, dtype=bool)
    for A in range(1 << n):
        best = 0
        S = A
        while True:
            v = eB[S] - bin(S).count("1")
            if v > best:
                best = v
            if S == 0:
                break
            S = (S - 1) & A
        ok[A] = best <= 0
    for A in range(1 << n):
        if ok[A]:
            N[bin(A).count("1")] += 1
    return N


def main():
    n = int(sys.argv[1])
    mask = int(sys.argv[2], 0)
    edges = list(itertools.combinations(range(n), 2))
    es = [e for j, e in enumerate(edges) if (mask >> j) & 1]
    adj = {v: [] for v in range(n)}
    for a, b in es:
        adj[a].append(b)
        adj[b].append(a)
    print("n=%d mask=%d edges=%s" % (n, mask, es), flush=True)

    NA = npf_unionfind(n, es, adj)
    NB = npf_maxexcess(n, es)
    print("route A (union-find) N_k =", NA.tolist(), flush=True)
    print("route B (max-excess) N_k =", NB.tolist(), flush=True)
    print("A == B :", bool(np.array_equal(NA, NB)), flush=True)

    print("\n k   N_k   N_k^2/(N_{k-1}N_{k+1})   verdict", flush=True)
    viols = []
    for k in range(1, n):
        if NA[k - 1] > 0 and NA[k] > 0 and NA[k + 1] > 0:
            r = NA[k] ** 2 / (NA[k - 1] * NA[k + 1])
            v = "VIOLATION" if r < 1 else ""
            if r < 1:
                viols.append((k, r))
            print(" %2d  %6d      %.6f            %s" % (k, NA[k], r, v), flush=True)

    # tangent diagnostic (needs kappa_q, c): report raw secant slope with kappa_q = k_max/n
    kmax = int(np.nonzero(NA > 0)[0][-1])
    lN = np.log(NA[:kmax + 1].astype(float))
    ks = np.arange(0, kmax)
    sec = float(((lN[ks] - lN[kmax]) / (kmax - ks)).max())
    print("\nk_max=%d  k_max/n=%.4f  sec_n=%.4f  (beta*(3)=44, beta*(4)=23.14)"
          % (kmax, kmax / n, sec), flush=True)

    d = json.loads((ROOT / "decycling_results" / "finiten"
                    / "verify_hqconcave_exhaustive_exh.json").read_text(encoding="utf-8"))
    rec = {"n": n, "mask": mask, "edges": [list(e) for e in es],
           "N_unionfind": NA.tolist(), "N_maxexcess": NB.tolist(),
           "routes_agree": bool(np.array_equal(NA, NB)),
           "violations": viols, "k_max": kmax, "sec_n": sec,
           "prior_exhaustive_worst": d.get("worst")}
    p = out("finiten", "verify_concavity_counterexample_n%d_m%d.json" % (n, mask))
    Path(p).write_text(json.dumps(rec, indent=1, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
