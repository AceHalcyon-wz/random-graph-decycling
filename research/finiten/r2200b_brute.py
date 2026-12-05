"""R2200b: independent brute-force validation of the (k,e) profile machine
(small n, explicit DSU per subset) and the degree-only lower bound
   E_0 >= q*,   q* = min{ q : (sum of q largest degrees) >= r(G)+i(G) }.
"""
import json
import os

import numpy as np
from scipy.stats import poisson

OUT = os.path.join("decycling_results", "finiten")
os.makedirs(OUT, exist_ok=True)


def pf_test(n, elist, A):
    """explicit DSU pseudoforest test; returns (is_pf, e(A))."""
    par = list(range(n))
    cyc = set()

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    cnt = 0
    for (a, b) in elist:
        if (A >> a) & 1 and (A >> b) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                if ra in cyc:
                    return False, cnt
                cyc.add(ra)
            else:
                if ra in cyc and rb in cyc:
                    return False, cnt          # merge of two unicyclic comps
                had = ra in cyc or rb in cyc
                par[ra] = rb
                cyc.discard(ra)
                if had:
                    cyc.add(rb)
            cnt += 1
    return True, cnt


def brute_profile(n, edges):
    hist = {}
    elist = [tuple(map(int, e)) for e in edges]
    for A in range(1 << n):
        ok, j = pf_test(n, elist, A)
        if ok:
            k = bin(A).count("1")
            hist[(k, j)] = hist.get((k, j), 0) + 1
    return hist


def run_check(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / n
    iu, ju = np.triu_indices(n, 1)
    keep = rng.random(iu.size) < p
    edges = np.stack([iu[keep], ju[keep]], axis=1)
    ref = brute_profile(n, edges)
    K = max(k for (k, j) in ref)
    ct = {}
    for (k, j) in ref:
        if k == K:
            ct[K - j] = ct.get(K - j, 0) + 1
    return {"n": n, "c": c, "seed": seed, "m": int(edges.shape[0]),
            "K": int(K), "NK": sum(ct.values()),
            "profile": {int(t): int(v) for t, v in sorted(ct.items())}}


def qstar(c, Emax=40):
    """smallest q such that the mean of the top q-fraction of Poisson(c)
    degrees is >= (c-2)/2 + exp(-c); linear interpolation in q."""
    # correct condition: top-q degree sum >= r + i + q  (the +q is |B|)
    thr = (c - 2.0) / 2.0 + np.exp(-c)
    ps = poisson.pmf(np.arange(0, Emax), c)
    rows = []
    for z in range(1, Emax):
        rows.append((ps[z:].sum(), (np.arange(z, Emax) * ps[z:]).sum()))
    rows.sort()  # increasing q

    def top(q):
        if q <= rows[0][0]:
            return rows[0][1] * (q / rows[0][0]) if rows[0][0] > 0 else 0.0
        for i in range(len(rows) - 1):
            q0, s0 = rows[i]
            q1, s1 = rows[i + 1]
            if q1 >= q >= q0:
                return s0 if q1 == q0 else s0 + (s1 - s0) * (q - q0) / (q1 - q0)
        return rows[-1][1]

    lo, hi = 1e-9, 0.9999
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if top(m) - m >= thr:
            hi = m
        else:
            lo = m
    return {"c": c, "threshold": thr, "qstar": hi}


def main():
    res = []
    for n in (8, 10, 12):
        for c in (3, 4):
            for seed in (1, 2):
                r = run_check(n, c, 900 + seed + n)
                res.append(r)
                print(json.dumps(r), flush=True)
    with open(os.path.join(OUT, "r2200b_brute.json"), "w",
              encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    qs = []
    for c in (1.5, 2, 3, 4, 6, 8, 10):
        q = qstar(c)
        qs.append(q)
        print(json.dumps(q), flush=True)
    with open(os.path.join(OUT, "r2200b_qstar.json"), "w",
              encoding="utf-8") as f:
        json.dump(qs, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main()
