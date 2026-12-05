# -*- coding: utf-8 -*-
"""R2306: uniform-fugacity Rayleigh difference, global gate.

Object (exact, univariate, integer coefficients):
    Z_G(t) = sum_{F forest of G} t^{|F|}
    Z_e    = Z_{G/e},  Z_f = Z_{G/f},  Z_ef = Z_{G/{e,f}}   (contract, loops dropped)
    D_ef(t) = Z_e Z_f - Z_G Z_ef = (d_e Z)(d_f Z) - Z (d_e d_f Z) at w = t*1.

Computation uses deletion-contraction with an exact memo on canonical multigraphs:
    Z_G = Z_{G-e} + t Z_{G/e}   (e non-loop),   Z_G = Z_{G-e}  (e loop).
This avoids 2^m forest enumeration, so graphs with m up to ~20 are cheap.

Two independent checks:
  (1) cross-check D_ef(t) against r2290_wagner_newton.rayleigh specialised to t
      (a SECOND, independent engine, full forest enumeration);
  (2) value-level sign of D_ef on a geometric positive grid (exact integers).

Question asked: does  D_ef >= coeff 0  hold for ALL simple graphs and ALL edge
pairs, or is there a counterexample?  The R2290/R2305 certificate programme was
run on this cone; if it is vacuous (all coefficients already nonnegative) then
every LP certificate on the univariate specialisation is meaningless.

Output: research/cert/r2306_univariate_rayleigh.json
"""
import json
import os
import random
import sys
import time
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

MEMO = {}


# ------------------------------------------------------------------ GF engine
def canon(edges):
    """cheap deterministic canonical form of a multigraph edge list."""
    e = tuple(sorted((min(a, b), max(a, b)) for a, b in edges))
    mp = {}
    out = []
    for a, b in e:
        for x in (a, b):
            if x not in mp:
                mp[x] = len(mp)
        u, v = mp[a], mp[b]
        out.append((min(u, v), max(u, v)))
    return tuple(sorted(out))


def padd(p, q):
    n = max(len(p), len(q))
    return tuple((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                 for i in range(n))


def pshift(p):
    return (0,) + tuple(p)


def pmul(p, q):
    if not p or not q:
        return (0,)
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return tuple(r)


def zpoly(edges):
    """forest GF coefficient tuple, for a multigraph (loops allowed, ignored)."""
    edges = canon(edges)
    if not edges:
        return (1,)
    hit = MEMO.get(edges)
    if hit is not None:
        return hit
    e = edges[-1]
    rest = edges[:-1]
    a, b = e
    if a == b:
        r = zpoly(rest)
    else:
        g2 = []
        for x, y in rest:
            x2 = a if x == b else x
            y2 = a if y == b else y
            g2.append((min(x2, y2), max(x2, y2)))
        r = padd(zpoly(rest), pshift(zpoly(g2)))
    MEMO[edges] = r
    return r


def contract(edges, S):
    """contract the edges with indices in S; delete them and all created loops."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[max(rx, ry)] = min(rx, ry)

    for i in S:
        a, b = edges[i]
        union(a, b)
    out = []
    for i, (a, b) in enumerate(edges):
        if i in S:
            continue
        x, y = find(a), find(b)
        if x == y:
            continue
        out.append((x, y))
    return canon(out)


def pmin(edges, e, f):
    # D-322 / R2306: for PARALLEL e,f no forest contains both, so Z_ef = 0
    # and Delta = Z_e Z_f is trivially coefficientwise nonnegative.  The
    # contraction engine would wrongly return Z_{H} (nonzero) for Z_ef.
    if set(edges[e]) == set(edges[f]):
        return pmul(zpoly(contract(edges, {e})), zpoly(contract(edges, {f})))
    ze, zf = zpoly(contract(edges, {e})), zpoly(contract(edges, {f}))
    z0, zef = zpoly(edges), zpoly(contract(edges, {e, f}))
    a, b = pmul(ze, zf), pmul(z0, zef)
    n = max(len(a), len(b))
    a = a + (0,) * (n - len(a))
    b = b + (0,) * (n - len(b))
    return tuple(a[i] - b[i] for i in range(n))


# ------------------------------------------------------------- cross-check #2
def brute_univariate(edges, nv, e, f):
    from r2290_wagner_newton import forest_masks, rayleigh
    masks = forest_masks(edges, nv)
    R = rayleigh(edges, nv, masks, e, f, len(edges))
    d = {}
    for k, c in R.items():
        d[sum(k)] = d.get(sum(k), 0) + c
    if not d:
        return (0,)
    return tuple(d.get(i, 0) for i in range(max(d) + 1))


def named():
    K = lambda n: list(combinations(range(n), 2))
    out = {}
    out["C4"] = ([(0, 1), (1, 2), (2, 3), (3, 0)], 4)
    out["K4"] = (K(4), 4)
    out["K5"] = (K(5), 5)
    out["K6"] = (K(6), 6)
    out["K33"] = ([(i, 3 + j) for i in range(3) for j in range(3)], 6)
    out["W5"] = ([(0, i) for i in range(1, 6)] +
                 [(i, i + 1) for i in range(1, 5)] + [(5, 1)], 6)
    out["prism"] = ([(i, (i + 1) % 3) for i in range(3)] +
                    [(3 + i, 3 + (i + 1) % 3) for i in range(3)] +
                    [(i, 3 + i) for i in range(3)], 6)
    out["Petersen"] = ([(i, (i + 1) % 5) for i in range(5)] +
                       [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                       [(i, 5 + i) for i in range(5)], 10)
    return out


def value_eval(d, t):
    """exact evaluation with Fraction-free integer powers (t = p/q)."""
    p, q = t
    s = 0
    for k, c in enumerate(d):
        s += c * p ** k * q ** (len(d) - 1 - k)
    return s


def main():
    t0 = time.time()
    out = {"crosscheck": [], "exhaustive": {}, "random": {}, "named": [],
           "counterexamples": []}

    # ---- engine cross-check against full forest enumeration
    ok = True
    for name, (E, nv) in named().items():
        if len(E) > 14:
            continue
        for e, f in list(combinations(range(len(E)), 2))[:6]:
            d1 = pmin(E, e, f)
            d2 = brute_univariate(E, nv, e, f)
            same = (d1 == d2)
            ok &= same
            out["crosscheck"].append({"graph": name, "e": e, "f": f,
                                     "agree": same, "deg": len(d1) - 1,
                                     "min_coeff": min(d1)})
            if not same:
                out["counterexamples"].append(
                    {"type": "engine_mismatch", "graph": name, "e": e, "f": f,
                     "dc": list(d1), "brute": list(d2)})
    out["crosscheck_all_agree"] = bool(ok)
    print("crosscheck", ok, len(out["crosscheck"]), flush=True)
    if not ok:
        json.dump(out, open(os.path.join(HERE, "r2306_univariate_rayleigh.json"),
                            "w", encoding="utf-8"), indent=1)
        return

    # ---- exhaustive: all simple graphs on n vertices (n = 4, 5, 6)
    for n in (4, 5):
        allE = list(combinations(range(n), 2))
        M = len(allE)
        ng = npairs = nneg = 0
        worst = 0
        first = None
        for mask in range(1, 1 << M):
            E = [allE[i] for i in range(M) if (mask >> i) & 1]
            if len(E) < 2 or len(E) > 15:
                continue
            ng += 1
            for e, f in combinations(range(len(E)), 2):
                d = pmin(E, e, f)
                npairs += 1
                mn = min(d)
                if mn < 0:
                    nneg += 1
                    worst = min(worst, mn)
                    if first is None:
                        first = {"n": n, "mask": mask, "edges": E,
                                 "e": e, "f": f, "coeffs": list(d)}
        out["exhaustive"]["n%d" % n] = {
            "graphs": ng, "pairs": npairs,
            "pairs_with_negative_coefficient": nneg,
            "worst_coefficient": worst, "first_negative": first}
        print("exhaustive n", n, ng, npairs, "neg", nneg,
              "%.1fs" % (time.time() - t0), flush=True)
        if first is not None:
            out["counterexamples"].append(first)

    # ---- random larger graphs
    rng = random.Random(2306)
    stats = {"graphs": 0, "pairs": 0, "neg": 0, "worst": 0,
             "value_grid_neg": 0, "value_grid": 0}
    for n in (6, 7, 8, 9, 10):
        for trial in range(80):
            m = rng.randint(n, min(n * 2 + 2, 20))
            allE = list(combinations(range(n), 2))
            E = rng.sample(allE, m)
            # force connectedness of a spanning backbone so forests are rich
            spine = [(i, i + 1) for i in range(n - 1)]
            E = list(dict.fromkeys(spine + E))[:min(m + n, 22)]
            pairs = list(combinations(range(len(E)), 2))
            if len(pairs) > 120:
                pairs = rng.sample(pairs, 120)
            stats["graphs"] += 1
            for e, f in pairs:
                d = pmin(E, e, f)
                stats["pairs"] += 1
                mn = min(d)
                if mn < 0:
                    stats["neg"] += 1
                    stats["worst"] = min(stats["worst"], mn)
                    out["counterexamples"].append(
                        {"type": "random", "n": n, "edges": E,
                         "e": e, "f": f, "coeffs": list(d)})
                for tt in ((1, 1), (1, 2), (2, 1), (3, 1), (1, 3), (10, 1)):
                    stats["value_grid"] += 1
                    if value_eval(d, tt) < 0:
                        stats["value_grid_neg"] += 1
        out["random"]["n%d" % n] = dict(stats)
        print("random n", n, "pairs", stats["pairs"], "neg", stats["neg"],
              "%.1fs" % (time.time() - t0), flush=True)
    out["random_total"] = stats
    out["memo_states"] = len(MEMO)
    out["seconds"] = round(time.time() - t0, 2)
    p = os.path.join(HERE, "r2306_univariate_rayleigh.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=1)
    print("written", p, "states", len(MEMO), "secs", out["seconds"], flush=True)


if __name__ == "__main__":
    main()
