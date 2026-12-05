#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent, from-scratch verification of the R1551 identity chain (P1)-(P4).

Design (deliberately independent of every existing script in this repo):

* Everything is exact: a polynomial in t is a Python list of ints
  (index = degree).  No numpy, no floating point, no symbolic algebra.
* Forests of a graph with m edges are enumerated by brute force over all 2^m
  edge subsets.  Acyclicity is decided by a component DP
      comps[mask] = bytes of component labels (one per vertex),
      or None if the edge subset contains a cycle,
  built incrementally from comps[mask ^ lowest_bit]; the new edge is legal iff
  its endpoints lie in different components.  This is union-find semantics
  written from scratch; it is cross-checked against a second, deliberately
  naive implementation (explicit DSU class, edge by edge).
* Z_pi(t) = sum over forests F with terminal partition pi of t^|F| is
  accumulated per partition (restricted-growth-string of the 4 terminals).
* Ghost edges: we literally enumerate forests of the multigraph
  H + {0,1} + {2,3} and bucket by (bit of ghost 01, bit of ghost 23).  This
  yields Z^gh(t;x,y) = sum_{a,b} Z_ab(x^a y^b) coefficientwise without any
  symbolic algebra, and is multigraph-safe if H already contains 01 or 23.
* Quantity definitions (exactly as in task card task-3):
      Z            = sum over all pi Z_pi
      Z_-X, Z_-Y   = sum over pi with 0 not~ 1 (resp. 2 not~ 3)
      Z_-X^-Y      = sum over pi with both
      D1 = {0,2}|{1,3}, D2 = {0,3}|{1,2}
      Z_BAD        = Z_-X^-Y - Z_D1 - Z_D2
      N            = Z_-X * Z_-Y - Z * Z_BAD
      Xp           = Z_D1 - Z_D2
      R            = N - Xp^2
  Supplementary (used only to explain / repair P1):
      Nraw         = Z_-X * Z_-Y - Z * Z_-X^-Y
      Rraw         = Nraw - Xp^2

Run:  PYTHONIOENCODING=utf-8 python research/r1551_verify.py
      PYTHONIOENCODING=utf-8 python research/r1551_verify.py p1 p3   # phases
"""

import json
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(HERE, "r1551_verify.json")
SEED = 20261023

ZERO = [0]
ONE = [1]


# --------------------------------------------------------------------------
# exact integer polynomials in t:  p[d] = coefficient of t^d
# --------------------------------------------------------------------------
def p_trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a if a else [0]


def p_add(a, b):
    if len(a) < len(b):
        a, b = b, a
    out = list(a)
    for i, x in enumerate(b):
        out[i] += x
    return out


def p_sub(a, b):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        out[i] = (a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)
    return out


def p_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def p_neg(a):
    return [-x for x in a]


def p_eq(a, b):
    n = max(len(a), len(b))
    for i in range(n):
        x = a[i] if i < len(a) else 0
        y = b[i] if i < len(b) else 0
        if x != y:
            return False
    return True


def p_is_zero(a):
    return all(x == 0 for x in a)


def p_neg_degrees(a):
    """degrees d with coefficient < 0 (after trimming)."""
    a = p_trim(a)
    return [d for d, x in enumerate(a) if x < 0]


def p_str(a):
    a = p_trim(a)
    if len(a) == 1 and a[0] == 0:
        return "0"
    chunks = []
    for d in range(len(a) - 1, -1, -1):
        c = a[d]
        if c == 0:
            continue
        if d == 0:
            term = str(abs(c))
        elif d == 1:
            term = ("" if abs(c) == 1 else str(abs(c))) + "t"
        else:
            term = ("" if abs(c) == 1 else str(abs(c))) + "t^" + str(d)
        if not chunks:
            chunks.append(("-" if c < 0 else "") + term)
        else:
            chunks.append((" - " if c < 0 else " + ") + term)
    return "".join(chunks)


# --------------------------------------------------------------------------
# forest enumeration (fast component DP)
# --------------------------------------------------------------------------
def all_forest_comps(n, edges):
    """comps[mask] = component labels (bytes, one per vertex) of edge subset
    mask if it is acyclic, else None.  mask == 0 is the empty forest."""
    m = len(edges)
    comps = [None] * (1 << m)
    comps[0] = bytes(range(n))
    for mask in range(1, 1 << m):
        lb = mask & -mask
        i = lb.bit_length() - 1
        cur = comps[mask ^ lb]
        if cur is None:
            continue
        u, v = edges[i]
        a = cur[u]
        b = cur[v]
        if a == b:
            continue
        lo = a if a < b else b
        hi = b if a < b else a
        comps[mask] = bytes(lo if x == hi else x for x in cur)
    return comps


def _rgs(labels):
    """restricted growth string of a 4-tuple of component labels."""
    mp = {}
    out = []
    nxt = 0
    for x in labels:
        j = mp.get(x)
        if j is None:
            j = nxt
            mp[x] = j
            nxt += 1
        out.append(j)
    return tuple(out)


def forest_partition_polys(n, edges, terminals):
    """dict: rgs-of-terminals -> poly of t (sum over forests with that pi)."""
    comps = all_forest_comps(n, edges)
    m = len(edges)
    polys = {}
    for mask, cur in enumerate(comps):
        if cur is None:
            continue
        d = mask.bit_count()
        key = _rgs([cur[t] for t in terminals])
        p = polys.get(key)
        if p is None:
            p = [0] * (m + 1)
            polys[key] = p
        p[d] += 1
    return polys


def ghost_coeffs(n, real_edges, ghost_edges):
    """coeff[a*2+b] = poly of t = forests of H+ghosts with ghost01-bit a,
    ghost23-bit b (degree counts real edges only)."""
    edges = list(real_edges) + list(ghost_edges)
    m = len(real_edges)
    comps = all_forest_comps(n, edges)
    coeff = [[0] * (m + 1) for _ in range(4)]
    low = (1 << m) - 1
    for mask, cur in enumerate(comps):
        if cur is None:
            continue
        a = (mask >> m) & 1
        b = (mask >> (m + 1)) & 1
        deg = (mask & low).bit_count()
        coeff[a * 2 + b][deg] += 1
    return coeff


# --------------------------------------------------------------------------
# naive reference implementation (independent code path)
# --------------------------------------------------------------------------
class DSU(object):
    __slots__ = ("par",)

    def __init__(self, n):
        self.par = list(range(n))

    def find(self, x):
        par = self.par
        r = x
        while par[r] != r:
            r = par[r]
        while par[x] != r:
            par[x], x = r, par[x]
        return r

    def union(self, a, b):
        ra = self.find(a)
        rb = self.find(b)
        if ra == rb:
            return False
        self.par[rb] = ra
        return True


def naive_partition_polys(n, edges, terminals):
    m = len(edges)
    polys = {}
    for mask in range(1 << m):
        dsu = DSU(n)
        ok = True
        for idx, (u, v) in enumerate(edges):
            if (mask >> idx) & 1:
                if not dsu.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        deg = mask.bit_count()
        key = _rgs([dsu.find(t) for t in terminals])
        p = polys.get(key)
        if p is None:
            p = [0] * (m + 1)
            polys[key] = p
        p[deg] += 1
    return polys


def naive_ghost_coeffs(n, real_edges, ghost_edges):
    edges = list(real_edges) + list(ghost_edges)
    m = len(real_edges)
    coeff = [[0] * (m + 1) for _ in range(4)]
    low = (1 << m) - 1
    for mask in range(1 << len(edges)):
        dsu = DSU(n)
        ok = True
        for idx, (u, v) in enumerate(edges):
            if (mask >> idx) & 1:
                if not dsu.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        a = (mask >> m) & 1
        b = (mask >> (m + 1)) & 1
        coeff[a * 2 + b][(mask & low).bit_count()] += 1
    return coeff


# --------------------------------------------------------------------------
# partition helpers / main quantities
# --------------------------------------------------------------------------
def rgs_of_blocks(blocks):
    arr = [None] * 4
    for bi, blk in enumerate(blocks):
        for t in blk:
            arr[t] = bi
    assert all(x is not None for x in arr), "blocks must partition {0,1,2,3}"
    return _rgs(arr)


def poly_of(parts, blocks):
    p = parts.get(rgs_of_blocks(blocks))
    return p if p is not None else [0]


def metrics(parts, pairing):
    """pairing = ((i,j),(k,l)): X = {i~j}, Y = {k~l}."""
    (i, j), (k, l) = pairing
    Z = [0]
    ZnX = [0]
    ZnY = [0]
    ZnXnY = [0]
    for key, p in parts.items():
        Z = p_add(Z, p)
        nx = key[i] != key[j]
        ny = key[k] != key[l]
        if nx:
            ZnX = p_add(ZnX, p)
        if ny:
            ZnY = p_add(ZnY, p)
        if nx and ny:
            ZnXnY = p_add(ZnXnY, p)
    ZD1 = poly_of(parts, ((i, k), (j, l)))
    ZD2 = poly_of(parts, ((i, l), (j, k)))
    Zdisc = poly_of(parts, ((0,), (1,), (2,), (3,)))
    ZBAD = p_sub(ZnXnY, p_add(ZD1, ZD2))
    N = p_sub(p_mul(ZnX, ZnY), p_mul(Z, ZBAD))
    Nraw = p_sub(p_mul(ZnX, ZnY), p_mul(Z, ZnXnY))
    Xp = p_sub(ZD1, ZD2)
    Xp2 = p_mul(Xp, Xp)
    return {
        "Z": Z,
        "ZnX": ZnX,
        "ZnY": ZnY,
        "ZnXnY": ZnXnY,
        "ZD1": ZD1,
        "ZD2": ZD2,
        "Zdisc": Zdisc,
        "ZBAD": ZBAD,
        "N": N,
        "Nraw": Nraw,
        "Xp": Xp,
        "R": p_sub(N, Xp2),
        "Rraw": p_sub(Nraw, Xp2),
    }


# --------------------------------------------------------------------------
# graph helpers
# --------------------------------------------------------------------------
_PAIRS = {}


def all_pairs(n):
    if n not in _PAIRS:
        _PAIRS[n] = [(a, b) for a in range(n) for b in range(a + 1, n)]
    return _PAIRS[n]


def random_graph(n, m, rng):
    return sorted(rng.sample(all_pairs(n), m))


def cycle_edges(n):
    return [(i, (i + 1) % n) for i in range(n)]


def fmt_edges(edges):
    return sorted([list(e) for e in edges])


def fmt_blocks(pairing):
    (i, j), (k, l) = pairing
    return [[i, j], [k, l]]


def poly_json(p):
    return p_trim(p)


def pow1p(k):
    return [math.comb(k, d) for d in range(k + 1)]


def shift(p, s):
    p = p_trim(p)
    if p_is_zero(p):
        return [0]
    return [0] * s + p


def desc_edges(edges):
    u = 0
    return " ".join("%d-%d" % (a, b) for a, b in sorted(tuple(e) for e in edges))


# --------------------------------------------------------------------------
# phase: sanity checks of the from-scratch enumerator
# --------------------------------------------------------------------------
def phase_sanity(res, rng):
    t0 = time.time()
    san = {"checks": [], "all_pass": True}

    def ok(name, cond, detail=""):
        san["checks"].append({"name": name, "pass": bool(cond), "detail": detail})
        if not cond:
            san["all_pass"] = False
            print("  SANITY FAIL:", name, detail)

    # (1) trees: Z = (1+t)^(n-1)
    n_trees = 0
    for n in range(2, 10):
        for _ in range(6):
            edges = [(v, rng.randrange(v)) for v in range(1, n)]
            terms = (0, 1, 2, 3) if n >= 4 else (0, 1, 1, 1)
            parts = forest_partition_polys(n, edges, terms)
            tot = [0]
            for p in parts.values():
                tot = p_add(tot, p)
            n_trees += 1
            ok("tree n=%d Z=(1+t)^(n-1)" % n, p_eq(tot, pow1p(n - 1)))
    san["trees"] = n_trees

    # (2) cycles: Z(C_n) = sum_{k<=n-2} C(n,k) t^k + n t^(n-1)
    for n in range(3, 11):
        terms = (0, 1, 2, 3) if n >= 4 else (0, 1, 1, 1)
        parts = forest_partition_polys(n, cycle_edges(n), terms)
        tot = [0]
        for p in parts.values():
            tot = p_add(tot, p)
        exp = [math.comb(n, k) for k in range(n - 1)] + [n]
        ok("cycle C%d forest poly" % n, p_eq(tot, exp), p_str(tot))

    # (3) fast DP vs naive DSU (partitions + ghost coefficients)
    cases = 0
    for _ in range(60):
        n = rng.randrange(2, 7)
        m = rng.randrange(0, min(7, len(all_pairs(n))) + 1)
        edges = random_graph(n, m, rng)
        terms = tuple(rng.sample(range(n), min(4, n)))
        while len(terms) < 4:
            terms = terms + (terms[-1],)
        a = forest_partition_polys(n, edges, terms)
        b = naive_partition_polys(n, edges, terms)
        cases += 1
        ok("fast-vs-naive partitions n=%d m=%d" % (n, m),
           sorted((k, tuple(v)) for k, v in a.items()) == sorted((k, tuple(v)) for k, v in b.items()))
    for _ in range(40):
        n = rng.randrange(4, 7)
        m = rng.randrange(0, min(7, len(all_pairs(n))) + 1)
        edges = random_graph(n, m, rng)
        g = ghost_coeffs(n, edges, [(0, 1), (2, 3)])
        h = naive_ghost_coeffs(n, edges, [(0, 1), (2, 3)])
        ok("fast-vs-naive ghosts n=%d m=%d" % (n, m),
           sorted((i, tuple(v)) for i, v in enumerate(g)) == sorted((i, tuple(v)) for i, v in enumerate(h)))
    san["cross_checks"] = cases

    # (4) star K1,4 with the four LEAVES as terminals (centre vertex 4 is not a
    #     terminal): cross partitions D1,D2 are impossible, because 0~2 and 1~3
    #     would both have to run through the centre, which would also give 0~1.
    star = [(4, v) for v in range(4)]
    parts = forest_partition_polys(5, star, (0, 1, 2, 3))
    mm = metrics(parts, ((0, 1), (2, 3)))
    ok("star K1,4 leaves: ZD1=0", p_is_zero(mm["ZD1"]))
    ok("star K1,4 leaves: ZD2=0", p_is_zero(mm["ZD2"]))
    singles = poly_of(parts, ((0, 2), (1,), (3,)))
    for _blk in (((0, 3), (1,), (2,)), ((1, 2), (0,), (3,)), ((1, 3), (0,), (2,))):
        singles = p_add(singles, poly_of(parts, _blk))
    ok("star K1,4 leaves: ZBAD = Zdisc + 4 singles",
       p_eq(mm["ZBAD"], p_add(mm["Zdisc"], singles)))
    _r = check_P1_graph(5, star)
    ok("star K1,4 leaves: literal P1 chain holds because ZD1=ZD2=0",
       _r["C_dxdy_eq_ZBAD"] and _r["D_N_eq_formula"] and _r["C_dxdy_eq_ZnXnY"])

    # (5) Z_-X^-Y = Zdisc + ZD1 + ZD2 + (four one-cross-pair partitions)
    lem = 0
    for _ in range(40):
        n = 6
        m = rng.randrange(4, 9)
        edges = random_graph(n, m, rng)
        terms = tuple(rng.sample(range(n), 4))
        parts = forest_partition_polys(n, edges, terms)
        i, j, k, l = 0, 1, 2, 3
        lhs = metrics(parts, ((i, j), (k, l)))["ZnXnY"]
        rhs = poly_of(parts, ((0,), (1,), (2,), (3,)))
        rhs = p_add(rhs, poly_of(parts, ((i, k), (j, l))))
        rhs = p_add(rhs, poly_of(parts, ((i, l), (j, k))))
        for (a, b) in ((i, k), (i, l), (j, k), (j, l)):
            rest = [x for x in (i, j, k, l) if x not in (a, b)]
            rhs = p_add(rhs, poly_of(parts, ((a, b), (rest[0],), (rest[1],))))
        lem += 1
        ok("Z_-X^-Y decomposition lemma", p_eq(lhs, rhs))
    san["lemma_cases"] = lem

    san["seconds"] = round(time.time() - t0, 2)
    print("  sanity: %d checks, all_pass=%s (%.2fs)" % (len(san["checks"]), san["all_pass"], san["seconds"]))
    res["sanity"] = san
    save(res)


# --------------------------------------------------------------------------
# phase P1: ghost-edge derivative identities, coefficientwise
# --------------------------------------------------------------------------
def check_P1_graph(n, edges, terms=(0, 1, 2, 3)):
    parts = forest_partition_polys(n, edges, terms)
    mm = metrics(parts, ((0, 1), (2, 3)))
    coeff = ghost_coeffs(n, edges, [(terms[0], terms[1]), (terms[2], terms[3])])
    Z00, Z01, Z10, Z11 = coeff[0], coeff[1], coeff[2], coeff[3]
    Z = mm["Z"]
    Z10_formula = p_sub(p_mul(Z10, Z01), p_mul(Z00, Z11))
    Z10_fixed = p_add(Z10_formula, p_mul(Z00, p_add(mm["ZD1"], mm["ZD2"])))
    return {
        "n": n,
        "edges": fmt_edges(edges),
        "terms": list(terms),
        "A_Z00_eq_Z": p_eq(Z00, Z),
        "B_dx_eq_ZnX": p_eq(Z10, mm["ZnX"]),
        "B_dy_eq_ZnY": p_eq(Z01, mm["ZnY"]),
        "C_dxdy_eq_ZBAD": p_eq(Z11, mm["ZBAD"]),
        "C_dxdy_eq_ZnXnY": p_eq(Z11, mm["ZnXnY"]),
        "C_gap_eq_ZD1pZD2": p_eq(p_sub(Z11, mm["ZBAD"]), p_add(mm["ZD1"], mm["ZD2"])),
        "D_N_eq_formula": p_eq(mm["N"], Z10_formula),
        "D_N_eq_repaired": p_eq(mm["N"], Z10_fixed),
        "cross_zero": p_is_zero(p_add(mm["ZD1"], mm["ZD2"])),
        "_payload": {
            "n": n,
            "edges": fmt_edges(edges),
            "terms": list(terms),
            "pairing": fmt_blocks(((0, 1), (2, 3))),
            "Z": poly_json(Z),
            "Z10Z01_minus_Z00Z11": poly_json(Z10_formula),
            "repaired_formula": poly_json(Z10_fixed),
            "N": poly_json(mm["N"]),
            "ZBAD": poly_json(mm["ZBAD"]),
            "Z11": poly_json(Z11),
            "ZnXnY": poly_json(mm["ZnXnY"]),
            "ZD1": poly_json(mm["ZD1"]),
            "ZD2": poly_json(mm["ZD2"]),
            "Z10": poly_json(Z10),
            "Z01": poly_json(Z01),
            "Z00": poly_json(Z00),
        },
    }


def phase_P1(res, rng):
    t0 = time.time()
    out = {
        "coverage_graphs": 0,
        "by_n": {},
        "claims": {},
        "counterexamples": [],
        "cross_zero_graphs": 0,
        "seconds": 0.0,
    }
    keys = ["A_Z00_eq_Z", "B_dx_eq_ZnX", "B_dy_eq_ZnY", "C_dxdy_eq_ZBAD",
            "C_dxdy_eq_ZnXnY", "C_gap_eq_ZD1pZD2", "D_N_eq_formula", "D_N_eq_repaired"]
    counts = {k: 0 for k in keys}
    fails = {k: 0 for k in keys}
    fail_examples = {k: [] for k in keys}

    graphs = []
    # n = 5: EVERY graph on 5 vertices with m in [3,10]  (1024 - 56 = 968)
    for mask in range(1 << 10):
        edges = [all_pairs(5)[i] for i in range(10) if (mask >> i) & 1]
        if len(edges) >= 3:
            graphs.append((5, edges))
    # n = 6, 7: random graphs, m cycling through 3..10
    for n, cnt in ((6, 256), (7, 256)):
        for idx in range(cnt):
            m = 3 + (idx % 8)
            graphs.append((n, random_graph(n, m, rng)))

    for (n, edges) in graphs:
        r = check_P1_graph(n, edges)
        out["coverage_graphs"] += 1
        out["by_n"][n] = out["by_n"].get(n, 0) + 1
        if r["cross_zero"]:
            out["cross_zero_graphs"] += 1
        for k in keys:
            counts[k] += 1
            if not r[k]:
                fails[k] += 1
                if len(fail_examples[k]) < 6:
                    fail_examples[k].append(r["_payload"])
    out["claims"] = {
        k: {"checked": counts[k], "pass": counts[k] - fails[k], "fail": fails[k]}
        for k in keys
    }
    for k in ("C_dxdy_eq_ZBAD", "D_N_eq_formula"):
        out["counterexamples"].append({"claim": k, "examples": fail_examples[k]})
    out["seconds"] = round(time.time() - t0, 2)
    res["P1"] = out
    print("  P1: graphs=%d, fails: %s (%.2fs)" % (
        out["coverage_graphs"],
        {k: v for k, v in fails.items() if v},
        out["seconds"],
    ))
    save(res)


# --------------------------------------------------------------------------
# phase P2: R >=_coeff 0 search
# --------------------------------------------------------------------------
class NegTracker(object):
    def __init__(self, cap=25):
        self.cap = cap
        self.examples = []
        self.count = 0
        self.count_raw = 0
        self.min_val = 0
        self.min_where = None
        self.zero_R = 0
        self.configs = 0

    def feed(self, n, edges, terms, pairing, mm):
        self.configs += 1
        R = p_trim(mm["R"])
        neg = [d for d, x in enumerate(R) if x < 0]
        if neg:
            self.count += 1
            if len(self.examples) < self.cap:
                self.examples.append({
                    "n": n,
                    "edges": fmt_edges(edges),
                    "terminals": list(terms),
                    "pairing": fmt_blocks(pairing),
                    "R": R,
                    "negative_coeffs": {"t^%d" % d: R[d] for d in neg},
                    "Rraw": p_trim(mm["Rraw"]),
                })
        if p_is_zero(R):
            self.zero_R += 1
        if p_neg_degrees(mm["Rraw"]):
            self.count_raw += 1
        lo = min(R)
        if lo < self.min_val:
            self.min_val = lo
            self.min_where = {
                "n": n,
                "edges": fmt_edges(edges),
                "terminals": list(terms),
                "pairing": fmt_blocks(pairing),
                "R": R,
            }

    def summary(self):
        return {
            "configs": self.configs,
            "R_negative_configs": self.count,
            "R_identically_zero_configs": self.zero_R,
            "Rraw_negative_configs": self.count_raw,
            "min_R_coefficient": self.min_val,
            "min_R_witness": self.min_where,
            "counterexamples": self.examples,
        }


def phase_P2(res, rng):
    t0 = time.time()
    tr = NegTracker()
    cov = {}
    from itertools import combinations
    sets5 = [tuple(c) for c in combinations(range(5), 4)]
    pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]

    # (a) n = 5: every graph, every 4-subset of vertices, all 3 pairings
    n_cfg_a = 0
    for mask in range(1 << 10):
        edges = [all_pairs(5)[i] for i in range(10) if (mask >> i) & 1]
        for terms in sets5:
            parts = forest_partition_polys(5, edges, terms)
            for pr in pairings:
                tr.feed(5, edges, terms, pr, metrics(parts, pr))
                n_cfg_a += 1
    cov["n5_exhaustive"] = {
        "graphs": 1024,
        "four_sets": len(sets5),
        "pairings": 3,
        "configs": n_cfg_a,
        "note": "all labeled graphs on 5 vertices, m = 0..10, all 4-terminal subsets, all 3 pairings",
    }

    # (b) n = 6,7: random graphs (m cycling 3..10), random 4-set, 3 pairings
    n_cfg_b = 0
    for n, samples in ((6, 500), (7, 500)):
        for idx in range(samples):
            m = 3 + (idx % 8)
            edges = random_graph(n, m, rng)
            terms = tuple(sorted(rng.sample(range(n), 4)))
            parts = forest_partition_polys(n, edges, terms)
            for pr in pairings:
                tr.feed(n, edges, terms, pr, metrics(parts, pr))
                n_cfg_b += 1
    cov["n67_random"] = {
        "samples": 1000,
        "pairings": 3,
        "configs": n_cfg_b,
        "note": "random graph (m cycles 3..10), random 4-terminal subset, all 3 pairings",
    }

    # (c) supplemental: K4,K5,K6 and random m=11,12
    n_cfg_c = 0
    for n in (4, 5, 6):
        kg = all_pairs(n)
        for terms in [tuple(c) for c in combinations(range(n), 4)]:
            parts = forest_partition_polys(n, kg, terms)
            for pr in pairings:
                tr.feed(n, kg, terms, pr, metrics(parts, pr))
                n_cfg_c += 1
    for n, samples in ((6, 100), (7, 100)):
        for idx in range(samples):
            m = 11 + (idx % 2)
            edges = random_graph(n, m, rng)
            terms = tuple(sorted(rng.sample(range(n), 4)))
            parts = forest_partition_polys(n, edges, terms)
            for pr in pairings:
                tr.feed(n, edges, terms, pr, metrics(parts, pr))
                n_cfg_c += 1
    cov["supplemental"] = {
        "complete_graphs": "K4 (3 pairings), K5 and K6 (all 4-terminal subsets x 3 pairings)",
        "random_m_11_12": "n=6,7 x 100 graphs, m in {11,12}",
        "configs": n_cfg_c,
    }

    # (d) supplemental stress: m = 13 (full 2^13 enumeration), n = 6..9
    n_cfg_d = 0
    for n in (6, 7, 8, 9):
        for idx in range(50):
            edges = random_graph(n, 13, rng)
            terms = tuple(sorted(rng.sample(range(n), 4)))
            parts = forest_partition_polys(n, edges, terms)
            for pr in pairings:
                tr.feed(n, edges, terms, pr, metrics(parts, pr))
                n_cfg_d += 1
    cov["supplemental_m13"] = {
        "note": "n=6..9, m=13, 50 random graphs each, random 4-set, 3 pairings",
        "configs": n_cfg_d,
    }

    out = tr.summary()
    out["coverage"] = cov
    out["verdict"] = "ZERO_COUNTEREXAMPLE" if tr.count == 0 else "COUNTEREXAMPLE_FOUND"
    out["seconds"] = round(time.time() - t0, 2)
    res["P2"] = out
    print("  P2: configs=%d, R-negative=%d, Rraw-negative=%d, min coeff=%s (%.2fs)" % (
        tr.configs, tr.count, tr.count_raw, tr.min_val, out["seconds"]))
    save(res)


# --------------------------------------------------------------------------
# phase P3: cycle C_n, adjacency pairing, g1=g3=1 closed form
# --------------------------------------------------------------------------
def phase_P3(res, rng):
    t0 = time.time()
    rows = []
    fails = 0
    for n in range(5, 11):
        k = n - 2
        Nexp = shift(pow1p(k), k)
        Xexp = shift([-1], k)
        Rexp = p_sub(Nexp, p_mul(Xexp, Xexp))
        for g2 in range(1, n - 2):
            g4 = n - 2 - g2
            g = (1, g2, 1, g4)
            terms = (0, g[0], g[0] + g[1], g[0] + g[1] + g[2])
            parts = forest_partition_polys(n, cycle_edges(n), terms)
            mm = metrics(parts, ((0, 1), (2, 3)))
            row = {
                "n": n,
                "g": list(g),
                "terminals": list(terms),
                "N": poly_json(mm["N"]),
                "N_expected": poly_json(Nexp),
                "N_ok": p_eq(mm["N"], Nexp),
                "Xp": poly_json(mm["Xp"]),
                "Xp_expected": poly_json(Xexp),
                "Xp_ok": p_eq(mm["Xp"], Xexp),
                "R": poly_json(mm["R"]),
                "R_expected": poly_json(Rexp),
                "R_ok": p_eq(mm["R"], Rexp),
                "all_ok": p_eq(mm["N"], Nexp) and p_eq(mm["Xp"], Xexp) and p_eq(mm["R"], Rexp),
            }
            rows.append(row)
            if not row["all_ok"]:
                fails += 1
    res["P3"] = {
        "coverage": "C_n, n=5..10, every gap type with g1=g3=1 (all g2+g4=n-2), pairing X=(t0,t1), Y=(t2,t3)",
        "types": len(rows),
        "failures": fails,
        "verdict": "PASS" if fails == 0 else "FAIL",
        "rows": rows,
        "seconds": round(time.time() - t0, 2),
    }
    print("  P3: types=%d failures=%d (%.2fs)" % (len(rows), fails, res["P3"]["seconds"]))
    save(res)


# --------------------------------------------------------------------------
# phase P4: cycle C_n, cross pairing, R >=_coeff 0 and Xp == 0 pattern
# --------------------------------------------------------------------------
def compositions4(n):
    out = []
    for g1 in range(1, n - 2):
        for g2 in range(1, n - g1 - 1):
            for g3 in range(1, n - g1 - g2):
                g4 = n - g1 - g2 - g3
                if g4 >= 1:
                    out.append((g1, g2, g3, g4))
    return out


def phase_P4(res, rng):
    t0 = time.time()
    rows = []
    neg = 0
    xp_zero = []
    for n in range(5, 11):
        for g in compositions4(n):
            terms = (0, g[0], g[0] + g[1], g[0] + g[1] + g[2])
            parts = forest_partition_polys(n, cycle_edges(n), terms)
            mm = metrics(parts, ((0, 2), (1, 3)))
            R = p_trim(mm["R"])
            negs = [d for d, x in enumerate(R) if x < 0]
            is_xp0 = p_is_zero(mm["Xp"])
            if is_xp0:
                xp_zero.append({"n": n, "g": list(g)})
            if negs:
                neg += 1
            rows.append({
                "n": n,
                "g": list(g),
                "Xp": poly_json(mm["Xp"]),
                "Xp_zero": is_xp0,
                "R": R,
                "R_negative": bool(negs),
                "R_negative_coeffs": {"t^%d" % d: R[d] for d in negs},
            })
    patterns = {
        "g1_eq_g2": lambda g: g[0] == g[1],
        "g1_eq_g3": lambda g: g[0] == g[2],
        "g1_eq_g4": lambda g: g[0] == g[3],
        "g2_eq_g3": lambda g: g[1] == g[2],
        "g2_eq_g4": lambda g: g[1] == g[3],
        "g3_eq_g4": lambda g: g[2] == g[3],
        "g1_plus_g2_eq_g3_plus_g4": lambda g: g[0] + g[1] == g[2] + g[3],
    }
    fit = {}
    for name, fn in patterns.items():
        fit[name] = all((fn(tuple(r["g"])) == r["Xp_zero"]) for r in rows)

    def cyclic_aabb(gg):
        k = len(gg)
        for r0 in range(k):
            h = gg[r0:] + gg[:r0]
            if h[0] == h[1] and h[2] == h[3]:
                return True
        return False

    rule_rows = [r for r in rows if cyclic_aabb(tuple(r["g"]))]
    rule_match = all(cyclic_aabb(tuple(r["g"])) == r["Xp_zero"] for r in rows)
    by_parity = {
        "odd_n_Xp_zero": sum(1 for r in rows if r["n"] % 2 == 1 and r["Xp_zero"]),
        "even_n_Xp_zero": sum(1 for r in rows if r["n"] % 2 == 0 and r["Xp_zero"]),
    }
    res["P4"] = {
        "coverage": "C_n, n=5..10, all gap types (ordered compositions of n into 4 positive parts), cross pairing X=(t0,t2), Y=(t1,t3)",
        "types": len(rows),
        "R_negative_types": neg,
        "Xp_zero_types": len(xp_zero),
        "Xp_zero_list": xp_zero,
        "Xp_zero_pattern_fits": fit,
        "Xp_zero_rule": {
            "rule": "cyclic gap sequence is (a,a,b,b) up to rotation (two adjacent equal gap pairs); this forces n = 2(a+b), i.e. n even",
            "rule_matches_all": rule_match,
            "rows_satisfying_rule": len(rule_rows),
            "by_n_parity": by_parity,
        },
        "verdict_R_nonneg": "PASS" if neg == 0 else "FAIL",
        "rows": rows,
        "seconds": round(time.time() - t0, 2),
    }
    print("  P4: types=%d R-negative=%d Xp-zero=%d (%.2fs)" % (
        len(rows), neg, len(xp_zero), res["P4"]["seconds"]))
    save(res)


# --------------------------------------------------------------------------
# phase: illustrative hand-checkable counterexample for the literal P1 chain
# --------------------------------------------------------------------------
def phase_handcheck(res):
    rows = []
    cases = [
        (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2, 3)),
        (5, cycle_edges(5), (0, 1, 2, 3)),
        (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)], (0, 1, 2, 3)),
    ]
    for (n, edges, terms) in cases:
        r = check_P1_graph(n, edges, terms)
        payload = r.pop("_payload")
        parts = forest_partition_polys(n, edges, terms)
        mm = metrics(parts, ((0, 1), (2, 3)))
        gc = ghost_coeffs(n, edges, [(terms[0], terms[1]), (terms[2], terms[3])])
        r["detail"] = payload
        r["detail"]["Zdisc"] = poly_json(mm["Zdisc"])
        r["detail"]["Nraw"] = poly_json(mm["Nraw"])
        r["detail"]["ghost_coeffs"] = {
            "Z00": poly_json(gc[0]), "Z01": poly_json(gc[1]),
            "Z10": poly_json(gc[2]), "Z11": poly_json(gc[3]),
        }
        rows.append(r)
    res["handcheck_P1"] = rows
    save(res)


# --------------------------------------------------------------------------
def save(res):
    tmp = OUT_JSON + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    os.replace(tmp, OUT_JSON)


def main():
    rng = random.Random(SEED)
    wanted = [a.lower() for a in sys.argv[1:]] or ["sanity", "handcheck", "p1", "p2", "p3", "p4"]
    res = {}
    if os.path.exists(OUT_JSON):
        try:
            with open(OUT_JSON, "r", encoding="utf-8") as fh:
                res = json.load(fh)
        except Exception:
            res = {}
    res["meta"] = {
        "script": "research/r1551_verify.py",
        "task": "task-3 (independent verification of R1551 (P1)-(P4))",
        "seed": SEED,
        "python": sys.version.split()[0],
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "reproduce": "PYTHONIOENCODING=utf-8 python research/r1551_verify.py",
        "definitions": {
            "Z_pi": "sum over forests F of H of t^|F| where pi(F) is the terminal partition",
            "Z_-X": "sum over pi with 0 not~ 1",
            "Z_-Y": "sum over pi with 2 not~ 3",
            "Z_BAD": "Z_-X^-Y - Z_D1 - Z_D2",
            "N": "Z_-X*Z_-Y - Z*Z_BAD",
            "Xp": "Z_D1 - Z_D2",
            "R": "N - Xp^2",
            "D1": "{0,2}|{1,3}",
            "D2": "{0,3}|{1,2}",
        },
    }
    print("== r1551_verify: independent exact verification ==")
    if "sanity" in wanted:
        phase_sanity(res, rng)
    if "handcheck" in wanted:
        phase_handcheck(res)
    if "p1" in wanted:
        phase_P1(res, rng)
    if "p2" in wanted:
        phase_P2(res, rng)
    if "p3" in wanted:
        phase_P3(res, rng)
    if "p4" in wanted:
        phase_P4(res, rng)

    v = {}
    if "P1" in res:
        c = res["P1"]["claims"]
        v["P1_A_Z00_eq_Z"] = "PASS" if c["A_Z00_eq_Z"]["fail"] == 0 else "FAIL"
        v["P1_B_dx_eq_ZnX"] = "PASS" if c["B_dx_eq_ZnX"]["fail"] == 0 else "FAIL"
        v["P1_B_dy_eq_ZnY"] = "PASS" if c["B_dy_eq_ZnY"]["fail"] == 0 else "FAIL"
        v["P1_C_dxdy_eq_ZBAD"] = "PASS" if c["C_dxdy_eq_ZBAD"]["fail"] == 0 else "FAIL"
        v["P1_D_N_eq_Z10Z01_minus_Z00Z11"] = "PASS" if c["D_N_eq_formula"]["fail"] == 0 else "FAIL"
        v["P1_control_dxdy_eq_ZnXnY"] = "PASS" if c["C_dxdy_eq_ZnXnY"]["fail"] == 0 else "FAIL"
        v["P1_control_N_eq_formula_plus_ZD1ZD2"] = "PASS" if c["D_N_eq_repaired"]["fail"] == 0 else "FAIL"
        v["P1_as_stated"] = "PASS" if (c["A_Z00_eq_Z"]["fail"] == 0 and c["B_dx_eq_ZnX"]["fail"] == 0
                                        and c["C_dxdy_eq_ZBAD"]["fail"] == 0
                                        and c["D_N_eq_formula"]["fail"] == 0) else "FAIL"
    if "P2" in res:
        v["P2_R_nonneg"] = "PASS" if res["P2"]["R_negative_configs"] == 0 else "FAIL"
    if "P3" in res:
        v["P3_closed_form"] = res["P3"]["verdict"]
    if "P4" in res:
        v["P4_R_nonneg"] = res["P4"]["verdict_R_nonneg"]
        v["P4_Xp_zero_rule_matches"] = "PASS" if res["P4"]["Xp_zero_rule"]["rule_matches_all"] else "FAIL"
    res["verdicts"] = v
    save(res)
    print("== verdicts ==")
    for k in sorted(v):
        print("   %-36s %s" % (k, v[k]))
    print("written:", OUT_JSON)


if __name__ == "__main__":
    main()
